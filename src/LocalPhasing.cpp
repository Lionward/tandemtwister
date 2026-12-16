#include "include/TandemTwister.hpp"

// local phasing (-lp): the reads of a region are phased with the heterozygous SNVs in the flanks of the tandem repeat,
// the phase of each read becomes one more column for the clustering (next to length, CN, purity, score and the motifs).
// the idea: stutter reads of the long reads come from both haplotypes, a real second allele comes only from one,
// so with the phase the clustering can tell them apart also when the bam has no HP tags.


void TandemTwister::collectFlankMismatches(bam1_t* read, const std::string& window_ref, uint32_t window_start,
                                           uint32_t tr_start, uint32_t tr_end, ReadSnvObservations& observations) {
    /**
     * Collect the mismatches of a read against the reference in the flanks of the tandem repeat
     * @param read: The read
     * @param window_ref: The reference sequence of the window around the tandem repeat
     * @param window_start: The 0-based start of the window on the reference
     * @param tr_start: The 0-based start of the tandem repeat region (the flank ends here)
     * @param tr_end: The 0-based end of the tandem repeat region (the flank starts here)
     * @param observations: The span of the read in the window and its mismatches (position, base code 0-3)
     */
    // I leave some bases next to the repeat out, the alignment of the long reads is not good there
    const uint32_t guard = 20;
    // mismatches with a lower base quality are sequencing errors in most cases, so they are not counted
    const uint8_t min_base_quality = 10;
    const uint64_t window_end = static_cast<uint64_t>(window_start) + window_ref.size();
    const uint32_t* cigar = bam_get_cigar(read);
    const uint8_t* seq = bam_get_seq(read);
    const uint8_t* qual = bam_get_qual(read);
    uint64_t ref_pos = static_cast<uint64_t>(read->core.pos);
    uint64_t read_pos = 0;
    observations.ref_start = static_cast<uint32_t>(std::max<uint64_t>(ref_pos, window_start));
    observations.ref_end = static_cast<uint32_t>(std::min<uint64_t>(static_cast<uint64_t>(bam_endpos(read)), window_end));
    observations.mismatches.clear();

    for (uint32_t c = 0; c < read->core.n_cigar; ++c) {
        const uint32_t op = bam_cigar_op(cigar[c]);
        const uint64_t len = bam_cigar_oplen(cigar[c]);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            // only the part of the operation inside the window is checked, the rest of the read is skipped
            uint64_t k_start = (window_start > ref_pos) ? window_start - ref_pos : 0;
            uint64_t k_end = (window_end > ref_pos) ? std::min<uint64_t>(len, window_end - ref_pos) : 0;
            for (uint64_t k = k_start; k < k_end; ++k) {
                const uint64_t pos = ref_pos + k;
                if (pos + guard >= tr_start && pos <= static_cast<uint64_t>(tr_end) + guard) {
                    continue;
                }
                const char ref_base = static_cast<char>(std::toupper(window_ref[pos - window_start]));
                const char read_base = seq_nt16_str[bam_seqi(seq, read_pos + k)];
                if (ref_base == read_base) {
                    continue;
                }
                const char* bases = "ACGT";
                const char* ref_hit = std::strchr(bases, ref_base);
                const char* read_hit = std::strchr(bases, read_base);
                if (ref_base == '\0' || read_base == '\0' || ref_hit == nullptr || read_hit == nullptr) {
                    continue;
                }
                if (qual[0] != 0xff && qual[read_pos + k] < min_base_quality) {
                    continue;
                }
                observations.mismatches.emplace_back(static_cast<uint32_t>(pos), static_cast<uint8_t>(read_hit - bases));
            }
            ref_pos += len;
            read_pos += len;
        }
        else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
            read_pos += len;
        }
        else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
            ref_pos += len;
        }
        if (ref_pos >= window_end) {
            break;
        }
    }
}


std::vector<double> TandemTwister::localPhaseScores(const std::vector<ReadSnvObservations>& observations, const std::string& region) {
    /**
     * Phase the reads of a region with the heterozygous SNVs in the flanks
     * @param observations: The span and the mismatches of each read (same order as the reads of the region)
     * @param region: The region (only for the log)
     * @return: The phase of each read between -1 and 1 (0 = no SNV covered), empty if the region can't be phased
     */
    const uint16_t min_alt_reads = 3;
    const double min_alt_frac = 0.2;
    const double max_alt_frac = 0.8;
    // a site has to agree with the phase of the reads at least this much, otherwise it is a sequencing error and not a SNV
    const double min_site_consistency = 0.6;
    const double confident_phase = 0.5;
    const uint16_t min_reads_per_haplotype = 2;
    const size_t n_reads = observations.size();
    if (n_reads < 2 * min_reads_per_haplotype) {
        return {};
    }

    // step 1: the candidate SNVs, positions where a part of the reads (not all of them) have the same other base
    std::map<uint32_t, std::array<uint16_t, 4>> alt_counts;
    for (const auto& read : observations) {
        for (const auto& [pos, base] : read.mismatches) {
            auto it = alt_counts.find(pos);
            if (it == alt_counts.end()) {
                it = alt_counts.emplace(pos, std::array<uint16_t, 4>{0, 0, 0, 0}).first;
            }
            ++it->second[base];
        }
    }
    std::vector<std::pair<uint32_t, uint8_t>> sites;
    for (const auto& [pos, counts] : alt_counts) {
        uint8_t best_base = static_cast<uint8_t>(std::max_element(counts.begin(), counts.end()) - counts.begin());
        uint16_t alt_reads = counts[best_base];
        if (alt_reads < min_alt_reads) {
            continue;
        }
        uint32_t coverage = 0;
        for (const auto& read : observations) {
            if (read.ref_start <= pos && pos < read.ref_end) {
                ++coverage;
            }
        }
        double alt_frac = static_cast<double>(alt_reads) / std::max<uint32_t>(coverage, 1);
        if (alt_frac < min_alt_frac || alt_frac > max_alt_frac) {
            continue;
        }
        sites.emplace_back(pos, best_base);
    }
    if (sites.size() < 2) {
        spdlog::debug("local phasing: region {} has {} SNV sites, not phased", region, sites.size());
        return {};
    }

    // step 2: the read x site matrix, +1 the read has the other base, -1 the read has the reference base (or another base), 0 not covered
    const size_t n_sites = sites.size();
    std::vector<std::vector<int8_t>> read_sites(n_reads, std::vector<int8_t>(n_sites, 0));
    for (size_t i = 0; i < n_reads; ++i) {
        std::unordered_map<uint32_t, uint8_t> read_mismatches(observations[i].mismatches.begin(), observations[i].mismatches.end());
        for (size_t j = 0; j < n_sites; ++j) {
            const uint32_t pos = sites[j].first;
            if (pos < observations[i].ref_start || pos >= observations[i].ref_end) {
                continue;
            }
            auto it = read_mismatches.find(pos);
            read_sites[i][j] = (it != read_mismatches.end() && it->second == sites[j].second) ? 1 : -1;
        }
    }

    // step 3: the haplotype of the sites. the main direction of the site x site matrix (power iteration, armadillo is not linked
    // to lapack here) gives the sites that go together, then I refine it a few times: phase of the reads from the sites,
    // sites from the phase of the reads, and the sites that don't fit to the phase of the reads are dropped
    std::vector<double> site_site(n_sites * n_sites, 0.0);
    for (size_t i = 0; i < n_reads; ++i) {
        for (size_t a = 0; a < n_sites; ++a) {
            if (read_sites[i][a] == 0) {
                continue;
            }
            for (size_t b = 0; b < n_sites; ++b) {
                site_site[a * n_sites + b] += read_sites[i][a] * read_sites[i][b];
            }
        }
    }
    std::vector<double> direction(n_sites, 1.0);
    // I start with the first site as +1 and the others from its correlation, so the start is not orthogonal to the answer
    for (size_t b = 0; b < n_sites; ++b) {
        direction[b] = (site_site[b] >= 0) ? 1.0 : -1.0;
    }
    for (uint16_t iteration = 0; iteration < 50; ++iteration) {
        std::vector<double> next(n_sites, 0.0);
        double norm = 0;
        for (size_t a = 0; a < n_sites; ++a) {
            for (size_t b = 0; b < n_sites; ++b) {
                next[a] += site_site[a * n_sites + b] * direction[b];
            }
            norm += next[a] * next[a];
        }
        if (norm == 0) {
            break;
        }
        norm = std::sqrt(norm);
        for (size_t a = 0; a < n_sites; ++a) {
            direction[a] = next[a] / norm;
        }
    }
    std::vector<double> haplotype(n_sites, 1.0);
    for (size_t j = 0; j < n_sites; ++j) {
        haplotype[j] = (direction[j] >= 0) ? 1.0 : -1.0;
    }

    // phase of each read: the mean agreement of the read with the haplotype over the used sites it covers
    auto phase_of_reads = [&]() {
        std::vector<double> phase(n_reads, 0.0);
        for (size_t i = 0; i < n_reads; ++i) {
            double sum = 0;
            uint32_t covered = 0;
            for (size_t j = 0; j < n_sites; ++j) {
                if (read_sites[i][j] == 0 || haplotype[j] == 0) {
                    continue;
                }
                sum += read_sites[i][j] * haplotype[j];
                ++covered;
            }
            phase[i] = (covered > 0) ? sum / covered : 0.0;
        }
        return phase;
    };
    std::vector<double> read_phase(n_reads, 0.0);
    for (uint16_t iteration = 0; iteration < 5; ++iteration) {
        read_phase = phase_of_reads();
        for (size_t j = 0; j < n_sites; ++j) {
            double agreement = 0;
            double site_coverage = 0;
            for (size_t i = 0; i < n_reads; ++i) {
                if (read_sites[i][j] == 0 || read_phase[i] == 0) {
                    continue;
                }
                double read_sign = (read_phase[i] > 0) ? 1.0 : -1.0;
                agreement += read_sign * read_sites[i][j];
                site_coverage += 1.0;
            }
            if (site_coverage == 0 || std::abs(agreement) / site_coverage < min_site_consistency) {
                // the site doesn't fit to the phase of the reads, it is not used anymore
                haplotype[j] = 0.0;
                continue;
            }
            haplotype[j] = (agreement >= 0) ? 1.0 : -1.0;
        }
    }
    read_phase = phase_of_reads();

    const size_t used_sites = std::count_if(haplotype.begin(), haplotype.end(), [](double h) { return h != 0.0; });
    const size_t reads_hap_1 = std::count_if(read_phase.begin(), read_phase.end(), [&](double p) { return p > confident_phase; });
    const size_t reads_hap_2 = std::count_if(read_phase.begin(), read_phase.end(), [&](double p) { return p < -confident_phase; });
    spdlog::debug("local phasing: region {} sites {} used {} reads hap1 {} hap2 {} of {}", region, n_sites, used_sites, reads_hap_1, reads_hap_2, n_reads);
    if (used_sites < 2 || reads_hap_1 < min_reads_per_haplotype || reads_hap_2 < min_reads_per_haplotype) {
        return {};
    }
    return read_phase;
}
