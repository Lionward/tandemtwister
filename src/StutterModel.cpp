#include "include/TandemTwister.hpp"
#include <array>
#include <cctype>
#include <cmath>

// stutter model (-stm)
//
// the reads of a locus are split into two clusters, and each cluster becomes an allele. in a short tandem repeat many reads
// are one motif shorter or longer than their allele (stutter), and the long reads (ONT, CLR) add their own small length
// errors. at a homozygous locus these reads can form a second cluster, and then the locus is called heterozygous with a
// second allele one motif away from the first one. this is the most common error at the loci with a motif of 2 bp or more.
//
// here every read gives only one number, its length, and the two alleles of the clusters are tested again: are the reads
// better explained by one allele (homozygous) or by both (heterozygous)? the answer needs to know how often a read is
// 1, 2, ... bp too short or too long, which depends on the motif, the length of the allele and its longest run of one base.
// this error profile and the share of heterozygous loci are not set by hand: they are
// learned from the reads of the sample itself, over all loci together, with expectation-maximization (EM), in the same way
// as the homopolymer model does it.
//
// what the model does and what it doesn't do:
//   - it only turns a heterozygous call into a homozygous one, it never splits an allele. the allele it keeps is the one of
//     the two clusters that explains the reads better, its sequence stays the consensus of that cluster
//   - it only tests two alleles that are at most 2 motifs apart, alleles further apart are not stutter
//   - homopolymers (1 bp motifs) are left to the homopolymer model
//   - it runs after the homopolymer model: the runs of one base inside the alleles have their called length then, so two
//     alleles that only differed by a run that was 1 bp off are already the same, and the lengths of the alleles are right
//   - EM needs enough loci: with less than 200 loci the start profile is used

namespace {

constexpr int kMaxError = 20;           // the error profile has one value for each error -20 .. +20 bp, and one for the rest
constexpr int kNumErrorBins = 2 * kMaxError + 2;
constexpr int kNumMotifBins = 6;        // smallest motif of the locus: 2, 3, 4, 5, 6, 7 or more bp
// length of the longer allele: < 20, 20 - 29, 30 - 44, 45 - 59, 60 - 79, 80 - 99, 100 - 149, 150 - 199, >= 200 bp. the reads of a
// longer allele have more length errors, and the share of stutter reads grows with the number of motifs
constexpr std::array<size_t, 8> kLengthBinStarts = {20, 30, 45, 60, 80, 100, 150, 200};
constexpr int kNumLengthBins = static_cast<int>(kLengthBinStarts.size()) + 1;
// longest run of one base in the alleles: < 4, 4 - 5, 6 - 7, 8 - 9, 10 - 11, 12 - 14, >= 15 bp. long reads (above all ONT) lose
// and gain bases mostly in such runs, so a locus with a long run has many more reads that are 1 or 2 bp off, also when the
// motif is longer. without this, these reads looked like a second allele
constexpr std::array<size_t, 6> kRunBinStarts = {4, 6, 8, 10, 12, 15};
constexpr int kNumRunBins = static_cast<int>(kRunBinStarts.size()) + 1;
// one profile for each pair of a length bin and a run bin
constexpr int kNumShapeBins = kNumLengthBins * kNumRunBins;
constexpr double kMaxMotifsApart = 2.0; // only alleles that are at most this many motifs apart are tested
constexpr int kIterations = 10;
constexpr size_t kMinLociForEm = 200;
// a read outside of -20 .. +20 bp gets the probability of the last bin, spread over this many bp
constexpr double kTailWidth = 50.0;

using Profile = std::array<std::array<std::array<double, kNumErrorBins>, kNumShapeBins>, kNumMotifBins>;

struct Locus {
    size_t record = 0;
    int motif_bin = 0;
    int shape_bin = 0;                  // length bin * kNumRunBins + run bin
    int64_t length_a = 0;               // length of allele 1 (first cluster)
    int64_t length_b = 0;               // length of allele 2, the same as length_a if the locus is already homozygous
    const std::vector<uint32_t>* reads = nullptr;
};

struct Parameters {
    Profile profile{};
    double het = 0.5;
};

int errorBin(int64_t error) {
    /**
     * The bin of the error profile for the length error of a read
     * @param error: The length of the read - the length of the allele
     * @return: The bin, the last one for all errors outside of -kMaxError .. kMaxError
     */
    if (error < -kMaxError || error > kMaxError) {
        return kNumErrorBins - 1;
    }
    return static_cast<int>(error) + kMaxError;
}

double errorProbability(const std::array<double, kNumErrorBins>& bins, int64_t error) {
    /**
     * The probability of a length error of a read
     * @param bins: The error profile of the locus
     * @param error: The length of the read - the length of the allele
     * @return: The probability
     */
    const int bin = errorBin(error);
    if (bin == kNumErrorBins - 1) {
        return bins[bin] / kTailWidth;
    }
    return bins[bin];
}

int lengthBin(size_t length) {
    /**
     * The bin of the error profile for the length of the longer allele
     * @param length: The length of the allele
     * @return: The bin (0 .. kNumLengthBins - 1)
     */
    int bin = 0;
    while (bin < static_cast<int>(kLengthBinStarts.size()) && length >= kLengthBinStarts[bin]) {
        ++bin;
    }
    return bin;
}

int runBin(const std::vector<std::string>& alleles) {
    /**
     * The bin of the error profile for the longest run of one base in the alleles
     * @param alleles: The sequences of the alleles, the first base is the anchor base in front of the repeat and is not counted
     * @return: The bin (0 .. kNumRunBins - 1)
     */
    size_t longest = 0;
    for (const std::string& allele : alleles) {
        size_t run = 0;
        for (size_t i = 1; i < allele.size(); ++i) {
            const bool same = (i > 1 && std::toupper(static_cast<unsigned char>(allele[i])) == std::toupper(static_cast<unsigned char>(allele[i - 1])));
            run = same ? run + 1 : 1;
            longest = std::max(longest, run);
        }
    }
    int bin = 0;
    while (bin < static_cast<int>(kRunBinStarts.size()) && longest >= kRunBinStarts[bin]) {
        ++bin;
    }
    return bin;
}

Parameters startParameters() {
    /**
     * The parameters before EM: most reads have the length of their allele, fewer reads are further off
     * @return: The start parameters
     */
    Parameters parameters;
    std::array<double, kNumErrorBins> bins{};
    double total = 0.0;
    for (int k = 0; k < kNumErrorBins - 1; ++k) {
        bins[k] = std::exp(-std::abs(k - kMaxError));
        total += bins[k];
    }
    bins[kNumErrorBins - 1] = 1e-3;
    total += bins[kNumErrorBins - 1];
    for (double& bin : bins) {
        bin /= total;
    }
    for (auto& by_length : parameters.profile) {
        by_length.fill(bins);
    }
    return parameters;
}

std::array<double, 3> genotypePosterior(const Locus& locus, const Parameters& parameters) {
    /**
     * The posterior of the three genotypes of a locus: homozygous for allele 1, homozygous for allele 2, heterozygous
     * @param locus: The locus
     * @param parameters: The error profile and the share of heterozygous loci
     * @return: The posterior of each genotype, a locus that is already homozygous gets {1, 0, 0}
     */
    if (locus.length_a == locus.length_b) {
        return {1.0, 0.0, 0.0};
    }
    const auto& bins = parameters.profile[locus.motif_bin][locus.shape_bin];
    double log_a = 0.0;
    double log_b = 0.0;
    double log_het = 0.0;
    for (const uint32_t length : *locus.reads) {
        const double from_a = errorProbability(bins, static_cast<int64_t>(length) - locus.length_a);
        const double from_b = errorProbability(bins, static_cast<int64_t>(length) - locus.length_b);
        log_a += std::log(from_a);
        log_b += std::log(from_b);
        log_het += std::log(0.5 * from_a + 0.5 * from_b);
    }
    // the homozygous genotypes share the prior 1 - het
    std::array<double, 3> log_posterior = {log_a + std::log(0.5 * (1.0 - parameters.het)),
                                           log_b + std::log(0.5 * (1.0 - parameters.het)),
                                           log_het + std::log(parameters.het)};
    const double best = std::max({log_posterior[0], log_posterior[1], log_posterior[2]});
    std::array<double, 3> posterior{};
    double total = 0.0;
    for (int g = 0; g < 3; ++g) {
        posterior[g] = std::exp(log_posterior[g] - best);
        total += posterior[g];
    }
    for (double& value : posterior) {
        value /= total;
    }
    return posterior;
}

} // namespace


void TandemTwister::genotypeStutter(std::vector<vcfRecordInfoReads>& records) {
    /**
     * Test the heterozygous calls of all loci with a motif of 2 bp or more: learn the error profile of the read lengths with
     * EM over all loci, then call a locus homozygous if its reads are better explained by one of its two alleles
     * @param records: All VCF records of the run, only the records with read lengths (stutter_read_lengths) are used
     */
    std::vector<Locus> loci;
    for (size_t i = 0; i < records.size(); ++i) {
        const vcfRecordInfoReads& record = records[i];
        if (record.stutter_read_lengths.size() < std::max<size_t>(this->minReadsInRegion, 1) || record.alleles_seq.size() < 2 || record.motifs.empty()) {
            continue;
        }
        if (record.alleles_seq[0].empty() || record.alleles_seq[1].empty()) {
            continue;
        }
        size_t motif_length = record.motifs[0].size();
        for (const std::string& motif : record.motifs) {
            motif_length = std::min(motif_length, motif.size());
        }
        // homopolymers are genotyped by the homopolymer model
        if (motif_length < 2) {
            continue;
        }
        Locus locus;
        locus.record = i;
        locus.motif_bin = static_cast<int>(std::min<size_t>(motif_length, kNumMotifBins + 1) - 2);
        locus.length_a = static_cast<int64_t>(record.alleles_seq[0].size());
        locus.length_b = record.second_allele_is_copy ? locus.length_a : static_cast<int64_t>(record.alleles_seq[1].size());
        locus.shape_bin = lengthBin(static_cast<size_t>(std::max(locus.length_a, locus.length_b))) * kNumRunBins + runBin(record.alleles_seq);
        locus.reads = &record.stutter_read_lengths;
        // alleles that are far apart are not stutter, these loci are not used at all (also not for the profile)
        if (std::abs(locus.length_a - locus.length_b) > kMaxMotifsApart * static_cast<double>(motif_length)) {
            continue;
        }
        loci.push_back(locus);
    }
    if (loci.empty()) {
        return;
    }
    // the records come in the order the threads finished, I sort the loci by position so that the sums of EM are always done
    // in the same order and the calls don't change from run to run
    std::sort(loci.begin(), loci.end(), [&](const Locus& first, const Locus& second) {
        const vcfRecordInfoReads& a = records[first.record];
        const vcfRecordInfoReads& b = records[second.record];
        return std::tie(a.chr, a.start_pos, a.region) < std::tie(b.chr, b.start_pos, b.region);
    });

    // EM over all loci. the homozygous loci only add to the profile, the tested ones add to the profile and to the share of
    // heterozygous loci
    Parameters parameters = startParameters();
    const int iterations = (loci.size() >= kMinLociForEm) ? kIterations : 0;
    if (iterations == 0) {
        spdlog::info("Stutter model: only {} loci with reads (at least {} are needed to learn the model), the start profile is used", loci.size(), kMinLociForEm);
    }
    for (int iteration = 0; iteration < iterations; ++iteration) {
        // pseudo counts, so a bin without reads doesn't get a probability of 0
        Profile counts{};
        for (auto& by_length : counts) {
            for (auto& bins : by_length) {
                bins.fill(0.5);
            }
        }
        double het_sum = 0.0;
        double n_tested = 0.0;
        for (const Locus& locus : loci) {
            const std::array<double, 3> posterior = genotypePosterior(locus, parameters);
            const auto& bins = parameters.profile[locus.motif_bin][locus.shape_bin];
            auto& locus_counts = counts[locus.motif_bin][locus.shape_bin];
            if (locus.length_a != locus.length_b) {
                het_sum += posterior[2];
                n_tested += 1.0;
            }
            for (const uint32_t length : *locus.reads) {
                const int64_t error_a = static_cast<int64_t>(length) - locus.length_a;
                const int64_t error_b = static_cast<int64_t>(length) - locus.length_b;
                // homozygous: the read comes from that allele
                locus_counts[errorBin(error_a)] += posterior[0];
                locus_counts[errorBin(error_b)] += posterior[1];
                // heterozygous: the read comes from the allele that explains it better, in proportion
                if (posterior[2] > 1e-6) {
                    const double from_a = errorProbability(bins, error_a);
                    const double from_b = errorProbability(bins, error_b);
                    const double share_a = from_a / (from_a + from_b);
                    locus_counts[errorBin(error_a)] += posterior[2] * share_a;
                    locus_counts[errorBin(error_b)] += posterior[2] * (1.0 - share_a);
                }
            }
        }
        for (int m = 0; m < kNumMotifBins; ++m) {
            for (int l = 0; l < kNumShapeBins; ++l) {
                double total = 0.0;
                for (double count : counts[m][l]) {
                    total += count;
                }
                for (int k = 0; k < kNumErrorBins; ++k) {
                    parameters.profile[m][l][k] = counts[m][l][k] / total;
                }
            }
        }
        if (n_tested > 0.0) {
            parameters.het = std::clamp(het_sum / n_tested, 0.05, 0.95);
        }
    }

    // the call of each tested locus: homozygous if the two homozygous genotypes together are more likely than the heterozygous one
    size_t n_tested = 0;
    size_t n_homozygous = 0;
    for (const Locus& locus : loci) {
        if (locus.length_a == locus.length_b) {
            continue;
        }
        ++n_tested;
        const std::array<double, 3> posterior = genotypePosterior(locus, parameters);
        if (posterior[0] + posterior[1] <= posterior[2]) {
            continue;
        }
        ++n_homozygous;
        // the allele that explains the reads better is kept for both copies, the reads of both clusters belong to it
        const size_t keep = (posterior[0] >= posterior[1]) ? 0 : 1;
        const size_t other = 1 - keep;
        vcfRecordInfoReads& record = records[locus.record];
        const auto repeat_length = [](const std::string& allele) { return allele.empty() ? 0 : static_cast<int32_t>(allele.size()) - 1; };
        record.stutter_posterior = static_cast<float>(posterior[0] + posterior[1]);
        record.merged_lengths = {repeat_length(record.alleles_seq[keep]), repeat_length(record.alleles_seq[other])};
        if (record.cluster_sizes.size() == 2) {
            record.merged_reads = {static_cast<int32_t>(record.cluster_sizes[keep]), static_cast<int32_t>(record.cluster_sizes[other])};
        }
        record.run_changes[other] = record.run_changes[keep];
        record.alleles_seq[other] = record.alleles_seq[keep];
        if (record.alleles_CN.size() > keep) {
            record.alleles_CN.resize(2, 0);
            record.alleles_CN[other] = record.alleles_CN[keep];
        }
        if (record.motif_occurrences_alleles.size() > keep) {
            record.motif_occurrences_alleles.resize(2);
            record.motif_occurrences_alleles[other] = record.motif_occurrences_alleles[keep];
        }
        if (record.motifs_intervals_alleles.size() > keep) {
            record.motifs_intervals_alleles.resize(2);
            record.motifs_intervals_alleles[other] = record.motifs_intervals_alleles[keep];
        }
        if (record.alleles_methylation.size() > keep) {
            // the reads of both clusters are one allele now, the methylation of the kept cluster is used for both
            record.alleles_methylation.resize(2);
            record.alleles_methylation[other] = record.alleles_methylation[keep];
        }
        uint32_t n_reads = 0;
        for (const uint32_t size : record.cluster_sizes) {
            n_reads += size;
        }
        record.cluster_sizes = {n_reads, n_reads};
        record.second_allele_is_copy = true;
    }
    spdlog::info("Stutter model: {} loci, heterozygous share {:.3f}, {} of {} tested heterozygous loci are homozygous, reads with the exact length (2 bp motif, 30-44 bp, no run of 4 bp) {:.3f}",
                 loci.size(), parameters.het, n_homozygous, n_tested, parameters.profile[0][2 * kNumRunBins][kMaxError]);
}
