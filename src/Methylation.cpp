/*


Copyright <2024> <Lion Ward Al Raei>

this code was made available only for reviewing purposes. it is not allowed to be used or distributed without the permission of the authors.

*/

#include "include/Methylation.hpp"
#include <algorithm>
#include <cstdio>

namespace tandemtwister {

MethylationStats read_cpg_methylation(const bam1_t* read, hts_base_mod_state* state, int64_t window_start, int64_t window_end) {
    /**
     * Get the 5mC methylation of the CpGs of one read inside a window of the read
     * @param read: The read (with MM/ML tags)
     * @param state: The base modification state, allocated once by the caller and reused for all reads
     * @param window_start: The first read position of the window (0-based, in the orientation of the BAM sequence)
     * @param window_end: The last read position of the window (0-based, inclusive)
     * @return: The methylation stats of the read (empty if the read has no 5mC calls in the window)
     */
    MethylationStats stats;
    const int64_t read_length = read->core.l_qseq;
    if (state == nullptr || read_length < 2) {
        return stats;
    }
    window_start = std::max<int64_t>(window_start, 0);
    window_end = std::min<int64_t>(window_end, read_length - 1);
    if (window_end < window_start) {
        return stats;
    }
    if (bam_parse_basemod(read, state) < 0) {
        return stats;
    }

    // only 5mC (C+m) is used, the 6mA (A+a) and 5hmC (C+h) calls of the read are skipped
    int mod_strand = 0;
    int mod_implicit = 0;
    char mod_canonical = 0;
    if (bam_mods_query_type(state, 'm', &mod_strand, &mod_implicit, &mod_canonical) < 0) {
        return stats;
    }
    if (mod_canonical != 'C') {
        return stats;
    }

    // the 5mC call of each position of the window, -100 means that the position is not listed in the MM tag
    const int not_listed = -100;
    std::vector<int> window_quals(window_end - window_start + 1, not_listed);
    hts_base_mod mods[8];
    int mod_pos = 0;
    int n_mods = 0;
    while ((n_mods = bam_next_basemod(read, state, mods, 8, &mod_pos)) > 0) {
        if (mod_pos > window_end) {
            break;
        }
        if (mod_pos < window_start) {
            continue;
        }
        for (int k = 0; k < std::min(n_mods, 8); ++k) {
            // strand 0 is the strand of the read itself (C+m), I don't use the calls of the other strand (C-m, duplex)
            if (mods[k].modified_base == 'm' && mods[k].strand == 0) {
                window_quals[mod_pos - window_start] = mods[k].qual;
            }
        }
    }

    // the positions from htslib are in the orientation of the BAM sequence, so for a reverse read the C of the
    // CpG of the read is the G of the CG in the BAM sequence
    const bool is_reverse = (read->core.flag & BAM_FREVERSE) != 0;
    const uint8_t* seq = bam_get_seq(read);
    const int64_t first_dinuc = std::max<int64_t>(window_start - 1, 0);
    for (int64_t pos = first_dinuc; pos + 1 < read_length && pos <= window_end; ++pos) {
        // 2 is C and 4 is G in the 4 bit encoding of htslib
        if (bam_seqi(seq, pos) != 2 || bam_seqi(seq, pos + 1) != 4) {
            continue;
        }
        const int64_t call_pos = is_reverse ? pos + 1 : pos;
        if (call_pos < window_start || call_pos > window_end) {
            continue;
        }
        const int qual = window_quals[call_pos - window_start];
        double prob = 0.0;
        if (qual >= 0) {
            prob = (qual + 0.5) / 256.0;
        }
        else if (qual == not_listed && mod_implicit) {
            // with the '.' mode (or no mode) of the MM tag a C that is not listed is not methylated
            prob = 0.0;
        }
        else {
            // '?' mode (not listed) or a call without probability, I don't know anything about this CpG
            continue;
        }
        stats.prob_sum += prob;
        ++stats.n_cpg;
    }
    if (stats.n_cpg > 0) {
        stats.n_reads = 1;
    }
    return stats;
}


std::string format_methylation_fraction(const MethylationStats& stats) {
    /**
     * Format the mean 5mC probability of the CpGs for the VCF
     * @param stats: The methylation stats of an allele
     * @return: The mean 5mC probability with 3 decimals, or "." if there is no CpG call
     */
    if (stats.n_cpg == 0) {
        return ".";
    }
    char buffer[16];
    std::snprintf(buffer, sizeof(buffer), "%.3f", stats.prob_sum / stats.n_cpg);
    return std::string(buffer);
}

}
