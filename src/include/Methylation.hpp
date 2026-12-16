/*


Copyright <2024> <Lion Ward Al Raei>

this code was made available only for reviewing purposes. it is not allowed to be used or distributed without the permission of the authors.

*/


#ifndef Methylation_hpp
#define Methylation_hpp

#include <string>
#include <vector>
#include <tuple>
#include <unordered_map>
#include <htslib/sam.h>

// 5mC methylation of CpGs, summed over the reads of one read or one cluster
struct MethylationStats {
    // sum of the 5mC probabilities (ML/256) of all CpG calls
    double prob_sum = 0.0;
    // number of CpG calls (one call per CpG and read)
    uint32_t n_cpg = 0;
    // number of reads with at least one CpG call
    uint32_t n_reads = 0;
};

namespace tandemtwister {

MethylationStats read_cpg_methylation(const bam1_t* read, hts_base_mod_state* state, int64_t window_start, int64_t window_end);

template <typename Cluster>
MethylationStats cluster_cpg_methylation(const Cluster& cluster, const std::unordered_map<std::string, MethylationStats>& read_methylation) {
    /**
     * Sum the CpG methylation of all reads of one cluster
     * @param cluster: The cluster, the first element of each entry is the read name
     * @param read_methylation: The methylation of each read (read name -> stats)
     * @return: The methylation stats of the cluster
     */
    MethylationStats cluster_stats;
    for (const auto& read : cluster) {
        auto it = read_methylation.find(std::get<0>(read));
        if (it == read_methylation.end()) {
            continue;
        }
        cluster_stats.prob_sum += it->second.prob_sum;
        cluster_stats.n_cpg += it->second.n_cpg;
        cluster_stats.n_reads += it->second.n_reads;
    }
    return cluster_stats;
}

std::string format_methylation_fraction(const MethylationStats& stats);

}

#endif /* Methylation_hpp */
