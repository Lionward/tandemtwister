#ifndef TANDEMTWISTER_SOMATICMODEL_HPP
#define TANDEMTWISTER_SOMATICMODEL_HPP

#include <array>
#include <cstdint>
#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>
#include "MoleculeTable.hpp"

// The test of the somatic mode: does a haplotype have more reads with another length than the sequencing errors can explain?
// 1. the error model: how often a read is at least 1, 2, 3, ... motifs too long or too short, for each class of repeats (learned from all
//    repeats of the sample or read from a file). rho tells how different the repeats of one class are (beta-binomial distribution)
// 2. optional: reads of other people at the same repeat (background) make the error rate of this repeat more exact
// 3. optional: the inherited length comes from a normal sample of the same person, so changes in all cells of a tumour are found too

namespace tandemtwister {

// ONT makes very different errors on the two strands and in reads of low quality. 0 to 2: the strand that shows the motif (e.g. AG),
// 3 to 5: the other strand (CT), each with a base quality below 28, below 36 and higher
constexpr size_t n_read_kinds = 6;
using ReadKinds = std::array<int, n_read_kinds>;
size_t read_kind(const std::string& motif, char strand, double base_quality);

struct SomaticHaplotype {
    std::string region = "";
    std::string motif = "";
    int haplotype = 0;                 // HP tag, 0 for the only haplotype of chrX and chrY in a male. without tags: 1 = short allele, 2 = long allele
    const char* phasing = "HP";        // how the reads were assigned: HP (tags), haploid, or without tags by the length:
                                       // length (two clearly different alleles), close (two alleles that overlap: only shorter reads of the short one and
                                       // longer reads of the long one can be tested), same (both alleles have the same length), none (not clear)
    std::map<int64_t, int> lengths;    // length of the repeat in the reads -> number of reads
    std::map<int64_t, ReadKinds> kinds; // the same reads by strand and quality, see read_kind
    int reads = 0;
    int64_t inherited = -1;            // the most common length
    int sequence_class = 0;            // class of the motif by its size and bases, set by finish_haplotype
};

struct SomaticCall {
    std::string status = "";           // mosaic, not_mosaic, few_reads, not_phased, no_model (no error rates for this motif and length), high_depth (more than 1.75 times the usual reads: duplicated DNA), no_normal, in_normal (the normal sample has the new length as well), like_other_copy (enough changed reads, but with the length of the other copy: they can be reads with the wrong haplotype tag), uneven_copies (one copy has far more reads than the other, so the new length can be the inherited one of the other copy), only for ONT: both_copies (the other copy has the same new length: wrong tags or a typical error), irregular (many lengths that do not differ by whole motifs)
    int64_t inherited = -1;
    bool longer = true;
    int units = 0;                     // the changed reads differ by at least so many motifs
    int changed_reads = 0;
    double noise = 0;                  // expected part of the reads that look changed because of errors
    double fraction = 0, fraction_low = 0, fraction_high = 0;
    int64_t changed_median = -1, changed_min = -1, changed_max = -1;
    double p = 1;                      // corrected for the number of sizes that were tested
    double q = 1;                      // false discovery rate (Benjamini-Hochberg)
    bool like_other_haplotype = false; // the new length is the length of the other haplotype: possibly wrong phasing
};

struct ErrorRate {
    double p = 1e-4;                   // part of the reads
    double rho = 0.01;                 // how different the repeats of the class are, 0 = all the same
    size_t haplotypes = 0;
};
using ErrorKey = std::tuple<int, int, int, bool>; // motif class, length class, number of motifs, longer
struct ErrorModel {
    std::map<ErrorKey, ErrorRate> rates;
    // only for ONT: how many times more errors than the average has each kind of reads, for a motif class and 1, 2 to 3 or more motifs (0 to 2)
    std::map<std::pair<int, int>, std::array<double, n_read_kinds>> kinds;
    ErrorRate wrong_tags{0, 0, 0};     // part of the reads with the haplotype tag of the other copy, p = 0: not known
};
using SomaticTable = std::unordered_map<std::string, std::vector<SomaticHaplotype>>; // region -> haplotypes

struct SomaticOptions {
    int min_reads = 10;                // of one haplotype
    int min_changed = 3;               // needed for a call
    int min_changed_large = 2;         // the same for changes of at least 5 motifs and large_change bases
    int64_t large_change = 20;
    double max_p = 1e-3;
    double min_base_quality = 15;      // of the repeat in the read
    double max_background_reads = 200; // the reads of other people at a repeat count at most as much as so many reads
};

// splits the reads of a region by haplotype. reads of low quality and of a second phase block are left out
std::vector<SomaticHaplotype> somatic_haplotypes(const std::string& region, const std::string& motif, const std::vector<MoleculeRecord>& molecules, bool haploid, double min_base_quality);

// counts the reads and finds the inherited length, to be called when all lengths are added
void finish_haplotype(SomaticHaplotype& haplotype);

ErrorModel learn_error_model(const std::vector<SomaticHaplotype>& haplotypes, int min_reads, bool with_kinds, uint32_t threads);
ErrorRate learn_wrong_tags(const std::vector<SomaticHaplotype>& haplotypes, int min_reads); // depends on the sample and its phasing
bool write_error_model(const ErrorModel& model, const std::string& file);
ErrorModel read_error_model(const std::string& file);

std::vector<SomaticCall> test_haplotypes(const std::vector<SomaticHaplotype>& haplotypes, const ErrorModel& model, const std::vector<SomaticTable>& background,
                                         const SomaticTable* normal, const SomaticOptions& options, uint32_t threads);

// the output table can be read again as background or as normal sample
bool write_somatic_table(const std::string& file, const std::vector<SomaticHaplotype>& haplotypes, const std::vector<SomaticCall>& calls);
std::vector<SomaticHaplotype> read_somatic_table(const std::string& file);
SomaticTable by_region(std::vector<SomaticHaplotype> haplotypes);

} // namespace tandemtwister

#endif
