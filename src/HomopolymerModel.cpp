#include "include/TandemTwister.hpp"
#include <array>
#include <cctype>
#include <cmath>
#include <limits>

// homopolymer model (-hpm)
//
// the alleles of the other loci are a consensus of the reads of each cluster. in a homopolymer the long reads (ONT, CLR) get
// the length wrong very often, mostly by 1 bp, so the consensus of each haplotype is often 1 bp off and a homozygous locus
// gets two different lengths. here every read gives only one number, its length change against the reference, and the
// genotype is the pair of lengths that explains the reads of the locus best.
//
// the error profile of the reads (how often a read is 1, 2, ... bp too short or too long), the distribution of the allele
// changes and the share of heterozygous loci are not trained beforehand and not set by hand: they are learned from the reads
// of the sample itself, over all its homopolymer loci together, with expectation-maximization (EM). a new chemistry or
// basecaller needs no new model file.
//
// runs inside other repeats: a run of at least 9 bp inside a locus with a longer motif (e.g. the poly-A of an Alu in a
// VNTR) has the same problem, the rest of its allele is fine. such a run is one more locus of the model, its reads are
// phased by the cluster they belong to, and the called length replaces the length of the run in the consensus of each
// allele. the run is found in the allele by the bases next to it; if they are found more than once or not at all, the
// allele is left as it is.
//
// what the model needs and where it is weak:
//   - it needs phased reads: without any phase it can't tell a homozygous locus with noisy reads from a heterozygous one
//     with 1 bp between the alleles, and calls too many heterozygous loci
//   - its weak point: at some loci all reads are off by 1 bp in the same direction (on both strands). the reads can't
//     tell this from a real 1 bp allele, so some loci that have the reference length are called 1 bp off
//   - EM needs enough loci: with few loci the learned profile is unstable, so with less than 200 loci the start profile is used

namespace {

constexpr int kAnchorDistance = 5;      // the anchors are 5 bp outside of the run on each side
constexpr int kAnchorShift = 10;        // an anchor in a deletion of the read is moved outwards, at most this far
constexpr int kMaxChange = 12;          // candidate alleles: -12 .. +12 bp against the reference
constexpr int kNumCandidates = 2 * kMaxChange + 1;
constexpr int kMaxError = 8;            // the error profile has one value for each error -8 .. +8 bp, and one for the rest
constexpr int kNumErrorBins = 2 * kMaxError + 2;
// length of the run in the reference: < 11, then one bin per 2 bp up to 24, then 25 - 27, 28 - 31 and >= 32 bp
constexpr std::array<uint32_t, 10> kLengthBinStarts = {11, 13, 15, 17, 19, 21, 23, 25, 28, 32};
constexpr int kNumLengthBins = static_cast<int>(kLengthBinStarts.size()) + 1;
constexpr int kNumQualityBins = 3;      // lowest base quality of the read in the run: < 20, 20 - 29, >= 30
constexpr int kIterations = 8;
constexpr size_t kMinLociForEm = 200;
constexpr uint32_t kMinEmbeddedRun = 9;  // runs inside a locus with a longer motif get the model from this length on
constexpr size_t kRunContext = 8;       // bases on each side that find a run of the reference in an allele
constexpr int64_t kReadContext = 3;     // bases on each side that find a run of the reference in a read
constexpr int64_t kReadMargin = 10;     // the run is searched this far outside of the anchors
constexpr double kLog2 = 0.69314718055994530942;

using Profile = std::array<std::array<std::array<double, kNumErrorBins>, kNumQualityBins>, kNumLengthBins>;

int lengthBin(uint32_t length) {
    /**
     * The bin of the error profile for the length of the run in the reference
     * @param length: The length of the run in the reference
     * @return: The bin (0 .. kNumLengthBins - 1)
     */
    // the bin comes from the reference length of the locus and not from the length of the candidate allele: with the
    // candidate length, EM could explain the reads with a shifted genotype and a shifted profile.
    // the reads lose more bases the longer the run is. with wide bins the runs at the long end of a bin were called too
    // short and those at the short end too long, so the bins are 2 bp wide where most runs are
    int bin = 0;
    while (bin < static_cast<int>(kLengthBinStarts.size()) && length >= kLengthBinStarts[static_cast<size_t>(bin)]) {
        ++bin;
    }
    return bin;
}

int qualityBin(uint8_t quality) {
    /**
     * The bin of the error profile for the lowest base quality of the read in the run
     * @param quality: The lowest base quality
     * @return: The bin (0, 1 or 2)
     */
    if (quality < 20) {
        return 0;
    }
    if (quality < 30) {
        return 1;
    }
    return 2;
}

int errorBin(int error) {
    /**
     * The bin of the error profile for a read that is error bp off
     * @param error: Read change - allele change
     * @return: The bin, errors beyond -8 .. +8 share the last bin
     */
    if (error < -kMaxError || error > kMaxError) {
        return kNumErrorBins - 1;
    }
    return error + kMaxError;
}

double logAddExp(double a, double b) {
    /**
     * log(exp(a) + exp(b)) without overflow
     */
    if (a == -std::numeric_limits<double>::infinity()) {
        return b;
    }
    if (b == -std::numeric_limits<double>::infinity()) {
        return a;
    }
    const double high = std::max(a, b);
    return high + std::log1p(std::exp(-std::fabs(a - b)));
}

// one homopolymer locus in the EM
struct Locus {
    size_t record = 0;                      // index of its VCF record
    int run = -1;                           // index of the run in record.embedded_homopolymers, -1 for a homopolymer locus
    int length_bin = 0;
    int reference_length = 0;
    bool one_copy = false;
    std::vector<HomopolymerRead> reads;
};

// the parameters of the model
struct Parameters {
    Profile log_profile{};                                  // log P(error | length bin, quality bin)
    std::array<double, kNumCandidates> log_pi{};            // log share of the allele changes
    double het = 0.3;                                       // share of heterozygous loci
};

Parameters startParameters() {
    /**
     * The start of EM: 0.4 of the reads have the exact length, the rest halves with each bp on both sides; half of the
     * alleles have the reference length; 0.3 of the loci are heterozygous. EM moves all of it
     */
    Parameters parameters;
    std::array<double, kNumErrorBins> profile{};
    double total = 0.0;
    for (int error = -kMaxError; error <= kMaxError; ++error) {
        profile[errorBin(error)] = (error == 0) ? 0.4 : 0.3 * std::pow(0.5, std::abs(error));
        total += profile[errorBin(error)];
    }
    profile[kNumErrorBins - 1] = 0.01;
    total += 0.01;
    for (auto& by_quality : parameters.log_profile) {
        for (auto& bins : by_quality) {
            for (int k = 0; k < kNumErrorBins; ++k) {
                bins[k] = std::log(profile[k] / total);
            }
        }
    }
    double pi_total = 0.0;
    std::array<double, kNumCandidates> pi{};
    for (int c = -kMaxChange; c <= kMaxChange; ++c) {
        pi[c + kMaxChange] = (c == 0) ? 0.5 : 0.5 * std::pow(0.5, std::abs(c));
        pi_total += pi[c + kMaxChange];
    }
    for (int k = 0; k < kNumCandidates; ++k) {
        parameters.log_pi[k] = std::log(pi[k] / pi_total);
    }
    return parameters;
}

// the posterior of the genotypes of one locus
struct LocusPosterior {
    std::vector<std::pair<int, int>> genotypes;    // candidate indices a <= b
    std::vector<double> weights;                   // normalized posterior of each genotype
    std::vector<double> assignment_log_odds;       // log P(reads | HP1 from a, HP2 from b) - log P(reads | HP1 from b, HP2 from a)
    std::vector<std::array<double, kNumCandidates>> read_log_likelihood;   // log P(read | allele) of each read
};

LocusPosterior locusPosterior(const Locus& locus, const Parameters& parameters) {
    /**
     * The posterior of all genotypes of a locus under the current parameters
     * @param locus: The locus
     * @param parameters: The parameters
     * @return: The genotypes, their posterior, and what the M-step needs
     */
    LocusPosterior posterior;
    const double minus_infinity = -std::numeric_limits<double>::infinity();
    const size_t n_reads = locus.reads.size();
    posterior.read_log_likelihood.resize(n_reads);
    std::array<double, kNumCandidates> haplotype1{};
    std::array<double, kNumCandidates> haplotype2{};
    for (size_t r = 0; r < n_reads; ++r) {
        const HomopolymerRead& read = locus.reads[r];
        const auto& profile = parameters.log_profile[locus.length_bin][qualityBin(read.min_quality)];
        for (int k = 0; k < kNumCandidates; ++k) {
            const double value = profile[errorBin(read.change - (k - kMaxChange))];
            posterior.read_log_likelihood[r][k] = value;
            if (read.haplotype == 1) {
                haplotype1[k] += value;
            }
            else if (read.haplotype == 2) {
                haplotype2[k] += value;
            }
        }
    }
    // the het prior: pi(a) pi(b) for each unordered pair a < b, normalized by the sum over all such pairs
    double pi_square_sum = 0.0;
    for (double log_pi : parameters.log_pi) {
        pi_square_sum += std::exp(2.0 * log_pi);
    }
    const double log_het_norm = std::log((1.0 - pi_square_sum) / 2.0);
    const double log_het = std::log(parameters.het);
    const double log_hom = std::log(1.0 - parameters.het);

    std::vector<double> log_values;
    for (int a = 0; a < kNumCandidates; ++a) {
        // an allele can't be shorter than 0 bp
        if (a - kMaxChange < -locus.reference_length) {
            continue;
        }
        for (int b = a; b < kNumCandidates; ++b) {
            if (locus.one_copy && b != a) {
                break;
            }
            double log_likelihood = 0.0;
            double log_odds = 0.0;
            if (a == b) {
                // both haplotypes from the same allele, the unphased reads too
                log_likelihood = haplotype1[a] + haplotype2[a];
                for (size_t r = 0; r < n_reads; ++r) {
                    if (locus.reads[r].haplotype == 0) {
                        log_likelihood += posterior.read_log_likelihood[r][a];
                    }
                }
            }
            else {
                // phased reads: HP1 from a and HP2 from b, or the other way, each with probability 1/2
                const double first = haplotype1[a] + haplotype2[b];
                const double second = haplotype1[b] + haplotype2[a];
                log_odds = first - second;
                log_likelihood = logAddExp(first, second) - kLog2;
                // unphased reads: each read from a or b with probability 1/2
                for (size_t r = 0; r < n_reads; ++r) {
                    if (locus.reads[r].haplotype == 0) {
                        log_likelihood += logAddExp(posterior.read_log_likelihood[r][a], posterior.read_log_likelihood[r][b]) - kLog2;
                    }
                }
            }
            double log_prior = 0.0;
            if (a == b) {
                log_prior = log_hom + parameters.log_pi[a];
            }
            else {
                log_prior = log_het + parameters.log_pi[a] + parameters.log_pi[b] - log_het_norm;
            }
            // with one copy (chrX, chrY of a male) only homozygous genotypes are tested, they get the whole prior
            if (locus.one_copy) {
                log_prior = parameters.log_pi[a];
            }
            posterior.genotypes.emplace_back(a, b);
            posterior.assignment_log_odds.push_back(log_odds);
            log_values.push_back(log_likelihood + log_prior);
        }
    }
    double high = minus_infinity;
    for (double value : log_values) {
        high = std::max(high, value);
    }
    double total = 0.0;
    posterior.weights.resize(log_values.size());
    for (size_t g = 0; g < log_values.size(); ++g) {
        posterior.weights[g] = std::exp(log_values[g] - high);
        total += posterior.weights[g];
    }
    for (double& weight : posterior.weights) {
        weight /= total;
    }
    return posterior;
}

double sigmoid(double x) {
    return 1.0 / (1.0 + std::exp(-x));
}

double responsibilityOfA(const HomopolymerRead& read, const std::array<double, kNumCandidates>& read_log_likelihood,
                         int a, int b, double assignment_log_odds) {
    /**
     * The probability that a read comes from allele a and not from allele b (a != b)
     * @param read: The read
     * @param read_log_likelihood: log P(read | allele) for each candidate
     * @param assignment_log_odds: log odds of "HP1 from a, HP2 from b" against the other way
     * @return: The probability
     */
    // the phased reads of one haplotype go to an allele together, with the posterior of the assignment. if each read went
    // to the allele that fits it best, the learned profile would look better than the real one
    if (read.haplotype == 1) {
        return sigmoid(assignment_log_odds);
    }
    if (read.haplotype == 2) {
        return 1.0 - sigmoid(assignment_log_odds);
    }
    return sigmoid(read_log_likelihood[a] - read_log_likelihood[b]);
}

} // namespace


namespace {

bool sameBase(char a, char b) {
    return std::toupper(static_cast<unsigned char>(a)) == std::toupper(static_cast<unsigned char>(b));
}

bool locateRun(const std::string& allele, const std::string& reference_seq, const EmbeddedHomopolymer& run, size_t& run_start, size_t& run_length) {
    /**
     * Find a run of the reference in an allele by the bases on both sides of it
     * @param allele: The allele sequence (the first base is the anchor base before the repeat, as in the reference sequence)
     * @param reference_seq: The reference sequence of the record
     * @param run: The run in the reference
     * @param run_start: The index of the first base of the run in the allele
     * @param run_length: The length of the run in the allele
     * @return: true if the run is found exactly once
     */
    // the run is the longest stretch of its base, so the bases right before and after it are other bases. I take up to
    // kRunContext bases on each side; a run that is found more than once (e.g. in each copy of a VNTR) is left as it is
    const size_t left_begin = (run.offset > kRunContext) ? run.offset - kRunContext : 0;
    const std::string left = reference_seq.substr(left_begin, run.offset - left_begin);
    const size_t right_begin = static_cast<size_t>(run.offset) + run.length;
    const std::string right = reference_seq.substr(right_begin, std::min(kRunContext, reference_seq.size() - right_begin));
    if (left.empty() && right.empty()) {
        return false;
    }
    size_t found = 0;
    size_t i = 0;
    while (i < allele.size()) {
        if (!sameBase(allele[i], run.base)) {
            ++i;
            continue;
        }
        size_t j = i;
        while (j < allele.size() && sameBase(allele[j], run.base)) {
            ++j;
        }
        bool left_matches = (i >= left.size());
        for (size_t k = 0; left_matches && k < left.size(); ++k) {
            left_matches = sameBase(allele[i - left.size() + k], left[k]);
        }
        bool right_matches = (j + right.size() <= allele.size());
        for (size_t k = 0; right_matches && k < right.size(); ++k) {
            right_matches = sameBase(allele[j + k], right[k]);
        }
        if (left_matches && right_matches) {
            ++found;
            run_start = i;
            run_length = j - i;
        }
        i = j;
    }
    return found == 1;
}

bool countRunInRead(const bam1_t* read, int64_t left_query, int64_t right_query, int64_t run_start, int64_t run_end, const std::string& context, int64_t& change) {
    /**
     * The length change of a run, counted in the bases of the read
     * @param read: The read
     * @param left_query, right_query: The read positions of the two anchors
     * @param run_start, run_end: The run in the context (end exclusive)
     * @param context: The reference around the run
     * @param change: The bases of the run in the read - the bases in the reference
     * @return: true if exactly one run between the anchors has the same bases next to it as the run in the reference
     */
    const int64_t size = static_cast<int64_t>(context.size());
    if (run_start < 0 || run_end > size || run_start >= run_end) {
        return false;
    }
    // the run can go on outside of the locus
    const char base = context[static_cast<size_t>(run_start)];
    while (run_start > 0 && sameBase(context[static_cast<size_t>(run_start - 1)], base)) {
        --run_start;
    }
    while (run_end < size && sameBase(context[static_cast<size_t>(run_end)], base)) {
        ++run_end;
    }
    if (run_start < kReadContext || run_end + kReadContext > size) {
        return false;
    }
    const uint8_t* sequence = bam_get_seq(read);
    auto base_at = [&](int64_t i) { return seq_nt16_str[bam_seqi(sequence, i)]; };
    const int64_t first = std::max<int64_t>(left_query - kReadMargin, 0);
    const int64_t last = std::min<int64_t>(right_query + kReadMargin + 1, read->core.l_qseq);   // exclusive
    int found = 0;
    int64_t i = first;
    while (i < last) {
        if (!sameBase(base_at(i), base)) {
            ++i;
            continue;
        }
        int64_t j = i;
        while (j < last && sameBase(base_at(j), base)) {
            ++j;
        }
        bool matches = (i - kReadContext >= first && j + kReadContext <= last);
        for (int64_t k = 0; matches && k < kReadContext; ++k) {
            matches = sameBase(base_at(i - 1 - k), context[static_cast<size_t>(run_start - 1 - k)])
                      && sameBase(base_at(j + k), context[static_cast<size_t>(run_end + k)]);
        }
        if (matches) {
            ++found;
            change = (j - i) - (run_end - run_start);
        }
        i = j;
    }
    return found == 1;
}

}  // namespace


void TandemTwister::collectEmbeddedHomopolymers(vcfRecordInfoReads& record, const regionResult& region_results, const std::vector<bam1_t*>& locus_reads,
                                                int64_t reference_start, const std::string& context, int64_t context_start, bool one_copy) {
    /**
     * Find the homopolymer runs of at least kMinEmbeddedRun bp inside a locus and keep one observation of each read for each run
     * @param record: The VCF record of the locus, its reference sequence and alleles are set
     * @param region_results: The clusters of the locus, the cluster of a read is its haplotype
     * @param locus_reads: The reads of the locus
     * @param reference_start: The 0-based position of the first base of the reference sequence of the record (the anchor base)
     * @param context: The reference around the locus
     * @param context_start: The 0-based position of the first base of the context
     * @param one_copy: true if the sample has only one copy of the locus (chrX, chrY of a male)
     */
    const std::string& reference = record.reference_seq;
    if (reference.size() < kMinEmbeddedRun + 1 || record.alleles_seq.empty()) {
        return;
    }
    // the cluster of each read. with one cluster, or a second cluster that is only a copy of the first one, there is one allele
    const bool one_allele = one_copy || region_results.second_allele_is_copy || region_results.clusters.size() < 2
                            || region_results.clusters[0].empty() || region_results.clusters[1].empty();
    std::unordered_map<std::string, uint8_t> read_cluster;
    for (size_t c = 0; c < region_results.clusters.size() && c < 2; ++c) {
        for (const auto& read : region_results.clusters[c]) {
            read_cluster[std::get<0>(read)] = static_cast<uint8_t>(c + 1);
        }
    }
    // the runs of the reference, the anchor base is not part of a run
    size_t i = 1;
    while (i < reference.size()) {
        size_t j = i;
        while (j < reference.size() && sameBase(reference[j], reference[i])) {
            ++j;
        }
        const char base = static_cast<char>(std::toupper(static_cast<unsigned char>(reference[i])));
        if (j - i >= kMinEmbeddedRun && base != 'N') {
            EmbeddedHomopolymer run;
            run.offset = static_cast<uint32_t>(i);
            run.length = static_cast<uint32_t>(j - i);
            run.base = base;
            run.one_copy = one_allele;
            const int64_t run_start = reference_start + static_cast<int64_t>(i);
            const int64_t run_end = run_start + static_cast<int64_t>(run.length);
            for (const bam1_t* locus_read : locus_reads) {
                if ((locus_read->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) != 0) {
                    continue;
                }
                if (static_cast<int>(locus_read->core.qual) < this->quality_score) {
                    continue;
                }
                // only the reads of the clusters: the reads that were left out as noise are not part of an allele
                auto cluster = read_cluster.find(bam_get_qname(locus_read));
                if (cluster == read_cluster.end()) {
                    continue;
                }
                HomopolymerRead observation;
                if (!homopolymerObservation(locus_read, run_start, run_end, context, context_start, observation)) {
                    continue;
                }
                observation.haplotype = one_allele ? 0 : cluster->second;
                run.reads.push_back(observation);
            }
            if (run.reads.size() >= std::max<size_t>(this->minReadsInRegion, 1)) {
                record.embedded_homopolymers.push_back(std::move(run));
            }
        }
        i = j;
    }
}


bool TandemTwister::homopolymerObservation(const bam1_t* read, int64_t run_start, int64_t run_end, const std::string& context, int64_t context_start, HomopolymerRead& observation) {
    /**
     * The length change of a read in a homopolymer, measured between two anchors in the flanks
     * @param read: The read
     * @param run_start: 0-based start of the run in the reference
     * @param run_end: 0-based end of the run (exclusive)
     * @param context: The reference around the run, to count the run in the read (empty: only measure between the anchors)
     * @param context_start: The 0-based position of the first base of the context
     * @param observation: The change and the lowest base quality of the read in the run (the haplotype is set later)
     * @return: false if the read can't be used (it doesn't span the flanks, or an anchor can't be placed)
     */
    // the anchors are the reference positions run_start - 5 and run_end + 4, both have to be aligned to a base of the read.
    // the change is (read bases between the anchors) - (reference bases between the anchors), so every insertion and
    // deletion between them counts, also the 1 bp ones, and it doesn't matter where the aligner put it (left or right end
    // of the run, in pieces, or next to a mismatch). counting only the indels of 2 bp or more would make every 1 bp
    // allele invisible
    const int64_t margin = kAnchorDistance + kAnchorShift;
    if (read->core.pos > run_start - margin || bam_endpos(read) < run_end + margin) {
        return false;
    }
    const uint32_t* cigar = bam_get_cigar(read);
    // the 0-based read position aligned to a reference position, -1 if the position is deleted in the read
    auto read_position = [&](int64_t target) -> int64_t {
        int64_t reference = read->core.pos;
        int64_t query = 0;
        for (uint32_t k = 0; k < read->core.n_cigar; ++k) {
            const int op = bam_cigar_op(cigar[k]);
            const int64_t length = bam_cigar_oplen(cigar[k]);
            const int type = bam_cigar_type(op);
            const bool uses_reference = (type & 2) != 0;
            const bool uses_query = (type & 1) != 0;
            if (uses_reference && uses_query) {
                if (target >= reference && target < reference + length) {
                    return query + (target - reference);
                }
            }
            else if (uses_reference) {
                if (target >= reference && target < reference + length) {
                    return -1;
                }
            }
            if (uses_reference) {
                reference += length;
            }
            if (uses_query) {
                query += length;
            }
            if (reference > target) {
                return -1;
            }
        }
        return -1;
    };
    int64_t left_reference = -1;
    int64_t left_query = -1;
    for (int shift = 0; shift <= kAnchorShift; ++shift) {
        left_query = read_position(run_start - kAnchorDistance - shift);
        if (left_query >= 0) {
            left_reference = run_start - kAnchorDistance - shift;
            break;
        }
    }
    int64_t right_reference = -1;
    int64_t right_query = -1;
    for (int shift = 0; shift <= kAnchorShift; ++shift) {
        right_query = read_position(run_end + kAnchorDistance - 1 + shift);
        if (right_query >= 0) {
            right_reference = run_end + kAnchorDistance - 1 + shift;
            break;
        }
    }
    if (left_query < 0 || right_query < 0 || right_query <= left_query) {
        return false;
    }
    int64_t change = (right_query - left_query) - (right_reference - left_reference);
    // the bases between the anchors can have a part of another run, and the errors of that run are then counted too (the aligner puts
    // its deletions next to this run). so the run itself
    // is counted in the read if it can be found by the bases next to it. only for the runs inside other repeats: for a homopolymer
    // locus the calls did not get better (HG002, 5575 loci)
    int64_t counted = 0;
    if (countRunInRead(read, left_query, right_query, run_start - context_start, run_end - context_start, context, counted)) {
        change = counted;
    }
    observation.change = static_cast<int16_t>(std::clamp<int64_t>(change, -1000, 1000));
    // the lowest base quality of the read between the anchors, without the 5 flank bases on each side
    const uint8_t* qualities = bam_get_qual(read);
    observation.min_quality = 0;
    if (qualities != nullptr && read->core.l_qseq > 0 && qualities[0] != 0xff) {
        int64_t first = left_query;
        int64_t last = right_query;   // inclusive
        if (last - first + 1 > 2 * kAnchorDistance) {
            first += kAnchorDistance;
            last -= kAnchorDistance;
        }
        uint8_t lowest = 255;
        for (int64_t i = first; i <= last && i < read->core.l_qseq; ++i) {
            lowest = std::min(lowest, qualities[i]);
        }
        observation.min_quality = (lowest == 255) ? 0 : lowest;
    }
    observation.haplotype = 0;
    return true;
}


std::string TandemTwister::applyHomopolymerChange(const std::string& reference_seq, char base, int32_t change) {
    /**
     * The allele sequence: the reference sequence with the change applied to its longest run of the base
     * @param reference_seq: The reference sequence of the region (the first base is the anchor base before the repeat)
     * @param base: The base of the homopolymer
     * @param change: The length change of the allele
     * @return: The allele sequence
     */
    std::string allele = reference_seq;
    if (change == 0 || allele.empty()) {
        return allele;
    }
    // the longest run of the base, the anchor base is not part of it
    size_t run_start = 1;
    size_t run_length = 0;
    size_t i = 1;
    while (i < allele.size()) {
        if (std::toupper(allele[i]) != std::toupper(base)) {
            ++i;
            continue;
        }
        size_t j = i;
        while (j < allele.size() && std::toupper(allele[j]) == std::toupper(base)) {
            ++j;
        }
        if (j - i > run_length) {
            run_start = i;
            run_length = j - i;
        }
        i = j;
    }
    if (change > 0) {
        allele.insert(run_start, static_cast<size_t>(change), static_cast<char>(std::toupper(base)));
        return allele;
    }
    // a deletion longer than the run takes the other bases after it too, but never the anchor base
    const size_t remove = std::min(static_cast<size_t>(-change), allele.size() - run_start);
    allele.erase(run_start, remove);
    return allele;
}


void TandemTwister::genotypeHomopolymers(std::vector<vcfRecordInfoReads>& records) {
    /**
     * Genotype all homopolymer loci of the run together: learn the model with EM, then set the alleles of each locus
     * @param records: All VCF records of the run, only the homopolymer records with reads are changed
     */
    std::vector<Locus> loci;
    for (size_t i = 0; i < records.size(); ++i) {
        const vcfRecordInfoReads& record = records[i];
        if (record.homopolymer_reads.size() < std::max<size_t>(this->minReadsInRegion, 1) || record.reference_seq.size() < 2) {
            continue;
        }
        Locus locus;
        locus.record = i;
        locus.reference_length = static_cast<int>(record.homopolymer_length);
        locus.length_bin = lengthBin(record.homopolymer_length);
        locus.one_copy = record.one_copy;
        locus.reads = record.homopolymer_reads;
        loci.push_back(std::move(locus));
    }
    // the runs inside the loci with a longer motif: one more locus of the model each, phased by the clusters of the reads
    size_t n_embedded = 0;
    for (size_t i = 0; i < records.size(); ++i) {
        const vcfRecordInfoReads& record = records[i];
        for (size_t r = 0; r < record.embedded_homopolymers.size(); ++r) {
            const EmbeddedHomopolymer& run = record.embedded_homopolymers[r];
            Locus locus;
            locus.record = i;
            locus.run = static_cast<int>(r);
            locus.reference_length = static_cast<int>(run.length);
            locus.length_bin = lengthBin(run.length);
            locus.one_copy = run.one_copy;
            locus.reads = run.reads;
            loci.push_back(std::move(locus));
            ++n_embedded;
        }
    }
    if (loci.empty()) {
        return;
    }
    // the records come in the order the threads finished, I sort the loci by position so that the sums of EM are always done
    // in the same order and the calls don't change from run to run
    std::sort(loci.begin(), loci.end(), [&](const Locus& first, const Locus& second) {
        const vcfRecordInfoReads& a = records[first.record];
        const vcfRecordInfoReads& b = records[second.record];
        return std::tie(a.chr, a.start_pos, a.region, first.run) < std::tie(b.chr, b.start_pos, b.region, second.run);
    });

    // EM over all loci. with too few loci the learned profile is not stable, then the start profile is used
    Parameters parameters = startParameters();
    const int iterations = (loci.size() >= kMinLociForEm) ? kIterations : 0;
    if (iterations == 0) {
        spdlog::info("Homopolymer model: only {} homopolymer loci with reads (at least {} are needed to learn the model), the start profile is used", loci.size(), kMinLociForEm);
    }
    for (int iteration = 0; iteration < iterations; ++iteration) {
        // pseudo counts, so a bin without reads doesn't get a probability of 0
        Profile counts{};
        for (auto& by_quality : counts) {
            for (auto& bins : by_quality) {
                bins.fill(0.5);
            }
        }
        std::array<double, kNumCandidates> pi_counts{};
        pi_counts.fill(0.1);
        double het_sum = 0.0;
        double n_two_copies = 0.0;
        for (const Locus& locus : loci) {
            const LocusPosterior posterior = locusPosterior(locus, parameters);
            if (!locus.one_copy) {
                n_two_copies += 1.0;
            }
            for (size_t g = 0; g < posterior.genotypes.size(); ++g) {
                const double weight = posterior.weights[g];
                if (weight < 1e-3) {
                    continue;
                }
                const auto [a, b] = posterior.genotypes[g];
                pi_counts[a] += weight;
                pi_counts[b] += weight;
                if (a != b && !locus.one_copy) {
                    het_sum += weight;
                }
                for (size_t r = 0; r < locus.reads.size(); ++r) {
                    const HomopolymerRead& read = locus.reads[r];
                    auto& bins = counts[locus.length_bin][qualityBin(read.min_quality)];
                    double from_a = 1.0;
                    if (a != b) {
                        from_a = responsibilityOfA(read, posterior.read_log_likelihood[r], a, b, posterior.assignment_log_odds[g]);
                    }
                    bins[errorBin(read.change - (a - kMaxChange))] += weight * from_a;
                    if (a != b) {
                        bins[errorBin(read.change - (b - kMaxChange))] += weight * (1.0 - from_a);
                    }
                }
            }
        }
        for (int l = 0; l < kNumLengthBins; ++l) {
            for (int q = 0; q < kNumQualityBins; ++q) {
                double total = 0.0;
                for (double count : counts[l][q]) {
                    total += count;
                }
                for (int k = 0; k < kNumErrorBins; ++k) {
                    parameters.log_profile[l][q][k] = std::log(counts[l][q][k] / total);
                }
            }
        }
        // the share of the allele changes is symmetric: an allele 1 bp longer than the reference is as common as one 1 bp
        // shorter. without this EM can explain reads that are too short with alleles that are too short instead of with the
        // error profile (both fit the reads equally well), and then it calls too many alleles 1 bp shorter than they are
        for (int c = 1; c <= kMaxChange; ++c) {
            const double mean = 0.5 * (pi_counts[kMaxChange + c] + pi_counts[kMaxChange - c]);
            pi_counts[kMaxChange + c] = mean;
            pi_counts[kMaxChange - c] = mean;
        }
        double pi_total = 0.0;
        for (double count : pi_counts) {
            pi_total += count;
        }
        for (int k = 0; k < kNumCandidates; ++k) {
            parameters.log_pi[k] = std::log(pi_counts[k] / pi_total);
        }
        if (n_two_copies > 0.0) {
            parameters.het = std::clamp(het_sum / n_two_copies, 0.01, 0.9);
        }
    }
    spdlog::info("Homopolymer model: {} loci ({} of them runs inside other repeats), heterozygous share {:.3f}, reads with the exact length (13-14 bp, Q>=30) {:.3f}",
                 loci.size(), n_embedded, parameters.het, std::exp(parameters.log_profile[2][2][kMaxError]));

    // the records whose alleles got another run length, their motif paths are computed again at the end
    std::vector<bool> changed_records(records.size(), false);
    size_t n_runs_changed = 0;

    // the call of each locus: the genotype with the highest posterior. the alleles are the reference with the length change
    for (const Locus& locus : loci) {
        const LocusPosterior posterior = locusPosterior(locus, parameters);
        size_t best = 0;
        for (size_t g = 1; g < posterior.weights.size(); ++g) {
            if (posterior.weights[g] > posterior.weights[best]) {
                best = g;
            }
        }
        const auto [a, b] = posterior.genotypes[best];
        vcfRecordInfoReads& record = records[locus.record];
        if (locus.run >= 0) {
            // a run inside a longer repeat: haplotype 1 is the first cluster. with two alleles the more likely assignment of
            // a and b to the clusters decides which allele gets which length
            const EmbeddedHomopolymer& run = record.embedded_homopolymers[static_cast<size_t>(locus.run)];
            std::array<int, 2> changes = {a - kMaxChange, b - kMaxChange};
            if (locus.one_copy) {
                changes[1] = changes[0];
            }
            else if (posterior.assignment_log_odds[best] < 0.0) {
                std::swap(changes[0], changes[1]);
            }
            for (size_t i = 0; i < record.alleles_seq.size() && i < 2; ++i) {
                std::string& allele = record.alleles_seq[i];
                const int64_t target = static_cast<int64_t>(run.length) + changes[i];
                if (allele.empty() || target < 1) {
                    continue;
                }
                size_t run_start = 0;
                size_t run_length = 0;
                if (!locateRun(allele, record.reference_seq, run, run_start, run_length)) {
                    continue;
                }
                if (static_cast<int64_t>(run_length) == target) {
                    continue;
                }
                allele.replace(run_start, run_length, static_cast<size_t>(target), run.base);
                std::string& text = record.run_changes[i];
                text += (text.empty() ? "" : "&") + std::string(1, run.base) + std::to_string(run_length) + ">" + std::to_string(target);
                changed_records[locus.record] = true;
                ++n_runs_changed;
            }
            continue;
        }
        std::vector<std::string> motifs = record.motifs;
        std::sort(motifs.begin(), motifs.end());
        const std::vector<uint16_t> lcp = computeLCP(motifs);
        const std::array<int, 2> changes = {a - kMaxChange, b - kMaxChange};
        record.alleles_seq.assign(2, "");
        record.alleles_CN.assign(2, 0);
        record.motif_occurrences_alleles.assign(2, {});
        record.motifs_intervals_alleles.assign(2, {});
        for (size_t i = 0; i < 2; ++i) {
            record.alleles_seq[i] = applyHomopolymerChange(record.reference_seq, record.homopolymer_base, changes[i]);
            std::string allele_seq = record.alleles_seq[i];
            std::vector<std::string> motifs_copy = motifs;
            const std::vector<Interval> path = findBestPath(allele_seq, motifs_copy, this->match_score, this->mismatch_score, this->gap_score, lcp);
            record.alleles_CN[i] = static_cast<uint32_t>(path.size());
            for (const auto& interval : path) {
                record.motif_occurrences_alleles[i].push_back(interval.motif_id);
                record.motifs_intervals_alleles[i].push_back("(" + std::to_string(interval.start) + "-" + std::to_string(interval.end) + ")");
            }
        }
        // the reads of each allele (DP): all reads for a homozygous genotype, otherwise each read to its more likely allele
        const uint32_t n_reads = static_cast<uint32_t>(locus.reads.size());
        if (a == b) {
            record.cluster_sizes = {n_reads, n_reads};
            record.second_allele_is_copy = true;
        }
        else {
            double reads_a = 0.0;
            for (size_t r = 0; r < locus.reads.size(); ++r) {
                reads_a += responsibilityOfA(locus.reads[r], posterior.read_log_likelihood[r], a, b, posterior.assignment_log_odds[best]);
            }
            const uint32_t n_a = static_cast<uint32_t>(std::lround(reads_a));
            record.cluster_sizes = {n_a, n_reads - std::min(n_a, n_reads)};
            record.second_allele_is_copy = false;
        }
        record.homopolymer_posterior = static_cast<float>(posterior.weights[best]);
    }

    // the motif path and the copy number of the alleles with another run length
    for (size_t i = 0; i < records.size(); ++i) {
        if (!changed_records[i]) {
            continue;
        }
        vcfRecordInfoReads& record = records[i];
        std::vector<std::string> motifs = record.motifs;
        std::sort(motifs.begin(), motifs.end());
        const std::vector<uint16_t> lcp = computeLCP(motifs);
        record.alleles_CN.resize(record.alleles_seq.size(), 0);
        record.motif_occurrences_alleles.resize(record.alleles_seq.size());
        record.motifs_intervals_alleles.resize(record.alleles_seq.size());
        for (size_t a = 0; a < record.alleles_seq.size(); ++a) {
            if (record.alleles_seq[a].empty()) {
                continue;
            }
            std::string allele_seq = record.alleles_seq[a];
            std::vector<std::string> motifs_copy = motifs;
            const std::vector<Interval> path = findBestPath(allele_seq, motifs_copy, this->match_score, this->mismatch_score, this->gap_score, lcp);
            record.alleles_CN[a] = static_cast<uint32_t>(path.size());
            record.motif_occurrences_alleles[a].clear();
            record.motifs_intervals_alleles[a].clear();
            for (const auto& interval : path) {
                record.motif_occurrences_alleles[a].push_back(interval.motif_id);
                record.motifs_intervals_alleles[a].push_back("(" + std::to_string(interval.start) + "-" + std::to_string(interval.end) + ")");
            }
        }
    }
    if (n_embedded > 0) {
        spdlog::info("Homopolymer model: {} runs inside other repeats got another length in an allele", n_runs_changed);
    }
}
