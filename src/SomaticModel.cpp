#include "include/SomaticModel.hpp"
#include <algorithm>
#include <array>
#include <atomic>
#include <charconv>
#include <cmath>
#include <fstream>
#include <iterator>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <thread>
#include <unordered_set>
#include <spdlog/spdlog.h>

namespace tandemtwister {

namespace {

constexpr std::array<int, 7> tested_units = {1, 2, 3, 5, 10, 20, 40};
// large changes are rare and come from wrongly aligned or chimeric reads, not from the motif: one class for all motifs of at least 2 bp
constexpr int large_units = 5;
constexpr int any_motif = 6;
constexpr std::array<const char*, 14> motif_names = {"1", "2", "3", "4", "5-6", "7+", "2+",
                                                     // only if the kinds of the reads are used: AC and CG, AG, AT, and motifs of A and G (or C and T) only
                                                     "AC", "AG", "AT", "3AG", "4AG", "5-6AG", "7+AG"};
constexpr std::array<const char*, 6> length_names = {"0-15", "16-30", "31-60", "61-120", "121-300", "301+"};
constexpr size_t min_haplotypes_of_class = 30;
constexpr int min_normal_reads = 5;
constexpr size_t min_reads_without_tags = 30;
constexpr double max_depth = 1.75;             // of the median, above it are reads of several places (duplicated DNA)
constexpr double max_irregular = 0.2;          // part of the reads, see is_irregular
constexpr size_t min_regions_for_depth = 2500; // targeted data has another depth at each region
constexpr size_t min_copies_for_tags = 500;    // to learn how often reads have the wrong haplotype tag
constexpr double max_p_uneven = 1e-3;          // see is_uneven

std::string first_rotation(const std::string& motif) {
    const std::string twice = motif + motif;
    size_t first = 0;
    for (size_t i = 1; i < motif.size(); ++i) {
        first = twice.compare(i, motif.size(), twice, first, motif.size()) < 0 ? i : first;
    }
    return twice.substr(first, motif.size());
}

std::string other_strand(const std::string& motif) {
    std::string other(motif.rbegin(), motif.rend());
    for (char& base : other) {
        base = base == 'A' ? 'T' : base == 'C' ? 'G' : base == 'G' ? 'C' : base == 'T' ? 'A' : base;
    }
    return other;
}

// the class by size and sequence, for ONT
int sequence_class(const std::string& motif) {
    const std::string name = std::min(first_rotation(motif), first_rotation(other_strand(motif)));
    if (motif.size() < 2) {
        return 0;
    }
    if (motif.size() == 2) {
        return name == "AG" ? 8 : name == "AT" ? 9 : 7;
    }
    const int size = motif.size() == 3 ? 2 : motif.size() == 4 ? 3 : motif.size() <= 6 ? 4 : 5;
    return name.find_first_not_of("AG") == std::string::npos ? size + 8 : size;
}

int units_group(int units) {
    return units == 1 ? 0 : units < large_units ? 1 : 2;
}

int motif_class(const SomaticHaplotype& haplotype, int units, bool by_sequence) {
    const size_t motif_size = haplotype.motif.size();
    if (units >= large_units && motif_size > 1) {
        return any_motif;
    }
    if (by_sequence) {
        return haplotype.sequence_class;
    }
    return motif_size <= 4 ? std::max<int>(static_cast<int>(motif_size), 1) - 1 : motif_size <= 6 ? 4 : 5;
}

int length_class(int64_t length) {
    return length <= 15 ? 0 : length <= 30 ? 1 : length <= 60 ? 2 : length <= 120 ? 3 : length <= 300 ? 4 : 5;
}

struct Counts {
    int reads = 0;
    int changed = 0;
    double factor = 1; // more or fewer errors than on average, because of the strands and qualities of the reads
};

// number of reads that are at least `units` motifs longer (or shorter) than the length `from`
Counts count_changed(const SomaticHaplotype& haplotype, int64_t from, int units, bool longer) {
    Counts counts{haplotype.reads, 0};
    const int64_t change = static_cast<int64_t>(units) * static_cast<int64_t>(haplotype.motif.size());
    for (const auto& [length, reads] : haplotype.lengths) {
        if ((longer ? length - from : from - length) >= change) {
            counts.changed += reads;
        }
    }
    return counts;
}

double log_beta(double a, double b) {
    return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
}

// log probability of `changed` reads: beta-binomial, i.e. every repeat has its own error rate, on average p
double log_probability(int changed, int reads, double p, double rho) {
    const double choose = std::lgamma(reads + 1) - std::lgamma(changed + 1) - std::lgamma(reads - changed + 1);
    const double s = 1 / std::max(rho, 1e-9) - 1;
    return choose + log_beta(changed + p * s, reads - changed + (1 - p) * s) - log_beta(p * s, (1 - p) * s);
}

// probability of at least `changed` reads, summed from the far end so that small values are exact
double probability_of_at_least(int changed, int reads, double p, double rho) {
    double sum = 0;
    for (int i = reads; i >= changed; --i) {
        sum += std::exp(log_probability(i, reads, p, rho));
    }
    return changed <= 0 ? 1 : std::min(sum, 1.0);
}

ErrorRate fit_once(const std::vector<Counts>& data) {
    double reads = 0.5;
    double changed = 0.5;
    std::map<std::tuple<int, int, int>, int> table; // many haplotypes have the same counts
    for (const auto& counts : data) {
        reads += counts.reads;
        changed += counts.changed;
        ++table[{counts.reads, counts.changed, static_cast<int>(std::lround(10 * std::log(counts.factor)))}];
    }
    // weak priors: one more read with an error (never seen is not impossible) and a rho around 0.01 if the data can't tell it
    auto score = [&table](double log_p, double log_rho) {
        double sum = log_p - 0.5 * std::pow(log_rho - std::log(0.01), 2);
        for (const auto& [counts, times] : table) {
            const auto& [n, x, factor] = counts;
            sum += times * log_probability(x, n, std::min(std::exp(log_p + factor / 10.0), 0.6), std::exp(log_rho));
        }
        return sum;
    };
    double log_p = std::log(std::clamp(changed / reads, 1e-7, 0.5));
    double log_rho = std::log(0.02);
    double best = score(log_p, log_rho);
    for (double step = 1.5; step > 0.01; step *= 0.6) {
        for (bool moved = true; moved;) {
            moved = false;
            for (const auto& [a, b] : {std::pair{step, 0.0}, std::pair{-step, 0.0}, std::pair{0.0, step}, std::pair{0.0, -step}}) {
                const double next_p = log_p + a;
                const double next_rho = log_rho + b;
                if (next_p > std::log(0.6) || next_p < std::log(1e-8) || next_rho > std::log(0.95) || next_rho < std::log(1e-6)) {
                    continue;
                }
                const double value = score(next_p, next_rho);
                if (value > best + 1e-9) {
                    best = value;
                    log_p = next_p;
                    log_rho = next_rho;
                    moved = true;
                }
            }
        }
    }
    return {std::exp(log_p), std::exp(log_rho), data.size()};
}

// some repeats are really mosaic: haplotypes that don't fit at all are left out and the model is fitted again
ErrorRate fit(std::vector<Counts> data) {
    const double all = static_cast<double>(data.size());
    // if almost no haplotype has 3 changed reads, the few that have them are mosaic (or a wrong region), not the errors of this class
    const auto many = [](const Counts& counts) { return counts.changed >= 3; };
    if (static_cast<double>(std::count_if(data.begin(), data.end(), many)) < 0.005 * all) {
        std::erase_if(data, many);
    }
    ErrorRate rate;
    for (int i = 0; i < 5; ++i) {
        rate = fit_once(data);
        const size_t left_out = std::erase_if(data, [&](const Counts& counts) {
            return counts.changed >= 3 && probability_of_at_least(counts.changed, counts.reads, std::min(rate.p * counts.factor, 0.6), rate.rho) < 0.01 / all;
        });
        if (left_out == 0) {
            break;
        }
    }
    return rate;
}

// work(i) for all i < n
template <typename Work>
void in_parallel(size_t n, uint32_t threads, Work work) {
    std::atomic<size_t> next{0};
    std::vector<std::thread> workers;
    for (uint32_t t = 0; t < std::max<uint32_t>(threads, 1); ++t) {
        workers.emplace_back([&] {
            for (size_t i = next++; i < n; i = next++) {
                work(i);
            }
        });
    }
    for (auto& worker : workers) {
        worker.join();
    }
}

const SomaticHaplotype* closest_haplotype(const std::vector<SomaticHaplotype>& haplotypes, int64_t length) {
    const SomaticHaplotype* closest = nullptr;
    for (const auto& haplotype : haplotypes) {
        if (closest == nullptr || std::abs(haplotype.inherited - length) < std::abs(closest->inherited - length)) {
            closest = &haplotype;
        }
    }
    return closest;
}

bool is_phased(const SomaticHaplotype& haplotype) {
    return std::string_view(haplotype.phasing) != "none";
}

// regions with much more reads than the others: copies of duplicated DNA that are not in the reference (e.g. rDNA), so the reads come
// from several places and their lengths look like mosaicism. empty if the depth is uneven everywhere or there are few regions
std::unordered_set<std::string_view> regions_with_high_depth(const std::unordered_map<std::string_view, int>& depth) {
    std::unordered_set<std::string_view> regions;
    if (depth.size() < min_regions_for_depth) {
        return regions;
    }
    std::vector<int> reads;
    for (const auto& [region, n] : depth) {
        reads.push_back(n);
    }
    std::nth_element(reads.begin(), reads.begin() + static_cast<int64_t>(reads.size() / 2), reads.end());
    const double limit = max_depth * reads[reads.size() / 2];
    for (const auto& [region, n] : depth) {
        if (n > limit) {
            regions.insert(region);
        }
    }
    if (10 * regions.size() > depth.size()) {
        regions.clear();
    }
    // a duplicated piece of DNA is longer than one repeat: repeats with two deep ones within 10 kb belong to it as well
    std::map<std::string_view, std::vector<int64_t>> deep;
    auto position = [](std::string_view region) {
        const size_t colon = region.rfind(':');
        int64_t start = 0;
        std::from_chars(region.data() + colon + 1, region.data() + region.size(), start);
        return std::pair(region.substr(0, colon), start);
    };
    for (const auto& region : regions) {
        const auto [chromosome, start] = position(region);
        deep[chromosome].push_back(start);
    }
    for (auto& [chromosome, starts] : deep) {
        std::sort(starts.begin(), starts.end());
    }
    for (const auto& [region, n] : depth) {
        const auto [chromosome, start] = position(region);
        const auto it = deep.find(chromosome);
        if (it != deep.end()) {
            const auto& starts = it->second;
            const auto near = std::upper_bound(starts.begin(), starts.end(), start + 10000) - std::lower_bound(starts.begin(), starts.end(), start - 10000);
            if (near >= 2) {
                regions.insert(region);
            }
        }
    }
    return regions;
}

std::unordered_set<std::string_view> regions_with_high_depth(const std::vector<SomaticHaplotype>& haplotypes) {
    std::unordered_map<std::string_view, int> depth;
    for (const auto& haplotype : haplotypes) {
        depth[haplotype.region] += haplotype.reads;
    }
    return regions_with_high_depth(depth);
}

std::unordered_set<std::string_view> regions_with_high_depth(const SomaticTable& table) {
    std::unordered_map<std::string_view, int> depth;
    for (const auto& [region, haplotypes] : table) {
        for (const auto& haplotype : haplotypes) {
            depth[region] += haplotype.reads;
        }
    }
    return regions_with_high_depth(depth);
}

struct Alleles {
    const char* phasing = "none";
    int64_t border = -1; // first length of the long allele
};

// without haplotype tags (e.g. targeted sequencing): finds the two alleles by the lengths of the reads
Alleles alleles_by_length(std::vector<int64_t> lengths, int64_t motif_size) {
    const size_t n = lengths.size();
    if (n == 0) {
        return {};
    }
    std::sort(lengths.begin(), lengths.end());
    std::map<int64_t, size_t> counts;
    for (int64_t length : lengths) {
        ++counts[length];
    }
    auto reads_below = [&lengths](int64_t border) { return static_cast<size_t>(std::lower_bound(lengths.begin(), lengths.end(), border) - lengths.begin()); };
    // both alleles have about half of the reads, a smaller group is mosaicism. long molecules are read less often, so a long allele can have fewer
    const double all = static_cast<double>(n);
    auto balanced = [&](int64_t border, int64_t difference) {
        const double shorter = static_cast<double>(reads_below(border)) / all;
        const double smallest = std::clamp(0.5 - 1.75 / std::sqrt(all), 0.2, 0.3);
        return shorter >= smallest && 1 - shorter >= (difference >= 150 ? 0.2 : smallest);
    };
    // 1. two common lengths. an A stretch in the repeat blurs each length by 1 bp
    auto reads_at = [&counts](int64_t length) {
        const auto it = counts.find(length);
        return it != counts.end() ? it->second : 0;
    };
    auto most_common = [&](int64_t away_from, int64_t distance) {
        std::pair<int64_t, size_t> most{-1, 0};
        for (const auto& [length, reads] : counts) {
            const bool peak = reads >= reads_at(length - 1) && reads >= reads_at(length + 1);
            if (reads > most.second && (away_from < 0 || (peak && std::abs(length - away_from) >= distance))) {
                most = {length, reads};
            }
        }
        return most;
    };
    const auto first = most_common(-1, 0);
    const auto second = most_common(first.first, std::min<int64_t>(motif_size, 2));
    const int64_t difference = std::abs(first.first - second.first);
    size_t explained = 0; // reads of the two lengths +-1 bp
    for (const auto& [length, reads] : counts) {
        explained += std::min(std::abs(length - first.first), std::abs(length - second.first)) <= 1 ? reads : 0;
    }
    const bool clear = second.second > 0 && 10 * explained >= 6 * n && 10 * second.second >= 4 * first.second;
    if (clear && balanced((first.first + second.first) / 2 + 1, difference) && (n >= min_reads_without_tags || difference >= 3 * motif_size)) {
        return {difference >= 3 * motif_size ? "length" : "close", (first.first + second.first) / 2 + 1};
    }
    // 2. alleles without a common length, e.g. expansions: the border with the smallest spread of the log lengths on both sides
    std::vector<double> sum(n + 1, 0);
    std::vector<double> squares(n + 1, 0);
    for (size_t i = 0; i < n; ++i) {
        const double value = std::log(static_cast<double>(lengths[i] + motif_size));
        sum[i + 1] = sum[i] + value;
        squares[i + 1] = squares[i] + value * value;
    }
    auto spread = [&](size_t from, size_t to) {
        const double part = sum[to] - sum[from];
        return squares[to] - squares[from] - part * part / static_cast<double>(to - from);
    };
    size_t best = 0;
    for (size_t i = 1; i < n; ++i) {
        if (lengths[i] > lengths[i - 1] && (best == 0 || spread(0, i) + spread(i, n) < spread(0, best) + spread(best, n))) {
            best = i;
        }
    }
    const int64_t short_length = lengths[best / 2];
    const int64_t long_length = lengths[best + (n - best) / 2];
    if (best > 0 && long_length - short_length >= 3 * motif_size && balanced(lengths[best], long_length - short_length)) {
        return {"length", lengths[best]};
    }
    // 3. a very long allele of which only a few molecules were read
    if (best > n / 2 && n - best >= 3 && static_cast<double>(n - best) >= 0.02 * all && long_length >= 3 * short_length && long_length - short_length >= 150) {
        return {"length", lengths[best]};
    }
    // 4. both alleles have the same length
    size_t around = 0;
    for (const auto& [length, reads] : counts) {
        around += std::abs(length - first.first) <= 1 ? reads : 0;
    }
    if (n >= min_reads_without_tags && 2 * around >= n) {
        return {"same", -1};
    }
    return {};
}

// can the reads of this haplotype show longer (or shorter) lengths? see SomaticHaplotype::phasing
bool can_test(const SomaticHaplotype& haplotype, bool longer) {
    return std::string_view(haplotype.phasing) != "close" || (haplotype.haplotype == 2) == longer;
}

// the changed length is not new if the normal sample has it as well, in any copy, at a fifth or more of the share in the tumour.
// common in duplicated regions, where the reads of two places are mixed
bool is_in_normal(const std::vector<SomaticHaplotype>& normal, const SomaticHaplotype& haplotype, const SomaticCall& call) {
    int all_same = 0;
    int all = 0;
    for (const auto& copy : normal) {
        int same = 0;
        for (const auto& [length, count] : copy.lengths) {
            same += std::abs(length - call.changed_median) <= 1 ? count : 0;
        }
        // alleles that were found by their length: the fraction is the part of one copy, so compare it with one copy of the normal
        const bool one_copy = haplotype.phasing != std::string("HP") && copy.inherited == call.inherited;
        if (one_copy && same >= 2 && 5.0 * same >= call.fraction * copy.reads) {
            return true;
        }
        all_same += same;
        all += copy.reads;
    }
    return all_same >= 2 && 5.0 * all_same >= call.fraction * all;
}

// a mosaic change starts in one cell, i.e. on one of the two copies. both copies had the same length and both have the same new one:
// the reads were not separated correctly, or it is an error that is typical for this repeat
bool is_in_both_copies(const SomaticHaplotype& haplotype, const SomaticHaplotype& partner, const SomaticCall& call) {
    const int64_t motif_size = static_cast<int64_t>(haplotype.motif.size());
    // if the other copy has the changed length in most reads, it is its inherited length (see like_other_haplotype)
    const int64_t difference = call.longer ? partner.inherited - call.inherited : call.inherited - partner.inherited;
    if (std::abs(difference) > motif_size || difference >= call.units * motif_size) {
        return false;
    }
    int same = 0;
    for (const auto& [length, reads] : partner.lengths) {
        const int64_t change = call.longer ? length - call.inherited : call.inherited - length;
        same += change >= call.units * motif_size && length >= call.changed_min - 1 && length <= call.changed_max + 1 ? reads : 0;
    }
    return same >= 2 && 5.0 * same >= call.fraction * partner.reads;
}

// far more reads of this copy than of the other one, and the changed reads are the missing ones: both inherited lengths are probably on one tag
bool is_uneven(const SomaticHaplotype& haplotype, const SomaticHaplotype* partner, const SomaticCall& call) {
    const int here = haplotype.reads;
    const int there = partner != nullptr ? partner->reads : 0;
    return haplotype.phasing == std::string_view("HP") && call.changed_reads < here - there && probability_of_at_least(here, here + there, 0.5, 0) <= max_p_uneven;
}

// motifs of 3 to 6 bp: many reads around the inherited length that don't differ by whole motifs. such lengths are errors of the base calling
bool is_irregular(const SomaticHaplotype& haplotype, int64_t inherited) {
    const int64_t motif_size = static_cast<int64_t>(haplotype.motif.size());
    if (motif_size < 3 || motif_size > 6) {
        return false;
    }
    const int64_t tolerance = motif_size >= 4 ? 1 : 0;
    int around = 0;
    int irregular = 0;
    for (const auto& [length, reads] : haplotype.lengths) {
        const int64_t difference = std::abs(length - inherited);
        if (difference <= 2 * motif_size + tolerance) {
            around += reads;
            const int64_t rest = difference % motif_size;
            irregular += std::min(rest, motif_size - rest) > tolerance ? reads : 0;
        }
    }
    return irregular > max_irregular * around;
}

std::string number(double value) {
    return value != 0 && std::abs(value) < 0.001 ? fmt::format("{:.2e}", value) : fmt::format("{:.4g}", value);
}

// how many more errors than on average the reads of this haplotype have
double kinds_factor(const ErrorModel& model, const SomaticHaplotype& haplotype, int units) {
    const auto it = model.kinds.find({haplotype.sequence_class, units_group(units)});
    if (it == model.kinds.end()) {
        return 1;
    }
    double sum = 0;
    int reads = 0;
    for (const auto& [length, kinds] : haplotype.kinds) {
        for (size_t kind = 0; kind < n_read_kinds; ++kind) {
            sum += kinds[kind] * it->second[kind];
            reads += kinds[kind];
        }
    }
    return reads > 0 ? sum / reads : 1;
}

} // namespace

size_t read_kind(const std::string& motif, char strand, double base_quality) {
    const std::string name = first_rotation(motif);
    const std::string other = first_rotation(other_strand(motif));
    const bool same = name == other || (strand == '+') == (name < other);
    return (same ? 0 : 3) + (base_quality < 0 ? 1 : base_quality < 28 ? 0 : base_quality < 36 ? 1 : 2);
}

void finish_haplotype(SomaticHaplotype& haplotype) {
    haplotype.reads = 0;
    haplotype.sequence_class = sequence_class(haplotype.motif);
    int most = 0;
    for (const auto& [length, reads] : haplotype.lengths) {
        haplotype.reads += reads;
        if (reads > most) {
            most = reads;
            haplotype.inherited = length;
        }
    }
    // lengths that are spread out: the most common one can be at the edge by chance, so the most common group of neighbours (+-1 motif) is used
    if (haplotype.reads >= 5) {
        const int64_t width = std::clamp<int64_t>(static_cast<int64_t>(haplotype.motif.size()), 1, 10);
        int64_t center = -1;
        int in_group = 0;
        int at_center = 0;
        for (const auto& [length, reads] : haplotype.lengths) {
            int sum = 0;
            for (auto it = haplotype.lengths.lower_bound(length - width); it != haplotype.lengths.end() && it->first <= length + width; ++it) {
                sum += it->second;
            }
            if (sum > in_group || (sum == in_group && reads > at_center)) {
                in_group = sum;
                at_center = reads;
                center = length;
            }
        }
        // the most common length of the group if it is clear, otherwise the middle of the group
        int64_t common = center;
        int64_t middle = -1;
        int reads_common = 0;
        int seen = 0;
        for (auto it = haplotype.lengths.lower_bound(center - width); it != haplotype.lengths.end() && it->first <= center + width; ++it) {
            if (it->second > reads_common) {
                reads_common = it->second;
                common = it->first;
            }
            seen += it->second;
            if (middle < 0 && 2 * seen >= in_group) {
                middle = it->first;
            }
        }
        haplotype.inherited = 10 * reads_common >= 4 * in_group ? common : middle;
    }
    // no common length, e.g. in a long expansion that differs between the cells: the middle one
    if (haplotype.reads >= 10 && most < 0.15 * haplotype.reads) {
        int seen = 0;
        for (const auto& [length, reads] : haplotype.lengths) {
            seen += reads;
            if (2 * seen >= haplotype.reads) {
                haplotype.inherited = length;
                break;
            }
        }
    }
}

std::vector<SomaticHaplotype> somatic_haplotypes(const std::string& region, const std::string& motif, const std::vector<MoleculeRecord>& molecules, bool haploid, double min_base_quality) {
    auto usable = [min_base_quality](const MoleculeRecord& molecule) {
        return molecule.length >= 0 && (molecule.base_quality < 0 || molecule.base_quality >= min_base_quality); // without a quality (deleted repeat) the read is used
    };
    // haplotype 1 of one phase block can be haplotype 2 of the next one, so only the biggest block is used
    std::map<int64_t, int> blocks;
    int all = 0;
    int tagged = 0;
    for (const auto& molecule : molecules) {
        if (usable(molecule)) {
            ++all;
            if (molecule.haplotype == 1 || molecule.haplotype == 2) {
                ++tagged;
                ++blocks[molecule.phase_block];
            }
        }
    }
    int64_t block = -1;
    int most = 0;
    for (const auto& [name, reads] : blocks) {
        if (reads > most) {
            most = reads;
            block = name;
        }
    }
    const char* phasing = haploid ? "haploid" : 2 * tagged >= all ? "HP" : "none";
    int64_t border = -1;
    if (std::string_view(phasing) == "none") {
        std::vector<int64_t> lengths;
        for (const auto& molecule : molecules) {
            if (usable(molecule)) {
                lengths.push_back(molecule.length);
            }
        }
        const Alleles alleles = alleles_by_length(lengths, static_cast<int64_t>(motif.size()));
        border = alleles.border;
        phasing = alleles.phasing;
    }
    std::vector<SomaticHaplotype> haplotypes(std::string_view(phasing) == "HP" || border >= 0 ? 2 : 1);
    for (size_t i = 0; i < haplotypes.size(); ++i) {
        haplotypes[i].region = region;
        haplotypes[i].motif = motif;
        haplotypes[i].haplotype = haplotypes.size() == 2 ? static_cast<int>(i) + 1 : 0;
        haplotypes[i].phasing = phasing;
    }
    for (const auto& molecule : molecules) {
        if (!usable(molecule)) {
            continue;
        }
        SomaticHaplotype* haplotype = nullptr;
        if (haplotypes.size() == 1) {
            haplotype = &haplotypes[0];
        }
        else if (border >= 0) {
            haplotype = &haplotypes[molecule.length < border ? 0 : 1];
        }
        else if ((molecule.haplotype == 1 || molecule.haplotype == 2) && molecule.phase_block == block) {
            haplotype = &haplotypes[molecule.haplotype - 1];
        }
        if (haplotype != nullptr) {
            ++haplotype->lengths[molecule.length];
            ++haplotype->kinds[molecule.length][read_kind(motif, molecule.strand, molecule.base_quality)];
        }
    }
    for (auto& haplotype : haplotypes) {
        finish_haplotype(haplotype);
    }
    return haplotypes;
}

namespace {

// how many times more errors each kind of reads has, compared with all reads of the same class. also sets the factor of each haplotype
void learn_kinds(const std::map<ErrorKey, std::vector<const SomaticHaplotype*>>& sources, std::map<ErrorKey, std::vector<Counts>>& data, ErrorModel& model) {
    std::map<std::pair<int, int>, std::array<std::array<double, 2>, n_read_kinds>> sums; // observed and expected changed reads
    for (int round = 0; round < 8; ++round) {
        sums.clear();
        for (const auto& [key, haplotypes] : sources) {
            const auto& [motif, length, units, longer] = key;
            // average error rate of an average read
            double changed = 0;
            double reads = 0;
            for (size_t i = 0; i < haplotypes.size(); ++i) {
                changed += data.at(key)[i].changed;
                reads += data.at(key)[i].reads * kinds_factor(model, *haplotypes[i], units);
            }
            const double rate = reads > 0 ? changed / reads : 0;
            for (const SomaticHaplotype* haplotype : haplotypes) {
                auto& sum = sums[{haplotype->sequence_class, units_group(units)}];
                const int64_t change = static_cast<int64_t>(units) * static_cast<int64_t>(haplotype->motif.size());
                for (const auto& [read_length, kinds] : haplotype->kinds) {
                    const bool is_changed = (longer ? read_length - haplotype->inherited : haplotype->inherited - read_length) >= change;
                    for (size_t kind = 0; kind < n_read_kinds; ++kind) {
                        sum[kind][0] += is_changed ? kinds[kind] : 0;
                        sum[kind][1] += rate * kinds[kind];
                    }
                }
            }
        }
        for (const auto& [key, sum] : sums) {
            for (size_t kind = 0; kind < n_read_kinds; ++kind) {
                model.kinds[key][kind] = std::clamp((sum[kind][0] + 2) / (sum[kind][1] + 2), 0.02, 50.0); // few reads: close to 1
            }
        }
    }
    for (auto& [key, counts] : data) {
        for (size_t i = 0; i < counts.size(); ++i) {
            counts[i].factor = kinds_factor(model, *sources.at(key)[i], std::get<2>(key));
        }
    }
}

} // namespace

ErrorModel learn_error_model(const std::vector<SomaticHaplotype>& haplotypes, int min_reads, bool with_kinds, uint32_t threads) {
    // tags are better, but targeted data has none
    const auto has_tags = [](const SomaticHaplotype& h) { return std::string_view(h.phasing) == "HP" || std::string_view(h.phasing) == "haploid"; };
    const bool only_tagged = 2 * std::count_if(haplotypes.begin(), haplotypes.end(), has_tags) >= static_cast<int64_t>(haplotypes.size());
    const auto high_depth = regions_with_high_depth(haplotypes);
    std::map<ErrorKey, std::vector<Counts>> data;
    std::map<ErrorKey, std::vector<const SomaticHaplotype*>> sources;
    for (const auto& haplotype : haplotypes) {
        if (haplotype.reads < min_reads || high_depth.contains(haplotype.region) || !is_phased(haplotype) || (only_tagged && !has_tags(haplotype))) {
            continue;
        }
        for (int units : tested_units) {
            for (bool longer : {true, false}) {
                if (!can_test(haplotype, longer)) {
                    continue;
                }
                const ErrorKey key{motif_class(haplotype, units, with_kinds), length_class(haplotype.inherited), units, longer};
                data[key].push_back(count_changed(haplotype, haplotype.inherited, units, longer));
                if (with_kinds) {
                    sources[key].push_back(&haplotype);
                }
            }
        }
    }
    ErrorModel model;
    if (with_kinds) {
        learn_kinds(sources, data, model);
    }
    std::vector<ErrorKey> keys;
    for (const auto& [key, counts] : data) {
        if (counts.size() >= min_haplotypes_of_class) {
            keys.push_back(key);
        }
    }
    std::vector<ErrorRate> rates(keys.size());
    in_parallel(keys.size(), threads, [&](size_t i) { rates[i] = fit(data.at(keys[i])); });
    for (size_t i = 0; i < keys.size(); ++i) {
        model.rates[keys[i]] = rates[i];
    }
    return model;
}

// reads with the tag of the other copy have its length. this is counted at repeats whose copies differ so much that errors can't explain it
ErrorRate learn_wrong_tags(const std::vector<SomaticHaplotype>& haplotypes, int min_reads) {
    const auto high_depth = regions_with_high_depth(haplotypes);
    std::vector<Counts> data;
    for (size_t i = 0; i + 1 < haplotypes.size(); ++i) {
        const auto& first = haplotypes[i];
        const auto& second = haplotypes[i + 1];
        const int64_t difference = std::abs(first.inherited - second.inherited);
        if (first.region != second.region || first.phasing != std::string_view("HP") || std::min(first.reads, second.reads) < min_reads ||
            difference < std::max<int64_t>(3 * static_cast<int64_t>(first.motif.size()), 10) || high_depth.contains(first.region)) {
            continue;
        }
        for (const auto& [copy, other] : {std::pair{&first, &second}, std::pair{&second, &first}}) {
            Counts counts{copy->reads, 0};
            for (const auto& [length, reads] : copy->lengths) {
                counts.changed += std::abs(length - other->inherited) <= 1 ? reads : 0;
            }
            data.push_back(counts);
        }
    }
    return data.size() >= min_copies_for_tags ? fit_once(data) : ErrorRate{0.003, 0.1, 0};
}

bool write_error_model(const ErrorModel& model, const std::string& file) {
    std::ofstream out(file);
    out << "#motif_size\tinherited_length\tmotifs\tdirection\terror_rate\trho\thaplotypes\n";
    if (model.wrong_tags.p > 0) {
        out << fmt::format("wrong_tags\t{:.6g}\t{:.6g}\t{}\n", model.wrong_tags.p, model.wrong_tags.rho, model.wrong_tags.haplotypes);
    }
    for (const auto& [key, factors] : model.kinds) { // strand and quality of the reads
        out << "kinds\t" << motif_names[key.first] << '\t' << key.second;
        for (double factor : factors) {
            out << fmt::format("\t{:.4g}", factor);
        }
        out << '\n';
    }
    for (const auto& [key, rate] : model.rates) {
        const auto& [motif, length, units, longer] = key;
        out << fmt::format("{}\t{}\t{}\t{}\t{:.6g}\t{:.6g}\t{}\n", motif_names[motif], length_names[length], units, longer ? "longer" : "shorter", rate.p, rate.rho, rate.haplotypes);
    }
    out.close();
    return static_cast<bool>(out);
}

ErrorModel read_error_model(const std::string& file) {
    std::ifstream in(file);
    if (!in) {
        throw std::runtime_error("could not open the error model " + file);
    }
    ErrorModel model;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        std::istringstream fields(line);
        std::string motif, length, direction;
        if (line.starts_with("wrong_tags\t")) {
            fields >> direction >> model.wrong_tags.p >> model.wrong_tags.rho >> model.wrong_tags.haplotypes;
            if (!fields || model.wrong_tags.p <= 0 || model.wrong_tags.p >= 1 || model.wrong_tags.rho <= 0 || model.wrong_tags.rho >= 1) {
                throw std::runtime_error("wrong line in the error model " + file + ": " + line);
            }
            continue;
        }
        if (line.starts_with("kinds\t")) {
            int group = -1;
            std::array<double, n_read_kinds> factors{};
            fields >> direction >> motif >> group;
            for (double& factor : factors) {
                fields >> factor;
            }
            const auto m = std::find(motif_names.begin(), motif_names.end(), motif);
            if (!fields || m == motif_names.end() || group < 0 || group > 2 || *std::min_element(factors.begin(), factors.end()) <= 0) {
                throw std::runtime_error("wrong line in the error model " + file + ": " + line);
            }
            model.kinds[{static_cast<int>(m - motif_names.begin()), group}] = factors;
            continue;
        }
        int units = 0;
        ErrorRate rate;
        fields >> motif >> length >> units >> direction >> rate.p >> rate.rho >> rate.haplotypes;
        const auto m = std::find(motif_names.begin(), motif_names.end(), motif);
        const auto l = std::find(length_names.begin(), length_names.end(), length);
        if (!fields || m == motif_names.end() || l == length_names.end() || rate.p <= 0 || rate.p >= 1 || rate.rho <= 0 || rate.rho >= 1) {
            throw std::runtime_error("wrong line in the error model " + file + ": " + line);
        }
        model.rates[{static_cast<int>(m - motif_names.begin()), static_cast<int>(l - length_names.begin()), units, direction == "longer"}] = rate;
    }
    return model;
}

SomaticTable by_region(std::vector<SomaticHaplotype> haplotypes) {
    SomaticTable table;
    for (auto& haplotype : haplotypes) {
        table[haplotype.region].push_back(std::move(haplotype));
    }
    return table;
}

std::vector<SomaticCall> test_haplotypes(const std::vector<SomaticHaplotype>& haplotypes, const ErrorModel& model, const std::vector<SomaticTable>& background,
                                         const SomaticTable* normal, const SomaticOptions& options, uint32_t threads) {
    std::vector<SomaticCall> calls(haplotypes.size());
    const bool with_kinds = !model.kinds.empty(); // ONT
    // a tumour can really have more copies, so there the depth of the normal sample counts
    const auto high_depth = normal != nullptr ? regions_with_high_depth(*normal) : regions_with_high_depth(haplotypes);
    in_parallel(haplotypes.size(), threads, [&](size_t index) {
        const SomaticHaplotype& haplotype = haplotypes[index];
        SomaticCall& call = calls[index];
        call.inherited = haplotype.inherited;
        // with a normal sample the inherited lengths are known, so the tags are not needed (a tumour often has only one copy left)
        if (!is_phased(haplotype) && normal == nullptr) {
            call.status = "not_phased";
            return;
        }
        if (haplotype.reads < options.min_reads) {
            call.status = "few_reads";
            return;
        }
        if (high_depth.contains(haplotype.region)) {
            call.status = "high_depth";
            return;
        }
        // the inherited length and the length of the other haplotype
        const SomaticHaplotype* reference = nullptr;
        const SomaticHaplotype* partner = nullptr; // the other haplotype of the region, they are next to each other
        for (size_t i : {index - 1, index + 1}) {
            if (i < haplotypes.size() && haplotypes[i].region == haplotype.region && haplotypes[i].reads > 0) {
                partner = &haplotypes[i];
            }
        }
        int64_t other = -1;
        if (normal != nullptr) {
            const auto it = normal->find(haplotype.region);
            // both lengths of the normal sample have to be known, otherwise the second one looks new
            const bool known = it != normal->end() && std::all_of(it->second.begin(), it->second.end(), [](const SomaticHaplotype& h) { return is_phased(h) && h.reads >= min_normal_reads; });
            reference = known ? closest_haplotype(it->second, haplotype.inherited) : nullptr;
            if (reference == nullptr) {
                call.status = "no_normal";
                return;
            }
            // both copies are there: each one belongs to another copy of the normal sample, also if they have the same length now
            if (partner != nullptr && partner->reads >= options.min_reads && it->second.size() == 2) {
                const int64_t a = it->second[0].inherited;
                const int64_t b = it->second[1].inherited;
                const int64_t straight = std::abs(haplotype.inherited - a) + std::abs(partner->inherited - b);
                const int64_t crossed = std::abs(haplotype.inherited - b) + std::abs(partner->inherited - a);
                // the same length twice: the copies can't be told apart, the second one is the changed one
                const bool first = straight != crossed ? straight < crossed : haplotype.inherited == partner->inherited ? partner > &haplotype : &it->second[0] == reference;
                reference = &it->second[first ? 0 : 1];
            }
            call.inherited = reference->inherited;
            for (const auto& h : it->second) {
                other = &h != reference && h.inherited != reference->inherited ? h.inherited : other;
            }
        }
        else {
            other = partner != nullptr ? partner->inherited : -1;
        }
        const int64_t motif_size = static_cast<int64_t>(haplotype.motif.size());
        int tests = 0;
        double best = 1;
        double best_with_right_tags = 1; // if every read had the right haplotype tag
        call.status = "not_mosaic";
        for (int units : tested_units) {
            for (bool longer : {true, false}) {
                const auto rate = model.rates.find({motif_class(haplotype, units, with_kinds), length_class(call.inherited), units, longer});
                if (rate == model.rates.end() || !can_test(haplotype, longer) || (!longer && units * motif_size > call.inherited)) {
                    continue;
                }
                ++tests;
                Counts counts = count_changed(haplotype, call.inherited, units, longer);
                // with a normal sample: reads with the length of the other haplotype are not new. this is also true if the whole haplotype
                // has it: a tumour that lost one copy has only reads of the other copy, and they can get both tags
                if (reference != nullptr && other >= 0) {
                    for (const auto& [length, reads] : haplotype.lengths) {
                        if (std::abs(length - other) <= motif_size && (longer ? length - call.inherited : call.inherited - length) >= units * motif_size) {
                            counts.changed -= reads;
                        }
                    }
                }
                const bool large = units >= large_units && units * motif_size >= options.large_change;
                if (counts.changed < (large ? options.min_changed_large : options.min_changed)) {
                    continue;
                }
                // the error rate of the class is a beta distribution, the reads of other samples at this repeat update it
                const double strength = 1 / rate->second.rho - 1;
                const double factor = kinds_factor(model, haplotype, units);
                const double error_rate = std::min(rate->second.p * factor, 0.6);
                double a = error_rate * strength;
                double b = (1 - error_rate) * strength;
                double more_reads = 0;
                double more_changed = 0;
                // people with a similar length, because few have exactly the same one
                const int64_t similar = std::max(3 * motif_size, call.inherited / 5);
                auto add = [&](const SomaticHaplotype& h) {
                    if (h.reads >= options.min_reads && can_test(h, longer) && std::abs(h.inherited - call.inherited) <= similar) {
                        const Counts more = count_changed(h, h.inherited, units, longer);
                        more_changed += std::min<double>(more.changed * factor / kinds_factor(model, h, units), more.reads); // as if they had the same kinds of reads
                        more_reads += more.reads;
                    }
                };
                if (reference != nullptr) {
                    const Counts more = count_changed(*reference, call.inherited, units, longer);
                    a += more.changed;
                    b += more.reads - more.changed;
                }
                for (const auto& person : background) {
                    const auto it = person.find(haplotype.region);
                    if (it != person.end()) {
                        std::for_each(it->second.begin(), it->second.end(), add);
                    }
                }
                // people differ, so thousands of reads don't make the error rate of the repeat exact
                const double weight = more_reads > 0 ? std::min(1.0, options.max_background_reads / more_reads) : 0;
                a += weight * more_changed;
                b += weight * (more_reads - more_changed);
                double expected = a / (a + b);
                double rho = 1 / (a + b + 1);
                best_with_right_tags = std::min(best_with_right_tags, probability_of_at_least(counts.changed, counts.reads, expected, rho));
                // most changed reads have the length of the other copy: they can also be reads with the wrong tag, which come in groups (rho)
                const bool tagged = normal == nullptr && partner != nullptr && haplotype.phasing == std::string_view("HP") && model.wrong_tags.p > 0;
                if (tagged && (longer ? other - call.inherited : call.inherited - other) >= units * motif_size) {
                    // copies that differ clearly: also one motif next to it, because these reads have sequencing errors as well
                    const int64_t next_to = std::abs(other - call.inherited) >= 3 * motif_size ? motif_size : motif_size - 1;
                    int like_other = 0;
                    for (const auto& [length, reads] : haplotype.lengths) {
                        like_other += std::abs(length - other) <= next_to ? reads : 0;
                    }
                    if (2 * like_other >= counts.changed) {
                        const double wrong = model.wrong_tags.p;
                        const double variance = expected * (1 - expected) * rho + wrong * (1 - wrong) * model.wrong_tags.rho;
                        expected += wrong * (1 - expected);
                        rho = variance / (expected * (1 - expected));
                    }
                }
                const double p = probability_of_at_least(counts.changed, counts.reads, expected, rho);
                if (p < best) {
                    best = p;
                    call.units = units;
                    call.longer = longer;
                    call.changed_reads = counts.changed;
                    call.noise = expected;
                }
            }
        }
        if (tests == 0) {
            call.status = "no_model";
            return;
        }
        call.p = std::min(best * std::max(tests, 1), 1.0);
        if (call.changed_reads == 0) {
            return;
        }
        std::vector<int64_t> changed;
        for (const auto& [length, reads] : haplotype.lengths) {
            const bool of_other_copy = reference != nullptr && other >= 0 && std::abs(length - other) <= motif_size; // not counted above
            if (!of_other_copy && (call.longer ? length - call.inherited : call.inherited - length) >= call.units * motif_size) {
                changed.insert(changed.end(), reads, length);
            }
        }
        call.changed_min = changed.front();
        call.changed_max = changed.back();
        call.changed_median = changed[changed.size() / 2];
        call.like_other_haplotype = other >= 0 && std::abs(call.changed_median - other) <= motif_size && std::abs(other - call.inherited) >= call.units * motif_size;
        // part of the cells: the expected errors are subtracted, 95% Wilson interval
        const double n = haplotype.reads;
        const double part = call.changed_reads / n;
        const double z = 1.96;
        const double center = (part + z * z / (2 * n)) / (1 + z * z / n);
        const double width = z / (1 + z * z / n) * std::sqrt(part * (1 - part) / n + z * z / (4 * n * n));
        auto without_noise = [&call](double value) { return std::clamp((value - call.noise) / (1 - call.noise), 0.0, 1.0); };
        call.fraction = without_noise(part);
        call.fraction_low = without_noise(center - width);
        call.fraction_high = without_noise(center + width);
        if (call.p <= options.max_p) {
            call.status = normal != nullptr && is_in_normal(normal->at(haplotype.region), haplotype, call) ? "in_normal"
                        : normal == nullptr && is_uneven(haplotype, partner, call) ? "uneven_copies"
                        : with_kinds && normal == nullptr && partner != nullptr && is_in_both_copies(haplotype, *partner, call) ? "both_copies"
                        : with_kinds && is_irregular(haplotype, call.inherited) ? "irregular" : "mosaic";
        }
        else if (best_with_right_tags * tests <= options.max_p) {
            call.status = "like_other_copy";
        }
    });
    // false discovery rate over all tested haplotypes
    std::vector<size_t> order;
    for (size_t i = 0; i < calls.size(); ++i) {
        if (calls[i].status == "mosaic" || calls[i].status == "in_normal" || calls[i].status == "uneven_copies" || calls[i].status == "like_other_copy" || calls[i].status == "both_copies" || calls[i].status == "irregular" || calls[i].status == "not_mosaic") {
            order.push_back(i);
        }
    }
    std::sort(order.begin(), order.end(), [&calls](size_t a, size_t b) { return calls[a].p > calls[b].p; });
    double q = 1;
    for (size_t i = 0; i < order.size(); ++i) {
        q = std::min(q, calls[order[i]].p * static_cast<double>(order.size()) / static_cast<double>(order.size() - i));
        calls[order[i]].q = q;
    }
    return calls;
}

bool write_somatic_table(const std::string& file, const std::vector<SomaticHaplotype>& haplotypes, const std::vector<SomaticCall>& calls) {
    std::string rows = "#region\tmotif\thaplotype\treads\tinherited_length\tstatus\tdirection\tmin_change\tchanged_reads\tfraction\tfraction_low\tfraction_high\t"
                       "changed_median\tchanged_min\tchanged_max\texpected_noise\tp\tq\tlike_other_haplotype\tlengths\tphasing\tread_kinds\n";
    for (size_t i = 0; i < haplotypes.size(); ++i) {
        const auto& haplotype = haplotypes[i];
        const auto& call = calls[i];
        fmt::format_to(std::back_inserter(rows), "{}\t{}\t{}\t{}\t{}\t{}\t", haplotype.region, haplotype.motif, haplotype.haplotype, haplotype.reads, call.inherited, call.status);
        if (call.changed_reads > 0) {
            fmt::format_to(std::back_inserter(rows), "{}\t{}\t{}\t{:.3f}\t{:.3f}\t{:.3f}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t", call.longer ? "longer" : "shorter",
                           call.units * static_cast<int64_t>(haplotype.motif.size()), call.changed_reads, call.fraction, call.fraction_low, call.fraction_high,
                           call.changed_median, call.changed_min, call.changed_max, number(call.noise), number(call.p), number(call.q), call.like_other_haplotype ? "yes" : "no");
        }
        else {
            rows += ".\t.\t0\t0\t.\t.\t.\t.\t.\t.\t1\t1\t.\t";
        }
        bool first = true;
        for (const auto& [length, reads] : haplotype.lengths) {
            fmt::format_to(std::back_inserter(rows), "{}{}:{}", first ? "" : ",", length, reads);
            first = false;
        }
        fmt::format_to(std::back_inserter(rows), "{}\t{}\t", first ? "." : "", haplotype.phasing);
        first = true;
        for (const auto& [length, kinds] : haplotype.kinds) {
            fmt::format_to(std::back_inserter(rows), "{}{}", first ? "" : ",", length);
            for (size_t kind = 0; kind < n_read_kinds; ++kind) {
                fmt::format_to(std::back_inserter(rows), "{}{}", kind == 0 ? ":" : ".", kinds[kind]);
            }
            first = false;
        }
        rows += first ? ".\n" : "\n";
    }
    BGZF* out = bgzf_open(file.c_str(), "w");
    if (out == nullptr) {
        return false;
    }
    const bool written = bgzf_write(out, rows.data(), rows.size()) == static_cast<ssize_t>(rows.size());
    return bgzf_close(out) == 0 && written;
}

std::vector<SomaticHaplotype> read_somatic_table(const std::string& file) {
    BGZF* in = bgzf_open(file.c_str(), "r");
    if (in == nullptr) {
        throw std::runtime_error("could not open " + file);
    }
    std::vector<SomaticHaplotype> haplotypes;
    kstring_t line = KS_INITIALIZE;
    bool valid = true;
    while (valid && bgzf_getline(in, '\n', &line) >= 0) {
        if (line.l == 0 || line.s[0] == '#') {
            continue;
        }
        std::vector<std::string> fields;
        std::istringstream row(std::string(line.s, line.l));
        for (std::string field; std::getline(row, field, '\t');) {
            fields.push_back(field);
        }
        valid = fields.size() == 22;
        if (!valid) {
            break;
        }
        SomaticHaplotype haplotype;
        haplotype.region = fields[0];
        haplotype.motif = fields[1];
        haplotype.haplotype = std::stoi(fields[2]);
        for (const char* phasing : {"HP", "length", "close", "same", "haploid", "none"}) {
            haplotype.phasing = fields[20] == phasing ? phasing : haplotype.phasing;
        }
        std::istringstream lengths(fields[19] == "." ? "" : fields[19]);
        for (std::string item; std::getline(lengths, item, ',');) {
            const size_t colon = item.find(':');
            haplotype.lengths[std::stoll(item.substr(0, colon))] = std::stoi(item.substr(colon + 1));
        }
        std::istringstream kinds(fields[21] == "." ? "" : fields[21]);
        for (std::string item; std::getline(kinds, item, ',');) {
            std::istringstream counts(item.substr(item.find(':') + 1));
            auto& reads = haplotype.kinds[std::stoll(item)];
            size_t kind = 0;
            for (std::string count; kind < n_read_kinds && std::getline(counts, count, '.'); ++kind) {
                reads[kind] = std::stoi(count);
            }
        }
        finish_haplotype(haplotype);
        haplotypes.push_back(std::move(haplotype));
    }
    ks_free(&line);
    bgzf_close(in);
    if (!valid) {
        throw std::runtime_error(file + " is not a table of the somatic mode");
    }
    return haplotypes;
}

} // namespace tandemtwister
