#include "include/BigStackThread.hpp"
#include "include/FlankAnchor.hpp"
#include "include/TandemTwister.hpp"
#include "include/AbpoaWrapper.hpp"
#include <thread>
#include <mutex>
#include <iostream>
#include <chrono>
#include <limits>
#include <array>
#include <memory>
#include <map>
#include <optional>
#include <string_view>


namespace {
    /*
    * This namespace is used to colorize the motifs for debugging
    * @param: none
    * @return: none
    */
#ifdef _WIN32
    constexpr const char* ANSI_RESET = "";
    std::string colorizeSegment(const std::string& content, const char* /*color_code*/) {
        return content;
    }
    const char* motifColorFor(uint32_t /*motif_id*/) {
        return "";
    }
#else
    constexpr const char* ANSI_RESET = "\033[0m";
    std::string colorizeSegment(const std::string& content, const char* color_code) {
        if (color_code == nullptr || *color_code == '\0') {
            return content;
        }
        return std::string(color_code) + content + ANSI_RESET;
    }
    const char* motifColorFor(uint32_t motif_id) {
        static const std::array<const char*, 8> palette = {
            "\033[38;5;45m",
            "\033[38;5;214m",
            "\033[38;5;99m",
            "\033[38;5;46m",
            "\033[38;5;160m",
            "\033[38;5;226m",
            "\033[38;5;27m",
            "\033[38;5;201m"
        };
        return palette[motif_id % palette.size()];
    }
#endif

    void visualizeMotifRunsDebug(const std::vector<Interval>& intervals,
                                 const std::vector<std::vector<Interval>>& keptRuns,
                                 const std::vector<std::vector<Interval>>& removedRuns,
                                 const std::vector<std::string>& motifs,
                                 const std::string& sequence) {
        /*
        * This function is used to visualize the motif runs for debugging
        * @param intervals: The intervals to visualize
        * @param keptRuns: The kept runs
        * @param removedRuns: The removed runs
        * @param motifs: The motifs to visualize
        * @param sequence: The sequence to visualize
        * @return: none
        */
        if (sequence.empty()) {
            spdlog::debug("visualizeMotifRunsDebug: sequence is empty");
            return;
        }

        struct Annotation {
            size_t start;
            size_t end;
            uint32_t motif_id;
            bool kept;
        };

        std::vector<Annotation> annotations;
        annotations.reserve(intervals.size());
        std::string statusLine(sequence.size(), '.');

        auto recordRuns = [&](const std::vector<std::vector<Interval>>& runs, bool kept) {
            const char mark = kept ? '+' : 'X';
            for (const auto& run : runs) {
                for (const auto& interval : run) {
                    if (interval.end < interval.start) {
                        continue;
                    }
                    size_t startIdx = (interval.start > 0) ? static_cast<size_t>(interval.start - 1) : 0;
                    if (startIdx >= sequence.size()) {
                        continue;
                    }
                    size_t endIdx = static_cast<size_t>(interval.end);
                    endIdx = std::min(endIdx, sequence.size());
                    if (endIdx <= startIdx) {
                        continue;
                    }
                    annotations.push_back({startIdx, endIdx, interval.motif_id, kept});
                    for (size_t pos = startIdx; pos < endIdx; ++pos) {
                        statusLine[pos] = mark;
                    }
                }
            }
        };

        recordRuns(keptRuns, true);
        recordRuns(removedRuns, false);

        std::sort(annotations.begin(), annotations.end(), [](const Annotation& lhs, const Annotation& rhs) {
            return lhs.start < rhs.start;
        });

        std::string coloredSequence;
        coloredSequence.reserve(sequence.size() * 2);
        size_t cursor = 0;

        for (const auto& annotation : annotations) {
            if (cursor < annotation.start) {
                coloredSequence.append(sequence.substr(cursor, annotation.start - cursor));
            }
            const char* color_code = motifColorFor(annotation.motif_id);
            coloredSequence += colorizeSegment(sequence.substr(annotation.start, annotation.end - annotation.start), color_code);
            cursor = annotation.end;
        }
        if (cursor < sequence.size()) {
            coloredSequence.append(sequence.substr(cursor));
        }

        std::string coloredMotifsList = "{";
        for (size_t i = 0; i < motifs.size(); ++i) {
            const char* motif_color = motifColorFor(static_cast<uint32_t>(i));
            coloredMotifsList += colorizeSegment(motifs[i], motif_color);
            if (i + 1 < motifs.size()) {
                coloredMotifsList += ", ";
            }
        }
        coloredMotifsList += "}";

        spdlog::debug("findAllTandemRuns: motifs {}", coloredMotifsList);
        spdlog::debug("findAllTandemRuns: sequence view {}", coloredSequence);
        spdlog::debug("findAllTandemRuns: status line   {}", statusLine);
        spdlog::debug("findAllTandemRuns: legend '+' kept, 'X' removed, '.' untouched");
    }
}

namespace {
    // reads of a block of neighbouring loci, read with one sorted pass over the BAM/CRAM.
    // before, every locus had its own index query (sam_itr_querys), so a long read that covers several loci was decompressed
    // once for each of them, and every query started reading well before the locus because of the long reads,
    // so the BAM decompression took much of the run time.
    // now one multi-region iterator (sam_itr_regarray) gets all reads of the block in file order, each read only once, and
    // keeps the reads in a window as long as a later locus of the block can still use them.
    // for each locus the window gives exactly the reads that its own query gave before, in the same order (file order),
    // with the same overlap rule as htslib (read start < region end and read end > region start), so the calls do not change.
    // the loci of a block have to be on one chromosome and sorted by their start, process_chunk_reads makes the blocks like this
    class SortedReadWindow {
    public:
        SortedReadWindow(samFile* fp, bam_hdr_t* h, hts_idx_t* idx, const std::vector<std::string>& regions, int min_mapq, bool keep_all) : fp_(fp), min_mapq_(min_mapq), keep_all_(keep_all) {
            /**
             * Open one multi-region iterator over all loci of a block
             * @param fp: The BAM/CRAM file of the thread
             * @param h: The header
             * @param idx: The index
             * @param regions: The regions of the loci (chr:start-end with the padding, the same strings as for sam_itr_querys)
             * @param min_mapq: The minimum mapping quality (-qs), reads below it are not kept
             * @param keep_all: Keep the reads that are not used as well, the table of the reads (-mol) has a row for them
             */
            if (regions.empty()) {
                exhausted_ = true;
                return;
            }
            // sam_itr_regarray wants a char** and parses the strings when the iterator is made
            std::vector<char*> region_ptrs;
            region_ptrs.reserve(regions.size());
            for (const auto& region : regions) {
                region_ptrs.push_back(const_cast<char*>(region.c_str()));
            }
            iter_ = sam_itr_regarray(idx, h, region_ptrs.data(), static_cast<unsigned int>(region_ptrs.size()));
            if (iter_ == nullptr) {
                spdlog::error("Failed to fetch iterator for the block starting with region {}", regions.front());
                exhausted_ = true;
            }
        }

        ~SortedReadWindow() {
            for (bam1_t* read : window_) {
                bam_destroy1(read);
            }

            if (pending_ != nullptr) {
                bam_destroy1(pending_);
            }
            if (iter_ != nullptr) {
                hts_itr_destroy(iter_);
            }
        }

        SortedReadWindow(const SortedReadWindow&) = delete;
        SortedReadWindow& operator=(const SortedReadWindow&) = delete;

        const std::vector<bam1_t*>& readsOverlapping(hts_pos_t region_begin, hts_pos_t region_end) {
            /**
             * Get the reads of one locus
             * @param region_begin: The 0-based start of the region (start_pos - 1, as htslib parses chr:start_pos-end_pos)
             * @param region_end: The 0-based end of the region, exclusive (end_pos)
             * @return: The reads that overlap the region, in file order. The pointers stay valid until the next call
             */
            // the reads come sorted by their start, so I read until the first read that starts after the end of the region,
            // this read is kept for the next locus
            while (!exhausted_) {
                if (pending_ == nullptr) {
                    pending_ = bam_init1();
                    pending_is_read_ = false;
                }
                if (!pending_is_read_) {
                    int status = sam_itr_next(fp_, iter_, pending_);
                    if (status < 0) {
                        // -1 is the normal end, everything below is an error (e.g. a truncated bam file). I stop as v0.4.2
                        // does for one locus, the thread is then marked as failed and no VCF is written
                        if (status < -1) {
                            throw std::runtime_error("could not read the alignments of a block of regions (is the bam file truncated or the index old?)");
                        }
                        bam_destroy1(pending_);
                        pending_ = nullptr;
                        exhausted_ = true;
                        break;
                    }
                    pending_is_read_ = true;
                }
                if (pending_->core.pos >= region_end) {
                    break;
                }
                // processLongReads skips these reads for every locus (secondary, supplementary, duplicate, QC fail or a
                // mapping quality below -qs), so they are not kept in the window. in pileups (e.g. next to the centromeres,
                // where all reads have MAPQ < 10) the window would otherwise hold thousands of long reads.
                // the record is then used again for the next read
                const uint16_t skip_flags = BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL;
                if (!keep_all_ && ((pending_->core.flag & skip_flags) || static_cast<int>(pending_->core.qual) < min_mapq_)) {
                    pending_is_read_ = false;
                    continue;
                }
                window_.push_back(pending_);
                pending_ = nullptr;
            }
            // a read that ends before the start of this locus can not overlap a later locus either (they start at the same
            // position or later), so it is freed here
            size_t kept = 0;
            for (size_t i = 0; i < window_.size(); ++i) {
                if (bam_endpos(window_[i]) <= region_begin) {
                    bam_destroy1(window_[i]);
                    continue;
                }
                window_[kept] = window_[i];
                ++kept;
            }
            window_.resize(kept);
            selected_.clear();
            for (bam1_t* read : window_) {
                if (read->core.pos < region_end && bam_endpos(read) > region_begin) {
                    selected_.push_back(read);
                }
            }
            return selected_;
        }

    private:
        samFile* fp_ = nullptr;
        hts_itr_t* iter_ = nullptr;
        bam1_t* pending_ = nullptr;
        bool exhausted_ = false;
        std::vector<bam1_t*> window_;
        std::vector<bam1_t*> selected_;
        // false when pending_ is allocated but does not hold a read yet (it was skipped and is used for the next read)
        bool pending_is_read_ = false;
        int min_mapq_ = 0;
        bool keep_all_ = false;
    };
}


bool TandemTwister::IsMotifRun(const std::vector<Interval> & intervals, const std::vector<uint16_t>& motif_lengths){
    /**
    * Check if the intervals are motif runs
    * @param intervals: The intervals to check
    * @param motif_lengths: The size of the motifs indexed by motif id
    * @return: True if the intervals are motif runs, false otherwise
    */
    if (intervals.empty()) {
        spdlog::debug("IsMotifRun: rejecting empty interval run");
        return false;
    }

    if (spdlog::should_log(spdlog::level::debug)) {
        spdlog::debug("IsMotifRun: evaluating run [{} intervals] span {}-{}", intervals.size(), intervals.front().start, intervals.back().end);
    }

    auto motifLengthFor = [&motif_lengths](const Interval& interval) -> uint16_t {
        if (interval.motif_id < motif_lengths.size()) {
            return motif_lengths[interval.motif_id];
        }
        if (interval.end >= interval.start) {
            uint32_t span = interval.end - interval.start + 1;
            return span > std::numeric_limits<uint16_t>::max() ? std::numeric_limits<uint16_t>::max() : static_cast<uint16_t>(span);
        }
        return 0;
    };

    uint32_t maxMotifSpan = 0;
    uint16_t maxMotifLenInRun = 0;
    bool hasKnownLength = false;
    for (const auto& interval : intervals) {
        uint16_t motifLen = motifLengthFor(interval);
        if (motifLen > 0) {
            hasKnownLength = true;
        }
        maxMotifSpan += motifLen;
        maxMotifLenInRun = std::max<uint16_t>(maxMotifLenInRun, motifLen);
    }

    if (!hasKnownLength) {
        spdlog::debug("IsMotifRun: rejecting run {}-{} due to missing motif length mapping", intervals.front().start, intervals.back().end);
        return false;
    }

    uint32_t intervalSpan = (intervals.back().end >= intervals.front().start)
        ? intervals.back().end - intervals.front().start + 1
        : 0;
    if (intervalSpan == 0) {
        spdlog::debug("IsMotifRun: rejecting run with zero span ({}-{})", intervals.front().start, intervals.back().end);
        return false;
    }

    uint32_t intervalSpan2 = std::min(maxMotifSpan, intervalSpan);
    
    bool isHomopolymer = maxMotifLenInRun <= 1;
    if (isHomopolymer && intervalSpan2 < 4){ // for homopolymers we only consider motif runs that are at least 4 bases long
        spdlog::debug("IsMotifRun: rejecting homopolymer run {}-{} span {} <4", intervals.front().start, intervals.back().end, intervalSpan2);
        return false;
    }
    if (!isHomopolymer && intervalSpan2 < 8){
        spdlog::debug("IsMotifRun: rejecting mixed-motif run {}-{} span {} <8", intervals.front().start, intervals.back().end, intervalSpan2);
        return false;
    }

    uint32_t actualmotifspan = 0;
    const float threshold = 0.7f;
    if (intervals[0].start == intervals[0].end){
        actualmotifspan = intervals.size();
    }
    else{
        actualmotifspan = std::accumulate(intervals.begin(), intervals.end(), 0u, 
            [](uint32_t sum, const Interval& interval) {
                return sum + interval.end - interval.start + 1;
            });
    }
    float purity = static_cast<float>(actualmotifspan) / static_cast<float>(intervalSpan);
    bool isMotif = purity > threshold;
    spdlog::debug("IsMotifRun: run {}-{} purity {:.3f} (threshold {:.2f}) -> {}", intervals.front().start, intervals.back().end, purity, threshold, isMotif ? "accept" : "reject");
    return isMotif;
}


std::vector<std::vector<Interval>> TandemTwister::findAllTandemRuns(const std::vector<Interval>& intervals, const std::vector<std::string>& motifs, const std::string& sequence) {
    /**
     * Find all tandem runs in the intervals
     * @param intervals: The intervals to search for tandem runs
     * @param motifs: The motifs observed in the region
     * @return: A vector of vectors containing the tandem runs
     */
    if (intervals.empty()) {
        spdlog::debug("findAllTandemRuns: received empty interval list");
        return std::vector<std::vector<Interval>>();
    }

    std::vector<uint16_t> motif_lengths;
    motif_lengths.reserve(motifs.size());
    for (const auto& motif : motifs) {
        motif_lengths.push_back(static_cast<uint16_t>(motif.size()));
    }

    if (spdlog::should_log(spdlog::level::debug)) {
        uint16_t minLen = motif_lengths.empty() ? 0 : *std::min_element(motif_lengths.begin(), motif_lengths.end());
        uint16_t maxLen = motif_lengths.empty() ? 0 : *std::max_element(motif_lengths.begin(), motif_lengths.end());
        spdlog::debug("findAllTandemRuns: evaluating {} intervals across {} motifs (len range {}-{})", intervals.size(), motifs.size(), minLen, maxLen);
    }

    uint16_t currentRunStart = 0;
    std::vector<std::vector<Interval>> allRuns;
    allRuns.reserve(intervals.size()); 
    // Split intervals into runs based on the threshold the we have 
    // example : if the sequence has this run --------ATATATATATATATAT--ATATATATA-----ATATATATAT------
    // the intervals will be split into 2 runs, the first run will be the first 16 intervals, since the distance between the 2nd run and the first is only 2, which is less than the threshold so they weill be merged into one run
    // the second run will be the last 10 intervals 
    for (uint32_t i = 1; i < intervals.size(); ++i) {
        const Interval& currentInterval = intervals[i];
        const Interval& previousInterval = intervals[i-1];
        uint16_t currentMotifLength = std::max<uint16_t>(
            (currentInterval.motif_id < motif_lengths.size()) ? motif_lengths[currentInterval.motif_id] : 1,
            static_cast<uint16_t>(1));
        uint16_t previousMotifLength = std::max<uint16_t>(
            (previousInterval.motif_id < motif_lengths.size()) ? motif_lengths[previousInterval.motif_id] : 1,
            static_cast<uint16_t>(1));
        uint32_t threshold = this->tanCon * std::max<uint16_t>(currentMotifLength, previousMotifLength) + 1;
        int gap = static_cast<int>(currentInterval.start) - static_cast<int>(previousInterval.end);
        int absGap = std::abs(gap);
        if (absGap > static_cast<int>(threshold)) {
            spdlog::debug("findAllTandemRuns: splitting at idx {} gap {} (thr {}) prev motif {} curr motif {}", i, absGap, threshold, previousInterval.motif_id, currentInterval.motif_id);
            allRuns.push_back(std::vector<Interval>(intervals.begin() + currentRunStart, intervals.begin() + i));
            currentRunStart = i;
        }
    }
    allRuns.push_back(std::vector<Interval>(intervals.begin() + currentRunStart, intervals.end()));
    
    spdlog::debug("findAllTandemRuns: {} candidate runs before filtering", allRuns.size());

    std::vector<std::vector<Interval>> removedRuns;
    std::vector<std::vector<Interval>> keptRuns;
    removedRuns.reserve(allRuns.size());
    keptRuns.reserve(allRuns.size());

    for (auto& run : allRuns) {
        if (run.empty() || run.size() == 1 || !IsMotifRun(run , motif_lengths)) {
            removedRuns.push_back(run);
        } else {
            keptRuns.push_back(run);
        }
    }

    if (spdlog::should_log(spdlog::level::debug)) {
        visualizeMotifRunsDebug(intervals, keptRuns, removedRuns, motifs, sequence);
    }

    allRuns = std::move(keptRuns);

    if (allRuns.empty()) {
        return std::vector<std::vector<Interval>>{intervals};
    }

    return allRuns;
}


std::vector<Interval> TandemTwister::genotype_reference(std::string &regionWithPadding, std::vector<std::string> & motifs ,std::string & seq, int len, faidx_t* fai, const std::vector<uint16_t> & lcp) {   
    /**
     * Genotype the reference sequence
     * @param regionWithPadding: The region to genotype
     * @param motifs: The motifs to search for in the sequence
     * @param seq: The sequence to search for the motifs
     * @param len: The length of the sequence
     * @param fai: The FASTA index
     * @param lcp: The longest common prefix array of the motifs to avoid redundant calculations
     * @return: A vector of intervals that meet the threshold for a match
     */
    seq = std::string(fai_fetch(fai, regionWithPadding.c_str(), &len));  
    if (seq.empty()) {
        spdlog::error("Failed to fetch sequence for region {}", regionWithPadding);
        return std::vector<Interval>();
    }
    //std::unordered_map<char, uint16_t> nucleotides_occurences;
    std::vector<Interval> path_reference = {};
   
    path_reference = findBestPath(seq, motifs, this->match_score, this->mismatch_score, this->gap_score, lcp);
    return path_reference;
}


TandemTwister::RealignFeatures TandemTwister::deriveFeaturesFromConsensusAlignment(const std::string& consensus, const std::vector<Interval>& consensus_path,
                                                                                  const AlignResult& alignment, const std::vector<std::string>& motifs) {
    /**
     * Get the read features from the alignment of the read to the abPOA consensus
     * @param consensus: The consensus sequence from abPOA
     * @param consensus_path: The motif path of the consensus (findBestPath on the consensus)
     * @param alignment: The alignment of the cut read to the consensus (alignToClosestConsensus)
     * @param motifs: The motifs
     * @return: The intervals of the consensus that are covered by the read and the read features
     *          (length, CN, purity, score and the motif occurences)
     */
    // the idea: the motif path is only computed once on the consensus (less noise than on the single read),
    // then each motif interval of the consensus is kept for the read if the read covers at least half of it.
    // the motif path of the consensus and the alignment are computed by the caller, before both were computed
    // here again for every read (the alignment was the slowest part of the abPOA path)
    RealignFeatures out;
    out.cut_read_length = 0;
    out.CN_total = 0;
    out.path_purity = 0;
    out.path_total_score = 0;
    if (consensus.empty() || consensus_path.empty() || alignment.aligned_read.empty()) {
        return out;
    }
    if (alignment.aligned_ref.size() != alignment.aligned_read.size()) {
        return out;
    }

    // position in the consensus (0-based, without gaps) -> column in the alignment
    std::vector<size_t> consensus_pos_to_column(consensus.size() + 1, 0);
    size_t consensus_pos = 0;
    for (size_t column = 0; column < alignment.aligned_ref.size(); ++column) {
        if (alignment.aligned_ref[column] != '-') {
            if (consensus_pos < consensus_pos_to_column.size()) {
                consensus_pos_to_column[consensus_pos] = column;
            }
            ++consensus_pos;
        }
    }
    if (consensus_pos != consensus.size()) {
        return out;
    }

    // read length is the number of read bases, purity is the fraction of read bases that match the consensus
    uint32_t read_bases = 0;
    uint32_t matches = 0;
    for (size_t column = 0; column < alignment.aligned_read.size(); ++column) {
        if (alignment.aligned_read[column] != '-') {
            ++read_bases;
            if (alignment.aligned_ref[column] != '-' && alignment.aligned_ref[column] == alignment.aligned_read[column]) {
                ++matches;
            }
        }
    }
    out.cut_read_length = static_cast<double>(read_bases);
    out.path_purity = read_bases > 0 ? static_cast<double>(matches) / read_bases : 0;
    out.path_total_score = static_cast<double>(alignment.score);

    // keep the consensus intervals that are covered by at least half of their length in the read
    for (const Interval& interval : consensus_path) {
        // intervals are 1-based
        size_t start_0 = (interval.start >= 1) ? interval.start - 1 : 0;
        size_t end_0 = (interval.end >= 1) ? interval.end - 1 : 0;
        if (start_0 >= consensus_pos_to_column.size() || end_0 >= consensus_pos_to_column.size()) {
            continue;
        }
        size_t column_start = consensus_pos_to_column[start_0];
        size_t column_end = consensus_pos_to_column[end_0];
        if (column_end >= alignment.aligned_read.size()) {
            column_end = alignment.aligned_read.size() - 1;
        }
        uint32_t covered = 0;
        for (size_t column = column_start; column <= column_end && column < alignment.aligned_read.size(); ++column) {
            if (alignment.aligned_read[column] != '-') {
                ++covered;
            }
        }
        uint32_t span = (interval.end >= interval.start) ? (interval.end - interval.start + 1) : 0;
        if (span > 0 && covered >= (span + 1) / 2) {
            out.intervals.push_back(interval);
            out.CN_total += 1;
            if (interval.motif_id < motifs.size()) {
                out.motif_occurences[motifs[interval.motif_id]] += 1;
            }
        }
    }
    return out;
}


std::vector<std::pair<uint32_t, uint32_t>> TandemTwister::cut_read_in_TR_region(const  uint32_t reference_start, uint32_t* cigar_data, size_t cigar_length,const std::vector<std::pair<uint32_t, uint32_t>>& tandem_runs) {
    /**
     * Cut the read in the tandem repeat region
     * @param reference_start: The reference start position
     * @param cigar_data: The cigar data
     * @param cigar_length: The length of the cigar data
     * @param tandem_runs: The tandem runs to process the read only in the regions of high purity 
     * @return: A vector of pairs containing the cut positions
    */

    uint32_t current_ref_position = reference_start;
    uint32_t current_read_position = 0;
    uint32_t start_read = 0;
    uint32_t end_read = 0;
    int32_t remaining_length = 0;
    std::vector<bool> reached_start(tandem_runs.size(), false);
    std::vector<std::pair<uint32_t, uint32_t>> tandem_runs_cut_positions(tandem_runs.size());
    tandem_runs_cut_positions.resize(tandem_runs.size());
    uint16_t tandem_run_idx = 0;
    uint16_t cigartype = 0;
    uint32_t cigartype_length =0;
    for (int i : std::views::iota(static_cast<int>(0), static_cast<int>(cigar_length))) {
        cigartype = bam_cigar_op(cigar_data[i]);
        cigartype_length = bam_cigar_oplen(cigar_data[i]);

        // if the cigar type is a deletion then we add the current ref position to the breakpoints with its size 
        switch (cigartype) {
            case 0:
            case 7:
            case 8: // match or mismatch or sequence match
                current_ref_position += cigartype_length;
                current_read_position += cigartype_length;
                break;
            case 1:
            case 4:
            case 3: // insertion or soft clippingv or hard clipping
                current_read_position += cigartype_length;
                break;
            case 2:
                current_ref_position += cigartype_length;
                break;
            default:
                break;
        }
        remaining_length = 0;

        if (reached_start[tandem_run_idx] != true && current_ref_position >=  tandem_runs[tandem_run_idx].first-1) {
            if (cigartype != 2  && cigartype != 1) { 
                remaining_length = current_ref_position -  tandem_runs[tandem_run_idx].first;
            }
            else if (cigartype == 1){
                remaining_length = current_ref_position - tandem_runs[tandem_run_idx].first + cigartype_length ;
            }
            remaining_length = remaining_length < 0 ? 0 : remaining_length;
            start_read = current_read_position - remaining_length;
            reached_start[tandem_run_idx] = true;
            tandem_runs_cut_positions[tandem_run_idx].first = start_read;
        }
        remaining_length = 0;
        if (current_ref_position >=  tandem_runs[tandem_run_idx].second) {
            if (cigartype != 2) { 
                remaining_length = current_ref_position - tandem_runs[tandem_run_idx].second;
            }
            end_read = current_read_position - remaining_length;
            // reached_end = true;
            tandem_runs_cut_positions[tandem_run_idx].second = end_read;
            ++tandem_run_idx;
            // consider the case if the current ref postion is also over the next tandem run
            while(true){
                if (tandem_run_idx == tandem_runs.size()) {
                    break;
                }
                
                remaining_length = 0;
                if (reached_start[tandem_run_idx] != true &&  current_ref_position >=  tandem_runs[tandem_run_idx].first -1) {

                    if (cigartype != 2  && cigartype != 1 ) { //  && cigartype != 6 && cigartype != 5
                        remaining_length = current_ref_position -  tandem_runs[tandem_run_idx].first ;
                    }
                    else if (cigartype == 1){
                        remaining_length = current_ref_position   - tandem_runs[tandem_run_idx].first  + cigartype_length ;
                    }
                    remaining_length = remaining_length < 0 ? 0 : remaining_length;
   
                    start_read = current_read_position - remaining_length;

                    tandem_runs_cut_positions[tandem_run_idx].first = start_read;
                    reached_start[tandem_run_idx] = true;
                }
                remaining_length = 0;
                if (current_ref_position >=  tandem_runs[tandem_run_idx].second  ) {
                    if (cigartype != 2 && cigartype != 6 && cigartype != 5) {
                        remaining_length = current_ref_position - tandem_runs[tandem_run_idx].second;
                    }
                    
                    end_read = current_read_position - remaining_length;
                    tandem_runs_cut_positions[tandem_run_idx].second = end_read;
                    ++tandem_run_idx;
                }
                else {
                    break;
                }
            }
            if (tandem_run_idx == tandem_runs.size()) {
                break;
            }
        }

    }

    return tandem_runs_cut_positions;

}




namespace {
    std::optional<uint32_t> most_common_read(const std::vector<std::string_view>& sequences) {
        /**
         * Find the read that represents an allele: the most common sequence of the most common length.
         * If two lengths are equally common, the one closer to the median length is used
         * @param sequences: The sequences of the repeat in the reads of one cluster
         * @return: The index of the read, nothing if (almost) every read has another length (long expansions)
         */
        std::map<size_t, uint32_t> length_counts;
        std::map<std::string_view, uint32_t> sequence_counts;
        std::vector<size_t> lengths;
        for (const auto& sequence : sequences) {
            ++length_counts[sequence.size()];
            ++sequence_counts[sequence];
            lengths.push_back(sequence.size());
        }
        if (lengths.empty()) {
            return std::nullopt;
        }
        std::sort(lengths.begin(), lengths.end());
        const size_t n = lengths.size();
        const size_t two_medians = lengths[(n - 1) / 2] + lengths[n / 2]; // twice the median, so it stays a whole number
        auto distance = [&](size_t length) { return 2 * length > two_medians ? 2 * length - two_medians : two_medians - 2 * length; };

        size_t best_length = 0;
        uint32_t best_count = 0;
        for (const auto& [length, count] : length_counts) {
            if (count > best_count || (count == best_count && distance(length) < distance(best_length))) {
                best_length = length;
                best_count = count;
            }
        }
        if (best_count < 2 || best_count < 0.1 * n) {
            return std::nullopt;
        }

        std::optional<uint32_t> best_read;
        uint32_t best_sequence_count = 0;
        for (uint32_t i = 0; i < n; ++i) {
            if (sequences[i].size() == best_length && sequence_counts[sequences[i]] > best_sequence_count) {
                best_sequence_count = sequence_counts[sequences[i]];
                best_read = i;
            }
        }
        return best_read;
    }
}

std::tuple<uint32_t, uint32_t, uint32_t> TandemTwister::findMostOccurringCopyNumber(const std::vector<std::tuple<std::string, std::vector<Interval>, std::string>>& cluster) {
    /**
     * Find the most occurring copy number in the cluster
     * @param cluster: The cluster to search for the most occurring copy number
     * @return: A tuple containing the most occurring copy number, the frequency of the copy number, and the index of the most occurring copy number
     */

    if (cluster.empty()) {
        return std::make_tuple(0, 0, 0);
    }
    std::unordered_map<std::string, uint32_t> frequencyMap;



    std::string temp_feature = "";
    for (const auto& tuple : cluster) {
        temp_feature = std::get<2>(tuple);
        ++frequencyMap[temp_feature];
    }


    // Visualize the frequencyMap for debugging/inspection
    spdlog::debug("Copy number frequency map visualization:");
    for (const auto& entry : frequencyMap) {
        spdlog::debug("Copy number: {}, Frequency: {}", entry.first, entry.second);
    }


    // if the size of the cluster is 2 then check if the CN of both is the same then return the index of the first read, if not return the index of the maximum CN
    if (cluster.size() == 2) {
        if (std::get<1> (cluster[0]).size() == std::get<1>(cluster[1]).size()) {
            return std::make_tuple(std::get<1>(cluster[0]).size(), 2, 0);
        }
        else {
            return std::make_tuple(std::get<1>(cluster[0]).size() > std::get<1>(cluster[1]).size() ? std::get<1>(cluster[0]).size() : std::get<1>(cluster[1]).size(), 1, std::get<1>(cluster[0]).size() > std::get<1>(cluster[1]).size() ? 0 : 1);
        }
    }

    // if there are more than 2 copy numbers with the same frequency then return the index of the highest one
    auto maxElement = std::max_element(frequencyMap.begin(), frequencyMap.end(),
        [](const std::pair<std::string, uint32_t>& a, const std::pair<std::string, uint32_t>& b) {
            return a.second < b.second;
        });
    spdlog::debug("maxElement: copyNumber = {}, frequency = {}", maxElement->first, maxElement->second);

    // if (almost) every read has another composition (long expansions), the most occuring one is only chance.
    // then the read with the median length represents the allele
    if (maxElement->second == 1 || maxElement->second < 0.1 * cluster.size()) {
        auto repeat_length = [&](uint32_t read) {
            const auto& path = std::get<1>(cluster[read]);
            return path.empty() ? 0u : static_cast<uint32_t>(path.back().end - path.front().start);
        };
        std::vector<uint32_t> order(cluster.size());
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return repeat_length(a) < repeat_length(b); });
        const uint32_t median_read = order[order.size() / 2];
        const uint32_t median_cn = static_cast<uint32_t>(std::get<1>(cluster[median_read]).size());
        const auto same_cn = std::count_if(cluster.begin(), cluster.end(), [&](const auto& read) { return std::get<1>(read).size() == median_cn; });
        return std::make_tuple(median_cn, static_cast<uint32_t>(same_cn), median_read);
    }

    // get the second most occuring copy number
    auto secondMaxElement = frequencyMap.end();
    uint32_t secondMaxFreq = 0;
    for (const auto& entry : frequencyMap) {
        if (entry.first != maxElement->first && entry.second > secondMaxFreq) {
            secondMaxFreq = entry.second;
            secondMaxElement = frequencyMap.find(entry.first);
        }
    }

    if (secondMaxElement != frequencyMap.end()) {
        spdlog::debug("Second max element: copyNumber = {}, frequency = {}", secondMaxElement->first, secondMaxElement->second);
    } else {
        spdlog::debug("Second max element not found.");
    }
    auto sumCopyNumberFromFeatureString = [](const std::string& featureStr) -> uint32_t {
        uint32_t sum = 0;
        std::istringstream iss(featureStr);
        std::string token;
        while (iss >> token) {
            try {
                sum += static_cast<uint32_t>(std::stoul(token));
            } catch (const std::exception& e) {
                spdlog::warn("Failed to convert part of feature string '{}' to uint32_t: {}", token, e.what());
            }
        }
        return sum;
    };

    auto maxElement_cn = sumCopyNumberFromFeatureString(maxElement->first);
    
    std::string mostOccurringCopyNumber_str =  maxElement->first;
    uint32_t mostOccurringCopyNumber_int = maxElement_cn;
    uint32_t frequency = maxElement->second;
    uint32_t index = 0;

    // if the second most occuring copy number has the same frequency as the most occuring copy number then return the index of the highest copy number
    if (secondMaxElement != frequencyMap.end() && secondMaxElement->second == maxElement->second && frequencyMap.size() > 1) {
        auto secondMaxElement_cn = sumCopyNumberFromFeatureString(secondMaxElement->first);
        spdlog::debug("Second max element: copyNumber = {}, frequency = {}", secondMaxElement->first, secondMaxElement->second);
        auto maxCopyNumber = std::max(maxElement_cn, secondMaxElement_cn);
        if (maxCopyNumber != maxElement_cn){
            mostOccurringCopyNumber_str = secondMaxElement->first;
            frequency = secondMaxElement ->second;
            mostOccurringCopyNumber_int = secondMaxElement_cn;
        }
    }

    spdlog::debug("mostOccurringCopyNumber compostion is:  ({})", mostOccurringCopyNumber_str);

    for (size_t i = 0; i < cluster.size(); ++i) {
        if (std::get<2>(cluster[i]) == mostOccurringCopyNumber_str) {
            index = i;
            break;
        }
    }
    spdlog::debug("Index of the mostOccusring copy number is {}: " ,index );
    return std::make_tuple(mostOccurringCopyNumber_int, frequency, index);
}



std::tuple<uint32_t, uint32_t, uint32_t> TandemTwister::findMedianCopyNumber(const std::vector<std::pair<std::string, std::vector<Interval>>>& cluster) {
    /**
     * Find the median copy number in the cluster
     * @param cluster: The cluster to search for the median copy number
     * @return: A tuple containing the median copy number, the frequency of the median copy number, and the index of the median copy number
     */

    if (cluster.empty()) {
        return std::make_tuple(0, 0, 0);
    }

    std::vector<uint32_t> copyNumbers;
    for (const auto& tuple : cluster) {
        copyNumbers.push_back(tuple.second.size());
    }

    std::sort(copyNumbers.begin(), copyNumbers.end());

    uint32_t medianCopyNumber = copyNumbers[copyNumbers.size() / 2];
    uint32_t frequency = std::count(copyNumbers.begin(), copyNumbers.end(), medianCopyNumber);

    uint32_t index = 0;
    for (size_t i = 0; i < cluster.size(); ++i) {
        if (cluster[i].second.size() == medianCopyNumber) {
            index = i;
            break;
        }
    }

    return std::make_tuple(medianCopyNumber, frequency, index);
}



void TandemTwister::cluster_by_features(bool one_copy, 
                                        std::vector<std::tuple<std::string, std::vector<Interval>, uint8_t>>& reads_intervals, 
                                        std::vector<std::vector<std::tuple<std::string, std::vector<Interval>, std::string>>> & clusters, 
                                        std::vector<std::pair<std::string, std::vector<Interval>>>& noise_cluster, 
                                        arma::mat &region_features, 
                                        uint16_t motif_size,
                                        const arma::mat &extra_features) {
    /**
     * Cluster reads by features (e.g. cn , motif occurences , length, purity, score)
     * @param one_copy: The sample has only one copy of the region (chrX and chrY of a male)
     * @param reads_intervals: The reads intervals
     * @param clusters: The clusters
     * @param noise_cluster: The noise cluster
     * @param region_features: The region features
     * @param motif_size: The size of the motif
     * @param extra_features: The extra columns for the clustering (the phase of the local phasing), can be empty
     */

    cluster_reads(region_features, reads_intervals, clusters, noise_cluster, motif_size, extra_features);

    // chrX and chrY of a male have only one germline allele (except at their ends): the cluster with the most reads. the second cluster is emptied here and
    // becomes a copy of the first one later
    if (one_copy) {
        if (clusters.size() >= 2 && !clusters[0].empty() && clusters[0].size() == clusters[1].size()) {
            // the same number of reads: take the allele with more copies
            auto total_copies = [](const auto& cluster) {
                size_t copies = 0;
                for (const auto& read : cluster) {
                    copies += std::get<1>(read).size();
                }
                return copies;
            };
            if (total_copies(clusters[1]) > total_copies(clusters[0])) {
                std::swap(clusters[0], clusters[1]);
            }
        }
        clusters.resize(1);
        clusters.resize(2);
    }
}


void TandemTwister::get_hp_tag(uint8_t *&hp_tag, bam1_t *reads, uint32_t &hp_value)
{
    if (this->bamIsTagged)
    {
        hp_tag = bam_aux_get(reads, "HP");
        if (hp_tag)
        {
            hp_value = bam_aux2i(hp_tag);
        }
        else
        {
            // reads without HP tag are not phased (before they kept the hp value of the previous read)
            hp_value = 0;
        }
    }
    else
    {
        hp_value = 0;
    }
}

void TandemTwister::harmonizePhaseBlocks(std::vector<std::tuple<std::string, std::vector<Interval>, uint8_t>> &reads_intervals, const arma::mat &region_features,
                                         const std::unordered_map<std::string, int64_t> &read_phase_block, const std::string &region) {
    /**
     * Match the HP values of the reads from different phase blocks
     * @param reads_intervals: The reads (name, intervals, hp value), the hp value is changed here
     * @param region_features: The read features (the first column is the length of the cut read)
     * @param read_phase_block: The phase block (PS tag) of each tagged read
     * @param region: The region (only for the debug message)
     */
    // HP 1 and HP 2 are only defined inside one phase block, a read of the same allele can be HP 1 in one block and HP 2 in
    // the next block. the block with the most reads is the reference, the other blocks keep or swap their HP values,
    // whatever fits better to the median read length of HP 1 and HP 2 in the reference block

    // read lengths per phase block and hp value
    std::map<int64_t, std::array<std::vector<double>, 2>> block_lengths;
    for (size_t i = 0; i < reads_intervals.size(); ++i) {
        uint8_t hp = std::get<2>(reads_intervals[i]);
        auto it = read_phase_block.find(std::get<0>(reads_intervals[i]));
        if ((hp != 1 && hp != 2) || it == read_phase_block.end() || i >= region_features.n_rows) {
            continue;
        }
        block_lengths[it->second][hp - 1].push_back(region_features(i, 0));
    }
    if (block_lengths.size() < 2) {
        return;
    }

    auto median = [](std::vector<double> values) {
        std::sort(values.begin(), values.end());
        size_t mid = values.size() / 2;
        return values.size() % 2 == 1 ? values[mid] : (values[mid - 1] + values[mid]) / 2.0;
    };

    // the reference block is the block with the most reads that has both hp values
    int64_t reference_block = -1;
    size_t reference_size = 0;
    for (const auto &block : block_lengths) {
        size_t block_size = block.second[0].size() + block.second[1].size();
        if (!block.second[0].empty() && !block.second[1].empty() && block_size > reference_size) {
            reference_block = block.first;
            reference_size = block_size;
        }
    }
    if (reference_size == 0) {
        return;
    }
    const double reference_hp1 = median(block_lengths[reference_block][0]);
    const double reference_hp2 = median(block_lengths[reference_block][1]);
    // if both alleles of the reference block have (almost) the same length, there is nothing to match (1 bp is ONT noise)
    if (std::abs(reference_hp1 - reference_hp2) <= 1.0) {
        return;
    }

    // decide for each other block if its hp values have to be swapped
    std::unordered_set<int64_t> swap_blocks;
    for (const auto &block : block_lengths) {
        if (block.first == reference_block) {
            continue;
        }
        bool has_hp1 = !block.second[0].empty();
        bool has_hp2 = !block.second[1].empty();
        double cost_keep = 0;
        double cost_swap = 0;
        if (has_hp1) {
            double block_hp1 = median(block.second[0]);
            cost_keep += std::abs(block_hp1 - reference_hp1);
            cost_swap += std::abs(block_hp1 - reference_hp2);
        }
        if (has_hp2) {
            double block_hp2 = median(block.second[1]);
            cost_keep += std::abs(block_hp2 - reference_hp2);
            cost_swap += std::abs(block_hp2 - reference_hp1);
        }
        // only swap if it is clearly better (if both alleles have the same length the costs are the same and nothing changes)
        if (cost_swap < cost_keep) {
            swap_blocks.insert(block.first);
        }
    }
    if (swap_blocks.empty()) {
        return;
    }
    spdlog::debug("Region {}: reads from {} phase blocks, swapping the HP values of {} block(s)", region, block_lengths.size(), swap_blocks.size());

    for (auto &read : reads_intervals) {
        auto it = read_phase_block.find(std::get<0>(read));
        if (it == read_phase_block.end() || swap_blocks.find(it->second) == swap_blocks.end()) {
            continue;
        }
        if (std::get<2>(read) == 1) {
            std::get<2>(read) = 2;
        }
        else if (std::get<2>(read) == 2) {
            std::get<2>(read) = 1;
        }
    }
}


std::string get_read_features_str(const arma::rowvec& read_features) {
    /*
    * This function is used to get the read features as a string
    * @param read_features: The read features
    * @return: The read features as a string
    *   
    */
    std::string read_features_str = "";
    for (uint16_t i = 4; i < read_features.n_cols; ++i) {
        read_features_str += fmt::format("{} ", read_features(i));
    }
    return read_features_str;
}


// a seed that only depends on the region name (FNV-1a), so the random selection of the reads is the same in every run,
// on every computer and with any number of threads
static uint64_t region_seed(const std::string& region) {
    uint64_t hash = 14695981039346656037ULL;
    for (const char c : region) {
        hash ^= static_cast<unsigned char>(c);
        hash *= 1099511628211ULL;
    }
    return hash;
}

// at most max_seqs randomly selected sequences (a consensus doesn't get better with thousands of reads, only slower)
static std::vector<std::string> random_subset(std::vector<std::string> sequences, size_t max_seqs, const std::string& region) {
    if (sequences.size() <= max_seqs) {
        return sequences;
    }
    std::mt19937_64 rng(region_seed(region));
    for (size_t i = 0; i < max_seqs; ++i) {
        std::swap(sequences[i], sequences[i + rng() % (sequences.size() - i)]);
    }
    sequences.resize(max_seqs);
    return sequences;
}


regionResult TandemTwister::processLongReads(const std::vector<bam1_t*>& locus_reads, const size_t start_pos, const size_t end_pos, const std::string& region, 
                                    std::vector<std::string>& motifs, uint16_t motif_size, ::string &chr,
                                    std::vector<std::pair<uint32_t, uint32_t>> &tandem_runs,
                                    std::string &cut_reads_fasta, const std::vector<uint16_t>& lcp, faidx_t* fai,
                                    std::vector<tandemtwister::MoleculeRecord>* molecules) {
    /**
     * Process long reads
     * @param locus_reads: The reads that overlap the query region of the locus, in file order (SortedReadWindow)
     * @param start_pos: The start position
     * @param end_pos: The end position
     * @param region: The region
     * @param motifs: The motifs
     * @param chr: The chromosome
     * @param tandem_runs: The tandem runs
     * @param num_reads: The number of reads
     * @param cut_reads_fasta: The cut reads in FASTA format
     * @param lcp: The longest common prefix array
     * @param fai: The FASTA index (for the reference of the flanks, only used with -lp)
     * @param molecules: One record for each read at the region is added here (-mol), nullptr if it is not needed
     */

    // define the variables that will be outputted
    arma::mat region_features; 
    std::vector<std::vector<std::tuple<std::string, std::vector<Interval>, std::string>>> clusters;
    std::vector<std::pair<std::string, std::vector<Interval>>>  noise_cluster;
    std::vector<std::string> alt_seqs;
    std::vector<uint32_t> indices_consensus_read = {};
    std::vector<uint32_t> copy_numbers = {};
    std::vector<uint32_t> cn_occurences_in_cluster = {};
    uint32_t num_reads_covering_TR = 0;


    regionResult region_results{clusters, noise_cluster, alt_seqs, indices_consensus_read, copy_numbers, cn_occurences_in_cluster, num_reads_covering_TR};
    bam1_t* reads = bam_init1();
    uint8_t* seq_data;
    std::string read_name="";
    uint32_t* cigar_data;
    size_t read_reference_start;
    std::vector<Interval> path;
    // vector of tuples containing the read name, the path of the read, and the hp tag value
    std::vector<std::tuple<std::string,std::vector<Interval>,uint8_t >> reads_intervals = {};

    // map containing the read name and the read sequence
    std::unordered_map<std::string, std::string> reads_sequences = {};

    // map containing the read name and the cut read, used to build the consensus of each cluster with abPOA
    std::unordered_map<std::string, std::string> read_name_to_cut_seq;
    
    // map containing the read sequence and the path of the read (avoid processing identical reads)
    std::unordered_map<std::string, std::vector<Interval>> processed_reads;

    // map containing the motif and the number of occurences
    std::unordered_map<std::string, uint16_t> motif_occurences;

    // variables to store the read features
    float cut_read_length = 0.0f;
    float CN_total = 0.0f;
    float path_purity = 0.0f;
    float path_total_score = 0.0f;
    uint32_t start = 0;
    uint32_t end = 0;
    uint32_t length = 0;
    uint16_t region_features_idx = 0;
    uint8_t* hp_tag = 0;
    uint32_t hp_value = 0;

    // the features of each read, copied to region_features after the loop (inserting rows one by one is slow for deep regions)
    std::vector<arma::rowvec> read_feature_rows;

    // reserve the memory for the processed reads
    processed_reads.reserve(200);

    // phase block (PS tag) of each tagged read, the HP values are only comparable inside one phase block
    std::unordered_map<std::string, int64_t> read_phase_block;

    bool first_cluter = false;
    bool second_cluster = false;

    // abPOA is only used for the noisy reads (CLR and ONT), for CCS the consensus read is good enough
    const bool use_abpoa_path = (this->use_abpoa && (this->reads_type == "CLR" || this->reads_type == "ONT"));
    // the reads are collected first (read name, cut read, hp tag, cut positions), because the consensus needs all reads of the region
    std::vector<std::tuple<std::string, std::string, uint8_t, std::vector<std::pair<uint32_t, uint32_t>>>> abpoa_pending;

    // CpG methylation of each read (read name -> stats), summed up for each cluster after the clustering (-meth)
    std::unordered_map<std::string, MethylationStats> read_methylation;
    // the state is allocated once for the region and reused for all reads, the unique_ptr frees it on every return
    std::unique_ptr<hts_base_mod_state, decltype(&hts_base_mod_state_free)> meth_state(this->methylation ? hts_base_mod_state_alloc() : nullptr, &hts_base_mod_state_free);

    spdlog::info("Processing region {}", region);

    // local phasing (-lp): the reference of the flanks around the tandem repeat, the mismatches of each read are compared to it
    std::string phasing_window_ref = "";
    uint32_t phasing_window_start = 0;
    std::unordered_map<std::string, ReadSnvObservations> read_snv_observations;
    if (this->local_phasing && fai != nullptr) {
        phasing_window_start = (start_pos > this->local_phasing_window) ? static_cast<uint32_t>(start_pos - this->local_phasing_window) : 0;
        hts_pos_t window_len = 0;
        char* window_seq = faidx_fetch_seq64(fai, chr.c_str(), phasing_window_start, static_cast<hts_pos_t>(end_pos + this->local_phasing_window), &window_len);
        if (window_seq != nullptr && window_len > 0) {
            phasing_window_ref.assign(window_seq, window_len);
        }
        if (window_seq != nullptr) {
            free(window_seq);
        }
    }
    
    // the cheap check if a read can be used at all (flags, mapping quality and if it spans the region or is soft-clipped at the repeat)
    auto is_usable_read = [&](const bam1_t* read) {
        return !(read->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL))
               && static_cast<int>(read->core.qual) >= this->quality_score
               && tandemtwister::classify_read(read, start_pos, end_pos) != tandemtwister::ReadUse::no;
    };

    // the flanks next to the repeat, searched in the reads that are soft-clipped at the repeat (long expansions)
    // the bases [first, last) of a read
    auto read_bases = [](const bam1_t* read, int64_t first, int64_t last) {
        std::string sequence;
        first = std::max<int64_t>(first, 0);
        last = std::min<int64_t>(last, read->core.l_qseq);
        sequence.reserve(last > first ? last - first : 0);
        for (int64_t i = first; i < last; ++i) {
            sequence.push_back(seq_nt16_str[bam_seqi(bam_get_seq(read), i)]);
        }
        return sequence;
    };
    // the motifs of a read for its row in the table (-mol): run-length encoded, and with -rs the position of each one
    auto set_motifs = [&](tandemtwister::MoleculeRecord& molecule, const std::vector<Interval>& intervals) {
        for (size_t i = 0; i < intervals.size();) {
            size_t run_end = i + 1;
            while (run_end < intervals.size() && intervals[run_end].motif_id == intervals[i].motif_id) {
                ++run_end;
            }
            molecule.motif_path += (i > 0 ? "," : "") + std::to_string(intervals[i].motif_id) + "x" + std::to_string(run_end - i);
            i = run_end;
        }
        for (size_t i = 0; this->write_read_sequences && i < intervals.size(); ++i) {
            molecule.spans += (i > 0 ? "_(" : "(") + std::to_string(intervals[i].start) + "-" + std::to_string(intervals[i].end) + ")";
        }
    };
    // a read that ends inside the repeat: how much of the repeat it has, and with -rs also which bases and motifs
    auto set_part_in_repeat = [&](tandemtwister::MoleculeRecord& molecule, const bam1_t* read) {
        const auto [first, last] = tandemtwister::part_in_repeat(read, start_pos, end_pos);
        molecule.min_length = first < 0 ? -1 : last - first;
        if (!this->write_read_sequences || molecule.min_length <= 0) {
            return;
        }
        const tandemtwister::ReadUse use = tandemtwister::classify_read(read, start_pos, end_pos);
        const bool has_left = read->core.pos < static_cast<int64_t>(start_pos) && use != tandemtwister::ReadUse::clipped_left;
        const bool has_right = bam_endpos(read) > static_cast<int64_t>(end_pos) && use != tandemtwister::ReadUse::clipped_right;
        molecule.side = has_left == has_right ? "" : (has_left ? "left" : "right");
        molecule.sequence = read_bases(read, first, last);
        std::string sequence = molecule.sequence;
        set_motifs(molecule, findBestPath(sequence, motifs, this->match_score, this->mismatch_score, this->gap_score, lcp));
    };

    std::string left_flank = "";
    std::string right_flank = "";
    bool flanks_loaded = false;
    uint32_t n_clipped_spanning = 0;
    uint32_t n_not_spanning = 0;
    auto load_flanks = [&]() {
        flanks_loaded = true;
        auto fetch = [&](int64_t first, int64_t last) { // 0-based, inclusive
            std::string sequence = "";
            hts_pos_t sequence_length = 0;
            char* fetched = fai != nullptr ? faidx_fetch_seq64(fai, chr.c_str(), std::max<int64_t>(first, 0), last, &sequence_length) : nullptr;
            if (fetched != nullptr) {
                if (sequence_length > 0) {
                    sequence.assign(fetched, sequence_length);
                }
                free(fetched);
            }
            std::transform(sequence.begin(), sequence.end(), sequence.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
            return sequence;
        };
        const int64_t cut_start = tandem_runs.front().first;
        const int64_t cut_end = tandem_runs.back().second;
        left_flank = fetch(cut_start - tandemtwister::anchor_length, cut_start - 1);
        right_flank = fetch(cut_end, cut_end + tandemtwister::anchor_length - 1);
    };

    // the expensive part (cutting, motif path, features), it only runs for the reads that are really used
    auto analyse_read = [&](bam1_t* reads) {
        // a read that is soft-clipped at the repeat: the cut positions come from the flank in the clipped part. before, the clipped part was
        // ignored, so an expansion was either not seen or got the length of the reference
        tandemtwister::ReadUse read_use = tandemtwister::classify_read(reads, start_pos, end_pos);
        std::pair<uint32_t, uint32_t> clipped_cut = {0, 0};
        if (read_use != tandemtwister::ReadUse::spanning) {
            if (!flanks_loaded) {
                load_flanks();
            }
            if (tandemtwister::cut_clipped_read(reads, read_use == tandemtwister::ReadUse::clipped_right, left_flank, right_flank,
                                                tandem_runs.front().first, tandem_runs.back().second, clipped_cut)) {
                ++n_clipped_spanning;
            }
            else if (tandemtwister::is_aligned_over_region(reads, start_pos, end_pos)) {
                // the clipped part is something else (e.g. a breakpoint or an adapter), the alignment is used like for every other read
                read_use = tandemtwister::ReadUse::spanning;
            }
            else {
                ++n_not_spanning;
                if (molecules != nullptr) {
                    molecules->push_back(tandemtwister::make_molecule(reads, "ends_in_repeat"));
                    set_part_in_repeat(molecules->back(), reads);
                }
                return;
            }
        }

        ++num_reads_covering_TR;

        // get the read sequence
        seq_data = bam_get_seq(reads);

        // get the read name
        read_name = std::string(bam_get_qname(reads));

        // get the hp tag value
        get_hp_tag(hp_tag, reads, hp_value);

        // get the phase block of the read
        if (this->bamIsTagged && hp_value != 0) {
            uint8_t* ps_tag = bam_aux_get(reads, "PS");
            if (ps_tag) {
                read_phase_block[read_name] = bam_aux2i(ps_tag);
            }
        }

    
        if (hp_value == 1){
            first_cluter = true;
        }
        else if (hp_value == 2){
            second_cluster = true;
        }
        // get the cigar data
        cigar_data = bam_get_cigar(reads);  

        // get the read reference start
        read_reference_start = reads->core.pos;

        // cut the read in the tandem repeat region
        std::vector<std::pair<uint32_t, uint32_t>> tandemRepeatsCutPositions = {clipped_cut};
        if (read_use == tandemtwister::ReadUse::spanning) {
            tandemRepeatsCutPositions = cut_read_in_TR_region(read_reference_start, cigar_data, reads->core.n_cigar, tandem_runs);
        }
        
        // if the read is not in the tandem repeat region then continue (this could happen if the read is not covering the whole tandem repeat region)
        if (tandemRepeatsCutPositions.empty()) {
            if (molecules != nullptr) {
                molecules->push_back(tandemtwister::make_molecule(reads, "not_cut"));
            }
            return;
        }

        // the mismatches of the read in the flanks, for the local phasing (-lp)
        if (!phasing_window_ref.empty()) {
            collectFlankMismatches(reads, phasing_window_ref, phasing_window_start, static_cast<uint32_t>(start_pos), static_cast<uint32_t>(end_pos), read_snv_observations[read_name]);
        }

        // the bases of the read between two cut positions (1-based), only these bases are decoded and never more than the read has
        auto cut_sequence = [&](uint32_t cut_start, uint32_t cut_end) {
            const uint32_t first = cut_start > 0 ? cut_start - 1 : 0;
            return read_bases(reads, first, static_cast<int64_t>(first) + (cut_end - cut_start + 1));
        };

        region_features_idx = 0;
        start = tandemRepeatsCutPositions[0].first;
        end = tandemRepeatsCutPositions.back().second;
        length = end - start +1;
        std::string cut_read = cut_sequence(start, end);
        start = start > 0 ? start : 1;

        if (molecules != nullptr) {
            // the cut read starts with the base in front of the repeat, it is not a part of the length
            tandemtwister::MoleculeRecord molecule = tandemtwister::make_molecule(reads, read_use == tandemtwister::ReadUse::spanning ? "spanning" : "clipped_spanning");
            molecule.length = std::max<int64_t>(static_cast<int64_t>(cut_read.size()) - 1, 0);
            molecule.base_quality = tandemtwister::mean_base_quality(reads, start, start + molecule.length);
            if (this->write_read_sequences) {
                molecule.sequence = cut_read;
            }
            molecules->push_back(std::move(molecule));
        }

        // add the cut read to the cut reads in FASTA format (this is used for debugging) -kcr option in commanline
        if (this->keep_cut_sequence){
            cut_reads_fasta += region + ";" + read_name + "\n" + cut_read + "\n";
        }

        // store the read sequence
        reads_sequences[read_name] = cut_read;

        // the methylation window is the same part of the read as the cut read (plus the flank on each side)
        if (this->methylation) {
            const int64_t meth_window_start = static_cast<int64_t>(start) - 1 - static_cast<int64_t>(this->meth_flank);
            const int64_t meth_window_end = static_cast<int64_t>(start) - 1 + static_cast<int64_t>(length) - 1 + static_cast<int64_t>(this->meth_flank);
            read_methylation[read_name] = tandemtwister::read_cpg_methylation(reads, meth_state.get(), meth_window_start, meth_window_end);
        }

        // with abPOA the read features are computed after the loop (they need the consensus of all reads)
        if (use_abpoa_path) {
            abpoa_pending.emplace_back(read_name, cut_read, hp_value, tandemRepeatsCutPositions);
            return;
        }
        

        cut_read.clear();
        std::pair<std::string,std::vector<Interval>> path_dict;
        std::vector<Interval> path_total = {};
        
        for (const auto &pos : tandemRepeatsCutPositions) {
            start = pos.first;
            end = pos.second;
            length = end - start + 1;  
            std::string cut_read_run = cut_sequence(start, end);
            path.clear();

            // check if the read is already processed
            if (processed_reads.find(cut_read_run) != processed_reads.end()) {
                path = processed_reads[cut_read_run];
            }
            else {
                path = findBestPath(cut_read_run, motifs, this->match_score, this->mismatch_score, this->gap_score,lcp);
                processed_reads[cut_read_run] = path;
            }
            
            // caluclate the occurences of the motifs in the read
            for (const auto& interval : path) {
                ++motif_occurences[motifs[interval.motif_id]];
            }
            uint32_t  path_size = path.size();

            // adjust the path intervals to the total path
            if (region_features_idx> 0 && !path_total.empty()){
                auto temp = start - tandemRepeatsCutPositions[region_features_idx-1].second  + path_total.back().end ;
                for (auto &interval : path) {
                    interval.start += temp;
                    interval.end += temp;
                }
            }

            // if the path is empty then continue
            if (path_size == 0)
            {
                ++region_features_idx;
                continue; 
            }

            // calculate the read features
            cut_read_length += cut_read_run.length();

            // path puriity is how much of a read is covered by the path
            path_purity = std::accumulate(path.begin(), path.end(), 0, 
                [](uint32_t sum, const Interval& interval) {
                    return sum + interval.end - interval.start + 1;
                });
            
            // path total score is the sum of the scores of the path intervals
            path_total_score = std::accumulate(path.begin(), path.end(), 0, 
                [](uint32_t sum, const Interval& interval) {
                    return sum + interval.score;
                });

            // CN total is the sum of cn for each subregion
            CN_total += path_size;
            
            path_total.insert(path_total.end(), path.begin(), path.end());


            std::string().swap(cut_read_run);
            ++region_features_idx;
            length = 0;
        }

        if (path_total.empty()) {
            // remove the read from the reads_sequences
            reads_sequences.erase(read_name);
            return;
        }
        // store the read intervals
        reads_intervals.emplace_back(std::make_tuple(read_name, path_total,hp_value));

        // store the read features
        arma::rowvec read_features = {cut_read_length, CN_total, path_purity, path_total_score};

        // add the motif occurences to the read features
        for (const auto& motif : motifs) {
            read_features.insert_cols(read_features.n_cols, arma::rowvec({static_cast<double>(motif_occurences[motif])}));
        }

        // insert the read features to the reads features matrix
        read_feature_rows.push_back(read_features);


        cut_read_length = 0.0f;
        path_purity = 0.0f;
        path_total_score = 0.0f;
        CN_total = 0.0f;
        motif_occurences.clear();
        tandemRepeatsCutPositions.clear();
        path_total.clear();
    };

    // -maxR limits the number of reads (0 = all reads, the default of the somatic mode). if a region has more reads, a random
    // sample is taken (reservoir sampling: every read has the same chance). before only the first 201 reads were used, these are
    // the reads that start furthest to the left, so long reads (and the alleles that are on them) were preferred.
    // here the reads are only checked and kept, only the selected ones are analysed
    // the reads that are not used, only for the table of the reads (-mol)
    auto note_unused = [&](const bam1_t* read, const char* reason) {
        if (molecules != nullptr && tandemtwister::touches_region(read, start_pos, end_pos)) {
            molecules->push_back(tandemtwister::make_molecule(read, reason != nullptr ? reason : tandemtwister::molecule_status(read, start_pos, end_pos, this->quality_score)));
            if (std::string_view(molecules->back().status) == "partial") {
                set_part_in_repeat(molecules->back(), read);
            }
        }
    };
    // the reads belong to the SortedReadWindow of the block, they are only read here and the window frees them
    if (this->max_reads == 0) {
        for (bam1_t* locus_read : locus_reads) {
            if (is_usable_read(locus_read)) {
                analyse_read(locus_read);
            }
            else {
                note_unused(locus_read, nullptr);
            }
        }
    }
    else {
        typedef std::unique_ptr<bam1_t, decltype(&bam_destroy1)> BamRead;
        std::vector<std::pair<uint64_t, BamRead>> selected; // the number of the read in the region and the read
        std::mt19937_64 rng(region_seed(region));
        uint64_t n_usable = 0;
        for (bam1_t* locus_read : locus_reads) {
            if (!is_usable_read(locus_read)) {
                note_unused(locus_read, nullptr);
                continue;
            }
            const uint64_t read_number = n_usable++;
            if (selected.size() < this->max_reads) {
                selected.emplace_back(read_number, BamRead(bam_dup1(locus_read), &bam_destroy1));
                continue;
            }
            // the same random numbers as before, so the same reads are selected; the window owns its reads, so the
            // selected one is copied
            const uint64_t slot = rng() % n_usable;
            if (slot < selected.size()) {
                note_unused(selected[slot].second.get(), "not_sampled");
                selected[slot].second.reset(bam_dup1(locus_read));
                selected[slot].first = read_number;
            }
            else {
                note_unused(locus_read, "not_sampled");
            }
        }
        // back to the order of the bam file
        std::sort(selected.begin(), selected.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        if (n_usable > selected.size()) {
            spdlog::info("Region {}: {} of {} reads were randomly selected (-maxR)", region, selected.size(), n_usable);
        }
        for (auto& read : selected) {
            analyse_read(read.second.get());
            read.second.reset(); // free the read as early as possible
        }
    }

    if (n_clipped_spanning > 0) {
        spdlog::info("Region {}: the length of {} soft-clipped reads was found with the flank", region, n_clipped_spanning);
    }
    if (n_not_spanning > 0) {
        spdlog::warn("Region {}: {} reads end inside the repeat and were not used, there may be an allele that is longer than the reads", region, n_not_spanning);
    }

    // the number of reads for one abPOA consensus, all reads are still used for the clustering and are counted in DP
    const size_t max_consensus_reads = 200;
    if (use_abpoa_path && !abpoa_pending.empty()) {
        // step 1: build up to abpoa_max_cons consensus sequences from all cut reads of the region
        spdlog::debug("abPOA: assembling region {} from {} cut reads (max_cons={})", region, abpoa_pending.size(), this->abpoa_max_cons);
        std::vector<std::string> cut_seqs;
        cut_seqs.reserve(abpoa_pending.size());
        for (const auto& pending_read : abpoa_pending) {
            cut_seqs.push_back(std::get<1>(pending_read));
            read_name_to_cut_seq[std::get<0>(pending_read)] = std::get<1>(pending_read);
        }
        // in the tagged mode the clusters come from the HP tags, so the consensus of all reads (it is only used for the
        // read features of the clustering) is not needed. then all reads get their features like before (findBestPath on
        // each tandem run) and only the consensus of each cluster is built after the clustering--> this should be faster but only when HP tags are available
        const bool clusters_from_hp_tags = (this->bamIsTagged && (first_cluter || second_cluster));
        std::vector<std::string> consensus_seqs;
        if (!clusters_from_hp_tags) {
            consensus_seqs = tandemtwister::abpoa_consensus(random_subset(cut_seqs, max_consensus_reads, region), this->abpoa_max_cons);
        }
        else {
            spdlog::debug("abPOA: region {} is clustered by HP tags, skipping the consensus of all reads", region);
        }
        if (!consensus_seqs.empty()) {
            spdlog::debug("abPOA: got {} consensus sequence(s)", consensus_seqs.size());
        }
        else {
            spdlog::debug("abPOA: no consensus, all reads use the old path");
        }

        // step 2: align each read to the closest consensus and get the read features from this alignment
        const int32_t min_align_score = -10000;
        uint32_t n_realign = 0;
        uint32_t n_fallback = 0;
        AlignmentScores scores{static_cast<int>(this->match_score), static_cast<int>(this->mismatch_score),
                               static_cast<int>(this->gap_score), static_cast<int>(this->gap_score)};

        // the motif path of each consensus is the same for all reads, so it is computed only once here
        std::vector<std::vector<Interval>> consensus_paths;
        for (const auto& consensus_seq : consensus_seqs) {
            std::string consensus_copy = consensus_seq;
            std::vector<std::string> motifs_copy = motifs;
            consensus_paths.push_back(findBestPath(consensus_copy, motifs_copy, this->match_score, this->mismatch_score, this->gap_score, lcp));
        }

        // reads with the same cut sequence (often for STRs) get the same result, so I keep the result of each sequence
        struct RealignCache {
            int best_consensus_idx;
            int32_t best_align_score;
            RealignFeatures realign_features;
            std::vector<Interval> read_path;
        };
        std::unordered_map<std::string, RealignCache> realign_cache;

        for (size_t idx = 0; idx < abpoa_pending.size(); ++idx) {
            const std::string& read_name_abpoa = std::get<0>(abpoa_pending[idx]); // read name
            const std::string& cut_read_abpoa = std::get<1>(abpoa_pending[idx]); // cut read sequence
            uint8_t hp_value_abpoa = std::get<2>(abpoa_pending[idx]);
            const auto& tandemRepeatsCutPositions_abpoa = std::get<3>(abpoa_pending[idx]); 
            int best_consensus_idx = -1;
            int32_t best_align_score = min_align_score;
            RealignFeatures realign_features;
            std::vector<Interval> read_path;
            bool read_path_known = false;
            auto cached = realign_cache.find(cut_read_abpoa);
            if (cached != realign_cache.end()) {
                best_consensus_idx = cached->second.best_consensus_idx;
                best_align_score = cached->second.best_align_score;
                realign_features = cached->second.realign_features;
                read_path = cached->second.read_path;
                read_path_known = true;
            }
            else if (!consensus_seqs.empty()) {
                // the read is aligned to each consensus and the alignment of the closest one is kept
                AlignResult alignment = alignToClosestConsensus(consensus_seqs, cut_read_abpoa, scores, min_align_score, best_consensus_idx);
                best_align_score = alignment.score;
                if (best_consensus_idx >= 0 && !consensus_seqs[best_consensus_idx].empty()) {
                    realign_features = deriveFeaturesFromConsensusAlignment(consensus_seqs[best_consensus_idx], consensus_paths[best_consensus_idx], alignment, motifs);
                }
            }

            if (realign_features.intervals.empty()) {
                // fallback: no consensus or no interval of the consensus is covered by the read,
                // then the read gets its features like before (findBestPath on each tandem run of the read)
                spdlog::debug("abPOA: read {} fallback (align_score={} cons_idx={})", idx, best_align_score, best_consensus_idx);
                n_fallback++;
                std::vector<Interval> path_total_fallback;
                motif_occurences.clear();
                float cut_read_length_fallback = 0;
                float path_purity_fallback = 0;
                float path_total_score_fallback = 0;
                uint32_t CN_total_fallback = 0;
                // the cut read starts at the first tandem run, so the run positions are shifted by this offset
                uint32_t run_start_offset = (tandemRepeatsCutPositions_abpoa.empty() ? 0 : tandemRepeatsCutPositions_abpoa[0].first - 1);
                for (size_t run_idx = 0; run_idx < tandemRepeatsCutPositions_abpoa.size(); ++run_idx) {
                    const auto& pos = tandemRepeatsCutPositions_abpoa[run_idx];
                    uint32_t offset = pos.first - 1 - run_start_offset;
                    uint32_t run_length = pos.second - pos.first + 1;
                    if (offset + run_length > cut_read_abpoa.size()) {
                        continue;
                    }
                    std::string cut_run(cut_read_abpoa.substr(offset, run_length));
                    std::vector<std::string> motifs_copy = motifs;
                    std::vector<Interval> path_fallback = findBestPath(cut_run, motifs_copy, this->match_score, this->mismatch_score, this->gap_score, lcp);
                    for (const auto& interval : path_fallback) {
                        ++motif_occurences[motifs[interval.motif_id]];
                    }
                    cut_read_length_fallback += cut_run.length();
                    path_purity_fallback += std::accumulate(path_fallback.begin(), path_fallback.end(), 0u,
                        [](uint32_t sum, const Interval& interval) {
                            return sum + interval.end - interval.start + 1;
                        });
                    path_total_score_fallback += std::accumulate(path_fallback.begin(), path_fallback.end(), 0,
                        [](int sum, const Interval& interval) {
                            return sum + interval.score;
                        });
                    CN_total_fallback += path_fallback.size();
                    // shift the intervals of this run behind the intervals of the previous runs
                    uint32_t shift = 0;
                    if (!path_total_fallback.empty()) {
                        uint32_t previous_run_end = (run_idx > 0 ? tandemRepeatsCutPositions_abpoa[run_idx - 1].second : 0);
                        shift = pos.first - 1 - previous_run_end + path_total_fallback.back().end;
                    }
                    for (auto& interval : path_fallback) {
                        interval.start += shift;
                        interval.end += shift;
                    }
                    path_total_fallback.insert(path_total_fallback.end(), path_fallback.begin(), path_fallback.end());
                }
                if (path_total_fallback.empty()) {
                    reads_sequences.erase(read_name_abpoa);
                    continue;
                }
                reads_intervals.emplace_back(read_name_abpoa, path_total_fallback, hp_value_abpoa);
                arma::rowvec read_features = {static_cast<double>(cut_read_length_fallback), static_cast<double>(CN_total_fallback),
                                              static_cast<double>(path_purity_fallback), static_cast<double>(path_total_score_fallback)};
                for (const auto& motif : motifs) {
                    read_features.insert_cols(read_features.n_cols, arma::rowvec({static_cast<double>(motif_occurences[motif])}));
                }
                read_feature_rows.push_back(read_features);
            }
            else {
                n_realign++;
                spdlog::debug("abPOA: read {} realigned (cons_idx={} score={} CN={} purity={:.3f})", idx, best_consensus_idx, best_align_score, realign_features.CN_total, realign_features.path_purity);
                // the read keeps its own motif path (findBestPath on the read), the features for the clustering come from the alignment to the consensus
                if (!read_path_known) {
                    std::vector<std::string> motifs_copy = motifs;
                    std::string read_seq_copy = cut_read_abpoa;
                    read_path = findBestPath(read_seq_copy, motifs_copy, this->match_score, this->mismatch_score, this->gap_score, lcp);
                    realign_cache[cut_read_abpoa] = RealignCache{best_consensus_idx, best_align_score, realign_features, read_path};
                }
                if (!read_path.empty()) {
                    reads_intervals.emplace_back(read_name_abpoa, read_path, hp_value_abpoa);
                }
                else {
                    reads_intervals.emplace_back(read_name_abpoa, realign_features.intervals, hp_value_abpoa);
                }
                arma::rowvec read_features = {realign_features.cut_read_length, static_cast<double>(realign_features.CN_total),
                                              realign_features.path_purity, realign_features.path_total_score};
                for (const auto& motif : motifs) {
                    read_features.insert_cols(read_features.n_cols, arma::rowvec({static_cast<double>(realign_features.motif_occurences[motif])}));
                }
                read_feature_rows.push_back(read_features);
            }
        }
        spdlog::debug("abPOA: region {} realigned reads: {} fallback reads: {}", region, n_realign, n_fallback);
    }

    region_features.set_size(read_feature_rows.size(), 4 + motifs.size());
    for (size_t i = 0; i < read_feature_rows.size(); ++i) {
        region_features.row(i) = read_feature_rows[i];
    }

    spdlog::info("Number of reads in region {}: {}", region, reads_intervals.size());
    bam_destroy1(reads);

    // the motifs of each read, only for the table of the reads (-mol)
    std::unordered_map<std::string, tandemtwister::MoleculeRecord*> molecule_of_read;
    if (molecules != nullptr) {
        for (auto& molecule : *molecules) {
            if (molecule.length >= 0) {
                molecule_of_read[molecule.read_name] = &molecule;
            }
        }
        for (const auto& read : reads_intervals) {
            auto it = molecule_of_read.find(std::get<0>(read));
            if (it == molecule_of_read.end()) {
                continue;
            }
            const std::vector<Interval>& intervals = std::get<1>(read);
            it->second->units = static_cast<int64_t>(intervals.size());
            set_motifs(*it->second, intervals);
            if (const auto methylated = read_methylation.find(it->first); this->write_read_sequences && methylated != read_methylation.end()) {
                it->second->methylation = tandemtwister::format_methylation_fraction(methylated->second);
                it->second->cpgs = methylated->second.n_cpg;
            }
        }
    }
    const bool one_copy = hasOneCopy(chr, static_cast<int64_t>(start_pos), static_cast<int64_t>(end_pos), faidx_seq_len(fai, chr.c_str()));


    // this parameter is controlled by -minR  parameters which is the minimum number of reads in the region for the region to be processed
    if (region_features.n_rows < this->minReadsInRegion) {
        spdlog::warn("Not enough reads in region {}: {}", region, region_features.n_rows);
        clusters.resize(2);
        alt_seqs.resize(2, "");
        copy_numbers.resize(2, 0);
        cn_occurences_in_cluster.resize(2, 0);
        indices_consensus_read.resize(2, 0);        
        region_results = regionResult{clusters, noise_cluster, alt_seqs, indices_consensus_read, copy_numbers, cn_occurences_in_cluster, num_reads_covering_TR};
        return region_results;
    }


    // if the reads of the region come from more than one phase block, HP 1 in one block can be HP 2 in the other block,
    // so the HP values of the blocks are matched first
    if (this->bamIsTagged) {
        harmonizePhaseBlocks(reads_intervals, region_features, read_phase_block, region);
    }

    // the extra column for the clustering by features: the phase of the reads from the SNVs in the flanks (-lp).
    // it is only used when the clusters come from the features and not from HP tags
    arma::mat extra_features(reads_intervals.size(), 0);
    std::vector<double> read_phase;
    if (this->local_phasing && !read_snv_observations.empty()) {
        std::vector<ReadSnvObservations> observations;
        observations.reserve(reads_intervals.size());
        for (const auto& read : reads_intervals) {
            auto it = read_snv_observations.find(std::get<0>(read));
            observations.push_back(it != read_snv_observations.end() ? it->second : ReadSnvObservations{});
        }
        read_phase = localPhaseScores(observations, region);
        if (read_phase.size() == reads_intervals.size()) {
            for (size_t i = 0; molecules != nullptr && i < reads_intervals.size(); ++i) {
                auto it = molecule_of_read.find(std::get<0>(reads_intervals[i]));
                if (it != molecule_of_read.end()) {
                    it->second->phase = read_phase[i];
                }
            }
            arma::vec phase_column(read_phase);
            extra_features = arma::join_rows(extra_features, phase_column * this->local_phasing_weight);
        }
    }

    // homopolymer model (-hpm): the haplotype of each read. with -btg 1 the HP tag (after matching the phase blocks above),
    // otherwise the phase from the SNVs in the flanks if it is clear (|phase| > 0.5, the same threshold as localPhaseScores
    // uses for a confident read). the model needs phased reads, without them it calls too many heterozygous loci
    std::unordered_map<std::string, uint8_t> homopolymer_haplotypes;
    if (this->homopolymer_model && motif_size == 1) {
        const bool has_local_phase = (read_phase.size() == reads_intervals.size());
        for (size_t i = 0; i < reads_intervals.size(); ++i) {
            uint8_t haplotype = 0;
            if (this->bamIsTagged) {
                const uint8_t hp = std::get<2>(reads_intervals[i]);
                haplotype = (hp == 1 || hp == 2) ? hp : 0;
            }
            else if (has_local_phase && read_phase[i] > 0.5) {
                haplotype = 1;
            }
            else if (has_local_phase && read_phase[i] < -0.5) {
                haplotype = 2;
            }
            if (haplotype != 0) {
                homopolymer_haplotypes[std::get<0>(reads_intervals[i])] = haplotype;
            }
        }
    }

    // if the bam is tagged then cluster the reads based on the hp tag (reads that are not tagged go to the closest hp cluster)
    if (this->bamIsTagged){
        clusters.resize(2);
        if (first_cluter && second_cluster){

            // median read length of the tagged reads of hp 1 and hp 2, used to put the not tagged reads to the closest cluster
            std::array<std::vector<double>, 2> hp_lengths;
            for (size_t i = 0; i < reads_intervals.size(); ++i) {
                uint8_t hp = std::get<2>(reads_intervals[i]);
                if (hp == 1 || hp == 2) {
                    hp_lengths[hp - 1].push_back(region_features(i, 0));
                }
            }
            std::array<double, 2> hp_median = {0, 0};
            for (uint8_t h = 0; h < 2; ++h) {
                if (!hp_lengths[h].empty()) {
                    std::sort(hp_lengths[h].begin(), hp_lengths[h].end());
                    hp_median[h] = hp_lengths[h][hp_lengths[h].size() / 2];
                }
            }

            for (const auto& read : reads_intervals) {
                // Use the index of the read in reads_intervals as the row index
                size_t read_index = &read - &reads_intervals[0];
                auto read_features = region_features.row(read_index);
                std::string read_features_str = get_read_features_str(read_features);
                if (std::get<2>(read) == 1){
                    // skip the first 4 features (cut_read_length, CN_total, path_purity, path_total_score)
                    clusters[0].push_back(std::make_tuple(std::get<0>(read),std::get<1>(read),read_features_str));
                }
                else if (std::get<2>(read) == 2){
                    clusters[1].push_back(std::make_tuple(std::get<0>(read),std::get<1>(read),read_features_str));
                }
                else if (!hp_lengths[0].empty() && !hp_lengths[1].empty()) {
                    // not tagged read: before it went to the noise cluster, now it goes to the hp cluster with the closest median length
                    // (if it is in the middle it goes to the bigger cluster)
                    double distance_hp1 = std::abs(read_features(0) - hp_median[0]);
                    double distance_hp2 = std::abs(read_features(0) - hp_median[1]);
                    bool closer_to_hp1 = (distance_hp1 < distance_hp2) || (distance_hp1 == distance_hp2 && hp_lengths[0].size() >= hp_lengths[1].size());
                    clusters[closer_to_hp1 ? 0 : 1].push_back(std::make_tuple(std::get<0>(read),std::get<1>(read),read_features_str));
                }
                else {
                    noise_cluster.push_back(std::make_pair(std::get<0>(read),std::get<1>(read)));
                }
            }
            if (clusters[0].empty() && clusters[1].empty()) {
                spdlog::warn("No reads in region {}: {}", region, region_features.n_rows);
                clusters.clear();
                first_cluter = false;
                second_cluster = false;
            }
        }
        else if (first_cluter || second_cluster) {
            clusters[0].reserve(reads_intervals.size());
            for (const auto& read : reads_intervals) {
                size_t read_index = &read - &reads_intervals[0];
                auto read_features = region_features.row(read_index);
                std::string read_features_str = get_read_features_str(read_features);
                // only one hp value in the region, so all reads (also the not tagged reads) belong to one allele
                clusters[0].push_back(std::make_tuple(std::get<0>(read), std::get<1>(read), read_features_str));
            }
        }
        else {
            spdlog::debug("Clustering by features as no haplotypes tags were found in the region.");
            clusters.clear();
            cluster_by_features(one_copy, reads_intervals, clusters, noise_cluster, region_features, motif_size, extra_features);
        }
    }

    else{
        spdlog::debug("Clustering by features (input bam is not tagged).");
        cluster_by_features(one_copy, reads_intervals, clusters, noise_cluster, region_features, motif_size, extra_features);
    }

    // the code below always needs two clusters (the second one can be empty)
    if (clusters.size() < 2) {
        clusters.resize(2);
    }

    // motif path of each allele when the allele comes from the abPOA consensus (empty otherwise)
    std::vector<std::vector<Interval>> assembly_paths_per_allele;

    // copy number and allele of each cluster (the read based correction (-cor) was removed in v0.3.0,
    // with abPOA the consensus of each cluster replaced its result anyway)
    for (size_t i = 0; i < clusters.size(); ++i) {
        const auto& cluster = clusters[i];
        if (cluster.size() > 0) {
            uint32_t cn = 0;
            uint32_t occurences = 0;
            uint32_t index_cn = 0;
            std::string allele_seq = "";
            std::vector<Interval> assembly_path;
            // with abPOA each cluster is assembled from its own reads, so the allele sequence and the CN belong to this cluster.
            // (the consensus sequences from above are built from all reads: they are at most two and their order doesn't have to match the clusters)
            if (use_abpoa_path) {
                std::vector<std::string> cluster_cut_seqs;
                for (const auto& read : cluster) {
                    auto it = read_name_to_cut_seq.find(std::get<0>(read));
                    if (it != read_name_to_cut_seq.end()) {
                        cluster_cut_seqs.push_back(it->second);
                    }
                }
                if (!cluster_cut_seqs.empty()) {
                    std::vector<std::string> cluster_consensus = tandemtwister::abpoa_consensus(random_subset(std::move(cluster_cut_seqs), max_consensus_reads, region), 1);
                    if (!cluster_consensus.empty()) {
                        allele_seq = cluster_consensus[0];
                    }
                }
            }
            if (!allele_seq.empty()) {
                // the CN is the number of motifs in the consensus and not the most occuring CN of the reads
                std::string assembly_seq = allele_seq;
                std::vector<std::string> motifs_copy = motifs;
                assembly_path = findBestPath(assembly_seq, motifs_copy, this->match_score, this->mismatch_score, this->gap_score, lcp);
                cn = static_cast<uint32_t>(assembly_path.size());
                occurences = static_cast<uint32_t>(cluster.size());
                spdlog::debug("abPOA: region {} cluster {} {} reads -> consensus length {} -> CN {}", region, i, cluster.size(), allele_seq.size(), cn);
            }
            else {
                std::tie(cn, occurences, index_cn) = findMostOccurringCopyNumber(cluster);
                // the first read with the most occuring CN can have a sequencing error, so the most common length decides which read is the allele
                std::vector<std::string_view> cluster_seqs;
                cluster_seqs.reserve(cluster.size());
                for (const auto& read : cluster) {
                    cluster_seqs.push_back(reads_sequences[std::get<0>(read)]);
                }
                if (const auto common_read = most_common_read(cluster_seqs)) {
                    index_cn = *common_read;
                    cn = static_cast<uint32_t>(std::get<1>(cluster[index_cn]).size());
                    occurences = static_cast<uint32_t>(std::count_if(cluster.begin(), cluster.end(), [&](const auto& read) { return std::get<1>(read).size() == cn; }));
                }
                allele_seq = reads_sequences[std::get<0>(cluster[index_cn])];
            }
            assembly_paths_per_allele.push_back(std::move(assembly_path));
            copy_numbers.push_back(cn);
            alt_seqs.push_back(allele_seq);
            indices_consensus_read.push_back(index_cn);
            cn_occurences_in_cluster.push_back(occurences);
        }
        else {
            copy_numbers.push_back(0);
            alt_seqs.push_back("");
            cn_occurences_in_cluster.push_back(0);
            indices_consensus_read.push_back(0);
            assembly_paths_per_allele.push_back({});
        }
    }


    if (copy_numbers[0] == 0 && copy_numbers[1] == 0) {
        region_results = regionResult{clusters, noise_cluster, alt_seqs, indices_consensus_read, copy_numbers, cn_occurences_in_cluster, num_reads_covering_TR};
        region_results.read_haplotype = std::move(homopolymer_haplotypes);
        return region_results;
    }

    // true when the second allele is only a copy of the first one (homozygous or homopolymer correction)
    bool cluster1_is_copy_of_cluster0 = false;
    if (clusters.size() == 2) {
        const float homopolymerThreshold = 0.2f;
        const uint16_t cnDifferenceThreshold = 2;
        float homozygousThreshold = 0.7f;
        const uint16_t minReadsForCorrection = 7;

      
        bool isHomopolymerCorrection = (motif_size == 1  
                                        && std::abs(static_cast<int>(copy_numbers[0]) - static_cast<int>(copy_numbers[1])) < cnDifferenceThreshold 
                                        && clusters[1].size() < std::round(homopolymerThreshold * (region_features.n_rows - noise_cluster.size())));
 
        // a second cluster without any read is not an allele: the region is homozygous (or haploid). before this was only done with
        // at least 7 reads, with less reads the empty cluster was written as an allele with 0 copies (e.g. 0/1 with CN 20,0)
        bool isSecondClusterEmpty = clusters[1].empty() && !clusters[0].empty();

        bool isHomozygousCorrection = ((copy_numbers[1] == 0 
                                      && clusters[0].size() > std::round(homozygousThreshold * (region_features.n_rows - noise_cluster.size()))) 
                                      && region_features.n_rows >= minReadsForCorrection);
        

        if (isHomopolymerCorrection || isHomozygousCorrection || isSecondClusterEmpty){ 
            cluster1_is_copy_of_cluster0 = true;
            spdlog::debug("isHomopolymerCorrection: {} isHomozygousCorrection: {}", isHomopolymerCorrection, isHomozygousCorrection);
            copy_numbers[1] = copy_numbers[0];
            alt_seqs[1] = alt_seqs[0];
            clusters[1] = clusters[0];
            assembly_paths_per_allele[1] = assembly_paths_per_allele[0];
            indices_consensus_read[1] = indices_consensus_read[0];
            cn_occurences_in_cluster[1] = cn_occurences_in_cluster[0];
        }
    }


    spdlog::debug("Copy numbers: {} {}", copy_numbers[0], copy_numbers[1]);
    


    region_results = regionResult{clusters, noise_cluster, alt_seqs, indices_consensus_read, copy_numbers, cn_occurences_in_cluster, num_reads_covering_TR, assembly_paths_per_allele};

    region_results.second_allele_is_copy = cluster1_is_copy_of_cluster0;
    region_results.n_not_spanning = n_not_spanning;
    region_results.read_haplotype = std::move(homopolymer_haplotypes);

    // stutter model (-stm): the length of each cut read, the cut reads and the consensus of the clusters start at the same
    // base, so the lengths can be compared with the lengths of the alleles. sorted, because the map has no fixed order
    if (this->stutter_model && motif_size >= 2) {
        region_results.read_lengths.reserve(reads_sequences.size());
        for (const auto& read : reads_sequences) {
            region_results.read_lengths.push_back(static_cast<uint32_t>(read.second.size()));
        }
        std::sort(region_results.read_lengths.begin(), region_results.read_lengths.end());
    }

    // methylation of each cluster, the clusters are final here (also if cluster 1 is a copy of cluster 0)
    if (this->methylation) {
        region_results.methylation.clear();
        for (const auto& cluster : region_results.clusters) {
            region_results.methylation.push_back(tandemtwister::cluster_cpg_methylation(cluster, read_methylation));
        }
    }

    reads_intervals.clear();
    reads_sequences.clear();
    return region_results;
}



// the allele of each read for the table of the reads (-rs): the number of its cluster. the homopolymer model and the stutter model
// can still change the alleles after all loci are done, final_allele_changes has the changes to the numbers of the VCF
static void set_allele_of_reads(std::vector<tandemtwister::MoleculeRecord>& molecules, const regionResult& results) {
    if (results.clusters.size() != 2 || results.alt_seqs.size() != 2 || (results.clusters[0].empty() && results.clusters[1].empty())) {
        return;
    }
    std::unordered_map<std::string, std::string> allele_of_read;
    for (size_t i = 0; i < 2; ++i) {
        for (const auto& read : results.clusters[i]) {
            allele_of_read[std::get<0>(read)] = results.second_allele_is_copy ? "1,2" : (i == 0 ? "1" : "2");
        }
    }
    for (auto& molecule : molecules) {
        const auto it = molecule.length >= 0 ? allele_of_read.find(molecule.read_name) : allele_of_read.end();
        if (it != allele_of_read.end()) {
            molecule.allele = it->second;
        }
    }
}

// the regions where the reads get another allele number than the number of their cluster: writeRecordsToVcf puts the alleles that are
// the same as the reference first, and the stutter model can make both clusters one allele
static std::unordered_map<std::string, tandemtwister::AlleleChange> final_allele_changes(const std::vector<vcfRecordInfoReads>& records) {
    std::unordered_map<std::string, tandemtwister::AlleleChange> changes;
    for (const auto& record : records) {
        if (record.second_allele_is_copy) {
            changes[record.region] = tandemtwister::AlleleChange::one_allele;
        }
        else if (record.alleles_seq.size() == 2 && record.alleles_seq[0] != record.reference_seq && record.alleles_seq[1] == record.reference_seq) {
            changes[record.region] = tandemtwister::AlleleChange::swapped;
        }
    }
    return changes;
}

std::vector<vcfRecordInfoReads> TandemTwister::process_chunk_reads(const std::vector<size_t>& locus_indices, samFile* fp, bam_hdr_t* h, hts_idx_t* idx, faidx_t* fai,std::string & cut_reads_fasta, BGZF* molecule_file,
                                                                   std::vector<std::vector<tandemtwister::SomaticHaplotype>>* somatic_haplotypes) {
    /**
     * Process chunk reads
     * @param locus_indices: The loci of one block (indices in TR_regions), on one chromosome and sorted by their start
     * @param fp: The file pointer
     * @param h: The header
     * @param idx: The index
     * @param fai: The FASTA index
     * @param cut_reads_fasta: The cut reads in FASTA format
     * @param molecule_file: The table of the reads (-mol), nullptr if it is not written
     * @param somatic_haplotypes: The read lengths of each haplotype are added here (somatic mode), nullptr if they are not needed
     * @return: A vector of genotype records
     */

    std::vector<Interval> path_reference;
    std::string chr, start, end;
    std::string region;
    uint32_t  start_pos = 0; // this is the start position of the region to extract reads from
    uint32_t end_pos= 0; // this is the end position of the region to extract reads from
    uint32_t ref_seq_len = 0; // length of the reference sequence
    std::string  seq = "";
    // std::string region_genotype_result; // this is the genotype result for the region in Bed format
    std::vector<std::string> chunk_genotype_results; // this is a vector of genotype results for the regions for each process
    std::vector<vcfRecordInfoReads> chunk_genotype_records; // this is a vector of genotype results for the regions for each process
    std::string TR_type ="";
    uint16_t motif_size = 0;
    // same condition as in processLongReads, if true the alleles are abPOA consensus sequences
    const bool use_abpoa_path = (this->use_abpoa && (this->reads_type == "CLR" || this->reads_type == "ONT"));

    // the query regions of all loci of the block (the same as in the loop below, anchor_max_distance wider than the locus),
    // the reads of the block are then read in one sorted pass (SortedReadWindow) instead of one index query per locus
    std::vector<std::string> block_regions;
    block_regions.reserve(locus_indices.size());
    for (size_t j : locus_indices) {
        std::tie(chr, start, end) = parse_region(this->TR_regions, j);
        start_pos = (std::stoi(start) - this->padding > 0) ? std::stoi(start) - this->padding : 1;
        end_pos = std::stoi(end) + this->padding;
        if (start_pos == end_pos || end_pos < start_pos) {
            continue;
        }
        const int64_t block_query_start = std::max<int64_t>(static_cast<int64_t>(start_pos) - tandemtwister::anchor_max_distance - 1, 1);
        block_regions.push_back(chr + ":" + std::to_string(block_query_start) + "-" + std::to_string(end_pos + tandemtwister::anchor_max_distance + 1));
    }
    SortedReadWindow read_window(fp, h, idx, block_regions, this->quality_score, molecule_file != nullptr);

    for (size_t j : locus_indices){
        std::vector<std::string> motifs = std::get<1>(this->TR_regions[j]);
        std::sort(motifs.begin(), motifs.end());
        const std::vector<uint16_t> lcp = computeLCP(motifs);
        // get the max length of motifs as motif size
        motif_size = std::max_element(motifs.begin(), motifs.end(), 
            [](const std::string& a, const std::string& b) {
            return a.size() < b.size();
            })->size();
        
        if ( motif_size < 7)
        {
            TR_type = "STR";
        }
        else
        {
            TR_type = "VNTR";
        }

        std::tie(chr, start, end) = parse_region(this->TR_regions,j);
        start_pos = (std::stoi(start) - this->padding > 0) ? std::stoi(start) - this->padding : 1; 
        end_pos = std::stoi(end) + this->padding;
        if (start_pos == end_pos || end_pos < start_pos ) {
            if (this->verbose == 2){
                spdlog::warn("WARNING: The start and end positions are the same in region " + chr + ":" + start + "-" + end + " skipping the region...");
            }
            continue;
        }
        uint16_t CN_reference_all_runs=0;
        std::vector<std::pair<uint32_t, uint32_t>> tandem_runs_positions = {}; // this is a vector of pairs of start and end positions of the tandem runs
        uint16_t buffer = 0; // this is a buffer for the start position of the tandem runs, if the start position is 0 or 1 then the buffer will be 1, otherwise it will be 2, to make sure to include ins/del in the first position of the tandem run
        std::string updated_region = chr + ":" + std::to_string(start_pos) + "-" + std::to_string(end_pos);
        std::vector<Interval> path_reference  = genotype_reference(updated_region,  std::get<1>(this->TR_regions[j]), seq, ref_seq_len, fai, lcp);
        std::vector<std::vector<Interval>> tandem_runs = {};

        if (path_reference.size() == 0) {
            spdlog::warn("unexpected behavior: no motif was found in the reference sequence for region, consider changing the mml threshold " + chr + ":" + start + "-" + end);
            continue;
        }

        if (motif_size <= this->motif_threashold_size && this->refineTrRegions) { 
            spdlog::debug("Finding all tandem runs");
            tandem_runs = findAllTandemRuns(path_reference, motifs, seq);
            tandem_runs_positions.reserve(tandem_runs.size());
        }
        else {
            tandem_runs = {path_reference};
            if (!this->refineTrRegions){
                CN_reference_all_runs = path_reference.size();
            }
            tandem_runs_positions = {std::make_pair(start_pos, end_pos)};
        }
        if (this->refineTrRegions){
            tandem_runs_positions.clear();
            buffer = tandem_runs[0][0].start < 2 ? 1 : 2;
            for (auto& tandem_run : tandem_runs) {
                CN_reference_all_runs += tandem_run.size();
                tandem_runs_positions.emplace_back(std::make_pair(tandem_run[0].start + start_pos - buffer, tandem_run.back().end + start_pos -1 ));
            }
        }

        tandem_runs.clear();
        // a bit wider than the region: the alignment of a clipped read can end just before or start just behind the repeat
        const int64_t query_start = std::max<int64_t>(static_cast<int64_t>(start_pos) - tandemtwister::anchor_max_distance - 1, 1);
        // the reads of this locus from the sorted pass over the block: the same reads as sam_itr_querys(query_region) gives
        // (htslib reads chr:a-b as the 0-based half-open interval [a - 1, b))
        const std::vector<bam1_t*>& locus_reads = read_window.readsOverlapping(static_cast<hts_pos_t>(query_start) - 1,
                                                                               static_cast<hts_pos_t>(end_pos + tandemtwister::anchor_max_distance + 1));

        // initialize the result region
        std::string result_region = "";
        // get the region
        std::string region = std::get<0>(this->TR_regions[j]);
        // initialize the recordInfo
        vcfRecordInfoReads recordInfo("", {}, {}, {}, {}, {},{},{}, "", "", "", 0, 0, 0, {});
        // initialize the reference coordinates
        std::vector<std::string> ref_cord = {};
        // initialize the reference sequence
        std::string reference_seq = seq;
        // initialize the motif ids for the alleles
        std::vector<std::vector<uint16_t>> motif_ids_alleles = {};
        // initialize the motif coordinates for the alleles
        std::vector<std::vector<std::string>> motif_cords_alleles = {};
        // initialize the cluster sizes
        std::vector<std::uint32_t> cluster_sizes = {};
        // clear the sequence
        seq.clear();
        // process the long reads
        std::vector<tandemtwister::MoleculeRecord> molecules;
        regionResult region_results = processLongReads(locus_reads, start_pos, end_pos, region,  motifs,motif_size, chr,tandem_runs_positions,cut_reads_fasta,lcp, fai,
                                                       molecule_file != nullptr || somatic_haplotypes != nullptr ? &molecules : nullptr);
        if (somatic_haplotypes != nullptr) {
            // changes are counted in the smallest motif of at least 2 bp, e.g. GAA and not A for FXN
            const auto unit = std::min_element(motifs.begin(), motifs.end(), [](const std::string& x, const std::string& y) {
                return std::pair(x.size() < 2, x.size()) < std::pair(y.size() < 2, y.size());
            });
            const bool one_copy = hasOneCopy(chr, static_cast<int64_t>(start_pos), static_cast<int64_t>(end_pos), faidx_seq_len(fai, chr.c_str()));
            for (auto& haplotype : tandemtwister::somatic_haplotypes(region, *unit, molecules, one_copy, this->somatic_options.min_base_quality)) {
                (*somatic_haplotypes)[j].push_back(std::move(haplotype));
            }
        }
        if (molecule_file != nullptr) {
            // the homopolymer model sets the alleles from all regions together, not from the clusters
            if (this->write_read_sequences && !(this->homopolymer_model && motif_size == 1)) {
                set_allele_of_reads(molecules, region_results);
            }
            std::string rows = "";
            tandemtwister::append_molecule_rows(region, motifs, molecules, this->write_read_sequences, rows);
            if (bgzf_write(molecule_file, rows.data(), rows.size()) != static_cast<ssize_t>(rows.size())) {
                throw std::runtime_error("could not write the table of the reads");
            }
        }
        // get the motif ids for the reference
        std::vector<uint16_t> motif_ids_reference = get_motif_ids(path_reference);
        // get the reference coordinates
        for(const auto &interval : path_reference){
                ref_cord.push_back("(" + std::to_string(interval.start) + "-" + std::to_string(interval.end) + ")");
        }
        // if the clusters are empty then set the recordInfo to the empty record
        if (region_results.clusters[0].empty() && region_results.clusters[1].empty()) {
            recordInfo = vcfRecordInfoReads(region, motifs, {{},{}}, motif_ids_reference, {{},{}}, ref_cord, {0,0},{"",""}, reference_seq, TR_type, chr, static_cast<uint32_t>(start_pos), 0, 0, {0,0});
        }
        else {
            ref_seq_len = 0;
            // iterate over the clusters
            for (uint16_t i = 0; i < region_results.clusters.size(); ++i) {
                auto &cluster = region_results.clusters[i];
                if (cluster.empty()) {
                    // if the cluster is empty then set the cluster sizes to 0
                    cluster_sizes.push_back(0);
                    motif_ids_alleles.push_back({});
                    motif_cords_alleles.push_back({});
                    continue;
                }
                // add the cluster size to the cluster sizes
                cluster_sizes.push_back(cluster.size());
                std::vector<uint16_t> motif_ids_allele = {};
                std::vector<std::string> motif_ids_allele_cord = {};
                // with abPOA the allele is the consensus and not a read of the cluster, so the motif ids and coordinates
                // have to come from the motif path of the consensus (stored in processLongReads, or computed here if missing)
                const bool has_assembly_path = (i < region_results.assembly_paths.size() && !region_results.assembly_paths[i].empty());
                const bool has_assembly_seq = (use_abpoa_path && i < region_results.alt_seqs.size() && !region_results.alt_seqs[i].empty());
                if (has_assembly_path || has_assembly_seq) {
                    std::vector<Interval> assembly_path;
                    if (has_assembly_path) {
                        assembly_path = region_results.assembly_paths[i];
                    }
                    else {
                        std::string assembly_seq = region_results.alt_seqs[i];
                        std::vector<std::string> motifs_copy = motifs;
                        assembly_path = findBestPath(assembly_seq, motifs_copy, this->match_score, this->mismatch_score, this->gap_score, lcp);
                    }
                    for (const auto &interval : assembly_path) {
                        motif_ids_allele.push_back(interval.motif_id);
                        motif_ids_allele_cord.push_back("(" + std::to_string(interval.start) + "-" + std::to_string(interval.end) + ")");
                    }
                    region_results.copy_numbers[i] = static_cast<uint32_t>(assembly_path.size());
                }
                else {
                    // iterate over the intervals in the cluster to get the motif ids and coordinates
                    for (const auto &interval : std::get<1>(cluster[region_results.indices_consensus_read[i]])) {
                        motif_ids_allele.push_back(interval.motif_id);
                        motif_ids_allele_cord.push_back("(" + std::to_string(interval.start) + "-" + std::to_string(interval.end) + ")");
                    }
                }
                // update the motif ids and coordinates for the alleles
                motif_ids_alleles.push_back(motif_ids_allele);
                motif_cords_alleles.push_back(motif_ids_allele_cord);
            }
            if (motif_ids_alleles.size() == 1) {
                // if there is only one cluster then set the motif ids and coordinates  for the second cluster to the first cluster
                motif_ids_alleles.push_back(motif_ids_alleles[0]);
                motif_cords_alleles.push_back(motif_cords_alleles[0]);
            }
            // return the recordInfo
            recordInfo = vcfRecordInfoReads(region, motifs,motif_ids_alleles,  motif_ids_reference, motif_cords_alleles, ref_cord, region_results.copy_numbers, region_results.alt_seqs,  reference_seq, TR_type, chr, static_cast<uint32_t>(start_pos), CN_reference_all_runs, region_results.num_reads_covering_TR,cluster_sizes);
            recordInfo.alleles_methylation = region_results.methylation;
            recordInfo.second_allele_is_copy = region_results.second_allele_is_copy;
            recordInfo.n_not_spanning = region_results.n_not_spanning;
            // stutter model (-stm): only in the germline mode, where a locus has two alleles at most. a locus with only one copy
            // (chrX, chrY of a male) is already homozygous
            if (this->stutter_model && this->analysis_type == "germline" && region_results.clusters.size() <= 2
                && !hasOneCopy(chr, static_cast<int64_t>(start_pos), static_cast<int64_t>(end_pos), faidx_seq_len(fai, chr.c_str()))) {
                recordInfo.stutter_read_lengths = std::move(region_results.read_lengths);
            }
        }

        // homopolymer model (-hpm): one observation of each read (its length change between anchors in the flanks), the
        // genotype is set after all loci of the run are done, because the model is learned from all homopolymers together
        if (this->homopolymer_model && motif_size == 1 && motifs.size() == 1) {
            const int64_t run_start = std::stoll(start);
            const int64_t run_end = std::stoll(end);
            recordInfo.homopolymer_length = static_cast<uint32_t>(std::max<int64_t>(run_end - run_start, 0));
            recordInfo.homopolymer_base = static_cast<char>(std::toupper(static_cast<unsigned char>(motifs[0][0])));
            recordInfo.one_copy = hasOneCopy(chr, run_start, run_end, faidx_seq_len(fai, chr.c_str()));
            for (const bam1_t* locus_read : locus_reads) {
                if ((locus_read->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) != 0) {
                    continue;
                }
                if (static_cast<int>(locus_read->core.qual) < this->quality_score) {
                    continue;
                }
                HomopolymerRead observation;
                if (!homopolymerObservation(locus_read, run_start, run_end, "", 0, observation)) {
                    continue;
                }
                auto haplotype = region_results.read_haplotype.find(bam_get_qname(locus_read));
                if (haplotype != region_results.read_haplotype.end()) {
                    observation.haplotype = haplotype->second;
                }
                recordInfo.homopolymer_reads.push_back(observation);
            }
        }
        // the runs of at least 9 bp inside a locus with a longer motif get their length from the same model, with the cluster
        // of each read as its haplotype. only in the germline mode, where a locus has two alleles at most
        else if (this->homopolymer_model && this->analysis_type == "germline" && region_results.clusters.size() <= 2) {
            const bool one_copy = hasOneCopy(chr, static_cast<int64_t>(start_pos), static_cast<int64_t>(end_pos), faidx_seq_len(fai, chr.c_str()));
            // the reference around the locus, to find the runs in the reads by the bases next to them
            const int64_t run_context_start = std::max<int64_t>(static_cast<int64_t>(start_pos) - 51, 0);
            std::string run_context;
            hts_pos_t context_length = 0;
            char* bases = faidx_fetch_seq64(fai, chr.c_str(), run_context_start, static_cast<hts_pos_t>(end_pos) + 50, &context_length);
            if (bases != nullptr) {
                run_context.assign(bases);
                free(bases);
            }
            collectEmbeddedHomopolymers(recordInfo, region_results, locus_reads, static_cast<int64_t>(start_pos) - 1, run_context, run_context_start, one_copy);
        }

        // add the recordInfo to the chunk genotype records
        chunk_genotype_records.push_back(recordInfo);
        // clear the tandem runs positions
        tandem_runs_positions.clear();
        // clear the CN reference all runs
        CN_reference_all_runs = 0;

    }
    return chunk_genotype_records;
}



bool TandemTwister::find_mosaic_repeats(std::vector<std::vector<tandemtwister::SomaticHaplotype>>& parts) {
    /**
     * Test of the somatic mode, after all regions are done because the error model is learned from all of them (see SomaticModel.hpp)
     * @param parts: The haplotypes with their read lengths, one vector for each region (moved)
     * @return false if a file could not be read or written
     */
    std::vector<tandemtwister::SomaticHaplotype> haplotypes;
    for (auto& part : parts) {
        std::move(part.begin(), part.end(), std::back_inserter(haplotypes));
    }
    try {
        // a run needs thousands of haplotypes to learn the errors. smaller ones (targeted data) learn them from the other people
        constexpr size_t enough_haplotypes = 5000;
        std::vector<tandemtwister::SomaticHaplotype> others;
        std::vector<tandemtwister::SomaticTable> background;
        for (const auto& file : this->background_files) {
            auto table = tandemtwister::read_somatic_table(file);
            if (this->error_model_file.empty() && haplotypes.size() < enough_haplotypes) {
                others.insert(others.end(), table.begin(), table.end());
            }
            background.push_back(tandemtwister::by_region(std::move(table)));
        }
        const auto& examples = others.empty() ? haplotypes : others;
        auto model = this->error_model_file.empty() ? tandemtwister::learn_error_model(examples, this->somatic_options.min_reads, this->reads_type != "CCS", this->num_threads)
                                                          : tandemtwister::read_error_model(this->error_model_file);
        if (model.wrong_tags.p <= 0) {
            model.wrong_tags = tandemtwister::learn_wrong_tags(haplotypes, this->somatic_options.min_reads);
        }
        // printed directly, because warnings are hidden at the default verbosity
        const char* help = "Use -em with the error model of a larger run, or -bg with healthy samples (same technology and kit)";
        if (model.rates.empty()) {
            fmt::print(stderr, "Warning: too few regions to learn the sequencing errors, no region is tested for mosaicism. {}\n", help);
        }
        else if (this->error_model_file.empty() && others.empty() && haplotypes.size() < enough_haplotypes) {
            fmt::print(stderr, "Warning: the sequencing errors were learned from only {} haplotypes, mosaic repeats can be missed because they are learned as errors. {}\n", haplotypes.size(), help);
        }
        tandemtwister::SomaticTable normal;
        if (!this->normal_file.empty()) {
            normal = tandemtwister::by_region(tandemtwister::read_somatic_table(this->normal_file));
        }
        const auto calls = tandemtwister::test_haplotypes(haplotypes, model, background, this->normal_file.empty() ? nullptr : &normal, this->somatic_options, this->num_threads);
        const std::string table_name = this->output_file + ".somatic.tsv.gz";
        const std::string model_name = this->output_file + ".error_model.tsv";
        if (!tandemtwister::write_somatic_table(table_name, haplotypes, calls) || !tandemtwister::write_error_model(model, model_name)) {
            spdlog::error("Failed to write {} or {}", table_name, model_name);
            return false;
        }
        std::map<std::string, size_t> status;
        for (const auto& call : calls) {
            ++status[call.status];
        }
        for (const auto& [name, number] : status) {
            spdlog::info("somatic test: {} haplotypes {}", number, name);
        }
    }
    catch (const std::exception& e) {
        spdlog::error("Somatic test: {}", e.what());
        return false;
    }
    return true;
}

void TandemTwister::processRegionsForLongReadsInput() {
    /**
     * Process regions for long reads input using multithreading
    */ 
    // Thread-safe data structures to collect results
    std::mutex results_mutex;
    std::vector<vcfRecordInfoReads> all_genotype_records;
    std::string all_cut_reads_fasta = "";
    
    // Track peak memory usage across all threads
    std::mutex memory_mutex;
    double peak_rss = 0.0;
    double peak_vm = 0.0;

    // the loci are sorted by chromosome and start and cut into blocks of neighbouring loci on one chromosome. the reads of a
    // block are read in one sorted pass (SortedReadWindow in process_chunk_reads), so a read that covers several loci of the
    // block is decompressed only once. before, every thread got every n-th locus of the catalog sorted by length (good for
    // the balance, but then the loci of a thread were far apart and every locus had its own index query).
    // the threads take the next free block until all blocks are done, this keeps the balance also with a few long VNTRs.
    // the calls of a locus do not depend on the thread or the order, and the VCF is sorted at the end
    std::vector<std::tuple<std::string, int64_t, int64_t, size_t>> sorted_loci; // chr, start, end, index in TR_regions
    sorted_loci.reserve(this->TR_regions.size());
    for (size_t j = 0; j < this->TR_regions.size(); ++j) {
        std::string locus_chr, locus_start, locus_end;
        std::tie(locus_chr, locus_start, locus_end) = parse_region(this->TR_regions, j);
        sorted_loci.emplace_back(locus_chr, std::stoll(locus_start), std::stoll(locus_end), j);
    }
    std::sort(sorted_loci.begin(), sorted_loci.end());
    // blocks of at most 64 loci, smaller for small catalogs so that each thread gets about 8 blocks
    const size_t threads_wanted = std::max<size_t>(1, this->num_threads);
    const size_t block_size = std::clamp<size_t>(sorted_loci.size() / (threads_wanted * 8), 1, 64);
    std::vector<std::vector<size_t>> locus_blocks;
    for (size_t k = 0; k < sorted_loci.size(); ++k) {
        const bool new_chromosome = (k > 0 && std::get<0>(sorted_loci[k]) != std::get<0>(sorted_loci[k - 1]));
        if (locus_blocks.empty() || new_chromosome || locus_blocks.back().size() >= block_size) {
            locus_blocks.emplace_back();
        }
        locus_blocks.back().push_back(std::get<3>(sorted_loci[k]));
    }
    // the blocks are handed out spread over the genome (0, s, 2s, ..., 1, s + 1, ...), so the threads that run at the same time
    // work in different regions. in genome order the threads worked on neighbouring blocks together, and where many long
    // VNTRs are close to each other all threads built their large alignment matrices at the same time (more peak memory).
    // inside a block the loci stay in order for the sorted read pass
    const size_t block_stride = std::max<size_t>(1, threads_wanted);
    std::vector<size_t> block_order;
    block_order.reserve(locus_blocks.size());
    for (size_t offset = 0; offset < block_stride; ++offset) {
        for (size_t block = offset; block < locus_blocks.size(); block += block_stride) {
            block_order.push_back(block);
        }
    }
    std::atomic<size_t> next_block{0};

    uint32_t num_threads = std::min(this->num_threads, static_cast<uint32_t>(locus_blocks.size()));
    num_threads = std::max<uint32_t>(num_threads, 1);
    std::atomic<bool> thread_failed{false};
    // every thread writes its own part of the table of the reads (-mol), they are joined at the end. the regions are not sorted, but the rows of one region stay together
    const std::string molecules_name = this->output_file + ".molecules.tsv.gz";
    std::vector<std::string> molecule_parts;
    for (uint32_t i = 0; this->write_molecules && i < num_threads; ++i) {
        molecule_parts.push_back(molecules_name + ".temp_" + std::to_string(getpid()) + "_" + std::to_string(i));
    }
    std::vector<std::vector<tandemtwister::SomaticHaplotype>> somatic_parts(this->somatic ? this->TR_regions.size() : 0); // for the test of the somatic mode, after all regions are done. one for each region, so the result does not depend on the threads
    // Lambda function for thread worker
    auto thread_worker = [&](size_t thread_id) {
        samFile* fp = NULL;
        bam_hdr_t* h = NULL;
        hts_idx_t* idx = NULL;
        faidx_t* fai = NULL;
        
        try {
            open_bam_file(this->input_bam, fp, h, idx);
            open_reference_file(this->input_reference, fai);

            std::string cut_reads_fasta = "";
            std::unique_ptr<BGZF, decltype(&bgzf_close)> molecule_file(this->write_molecules ? bgzf_open(molecule_parts[thread_id].c_str(), "w") : nullptr, &bgzf_close);
            if (this->write_molecules) {
                const std::string header = thread_id == 0 ? tandemtwister::molecule_header(this->write_read_sequences) : "";
                if (!molecule_file || bgzf_write(molecule_file.get(), header.data(), header.size()) != static_cast<ssize_t>(header.size())) {
                    throw std::runtime_error("could not write " + molecule_parts[thread_id]);
                }
            }
            std::vector<vcfRecordInfoReads> chunk_genotype_records;
            // take the next free block until all blocks are done
            for (size_t taken = next_block.fetch_add(1); taken < block_order.size(); taken = next_block.fetch_add(1)) {
                std::vector<vcfRecordInfoReads> block_records = process_chunk_reads(locus_blocks[block_order[taken]], fp, h, idx, fai, cut_reads_fasta, molecule_file.get(),
                                                                                    this->somatic ? &somatic_parts : nullptr);
                chunk_genotype_records.insert(chunk_genotype_records.end(), block_records.begin(), block_records.end());
            }
            if (molecule_file && bgzf_close(molecule_file.release()) != 0) {
                throw std::runtime_error("could not write " + molecule_parts[thread_id]);
            }

            // Collect results thread-safely (file writing done in main thread)
            {
                std::lock_guard<std::mutex> lock(results_mutex);
                all_genotype_records.insert(all_genotype_records.end(), 
                                           chunk_genotype_records.begin(), 
                                           chunk_genotype_records.end());
                all_cut_reads_fasta += cut_reads_fasta;
            }
            
            // Measure and update peak memory usage (thread-safe)
            {
                double vm = 0.0;
                double rss = 0.0;
                process_mem_usage(vm, rss);
                
                // Update peak memory usage thread-safely
                {
                    std::lock_guard<std::mutex> lock(memory_mutex);
                    if (rss > peak_rss) peak_rss = rss;
                    if (vm > peak_vm) peak_vm = vm;
                }
            }
       
            // Close file handles
            hts_close(fp);
            bam_hdr_destroy(h);
            hts_idx_destroy(idx);
            fai_destroy(fai);
        }
        catch (const std::exception& e) {
            spdlog::error("Error in thread {}: {}", thread_id, e.what());
            thread_failed = true;
            // Clean up on error
            if (fp) hts_close(fp);
            if (h) bam_hdr_destroy(h);
            if (idx) hts_idx_destroy(idx);
            if (fai) fai_destroy(fai);
        }
    };
    
    // Launch threads
    std::vector<tandemtwister::BigStackThread> threads;
    for (size_t i = 0; i < num_threads; ++i) {
        threads.emplace_back([&thread_worker, i] { thread_worker(i); });
    }
    
    // Wait for all threads to complete
    for (auto& t : threads) {
        t.join();
    }
    // the regions of a failed thread are missing, so no VCF is written (before it was written without them and the exit code was 0)
    if (thread_failed) {
        for (const auto& part : molecule_parts) {
            std::remove(part.c_str());
        }
        spdlog::error("Not all regions could be processed, no VCF file was written");
        exit(1);
    }
    if (this->write_molecules && !tandemtwister::join_bgzf_files(molecule_parts, molecules_name)) {
        spdlog::error("Failed to write file {}", molecules_name);
        exit(1);
    }
    
    if (this->somatic && !find_mosaic_repeats(somatic_parts)) {
        exit(1);
    }

    // Log peak memory usage if verbose
    if (this->verbose >= 2 && peak_rss > 0) {
        spdlog::info("Peak memory usage during processing - VM: {:.2f} GB, RSS: {:.2f} GB", 
                     peak_vm / (1024 * 1024), peak_rss / (1024 * 1024));
    }

    // homopolymer model (-hpm): learned from all homopolymer loci of the run together, then their alleles are set
    if (this->homopolymer_model) {
        genotypeHomopolymers(all_genotype_records);
    }

    // stutter model (-stm): learned from all loci of the run together, then the heterozygous calls are tested again. it runs
    // after the homopolymer model, so the runs of one base inside the alleles already have their called length
    if (this->stutter_model) {
        genotypeStutter(all_genotype_records);
    }

    // the reads get the allele numbers of the VCF, now that no model changes the alleles any more
    if (this->write_read_sequences && !tandemtwister::change_alleles(molecules_name, final_allele_changes(all_genotype_records))) {
        spdlog::error("Failed to write file {}", molecules_name);
        exit(1);
    }

    // the name comes from the output file and the process id, so runs in the same folder can't overwrite each other
    std::string temp_vcf = this->output_file_vcf + ".temp_" + std::to_string(getpid()) + ".vcf";
    writeRecordsToVcf(all_genotype_records, temp_vcf);
    
    // Open the main vcf file
    htsFile* outfile_vcf = bcf_open(this->output_file_vcf.c_str(), "wz");
    if (outfile_vcf == NULL) {
        spdlog::error("Failed to open file {}", this->output_file_vcf);
        std::remove(temp_vcf.c_str());
        exit(1);
    }
    
    if (bcf_hdr_write(outfile_vcf, this->vcf_header) != 0) {
        fprintf(stderr, "Error writing VCF header.\n");
        bcf_close(outfile_vcf);
        return;
    }
    
    // Read records from temporary VCF file for sorting
    std::vector<std::tuple<std::string, int, int, bcf1_t*>> records_with_pos; // chr, pos, rid, record
    htsFile* temp_vcf_file = hts_open(temp_vcf.c_str(), "r");
    if (temp_vcf_file != NULL) {
        bcf_hdr_t *hdr = bcf_hdr_read(temp_vcf_file);
        if (hdr) {
            bcf1_t *rec = bcf_init();
            while (bcf_read(temp_vcf_file, hdr, rec) == 0) {
                bcf_unpack(rec, BCF_UN_ALL);
                
                // create a copy of the record
                bcf1_t *rec_copy = bcf_dup(rec);
                bcf_unpack(rec_copy, BCF_UN_ALL);
                
                // get the chromosome name
                std::string chrom = bcf_hdr_id2name(hdr, rec_copy->rid);
                // get the reference ID
                int rid = rec_copy->rid;
                
                // add the record to the records with position
                records_with_pos.emplace_back(chrom, rec_copy->pos, rid, rec_copy);
            }
            bcf_destroy(rec);
            bcf_hdr_destroy(hdr);
        }
        hts_close(temp_vcf_file);
    }
    
    // Remove temporary file
    std::remove(temp_vcf.c_str());
    // sort all records by chromosome and position
    std::sort(records_with_pos.begin(), records_with_pos.end(),
    [](const auto& a, const auto& b) {
        // compare by reference ID (rid) - this ensures correct chromosome order
        if (std::get<2>(a) != std::get<2>(b)) {
            return std::get<2>(a) < std::get<2>(b);
        }
        // compare by position
        return std::get<1>(a) < std::get<1>(b);
    });

    
    
    // write sorted records to final VCF
    for (auto& record_data : records_with_pos) {
        bcf1_t* rec = std::get<3>(record_data);
        if (bcf_write(outfile_vcf, this->vcf_header, rec) < 0) {
            spdlog::error("Error writing VCF record to file.");
        }
        bcf_destroy(rec);
    }
    // Write cut reads if requested
    if (this->keep_cut_sequence) {
        this->outfile_cutReads << all_cut_reads_fasta;
        this->outfile_cutReads.flush();
        this->outfile_cutReads.close();
    }
    
    this->outfile.flush();
    this->outfile.close();
    
    // Close the vcf file
    bcf_close(outfile_vcf);
    
    // Index the vcf file
    std::string vcf_file_index = this->output_file_vcf + ".tbi";
    if (bcf_index_build(this->output_file_vcf.c_str(), 0) != 0) {
        spdlog::error("Failed to index the vcf file {}", this->output_file_vcf);
    }
   
}   
                               