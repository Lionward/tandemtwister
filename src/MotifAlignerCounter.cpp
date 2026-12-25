#include "include/TandemTwister.hpp"
#include <iomanip>
using IntervalScorePair = std::pair<Interval, std::tuple<int32_t, int32_t,int32_t>>;


// one row of the Smith-Waterman matrix of a motif against a read. Next to the score, each cell also carries what the
// backtrace from this cell would find: the start column of the path and the highest score on the path
struct MotifDpRow {
    std::vector<int32_t> score;
    std::vector<int32_t> path_best;
    std::vector<uint32_t> path_start;
};


void motifSmithWatermanLastRow(const std::string& motif, const std::string& seq, uint16_t match_score, int16_t mismatch_penalty,
                               int16_t gap_penalty, MotifDpRow& previous, MotifDpRow& current) {
    /**
     * Fill the Smith-Waterman matrix of a motif (rows) against a sequence (columns) row by row and keep only two rows
     * @param motif: The motif (rows of the matrix)
     * @param seq: The sequence, e.g. the cut read (columns of the matrix)
     * @param match_score: The score for a match
     * @param mismatch_penalty: The penalty for a mismatch
     * @param gap_penalty: The penalty for a gap
     * @param previous: Buffer for one row, reused between the calls
     * @param current: Buffer for one row, reused between the calls. At the end "previous" holds the last row
     *                 (score, highest score on the path and start column of the path for every end column)
     */
    // before, the whole matrix was filled with a pointer (pair of uint32) in every cell and then, for every column of
    // the last row, back_track followed the pointers up to the first row to get the start and the best score of the path.
    // that walk was done for every position of every read and every motif (millions of calls for a large catalog) and
    // jumped all over the memory. here I carry the result of this walk forward instead: a cell takes the start and the
    // best score of the cell its pointer points to, so the last row already has everything and the pointers are not needed.
    // the pointer choice is the same as before (up first, then diagonal, then left, and diagonal if the score is clamped
    // to 0), so the paths and with them the intervals are the same as with back_track.
    // the path of back_track ends in the first row or the first column, these cells have the score 0 and are the end
    // of the walk, so a cell that points there starts its path at (column of that cell + 1)
    const uint32_t rows = motif.size() + 1;
    const uint32_t cols = seq.size() + 1;
    previous.score.assign(cols, 0);
    previous.path_best.assign(cols, 0);
    previous.path_start.assign(cols, 0);
    current.score.assign(cols, 0);
    current.path_best.assign(cols, 0);
    current.path_start.assign(cols, 0);
    for (uint32_t i = 1; i < rows; ++i) {
        const char motif_char = motif[i - 1];
        // the first column stays 0 in every row (the walk ends there)
        current.score[0] = 0;
        current.path_best[0] = 0;
        current.path_start[0] = 0;
        // the row above is the first row, so every pointer up or diagonal ends the walk
        const bool row_above_is_first = (i == 1);
        for (uint32_t j = 1; j < cols; ++j) {
            const bool is_match = (motif_char == seq[j - 1]);
            const int32_t match = previous.score[j - 1] + (is_match ? match_score : mismatch_penalty);
            const int32_t delete_ = previous.score[j] + gap_penalty;
            const int32_t insert = current.score[j - 1] + gap_penalty;
            const int32_t score = std::max({match, delete_, insert, 0});
            int32_t path_best = score;
            uint32_t path_start = 0;
            if (score == delete_) {
                // pointer up to (i - 1, j)
                if (row_above_is_first) {
                    path_start = j + 1;
                }
                else {
                    path_best = std::max(score, previous.path_best[j]);
                    path_start = previous.path_start[j];
                }
            }
            else if (score == match || score != insert) {
                // pointer diagonal to (i - 1, j - 1), also when the score is clamped to 0
                if (row_above_is_first || j == 1) {
                    path_start = j;
                }
                else {
                    path_best = std::max(score, previous.path_best[j - 1]);
                    path_start = previous.path_start[j - 1];
                }
            }
            else {
                // pointer left to (i, j - 1)
                if (j == 1) {
                    path_start = 1;
                }
                else {
                    path_best = std::max(score, current.path_best[j - 1]);
                    path_start = current.path_start[j - 1];
                }
            }
            current.score[j] = score;
            current.path_best[j] = path_best;
            current.path_start[j] = path_start;
        }
        std::swap(previous, current);
    }
}




std::vector<Interval> findBestIntervalSet(std::vector<std::vector<Interval>>& allIntervals) {

    /**
    * @brief  find the best set of non-overlapping intervals.
    *
    * @param allIntervals  A vector of vectors of intervals.
    */

    std::unordered_map<uint64_t, std::vector<Interval>> intervalsByEnd;
    for (const auto& motifIntervals : allIntervals) {
        for (const auto& interval : motifIntervals) {
            intervalsByEnd[interval.end].push_back(interval);
        }
    }
 

    // Find the maximum end position
    uint64_t maxEnd = 0;
    for (const auto& entry : intervalsByEnd) {
        maxEnd = std::max(maxEnd, entry.first);
    }


    // DP table to store maximum scores
    std::vector<uint64_t> maxScores(maxEnd + 1, 0);

    // Vector to store selected intervals for each position
    std::vector<std::vector<Interval>> selectedIntervals(maxEnd + 1);

    // Iterate through each position
    for (uint64_t i = 1; i <= maxEnd; ++i) {
        // Initialize with the previous maximum score and intervals
        maxScores[i] = maxScores[i - 1];
        selectedIntervals[i] = selectedIntervals[i - 1];

        // Check if there are intervals ending at the current position
        if (intervalsByEnd.find(i) != intervalsByEnd.end()) {
            // Iterate through all intervals ending at position i
            for (const auto& interval : intervalsByEnd[i]) {
                // Calculate the potential new score
                uint64_t newScore = maxScores[interval.start - 1] + interval.score;

                // Update the DP table and selected intervals if the new score is higher
                if (newScore > maxScores[i]) {
                    maxScores[i] = newScore;
                    selectedIntervals[i] = selectedIntervals[interval.start - 1];
                    selectedIntervals[i].push_back(interval);
                }
            }
        }
    }


    // Return the selected intervals for the last position
    return selectedIntervals[maxEnd];
}




std::vector<Interval>  findMotifIntervals(std::string &seq, std::string& motif, double allowError, uint16_t matchScore, int16_t mismatchPenalty, int16_t gapPenalty, uint16_t motif_id, MotifDpRow& previous_row, MotifDpRow& current_row) {
    /**
    * @brief  Find the intervals for a motif in a sequence.

    * This function finds the intervals for a motif in a sequence. It uses the Smith-Waterman algorithm
    * to get the last row of the scoring matrix, where every cell also has the start and the best score
    * of its path, and keeps the columns that meet the threshold for a match.

    *
    * @param seq  The sequence to search for the motif.
    * @param motif The motif to search for in the sequence.
    * @param allowError The error rate allowed for the motif.
    * @param matchScore The score for a match.
    * @param mismatchPenalty The penalty for a mismatch.
    * @param gapPenalty The penalty for a gap.
    * @param motif_id The ID of the motif.
    * @param previous_row Buffer for one row of the matrix, reused for all motifs of the sequence.
    * @param current_row Buffer for one row of the matrix, reused for all motifs of the sequence.
    * @return A vector of intervals that meet the threshold for a match.
    */

   
    float motifSize = motif.size(); 
    float seq_size = seq.size();
    if (seq_size == 0 || seq_size < motifSize * allowError) {
        return {};
    }
 
    std::transform(seq.begin(), seq.end(), seq.begin(), ::toupper);
    std::transform(motif.begin(), motif.end(), motif.begin(), ::toupper);

    motifSmithWatermanLastRow(motif, seq, matchScore, mismatchPenalty, gapPenalty, previous_row, current_row);
    // after the last swap the last row of the matrix is in previous_row
    const MotifDpRow& last_row = previous_row;

    std::vector<Interval> intervals;
    intervals.reserve(seq.size());
    const uint32_t cols = seq.size()+1;
    
    allowError = motifSize <= 2 ? 1 : allowError;
    
    //Interval tempInterval;
    if (motifSize == 3 && motif.find('N') != std::string::npos) {
        allowError = 0.5;
    }
    auto threshold = std::ceil(allowError * motif.size() * matchScore);
    for (uint32_t i = 0; i < cols; i++) {
        intervals.push_back({i, i, motif_id, 0});
        // the column 0 is never a match (back_track did not walk from there)
        if (i == 0) {
            continue;
        }
        // back_track called it a match if a cell on the path (without the last one in the first row or column, which is 0)
        // reached the threshold, that is the same as the highest score on the path reaching it
        const int32_t best_score = last_row.path_best[i];
        if (!(best_score >= threshold)) {
            continue;
        }
        Interval& interval = intervals.back();
        interval.start = last_row.path_start[i];
        interval.end = i;
        interval.motif_id = motif_id;
        interval.score = best_score;
    }

    return intervals;
}


std::vector<Interval> TandemTwister::findBestPath(std::string &seq, std::vector<std::string> &motifs, uint16_t matchScore, int16_t mismatchPenalty, int16_t gapPenalty, [[maybe_unused]] const std::vector<uint16_t> &lcp ) {
    
    /**
    * @brief  Find the best path for a sequence.

    * This function finds the best path for a sequence by searching for multiple motifs in the sequence.
    * It uses the findMotifIntervals function to find the intervals for each motif and then flattens and
    * sorts the intervals and scores. It then finds the columns that meet the threshold for a match.

    *
    * @param seq  The sequence to search for the motifs.
    * @param motifs The motifs to search for in the sequence.
    * @param matchScore The score for a match.
    * @param mismatchPenalty The penalty for a mismatch.
    * @param gapPenalty The penalty for a gap.
    * @param lcp The longest common prefix of each motif with the motif before it. it is not used anymore: before, the rows of
    *            the common prefix were taken over from the matrix of the motif before, now only two rows are kept
    *            (motifSmithWatermanLastRow), so every motif is computed from the first row. the results are the same
    * @return A vector of intervals that meet the threshold for a match.
    */


    
    std::vector<std::vector<Interval>> allIntervals;
    allIntervals.reserve(motifs.size());
    std::vector<Interval> intervals;
    std::vector<int32_t> thresholds;
    double allowError =0.0;
    uint16_t motif_size = 0; 



    // two rows of the Smith-Waterman matrix, reused for all motifs (the whole matrix is not needed anymore)
    MotifDpRow previous_row;
    MotifDpRow current_row;
    std::sort(motifs.begin(), motifs.end());


    for (uint16_t i = 0; i < motifs.size(); i++) {
        motif_size = motifs[i].size();
        // check if motif is 3 and N is part of the motif 
        if (this->min_match_ratio_s  == 0) {
            allowError = motif_size < 11 ? this->motif_match_ratio[motif_size] : this->min_match_ratio_l;
        }
        else {
            allowError = motif_size < 11 ? this->min_match_ratio_s : this->min_match_ratio_l;
        }
        if (motifs[i].find('N') != std::string::npos) {
            // reduce the allowEroor by the number of Ns in the motif
            uint16_t Ns = std::count(motifs[i].begin(), motifs[i].end(), 'N');
            double NsRatio = Ns / motif_size;
            allowError = allowError - NsRatio - 0.1;
       
        }
        int32_t threshold = std::ceil(allowError * motifs[i].size() * matchScore);
        thresholds.push_back(threshold);

        std::vector<Interval> intervals = findMotifIntervals(seq, motifs[i], allowError, matchScore, mismatchPenalty, gapPenalty, i, previous_row, current_row);

        allIntervals.push_back(intervals); 
    }

    return findBestIntervalSet(allIntervals);
}