
#include "include/TandemTwister.hpp"

// alignment of the reads to the abPOA consensus (before v0.3.0 this file was ReadPolisher.cpp and also had the
// read based correction (-cor), which was removed in v0.3.0)


int32_t TandemTwister::needlemanWunschScore(const std::string& ref, const std::string& read, const AlignmentScores& scores) {
    /**
     * Get only the score of the alignment of a read to a consensus sequence (used for the abPOA path)
     * @param ref: The consensus sequence
     * @param read: The cut read
     * @param scores: The alignment scores (only match, mismatch and gap_open are used here)
     * @return: The alignment score (the same score as needlemanWunschAlign gives)
     */
    // to find the closest consensus of a read I only need the score, so I keep only two rows of the matrix
    // and skip the backtrace. the full alignment is then only done once with the closest consensus
    if (ref.empty() || read.empty()) {
        return 0;
    }
    const size_t m = ref.size();
    const size_t n = read.size();
    std::vector<int32_t> previous_row(n + 1, 0);
    std::vector<int32_t> current_row(n + 1, 0);
    for (size_t i = 1; i <= m; ++i) {
        current_row[0] = 0;
        for (size_t j = 1; j <= n; ++j) {
            int32_t match = previous_row[j - 1] + (ref[i - 1] == read[j - 1] ? scores.match : scores.mismatch);
            int32_t delete_ref = previous_row[j] + scores.gap_open;
            int32_t delete_read = current_row[j - 1] + scores.gap_open;
            current_row[j] = std::max(match, std::max(delete_ref, delete_read));
        }
        std::swap(previous_row, current_row);
    }
    return previous_row[n];
}


TandemTwister::AlignResult TandemTwister::needlemanWunschAlign(const std::string& ref, const std::string& read, const AlignmentScores& scores) {
    /**
     * Align a read to a consensus sequence (used for the abPOA path)
     * @param ref: The consensus sequence
     * @param read: The cut read
     * @param scores: The alignment scores (only match, mismatch and gap_open are used here)
     * @return: The two aligned sequences ('-' for a gap) and the alignment score
     */
    // here I need the aligned strings and the score, so I fill the whole matrix and keep a backtrace.
    // The first row and column stay 0, so gaps before the start of the alignment are free.
    // the matrix is one flat vector (row by row) and the backtrace only needs one byte per cell, this is a lot
    // faster than vector<vector<int>> for the long VNTRs
    AlignResult out;
    out.score = 0;
    if (ref.empty() || read.empty()) {
        return out;
    }
    const size_t m = ref.size();
    const size_t n = read.size();
    const size_t columns = n + 1;
    // Initialize the matrix
    std::vector<int32_t> dp((m + 1) * columns, 0);
    std::vector<uint8_t> backtrace((m + 1) * columns, 0);

    // Fill the matrix and backtrace matrix
    for (size_t i = 1; i <= m; ++i) {
        for (size_t j = 1; j <= n; ++j) {
            int32_t match = dp[(i - 1) * columns + (j - 1)] + (ref[i - 1] == read[j - 1] ? scores.match : scores.mismatch);
            int32_t delete_ref = dp[(i - 1) * columns + j] + scores.gap_open;
            int32_t delete_read = dp[i * columns + (j - 1)] + scores.gap_open;

            // Update backtrace matrix
            if (match >= delete_ref && match >= delete_read) {
                backtrace[i * columns + j] = 1;  // Diagonal
                dp[i * columns + j] = match;
            } else if (delete_ref >= delete_read) {
                backtrace[i * columns + j] = 2;  // Up
                dp[i * columns + j] = delete_ref;
            } else {
                backtrace[i * columns + j] = 3;  // Left
                dp[i * columns + j] = delete_read;
            }
        }
    }
    out.score = dp[m * columns + n];

    // back trace the matrix to get the aligned sequences
    size_t i = m;
    size_t j = n;
    std::string aligned_ref;
    std::string aligned_read;
    aligned_ref.reserve(m + n);
    aligned_read.reserve(m + n);
    while (i > 0 || j > 0) {
        if (i > 0 && j > 0 && backtrace[i * columns + j] == 1) {
            aligned_ref += ref[i - 1];
            aligned_read += read[j - 1];
            --i;
            --j;
        } else if (i > 0 && (j == 0 || backtrace[i * columns + j] == 2)) {
            aligned_ref += ref[i - 1];
            aligned_read += '-';
            --i;
        } else {
            aligned_ref += '-';
            aligned_read += read[j - 1];
            --j;
        }
    }
    std::reverse(aligned_ref.begin(), aligned_ref.end());
    std::reverse(aligned_read.begin(), aligned_read.end());
    out.aligned_ref = std::move(aligned_ref);
    out.aligned_read = std::move(aligned_read);
    return out;
}
