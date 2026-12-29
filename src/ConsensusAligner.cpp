#include "include/TandemTwister.hpp"

#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#define TT_HAS_X86_SIMD 1
#endif

// alignment of the reads to the abPOA consensus (before v0.3.0 this file was ReadPolisher.cpp and also had the
// read based correction (-cor), which was removed in v0.3.0)
//
// since v0.7.0 one row of the alignment matrix is filled with AVX2 if the CPU has it: 16 cells at once with 16 bit values
// if the scores can't get too large for them (most STRs), else 8 cells at once with 32 bit values. the gap score
// is linear, so the only part of a row that depends on the cell to its left is a running maximum, and this running
// maximum can be done in a few steps in a vector. the scores and the backtrace are exactly the same as the plain
// loop gives (the same ties are broken the same way), so the genotypes don't change. the CPU is checked once at the
// start, so the same binary still runs on CPUs without AVX2 (and on ARM), there the plain loop is used


namespace {

// a value far below any score, but far enough from INT32_MIN that adding gap scores can't overflow
constexpr int32_t kMinusInfinity = INT32_MIN / 4;
// the largest value of a cell with which the rows of 16 bit can be used, checked on every CPU
constexpr int32_t kShortLimit = 15000;


void alignRowScalar(const std::string& read, char ref_base, const int32_t* previous_row, int32_t* current_row,
                    const AlignmentScores& scores, uint8_t* backtrace_row) {
    /**
     * Fill one row of the alignment matrix with the plain loop (one cell after the other)
     * @param read: The cut read (the columns of the matrix)
     * @param ref_base: The base of the consensus of this row
     * @param previous_row: The row above (n + 1 values)
     * @param current_row: The row to fill (n + 1 values, the first one is set here to 0)
     * @param scores: The alignment scores (match, mismatch and gap_open are used)
     * @param backtrace_row: The backtrace of this row (n + 1 values) or nullptr if only the score is needed
     */
    const size_t n = read.size();
    current_row[0] = 0;
    for (size_t j = 1; j <= n; ++j) {
        int32_t match = previous_row[j - 1] + (ref_base == read[j - 1] ? scores.match : scores.mismatch);
        int32_t delete_ref = previous_row[j] + scores.gap_open;
        int32_t delete_read = current_row[j - 1] + scores.gap_open;
        if (match >= delete_ref && match >= delete_read) {
            current_row[j] = match;
            if (backtrace_row) {
                backtrace_row[j] = 1;  // Diagonal
            }
        } else if (delete_ref >= delete_read) {
            current_row[j] = delete_ref;
            if (backtrace_row) {
                backtrace_row[j] = 2;  // Up
            }
        } else {
            current_row[j] = delete_read;
            if (backtrace_row) {
                backtrace_row[j] = 3;  // Left
            }
        }
    }
}


#ifdef TT_HAS_X86_SIMD
__attribute__((target("avx2")))
inline __m256i shiftLanesUp(__m256i values, __m256i index, int lanes) {
    /**
     * Move the 8 values of a vector up by some lanes (lane k gets the value of lane k - lanes), the free lanes get minus infinity
     * @param values: The vector
     * @param index: The permutation that moves each lane up (lane k takes lane max(k - lanes, 0))
     * @param lanes: By how many lanes the values move (1, 2 or 4)
     * @return: The moved vector
     */
    __m256i moved = _mm256_permutevar8x32_epi32(values, index);
    __m256i lane_number = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    __m256i is_free = _mm256_cmpgt_epi32(_mm256_set1_epi32(lanes), lane_number);
    return _mm256_blendv_epi8(moved, _mm256_set1_epi32(kMinusInfinity), is_free);
}


__attribute__((target("avx2")))
void alignRowAvx2(const std::string& read, char ref_base, const int32_t* previous_row, int32_t* current_row,
                  const AlignmentScores& scores, uint8_t* backtrace_row) {
    /**
     * Fill one row of the alignment matrix with AVX2, 8 cells at once. Gives exactly the same values and backtrace as alignRowScalar
     * @param read: The cut read (the columns of the matrix)
     * @param ref_base: The base of the consensus of this row
     * @param previous_row: The row above (n + 1 values)
     * @param current_row: The row to fill (n + 1 values, the first one is set here to 0)
     * @param scores: The alignment scores (match, mismatch and gap_open are used)
     * @param backtrace_row: The backtrace of this row (n + 1 values) or nullptr if only the score is needed
     */
    // a cell is max(diagonal + match/mismatch, up + gap, left + gap). the first two only need the row above, so they
    // are done for 8 cells at once (t). the left part is a running maximum: cell j = max over k <= j of t[k] + (j - k) * gap.
    // inside the vector this is done in three steps (shift by 1, 2 and 4 lanes), then the last cell of the block
    // before is added (carry). the backtrace then compares the three values again for each cell, like the plain loop
    const size_t n = read.size();
    const int32_t gap = scores.gap_open;
    const __m256i match_v = _mm256_set1_epi32(scores.match);
    const __m256i mismatch_v = _mm256_set1_epi32(scores.mismatch);
    const __m256i gap_v = _mm256_set1_epi32(gap);
    const __m256i gap2_v = _mm256_set1_epi32(2 * gap);
    const __m256i gap4_v = _mm256_set1_epi32(4 * gap);
    const __m256i ref_v = _mm256_set1_epi32(static_cast<unsigned char>(ref_base));
    // gap times (lane + 1), added to the carry from the block before
    const __m256i carry_steps = _mm256_mullo_epi32(gap_v, _mm256_setr_epi32(1, 2, 3, 4, 5, 6, 7, 8));
    const __m256i up1 = _mm256_setr_epi32(0, 0, 1, 2, 3, 4, 5, 6);
    const __m256i up2 = _mm256_setr_epi32(0, 0, 0, 1, 2, 3, 4, 5);
    const __m256i up4 = _mm256_setr_epi32(0, 0, 0, 0, 0, 1, 2, 3);
    const __m256i one_v = _mm256_set1_epi32(1);
    const __m256i two_v = _mm256_set1_epi32(2);
    const __m256i three_v = _mm256_set1_epi32(3);

    current_row[0] = 0;
    int32_t carry = 0;
    size_t j = 1;
    for (; j + 8 <= n + 1; j += 8) {
        // the 8 read bases of the columns j .. j + 7
        uint64_t read_bytes = 0;
        std::memcpy(&read_bytes, read.data() + (j - 1), 8);
        __m256i read_v = _mm256_cvtepu8_epi32(_mm_cvtsi64_si128(static_cast<long long>(read_bytes)));
        __m256i same = _mm256_cmpeq_epi32(read_v, ref_v);
        __m256i substitution = _mm256_blendv_epi8(mismatch_v, match_v, same);

        __m256i diagonal = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(previous_row + (j - 1)));
        __m256i up = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(previous_row + j));
        __m256i match = _mm256_add_epi32(diagonal, substitution);
        __m256i delete_ref = _mm256_add_epi32(up, gap_v);
        __m256i best = _mm256_max_epi32(match, delete_ref);

        // running maximum with the gap score inside the block
        best = _mm256_max_epi32(best, _mm256_add_epi32(shiftLanesUp(best, up1, 1), gap_v));
        best = _mm256_max_epi32(best, _mm256_add_epi32(shiftLanesUp(best, up2, 2), gap2_v));
        best = _mm256_max_epi32(best, _mm256_add_epi32(shiftLanesUp(best, up4, 4), gap4_v));
        // and the last cell of the block before
        best = _mm256_max_epi32(best, _mm256_add_epi32(_mm256_set1_epi32(carry), carry_steps));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(current_row + j), best);
        carry = current_row[j + 7];

        if (backtrace_row) {
            // left + gap of each cell, the cell to the left is now final
            __m256i left = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(current_row + (j - 1)));
            __m256i delete_read = _mm256_add_epi32(left, gap_v);
            // diagonal if match >= up and match >= left, else up if up >= left, else left (the same order as the plain loop)
            __m256i up_wins = _mm256_cmpgt_epi32(delete_ref, match);
            __m256i left_wins = _mm256_cmpgt_epi32(delete_read, match);
            __m256i diagonal_wins = _mm256_andnot_si256(_mm256_or_si256(up_wins, left_wins), _mm256_set1_epi32(-1));
            __m256i left_over_up = _mm256_cmpgt_epi32(delete_read, delete_ref);
            __m256i code = _mm256_blendv_epi8(two_v, three_v, left_over_up);
            code = _mm256_blendv_epi8(code, one_v, diagonal_wins);
            // 8 x 32 bit -> 8 bytes
            __m256i packed16 = _mm256_packs_epi32(code, code);
            __m256i packed8 = _mm256_packus_epi16(packed16, packed16);
            uint32_t low = static_cast<uint32_t>(_mm_cvtsi128_si32(_mm256_castsi256_si128(packed8)));
            uint32_t high = static_cast<uint32_t>(_mm_cvtsi128_si32(_mm256_extracti128_si256(packed8, 1)));
            std::memcpy(backtrace_row + j, &low, 4);
            std::memcpy(backtrace_row + j + 4, &high, 4);
        }
    }
    // the last cells (less than 8) with the plain loop
    for (; j <= n; ++j) {
        int32_t match = previous_row[j - 1] + (ref_base == read[j - 1] ? scores.match : scores.mismatch);
        int32_t delete_ref = previous_row[j] + gap;
        int32_t delete_read = current_row[j - 1] + gap;
        if (match >= delete_ref && match >= delete_read) {
            current_row[j] = match;
            if (backtrace_row) {
                backtrace_row[j] = 1;
            }
        } else if (delete_ref >= delete_read) {
            current_row[j] = delete_ref;
            if (backtrace_row) {
                backtrace_row[j] = 2;
            }
        } else {
            current_row[j] = delete_read;
            if (backtrace_row) {
                backtrace_row[j] = 3;
            }
        }
    }
}
// the same with 16 bit values, 16 cells at once. only used if no score of the matrix can get near the limit of 16 bit
// (shortFits), this is the case for most STRs. the adds saturate, so the minus infinity of the free lanes can't wrap
constexpr int16_t kMinusInfinityShort = -16000;


template <int lanes>
__attribute__((target("avx2")))
inline __m256i shiftShortLanesUp(__m256i values) {
    /**
     * Move the 16 values (16 bit) of a vector up by some lanes, the free lanes get minus infinity
     * @param values: The vector
     * @return: The moved vector (lane k has the value of lane k - lanes)
     */
    // the low half of the helper is minus infinity, the high half is the low half of the values, then alignr moves
    // each 128 bit half by 2 * lanes bytes and fills it from the helper
    __m256i helper = _mm256_permute2x128_si256(values, _mm256_set1_epi16(kMinusInfinityShort), 0x02);
    if constexpr (lanes == 8) {
        return helper;
    } else {
        return _mm256_alignr_epi8(values, helper, 16 - 2 * lanes);
    }
}


__attribute__((target("avx2")))
void alignRowAvx2Short(const std::string& read, char ref_base, const int16_t* previous_row, int16_t* current_row,
                       const AlignmentScores& scores, uint8_t* backtrace_row) {
    /**
     * Fill one row of the alignment matrix with AVX2 and 16 bit values, 16 cells at once. Gives exactly the same values and backtrace as alignRowScalar if shortFits is true
     * @param read: The cut read (the columns of the matrix)
     * @param ref_base: The base of the consensus of this row
     * @param previous_row: The row above (n + 1 values)
     * @param current_row: The row to fill (n + 1 values, the first one is set here to 0)
     * @param scores: The alignment scores (match, mismatch and gap_open are used)
     * @param backtrace_row: The backtrace of this row (n + 1 values) or nullptr if only the score is needed
     */
    // the same steps as alignRowAvx2, with one more step of the running maximum (16 lanes)
    const size_t n = read.size();
    const int16_t gap = static_cast<int16_t>(scores.gap_open);
    const __m256i match_v = _mm256_set1_epi16(static_cast<int16_t>(scores.match));
    const __m256i mismatch_v = _mm256_set1_epi16(static_cast<int16_t>(scores.mismatch));
    const __m256i gap_v = _mm256_set1_epi16(gap);
    const __m256i gap2_v = _mm256_set1_epi16(static_cast<int16_t>(2 * gap));
    const __m256i gap4_v = _mm256_set1_epi16(static_cast<int16_t>(4 * gap));
    const __m256i gap8_v = _mm256_set1_epi16(static_cast<int16_t>(8 * gap));
    const __m256i ref_v = _mm256_set1_epi16(static_cast<unsigned char>(ref_base));
    const __m256i carry_steps = _mm256_mullo_epi16(gap_v, _mm256_setr_epi16(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16));
    const __m256i one_v = _mm256_set1_epi16(1);
    const __m256i two_v = _mm256_set1_epi16(2);
    const __m256i three_v = _mm256_set1_epi16(3);

    current_row[0] = 0;
    int16_t carry = 0;
    size_t j = 1;
    for (; j + 16 <= n + 1; j += 16) {
        __m256i read_v = _mm256_cvtepu8_epi16(_mm_loadu_si128(reinterpret_cast<const __m128i*>(read.data() + (j - 1))));
        __m256i same = _mm256_cmpeq_epi16(read_v, ref_v);
        __m256i substitution = _mm256_blendv_epi8(mismatch_v, match_v, same);

        __m256i diagonal = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(previous_row + (j - 1)));
        __m256i up = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(previous_row + j));
        __m256i match = _mm256_adds_epi16(diagonal, substitution);
        __m256i delete_ref = _mm256_adds_epi16(up, gap_v);
        __m256i best = _mm256_max_epi16(match, delete_ref);

        best = _mm256_max_epi16(best, _mm256_adds_epi16(shiftShortLanesUp<1>(best), gap_v));
        best = _mm256_max_epi16(best, _mm256_adds_epi16(shiftShortLanesUp<2>(best), gap2_v));
        best = _mm256_max_epi16(best, _mm256_adds_epi16(shiftShortLanesUp<4>(best), gap4_v));
        best = _mm256_max_epi16(best, _mm256_adds_epi16(shiftShortLanesUp<8>(best), gap8_v));
        best = _mm256_max_epi16(best, _mm256_adds_epi16(_mm256_set1_epi16(carry), carry_steps));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(current_row + j), best);
        carry = current_row[j + 15];

        if (backtrace_row) {
            __m256i left = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(current_row + (j - 1)));
            __m256i delete_read = _mm256_adds_epi16(left, gap_v);
            __m256i up_wins = _mm256_cmpgt_epi16(delete_ref, match);
            __m256i left_wins = _mm256_cmpgt_epi16(delete_read, match);
            __m256i diagonal_wins = _mm256_andnot_si256(_mm256_or_si256(up_wins, left_wins), _mm256_set1_epi16(-1));
            __m256i left_over_up = _mm256_cmpgt_epi16(delete_read, delete_ref);
            __m256i code = _mm256_blendv_epi8(two_v, three_v, left_over_up);
            code = _mm256_blendv_epi8(code, one_v, diagonal_wins);
            // 16 x 16 bit -> 16 bytes (packus works in each 128 bit half, the permute puts the two halves together)
            __m256i packed = _mm256_permute4x64_epi64(_mm256_packus_epi16(code, code), 0x08);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(backtrace_row + j), _mm256_castsi256_si128(packed));
        }
    }
    for (; j <= n; ++j) {
        int32_t match = previous_row[j - 1] + (ref_base == read[j - 1] ? scores.match : scores.mismatch);
        int32_t delete_ref = previous_row[j] + gap;
        int32_t delete_read = current_row[j - 1] + gap;
        if (match >= delete_ref && match >= delete_read) {
            current_row[j] = static_cast<int16_t>(match);
            if (backtrace_row) {
                backtrace_row[j] = 1;
            }
        } else if (delete_ref >= delete_read) {
            current_row[j] = static_cast<int16_t>(delete_ref);
            if (backtrace_row) {
                backtrace_row[j] = 2;
            }
        } else {
            current_row[j] = static_cast<int16_t>(delete_read);
            if (backtrace_row) {
                backtrace_row[j] = 3;
            }
        }
    }
}
#endif


using AlignRowFunction = void (*)(const std::string&, char, const int32_t*, int32_t*, const AlignmentScores&, uint8_t*);
using AlignShortRowFunction = void (*)(const std::string&, char, const int16_t*, int16_t*, const AlignmentScores&, uint8_t*);


bool cpuHasAvx2() {
    /**
     * Check once if the CPU has AVX2
     * @return: true if it has
     */
#ifdef TT_HAS_X86_SIMD
    // this runs before main, when the CPU info of the compiler is maybe not filled yet
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2");
#else
    return false;
#endif
}


const bool kUseAvx2 = cpuHasAvx2();
#ifdef TT_HAS_X86_SIMD
const AlignRowFunction alignRow = kUseAvx2 ? alignRowAvx2 : alignRowScalar;
const AlignShortRowFunction alignShortRow = kUseAvx2 ? alignRowAvx2Short : nullptr;
#else
const AlignRowFunction alignRow = alignRowScalar;
const AlignShortRowFunction alignShortRow = nullptr;
#endif


bool shortFits(size_t m, size_t n, const AlignmentScores& scores) {
    /**
     * Check if all values of the matrix fit in 16 bit (with room for the minus infinity of alignRowAvx2Short)
     * @param m: The length of the consensus
     * @param n: The length of the read
     * @param scores: The alignment scores
     * @return: true if the 16 bit rows can be used
     */
    // a cell is never more than match * min(m, n) and never less than the worst step times (m + n), because the first
    // row and column are 0. the 16 extra steps are for the carry of a whole vector
    const int64_t largest_step = std::max({static_cast<int64_t>(std::abs(scores.match)), static_cast<int64_t>(std::abs(scores.mismatch)),
                                           static_cast<int64_t>(std::abs(scores.gap_open))});
    return largest_step * static_cast<int64_t>(m + n + 16) <= kShortLimit;
}


template <typename Cell, typename RowFunction>
int32_t fillRows(const std::string& ref, const std::string& read, const AlignmentScores& scores, RowFunction fill_row, uint8_t* backtrace) {
    /**
     * Fill the alignment matrix row by row with two rows of scores
     * @param ref: The consensus sequence (the rows)
     * @param read: The cut read (the columns)
     * @param scores: The alignment scores
     * @param fill_row: The function that fills one row
     * @param backtrace: The backtrace of the whole matrix ((m + 1) * (n + 1) values) or nullptr if only the score is needed
     * @return: The score of the last cell
     */
    const size_t columns = read.size() + 1;
    std::vector<Cell> previous_row(columns, 0);
    std::vector<Cell> current_row(columns, 0);
    for (size_t i = 1; i <= ref.size(); ++i) {
        uint8_t* backtrace_row = (backtrace ? backtrace + i * columns : nullptr);
        fill_row(read, ref[i - 1], previous_row.data(), current_row.data(), scores, backtrace_row);
        std::swap(previous_row, current_row);
    }
    return static_cast<int32_t>(previous_row[columns - 1]);
}


int32_t fillMatrix(const std::string& ref, const std::string& read, const AlignmentScores& scores, uint8_t* backtrace) {
    /**
     * Fill the alignment matrix with the fastest way for this CPU and these lengths
     * @param ref: The consensus sequence (the rows)
     * @param read: The cut read (the columns)
     * @param scores: The alignment scores
     * @param backtrace: The backtrace of the whole matrix or nullptr if only the score is needed
     * @return: The alignment score
     */
    if (alignShortRow && shortFits(ref.size(), read.size(), scores)) {
        return fillRows<int16_t>(ref, read, scores, alignShortRow, backtrace);
    }
    return fillRows<int32_t>(ref, read, scores, alignRow, backtrace);
}

} // namespace


bool TandemTwister::alignmentUsesAvx2() {
    /**
     * Tell if the alignment of the reads to the consensus uses AVX2 on this CPU (for the log)
     * @return: true if AVX2 is used
     */
    return kUseAvx2;
}


TandemTwister::AlignResult TandemTwister::alignToClosestConsensus(const std::vector<std::string>& consensus_seqs, const std::string& read,
                                                                   const AlignmentScores& scores, int32_t min_score, int& best_idx) {
    /**
     * Align a read to the closest of the consensus sequences (used for the abPOA path)
     * @param consensus_seqs: The consensus sequences
     * @param read: The cut read
     * @param scores: The alignment scores (only match, mismatch and gap_open are used here)
     * @param min_score: A consensus is only taken if its score is higher than this
     * @param best_idx: Set to the index of the closest consensus (the first one with the highest score), or -1 if none is higher than min_score
     * @return: The two aligned sequences ('-' for a gap) and the score of the closest consensus (the strings are empty if there is none or it is empty)
     */
    // each consensus is aligned with a backtrace (one byte per cell), and only the backtrace of the best one is kept and
    // traced back. before v0.7.0 the best consensus was found with the score only and then aligned a second time,
    // so its matrix was filled twice. the first row and column stay 0, so gaps before the start of the alignment are free.
    // an empty consensus or read has the score 0 and no alignment
    AlignResult out;
    out.score = min_score;
    best_idx = -1;
    const size_t columns = read.size() + 1;
    std::vector<uint8_t> backtrace;
    std::vector<uint8_t> best_backtrace;
    for (size_t cons_idx = 0; cons_idx < consensus_seqs.size(); ++cons_idx) {
        const std::string& consensus = consensus_seqs[cons_idx];
        int32_t score = 0;
        if (!consensus.empty() && !read.empty()) {
            backtrace.assign((consensus.size() + 1) * columns, 0);
            score = fillMatrix(consensus, read, scores, backtrace.data());
        }
        else {
            backtrace.clear();
        }
        if (score > out.score) {
            out.score = score;
            best_idx = static_cast<int>(cons_idx);
            std::swap(best_backtrace, backtrace);
        }
    }
    if (best_idx < 0 || best_backtrace.empty()) {
        return out;
    }

    // back trace the matrix of the best consensus to get the aligned sequences
    const std::string& ref = consensus_seqs[best_idx];
    size_t i = ref.size();
    size_t j = read.size();
    std::string aligned_ref;
    std::string aligned_read;
    aligned_ref.reserve(i + j);
    aligned_read.reserve(i + j);
    while (i > 0 || j > 0) {
        if (i > 0 && j > 0 && best_backtrace[i * columns + j] == 1) {
            aligned_ref += ref[i - 1];
            aligned_read += read[j - 1];
            --i;
            --j;
        } else if (i > 0 && (j == 0 || best_backtrace[i * columns + j] == 2)) {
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
