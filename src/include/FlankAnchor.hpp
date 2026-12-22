#ifndef TANDEMTWISTER_FLANKANCHOR_HPP
#define TANDEMTWISTER_FLANKANCHOR_HPP

#include <algorithm>
#include <array>
#include <cstdint>
#include <string>
#include <htslib/sam.h>

// Long expansions are often not in the alignment: the aligner stops at the repeat and soft-clips the rest of the read (the
// expansion and the flank behind it). The functions here find the flank in the clipped part, so the real length of the allele is known.

namespace tandemtwister {

constexpr uint32_t anchor_length = 64;      // bases of the flank that are searched in the read (one machine word)
constexpr uint32_t anchor_max_edits = 16;   // 25%, enough for ONT and CLR; the best random hit in a long read has clearly more
constexpr uint32_t anchor_min_clip = 50;    // shorter soft clips are not an expansion
constexpr int64_t anchor_min_aligned = 20;  // a clipped read without the flank in its clip is only used if so many bases of the flank are aligned
constexpr int64_t anchor_max_distance = 50; // an alignment that ends at most so many bases next to the repeat stops because of the repeat

enum class ReadUse { no, spanning, clipped_left, clipped_right };

/**
 * Check how a read can be used for the region [region_start, region_end)
 * @return: spanning (the alignment covers the region), clipped_left/right (the read is cut off at the repeat, the flank has to be
 *          searched in the clipped part) or no
 */
inline ReadUse classify_read(const bam1_t* read, int64_t region_start, int64_t region_end) {
    const uint32_t* cigar = bam_get_cigar(read);
    const uint32_t n_cigar = read->core.n_cigar;
    const int64_t read_start = read->core.pos;
    const int64_t read_end = bam_endpos(read);
    auto clip_length = [&](uint32_t i) -> uint32_t {
        return n_cigar > 0 && bam_cigar_op(cigar[i]) == BAM_CSOFT_CLIP ? bam_cigar_oplen(cigar[i]) : 0;
    };
    const uint32_t left_clip = clip_length(0);
    const uint32_t right_clip = n_cigar > 1 ? clip_length(n_cigar - 1) : 0;
    const bool is_clipped_right = right_clip >= anchor_min_clip && read_start <= region_start
                                  && read_end >= region_start - anchor_max_distance && read_end <= region_end + anchor_max_distance;
    const bool is_clipped_left = left_clip >= anchor_min_clip && read_end >= region_end
                                 && read_start >= region_start - anchor_max_distance && read_start <= region_end + anchor_max_distance;
    if (is_clipped_right && (!is_clipped_left || right_clip >= left_clip)) {
        return ReadUse::clipped_right;
    }
    if (is_clipped_left) {
        return ReadUse::clipped_left;
    }
    return read_start <= region_start && read_end >= region_end ? ReadUse::spanning : ReadUse::no;
}

/**
 * True if the alignment covers the region and also enough bases of both flanks, so the clipped part is not an expansion
 */
inline bool is_aligned_over_region(const bam1_t* read, int64_t region_start, int64_t region_end) {
    return read->core.pos <= region_start - anchor_min_aligned && bam_endpos(read) >= region_end + anchor_min_aligned;
}

/**
 * The position in the read of the base that is aligned to a reference position (0-based), -1 if there is none
 */
inline int64_t read_position_of(const bam1_t* read, int64_t reference_position) {
    const uint32_t* cigar = bam_get_cigar(read);
    int64_t current_ref = read->core.pos;
    int64_t current_read = 0;
    for (uint32_t i = 0; i < read->core.n_cigar && current_ref <= reference_position; ++i) {
        const int type = bam_cigar_type(bam_cigar_op(cigar[i])); // bit 1: uses the read, bit 2: uses the reference
        const int64_t length = bam_cigar_oplen(cigar[i]);
        if (type == 3 && reference_position >= current_ref && reference_position < current_ref + length) {
            return current_read + reference_position - current_ref;
        }
        current_read += (type & 1) ? length : 0;
        current_ref += (type & 2) ? length : 0;
    }
    return -1;
}

/**
 * Search a flank (at most 64 bases) in a text, with mismatches and gaps (bit-parallel edit distance of Myers, 1999)
 * @param get_base: gives the base i of the text
 * @return: the position behind the last base of the best hit (the last one if there are more), -1 if it has more than anchor_max_edits
 */
template <typename GetBase>
int64_t find_flank(const std::string& flank, int64_t text_length, GetBase get_base) {
    const uint32_t length = static_cast<uint32_t>(flank.size());
    if (length == 0 || length > 64) {
        return -1;
    }
    std::array<uint64_t, 256> matches{};
    for (uint32_t i = 0; i < length; ++i) {
        if (flank[i] != 'N') {
            matches[static_cast<unsigned char>(flank[i])] |= uint64_t{1} << i;
        }
    }
    uint64_t positive = ~uint64_t{0};
    uint64_t negative = 0;
    const uint64_t last_row = uint64_t{1} << (length - 1);
    uint32_t edits = length;
    uint32_t best_edits = length;
    int64_t best_position = -1;
    for (int64_t i = 0; i < text_length; ++i) {
        const uint64_t match = matches[static_cast<unsigned char>(get_base(i))];
        const uint64_t vertical = match | negative;
        const uint64_t horizontal = (((match & positive) + positive) ^ positive) | match;
        uint64_t horizontal_positive = negative | ~(horizontal | positive);
        uint64_t horizontal_negative = positive & horizontal;
        if (horizontal_positive & last_row) {
            ++edits;
        }
        else if (horizontal_negative & last_row) {
            --edits;
        }
        horizontal_positive <<= 1; // no | 1: the hit can start everywhere in the text
        horizontal_negative <<= 1;
        positive = horizontal_negative | ~(vertical | horizontal_positive);
        negative = horizontal_positive & vertical;
        if (edits <= best_edits) {
            best_edits = edits;
            best_position = i + 1;
        }
    }
    return best_edits <= std::min(anchor_max_edits, length / 4) ? best_position : -1;
}

/**
 * Find the repeat in a read that is soft-clipped at the repeat
 * @param read: the read
 * @param is_clipped_right: true if the part behind the repeat is clipped, false for the part in front of it
 * @param left_flank: the reference in front of the cut (the last base is the base at cut_start)
 * @param right_flank: the reference behind the cut
 * @param cut_start, cut_end: the cut on the reference (1-based, inclusive)
 * @param read_cut: the cut on the read (1-based, inclusive), same meaning as in cut_read_in_TR_region
 * @return: false if one of the flanks is not in the read, then the read doesn't span the repeat
 */
inline bool cut_clipped_read(const bam1_t* read, bool is_clipped_right, const std::string& left_flank, const std::string& right_flank,
                             int64_t cut_start, int64_t cut_end, std::pair<uint32_t, uint32_t>& read_cut) {
    const uint8_t* sequence = bam_get_seq(read);
    const int64_t read_length = read->core.l_qseq;
    auto base = [&](int64_t i) { return seq_nt16_str[bam_seqi(sequence, i)]; };
    auto search_left = [&](int64_t text_end) { return find_flank(left_flank, text_end, base); };
    auto search_right = [&](int64_t text_start) {
        // backwards from the end of the read, so the start of the flank is found exactly
        const std::string reversed(right_flank.rbegin(), right_flank.rend());
        const int64_t hit = find_flank(reversed, read_length - text_start, [&](int64_t i) { return base(read_length - 1 - i); });
        return hit < 0 ? hit : read_length - hit;
    };

    // number of read bases up to the last base of the left flank / in front of the first base of the right flank
    int64_t left = -1;
    int64_t right = -1;
    // the side that is not clipped comes from the alignment, if it reaches the repeat
    if (is_clipped_right) {
        const int64_t aligned = read_position_of(read, cut_start - 1);
        left = aligned >= 0 ? aligned + 1 : search_left(read_length);
        if (left >= 0) {
            right = search_right(left);
        }
    }
    else {
        right = read_position_of(read, cut_end);
        if (right < 0) {
            right = search_right(0);
        }
        if (right >= 0) {
            left = search_left(right);
        }
    }
    if (left < 1 || right < left) {
        return false;
    }
    read_cut = {static_cast<uint32_t>(left), static_cast<uint32_t>(right)};
    return true;
}

} // namespace tandemtwister

#endif
