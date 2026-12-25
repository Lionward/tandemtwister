#include "include/MoleculeTable.hpp"
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <spdlog/spdlog.h>

namespace tandemtwister {

const char* molecule_status(const bam1_t* read, int64_t region_start, int64_t region_end, int min_mapping_quality) {
    if (read->core.flag & BAM_FSECONDARY) {
        return "secondary";
    }
    if (read->core.flag & BAM_FSUPPLEMENTARY) {
        return "supplementary";
    }
    if (read->core.flag & BAM_FDUP) {
        return "duplicate";
    }
    if (read->core.flag & BAM_FQCFAIL) {
        return "qc_fail";
    }
    if (static_cast<int>(read->core.qual) < min_mapping_quality) {
        return "low_mapq";
    }
    if (classify_read(read, region_start, region_end) == ReadUse::no) {
        return "partial";
    }
    return "used";
}

bool touches_region(const bam1_t* read, int64_t region_start, int64_t region_end) {
    return (read->core.pos < region_end && bam_endpos(read) > region_start) || classify_read(read, region_start, region_end) != ReadUse::no;
}

int64_t bases_in_repeat(const bam1_t* read, int64_t region_start, int64_t region_end) {
    const uint32_t* cigar = bam_get_cigar(read);
    const uint32_t n_cigar = read->core.n_cigar;
    if (n_cigar == 0 || read->core.l_qseq == 0) {
        return -1;
    }
    // a clipped part only counts if the read is cut off at the repeat, otherwise it can be anything (e.g. an adapter)
    const ReadUse use = classify_read(read, region_start, region_end);
    int64_t first = bam_cigar_op(cigar[0]) == BAM_CSOFT_CLIP ? bam_cigar_oplen(cigar[0]) : 0;
    int64_t last = read->core.l_qseq - (n_cigar > 1 && bam_cigar_op(cigar[n_cigar - 1]) == BAM_CSOFT_CLIP ? bam_cigar_oplen(cigar[n_cigar - 1]) : 0);
    if (use == ReadUse::clipped_left) {
        first = 0;
    }
    if (use == ReadUse::clipped_right) {
        last = read->core.l_qseq;
    }
    // on the clipped side the read ends in the repeat, also if the alignment goes a few bases over the border by chance
    if (read->core.pos < region_start && use != ReadUse::clipped_left) {
        const int64_t position = read_position_of(read, region_start - 1);
        if (position >= 0) {
            first = position + 1;
        }
        else if (use != ReadUse::clipped_right) {
            return -1; // the border is deleted in the read
        }
        else {
            first = last - bam_cigar_oplen(cigar[n_cigar - 1]); // the alignment ends in front of the repeat
        }
    }
    if (bam_endpos(read) > region_end && use != ReadUse::clipped_right) {
        const int64_t position = read_position_of(read, region_end);
        if (position >= 0) {
            last = position;
        }
        else if (use != ReadUse::clipped_left) {
            return -1;
        }
        else {
            last = bam_cigar_oplen(cigar[0]);
        }
    }
    return last >= first ? last - first : -1;
}

double mean_base_quality(const bam1_t* read, int64_t first, int64_t last) {
    first = std::max<int64_t>(first, 0);
    last = std::min<int64_t>(last, read->core.l_qseq);
    const uint8_t* quality = bam_get_qual(read);
    if (first >= last || quality[0] == 255) {
        return -1;
    }
    double error = 0;
    for (int64_t i = first; i < last; ++i) {
        error += std::pow(10.0, -quality[i] / 10.0);
    }
    return -10.0 * std::log10(error / static_cast<double>(last - first));
}

MoleculeRecord make_molecule(const bam1_t* read, const char* status) {
    MoleculeRecord molecule;
    molecule.read_name = bam_get_qname(read);
    molecule.status = status;
    molecule.strand = bam_is_rev(read) ? '-' : '+';
    molecule.mapping_quality = read->core.qual;
    molecule.read_length = read->core.l_qseq;
    if (const uint8_t* hp_tag = bam_aux_get(read, "HP")) {
        molecule.haplotype = static_cast<uint32_t>(bam_aux2i(hp_tag));
    }
    if (const uint8_t* ps_tag = bam_aux_get(read, "PS")) {
        molecule.phase_block = bam_aux2i(ps_tag);
    }
    return molecule;
}

std::string molecule_header() {
    return "#region\tmotifs\tread\tstatus\tlength\tmin_length\tunits\tmotif_path\thaplotype\tphase_block\tphase\tstrand\tmapq\tbase_quality\tread_length\n";
}

void append_molecule_rows(const std::string& region, const std::vector<std::string>& motifs, const std::vector<MoleculeRecord>& molecules, std::string& rows) {
    auto number = [](int64_t value) { return value < 0 ? std::string(".") : std::to_string(value); };
    std::string prefix = region + "\t";
    for (size_t i = 0; i < motifs.size(); ++i) {
        prefix += (i > 0 ? "," : "") + motifs[i];
    }
    prefix += "\t";
    for (const auto& molecule : molecules) {
        fmt::format_to(std::back_inserter(rows), "{}{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2f}\t{}\t{}\t{}\t{}\n", prefix, molecule.read_name, molecule.status,
                       number(molecule.length), number(molecule.min_length), number(molecule.units), molecule.motif_path.empty() ? "." : molecule.motif_path,
                       molecule.haplotype, number(molecule.phase_block), molecule.phase, molecule.strand, molecule.mapping_quality,
                       molecule.base_quality < 0 ? std::string(".") : fmt::format("{:.1f}", molecule.base_quality), molecule.read_length);
    }
}

bool join_bgzf_files(const std::vector<std::string>& parts, const std::string& output) {
    std::ofstream joined(output, std::ios::binary);
    const std::streamoff end_marker = 28; // the empty block at the end of a bgzip file, only the last file keeps it
    for (size_t i = 0; i < parts.size(); ++i) {
        std::ifstream part(parts[i], std::ios::binary | std::ios::ate);
        std::streamoff left = part ? static_cast<std::streamoff>(part.tellg()) - (i + 1 < parts.size() ? end_marker : 0) : -1;
        if (left < 0) {
            return false;
        }
        part.seekg(0);
        std::vector<char> buffer(1 << 20);
        while (left > 0 && part.read(buffer.data(), std::min<std::streamoff>(left, static_cast<std::streamoff>(buffer.size())))) {
            joined.write(buffer.data(), part.gcount());
            left -= part.gcount();
        }
        if (left > 0) {
            return false;
        }
    }
    joined.close();
    if (!joined) {
        return false;
    }
    for (const auto& part : parts) {
        std::remove(part.c_str());
    }
    return true;
}

} // namespace tandemtwister
