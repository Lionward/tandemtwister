#include "include/MoleculeTable.hpp"
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <spdlog/spdlog.h>
#include <unistd.h>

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

std::pair<int64_t, int64_t> part_in_repeat(const bam1_t* read, int64_t region_start, int64_t region_end) {
    const std::pair<int64_t, int64_t> unknown = {-1, -1};
    const uint32_t* cigar = bam_get_cigar(read);
    const uint32_t n_cigar = read->core.n_cigar;
    if (n_cigar == 0 || read->core.l_qseq == 0) {
        return unknown;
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
            return unknown; // the border is deleted in the read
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
            return unknown;
        }
        else {
            last = bam_cigar_oplen(cigar[0]);
        }
    }
    return last >= first ? std::pair(first, last) : unknown;
}

int64_t bases_in_repeat(const bam1_t* read, int64_t region_start, int64_t region_end) {
    const auto [first, last] = part_in_repeat(read, region_start, region_end);
    return first < 0 ? -1 : last - first;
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

std::string molecule_header(bool with_sequences) {
    const std::string columns = "#region\tmotifs\tread\tstatus\tlength\tmin_length\tunits\tmotif_path\thaplotype\tphase_block\tphase\tstrand\tmapq\tbase_quality\tread_length";
    return columns + (with_sequences ? "\tallele\tsequence\tspans\tside\tmethylation\tcpgs\n" : "\n");
}

void append_molecule_rows(const std::string& region, const std::vector<std::string>& motifs, const std::vector<MoleculeRecord>& molecules, bool with_sequences, std::string& rows) {
    auto number = [](int64_t value) { return value < 0 ? std::string(".") : std::to_string(value); };
    auto text = [](const std::string& value) { return value.empty() ? std::string(".") : value; };
    std::string prefix = region + "\t";
    for (size_t i = 0; i < motifs.size(); ++i) {
        prefix += (i > 0 ? "," : "") + motifs[i];
    }
    prefix += "\t";
    for (const auto& molecule : molecules) {
        fmt::format_to(std::back_inserter(rows), "{}{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2f}\t{}\t{}\t{}\t{}", prefix, molecule.read_name, molecule.status,
                       number(molecule.length), number(molecule.min_length), number(molecule.units), molecule.motif_path.empty() ? "." : molecule.motif_path,
                       molecule.haplotype, number(molecule.phase_block), molecule.phase, molecule.strand, molecule.mapping_quality,
                       molecule.base_quality < 0 ? std::string(".") : fmt::format("{:.1f}", molecule.base_quality), molecule.read_length);
        if (with_sequences) {
            fmt::format_to(std::back_inserter(rows), "\t{}\t{}\t{}\t{}\t{}\t{}", text(molecule.allele), text(molecule.sequence), text(molecule.spans),
                           text(molecule.side), text(molecule.methylation), number(molecule.cpgs));
        }
        rows += '\n';
    }
}

bool change_alleles(const std::string& table, const std::unordered_map<std::string, AlleleChange>& changes) {
    if (changes.empty()) {
        return true;
    }
    const std::string changed_table = table + ".temp_" + std::to_string(getpid());
    BGZF* input = bgzf_open(table.c_str(), "r");
    BGZF* output = bgzf_open(changed_table.c_str(), "w");
    bool ok = input != nullptr && output != nullptr;
    kstring_t line = KS_INITIALIZE;
    int read = -1;
    while (ok && (read = bgzf_getline(input, '\n', &line)) >= 0) {
        std::string row(line.s, line.l);
        const auto change = changes.find(row.substr(0, row.find('\t')));
        if (change != changes.end()) {
            size_t column = 0; // the allele is the first column behind the 15 columns of -mol
            for (int i = 0; i < 15 && column != std::string::npos; ++i) {
                column = row.find('\t', column + (i > 0 ? 1 : 0));
            }
            if (column != std::string::npos) {
                const size_t end = row.find('\t', column + 1);
                const std::string allele = row.substr(column + 1, end - column - 1);
                if (allele == "1" || allele == "2") {
                    row.replace(column + 1, 1, change->second == AlleleChange::one_allele ? "1,2" : (allele == "1" ? "2" : "1"));
                }
            }
        }
        row += '\n';
        ok = bgzf_write(output, row.data(), row.size()) == static_cast<ssize_t>(row.size());
    }
    ok = ok && read == -1; // -1 is the end of the file, less is an error
    ks_free(&line);
    if (input != nullptr) {
        bgzf_close(input);
    }
    if (output != nullptr && bgzf_close(output) != 0) {
        ok = false;
    }
    if (!ok || std::rename(changed_table.c_str(), table.c_str()) != 0) {
        std::remove(changed_table.c_str());
        return false;
    }
    return true;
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
