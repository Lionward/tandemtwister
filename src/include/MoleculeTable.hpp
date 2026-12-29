#ifndef TANDEMTWISTER_MOLECULETABLE_HPP
#define TANDEMTWISTER_MOLECULETABLE_HPP

#include <cstdint>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include <htslib/bgzf.h>
#include <htslib/sam.h>
#include "FlankAnchor.hpp"

// The per-read table (-mol): one row for each read at a repeat, also for the reads that are not used. Every read that is not used
// has a reason (status), so no read disappears without a trace.

namespace tandemtwister {

struct MoleculeRecord {
    std::string read_name = "";
    const char* status = "";        // see molecule_status and the README
    int64_t length = -1;            // bases of the repeat in the read, -1 if the read doesn't span it
    int64_t min_length = -1;        // the repeat is at least so long (only for the reads that end inside the repeat), -1 if unknown
    int64_t units = -1;             // number of motifs in the read, -1 if it was not genotyped
    std::string motif_path = "";    // the motifs in the read, run-length encoded: 0x12,1x1,0x5 (0 = first motif of the motifs column)
    uint32_t haplotype = 0;         // HP tag, 0 if there is none
    int64_t phase_block = -1;       // PS tag, -1 if there is none
    double phase = 0;               // local phasing (-lp): from -1 (one haplotype) to 1 (the other one), 0 if not known
    char strand = '+';
    uint32_t mapping_quality = 0;
    double base_quality = -1;       // mean quality (from the mean error probability) of the bases in the repeat, -1 if unknown
    int64_t read_length = 0;
    // only with -rs, see molecule_header
    std::string allele = "";        // the allele of the VCF record the read was put to: 1, 2 or 1,2 (only one allele was found), empty if none
    std::string sequence = "";      // the bases of the repeat
    std::string spans = "";         // position of each motif in the sequence, like SP in the VCF
    std::string side = "";          // left or right: the border of the repeat a not spanning read covers
    std::string methylation = "";   // mean 5mC probability of the CpGs, like MF in the VCF
    int64_t cpgs = -1;              // number of CpG calls
};

// why a read is not used, only for the reads that are not usable (flags, mapping quality, doesn't span the repeat)
const char* molecule_status(const bam1_t* read, int64_t region_start, int64_t region_end, int min_mapping_quality);

// true if the alignment overlaps the region or is cut off at it
bool touches_region(const bam1_t* read, int64_t region_start, int64_t region_end);

// the bases [first, last) of a not spanning read that are in the repeat, {-1, -1} if it can't be told
std::pair<int64_t, int64_t> part_in_repeat(const bam1_t* read, int64_t region_start, int64_t region_end);

// number of bases of a not spanning read that are in the repeat, -1 if it can't be told
int64_t bases_in_repeat(const bam1_t* read, int64_t region_start, int64_t region_end);

// mean quality of the read bases [first, last), from the mean error probability
double mean_base_quality(const bam1_t* read, int64_t first, int64_t last);

MoleculeRecord make_molecule(const bam1_t* read, const char* status);

// with_sequences: the additional columns of -rs, always behind the columns of -mol
std::string molecule_header(bool with_sequences);
void append_molecule_rows(const std::string& region, const std::vector<std::string>& motifs, const std::vector<MoleculeRecord>& molecules, bool with_sequences, std::string& rows);

// how the allele numbers of the reads of a region change after all loci are done
enum class AlleleChange { swapped, one_allele };

// changes the allele column (-rs) of the reads of these regions, false if something went wrong
bool change_alleles(const std::string& table, const std::unordered_map<std::string, AlleleChange>& changes);

// joins the files of the threads (bgzip files can be joined without decompressing them) and removes them, false if something went wrong
bool join_bgzf_files(const std::vector<std::string>& parts, const std::string& output);

} // namespace tandemtwister

#endif
