/*


Copyright <2024> <Lion Ward Al Raei>

this code was made available only for reviewing purposes. it is not allowed to be used or distributed without the permission of the authors.

*/


#ifndef TandemTwister_hpp
#define TandemTwister_hpp

#include <array>
#include <string>
#include <vector>
#include <tuple>
#include <unordered_map>
#include <fstream>
#include <filesystem>
#include <sys/wait.h>
#include <htslib/sam.h>
#include <htslib/faidx.h>
#include <iostream>
#include <cstring>
#include <cmath>
#include <algorithm>
#include <sstream>
#include <chrono>
#include <unistd.h>
#include <armadillo>
#include <iomanip>
#include <atomic>
#include <memory>
#include <random>
#include <stdexcept>
#include <unordered_set>
#include <map>
#include <ranges>
#include <numeric>
#include <htslib/hts.h>
#include <htslib/vcf.h>
#include <htslib/tbx.h>
#include <spdlog/spdlog.h>
#include <spdlog/sinks/stdout_color_sinks.h>
#include "Methylation.hpp"
#include "MoleculeTable.hpp"
#include "SomaticModel.hpp"
using namespace std;

struct Interval {
    uint32_t start;
    uint32_t end;
    uint32_t motif_id;
    uint16_t score;
    //float purity;

    bool operator<(const Interval& rhs) const {
        return start < rhs.start || (start == rhs.start && end < rhs.end);
    }
    bool operator==(const Interval& rhs) const {
        return start == rhs.start && end == rhs.end && motif_id == rhs.motif_id;
    }
    bool operator!=(const Interval& rhs) const {
        return start != rhs.start || end != rhs.end;
    }
    bool operator>(const Interval& rhs) const {
        return start > rhs.start || (start == rhs.start && end > rhs.end);
    }
    bool operator<=(const Interval& rhs) const {
        return start <= rhs.start || (start == rhs.start && end <= rhs.end ) ;
    }
};

// the span of a read in the window around a tandem repeat and its mismatches to the reference (position, base 0-3), for the local phasing
struct ReadSnvObservations {
    uint32_t ref_start = 0;
    uint32_t ref_end = 0;
    std::vector<std::pair<uint32_t, uint8_t>> mismatches = {};
};

// one read of a homopolymer locus for the homopolymer model (-hpm, HomopolymerModel.cpp)
struct HomopolymerRead {
    int16_t change = 0;        // read bases - reference bases between the two anchors in the flanks
    uint8_t min_quality = 0;   // the lowest base quality of the read in the run
    uint8_t haplotype = 0;     // 1 or 2 (HP tag or local SNV phase), 0 if the read is not phased
};

// a homopolymer run of at least 9 bp inside a locus with a longer motif (e.g. the poly-A of an Alu in a VNTR). the homopolymer
// model (-hpm) sets its length in each allele, the rest of the allele stays the consensus of the cluster
struct EmbeddedHomopolymer {
    uint32_t offset = 0;                        // index of the first base of the run in the reference sequence of the record
    uint32_t length = 0;                        // length of the run in the reference
    char base = 'N';
    bool one_copy = false;                      // one allele only: haploid, or the second allele is a copy of the first one
    std::vector<HomopolymerRead> reads = {};    // haplotype = the cluster of the read (1 or 2)
};

struct regionResult {
    std::vector<std::vector<std::tuple<std::string, std::vector<Interval>, std::string>>> clusters = {};
    std::vector<std::pair<std::string, std::vector<Interval>>>  noise_cluster = {};
    std::vector<std::string> alt_seqs = {};
    std::vector<uint32_t> indices_consensus_read = {};
    std::vector<uint32_t> copy_numbers = {};
    std::vector<uint32_t> cn_occurences_in_cluster = {};
    uint32_t num_reads_covering_TR = 0;
    // motif path of each allele, taken from the abPOA consensus of the cluster (empty if abPOA was not used)
    // I keep it here so process_chunk_reads does not need to run findBestPath on the same sequence again
    std::vector<std::vector<Interval>> assembly_paths = {};
    // CpG methylation of each cluster (same order as the clusters), only filled with -meth
    std::vector<MethylationStats> methylation = {};
    // true if the second allele is only a copy of the first one (homozygous or haploid), then its reads must not be counted twice
    bool second_allele_is_copy = false;
    // reads that are cut off inside the repeat: they are not used, but there may be an allele that is longer than the reads
    uint32_t n_not_spanning = 0;
    // homopolymer model (-hpm): the haplotype of each read (read name -> 1 or 2), from the HP tag or the local SNV phase
    std::unordered_map<std::string, uint8_t> read_haplotype = {};
    // stutter model (-stm): the length of each cut read of the locus (sorted), in the same frame as the alleles
    std::vector<uint32_t> read_lengths = {};
    regionResult(
        std::vector<std::vector<std::tuple<std::string, std::vector<Interval>, std::string>>> clusters,
        std::vector<std::pair<std::string, std::vector<Interval>>> noise_cluster,
        std::vector<std::string> alt_seqs,
        std::vector<uint32_t> indices_consensus_read,
        std::vector<uint32_t> copy_numbers,
        std::vector<uint32_t> cn_occurences_in_cluster,
        uint32_t num_reads_covering_TR,
        std::vector<std::vector<Interval>> assembly_paths = {}
    ) : clusters(clusters), noise_cluster(noise_cluster), alt_seqs(alt_seqs), indices_consensus_read(indices_consensus_read),
        copy_numbers(copy_numbers), cn_occurences_in_cluster(cn_occurences_in_cluster), num_reads_covering_TR(num_reads_covering_TR),
        assembly_paths(std::move(assembly_paths)) {}
};

struct ReadInfo
{
    std::string readSeq;
    std::string readName;
    std::string readState;
    unsigned int readPos_to_ref;
    bool operator==(const ReadInfo &other) const
    {
        return readSeq == other.readSeq && readName == other.readName && readState == other.readState;
    }
    
};



struct left_interval{
    Interval interval;
    uint16_t read_idx; // the index of the read in the cluster
    uint16_t idx; // the index of the position in the left_intervals
    std::vector<uint16_t> positions_for_0; // positions in the cluster that should be 0 
};


struct AlignmentScores {
    int match;
    int mismatch;
    int gap_open;
    int gap_extend;
};

struct vcfRecordInfoReads {
    std::string region;
    std::vector<std::string> motifs;
    std::vector<::vector<uint16_t>> motif_occurrences_alleles;
    std::vector<uint16_t> motif_occurrences_REF;
    std::vector<std::vector<std::string>> motifs_intervals_alleles;
    std::vector<std::string> motifs_intervals_REF;
    std::vector<uint32_t> alleles_CN;
    std::vector<std::string> alleles_seq;
    std::string reference_seq;
    std::string TR_type;
    std::string chr;
    uint32_t start_pos;
    uint32_t ref_CN;
    uint32_t numReadsInRegion;
    std::vector<std::uint32_t> cluster_sizes;
    // CpG methylation of each allele (same order as alleles_CN), only filled with -meth
    std::vector<MethylationStats> alleles_methylation = {};
    bool second_allele_is_copy = false; // see regionResult
    uint32_t n_not_spanning = 0;        // see regionResult
    // homopolymer model (-hpm): the reads of the locus, the length of the run in the reference, its base and if the sample has
    // only one copy of the locus. the genotype is set after all loci are done (genotypeHomopolymers)
    std::vector<HomopolymerRead> homopolymer_reads = {};
    uint32_t homopolymer_length = 0;
    char homopolymer_base = 'N';
    bool one_copy = false;
    // posterior of the genotype of the homopolymer model, negative if the model was not used
    float homopolymer_posterior = -1.0f;
    // homopolymer model (-hpm): the runs of at least 9 bp inside a locus with a longer motif
    std::vector<EmbeddedHomopolymer> embedded_homopolymers = {};
    // stutter model (-stm): the length of each cut read of the locus, the alleles are tested after all loci are done (genotypeStutter)
    std::vector<uint32_t> stutter_read_lengths = {};
    // what the models changed, written to the VCF (STM, STM_LEN, STM_DP and HPM_RUNS)
    float stutter_posterior = -1.0f;                    // posterior that the two alleles are one, negative if they were not merged
    std::array<int32_t, 2> merged_lengths = {0, 0};     // the two alleles before they were merged (bp without the anchor base), the kept one first
    std::array<int32_t, 2> merged_reads = {0, 0};       // the reads of these two alleles
    std::array<std::string, 2> run_changes = {};        // the runs with another length in each allele, e.g. A14>15 (two runs: A14>15&T9>10)
    vcfRecordInfoReads(const std::string &region,
                const std::vector<std::string> &motifs,
                const std::vector<std::vector<uint16_t>> &motif_occurrences_alleles,
                const std::vector<uint16_t> &motif_occurrences_REF,
                const std::vector<std::vector<std::string>> &motifs_intervals_alleles,
                const std::vector<std::string>& motifs_intervals_REF,
                const std::vector<uint32_t>& alleles_CN,
                const std::vector<std::string>& alleles_seq,
                const std::string& reference_seq,
                const std::string& TR_type,
                const std::string& chr,
                const uint32_t &start_pos,
                const uint32_t &ref_CN,
                const uint32_t &numReadsInRegion,
                const std::vector<std::uint32_t> &cluster_sizes
               )
        : region(region),
        motifs(motifs),
        motif_occurrences_alleles(motif_occurrences_alleles),
        motif_occurrences_REF(motif_occurrences_REF),
        motifs_intervals_alleles(motifs_intervals_alleles),
        motifs_intervals_REF(motifs_intervals_REF),
        alleles_CN(alleles_CN),
        alleles_seq(alleles_seq),
        reference_seq(reference_seq),
        TR_type(TR_type),
        chr(chr),
        start_pos(start_pos),
        ref_CN(ref_CN),
        numReadsInRegion(numReadsInRegion),
        cluster_sizes(cluster_sizes) {}
};





struct vcfRecordInfoAssembly {
    std::string region;
    std::vector<std::string> motifs;
    std::vector<uint16_t> motif_occurrences_allele;
    std::vector<uint16_t> motif_occurrences_ref;
    std::vector<std::string> motifs_intervals_allele;
    std::vector<std::string> motifs_intervals_ref;
    std::string TR_type;
    std::string chr;
    uint32_t start_pos;
    uint16_t allele_CN;
    uint16_t ref_CN;
    uint16_t alleleSpanStart;
    uint16_t alleleSpanEnd ;
    std::string allele_seq;
    std::string ref_seq;
    vcfRecordInfoAssembly(const std::string& region,
                const std::vector<std::string>& motifs,
                const std::vector<uint16_t>& motif_occurrences_allele,
                const std::vector<uint16_t>& motif_occurrences_ref,
                const std::vector<std::string>& motifs_span_allele,
                const std::vector<std::string>& motifs_span_ref,
                const std::string& TR_type,
                const std::string& chr,
                uint32_t start_pos,
                uint16_t allele_CN,
                uint16_t ref_CN,
                uint16_t alleleSpanStart,
                uint16_t alleleSpanEnd,
                std::string allele_seq,
                std::string ref_seq)

        : region(region),
        motifs(motifs),
        motif_occurrences_allele(motif_occurrences_allele),
        motif_occurrences_ref(motif_occurrences_ref),
        motifs_intervals_allele(motifs_span_allele),
        motifs_intervals_ref(motifs_span_ref),
        TR_type(TR_type),
        chr(chr),
        start_pos(start_pos),
        allele_CN(allele_CN),
        ref_CN(ref_CN),
        alleleSpanStart(alleleSpanStart),
        alleleSpanEnd(alleleSpanEnd),
        allele_seq(allele_seq),
        ref_seq(ref_seq) {}
};


// memory of this process in KB (main.cpp)
void process_mem_usage(double& vm_usage, double& resident_set);

class TandemTwister {
public:
    //input arguments Files
    std::string region_file="";
    std::string input_bam="";
    std::string output_path="";
    std::string output_file="";
    std::string input_reference="";
    std::string input_reference_fai="";
    std::string output_file_vcf="";
    std::string sampleName ="";
    bcf_hdr_t* vcf_header;
    htsFile *vcf_file;
    //reads extraction parameters
    uint16_t padding = 0;
    //genotyping parameters
    double min_match_ratio_l=0.5;
    double min_match_ratio_s=0;
    uint16_t match_score=0;
    int16_t mismatch_score=0;
    int16_t gap_score=0;
    //clustering parameters
    float start_eps_str=0;
    float start_eps_vntr=0;
    float minPts_frac=0;
    float minPts_str =0;
    float minPts_vntr =0;
    float noise_limit_str = 0;
    float noise_limit_vntr= 0;
    uint16_t cluster_iter=0;
    //consensus parameters
    //other parameters
    uint32_t num_threads=1;
    uint8_t sample_sex=0;
    const uint16_t STR_max_length = 7; // maximum length of a str motif
    std::string reads_type = "CCS"; // type of reads CLR , CCS or ONTa
    bool use_abpoa = false; // if 1 then build the alleles with abPOA (only for CLR and ONT reads)
    int abpoa_max_cons = 2; // the number of consensus sequences abPOA should return for the whole region (1 or 2)
    bool methylation = false; // if 1 then report the CpG methylation (5mC from the MM/ML tags) of each allele
    uint32_t meth_flank = 0; // number of read bases on each side of the cut read that are also used for the methylation
    bool local_phasing = false; // if 1 then the reads are phased with the SNVs in the flanks and the phase is used for the clustering (-lp)
    uint32_t local_phasing_window = 10000; // the size of each flank for the local phasing in bp (-lpw)
    float local_phasing_weight = 4.0; // the weight of the phase column in the clustering (-lpwt)
    bool homopolymer_model = false; // if 1 then the alleles of 1 bp motifs come from the homopolymer model and not from the consensus (-hpm)
    bool stutter_model = false; // if 1 then the heterozygous calls of motifs of 2 bp or more are tested again with a model of the read lengths (-stm)
    uint16_t  tanCon = 2; // the number of consecutive intervals to be considered a tandem run "2*motif_size"
    std::ofstream outfile;
    std::ofstream outfile_cutReads;
    std::unordered_map<std::string, std::string> args;
    bool keep_cut_sequence = false;
    bool write_molecules = false; // if 1 then a table with one row for each read is written (-mol)
    bool write_read_sequences = false; // if 1 then this table also has the allele, the bases and the motif positions of each read (-rs)
    bool remove_outliers_zscore = false;
    bool refineTrRegions = false;
    bool bamIsTagged = true;
    bool manual_reclustering = true;
    bool somatic = false; // if 1 then each haplotype is tested for mosaicism (SomaticModel.hpp), the genotypes are the same as in the germline mode
    tandemtwister::SomaticOptions somatic_options;
    std::string error_model_file = "";          // error model of another run (-em), empty = learned from this sample
    std::vector<std::string> background_files;  // somatic tables of other people (-bg)
    std::string normal_file = "";               // somatic table of the normal sample of the same person (-nm)
    float minReadsInCluster = 0.3;
    uint16_t motif_threashold_size = 0;
    uint16_t minReadsInRegion = 2;
    uint16_t quality_score = 10;
    uint32_t max_reads = 200; // the maximal number of reads per region, randomly selected (0 = all reads, the default for somatic)
    std::string analysis_type = "";
    std::string version = "v0.8.3";
    std::string commandline ="";
    uint16_t verbose = 0;
    std::vector<float> motif_match_ratio = {0,1.,1.,1,0.55,0.5,0.65,0.55,0.625,0.65,0.5};
    std::map<std::string, std::map<unsigned int , unsigned int>> lookup_table_ONT;
    std::map<std::string, char*> lookup_table_ONT_sequences;
    std::vector<std::string> accepted_chromosome_names = {"chr1" , "chr2", "chr3", "chr4", "chr5", "chr6", "chr7",
                                                    "chr8", "chr9", "chr10", "chr11", "chr12", "chr13",
                                                    "chr14", "chr15", "chr16", "chr17", "chr18", "chr19",
                                                    "chr20", "chr21", "chr22", "chrX", "chrY"};

    std::vector<std::string> input_chromosome_names = {};
    std::unordered_map<std::string, std::string> reference_sequences;
    std::vector<std::tuple<std::string,std::vector<std::string>>> TR_regions;
    std::unordered_map<std::string, std::vector<std::tuple<std::string, std::vector<std::string>>>> TR_regions_by_chr;
    std::unordered_map<std::string, uint16_t> contig_lines;
    // constructor
    TandemTwister(int argc, char *argv[]);
    // print usage
    void printUsage(std::unordered_map<std::string, std::string>& args);
    ~TandemTwister();
    void open_bam_file(const std::string& bam_file, samFile* &fp, bam_hdr_t* &h, hts_idx_t* &idx);
    void set_cram_decode_fields(samFile* fp); // CRAM: decode only the fields TandemTwister reads, no MD/NM rebuild
    void open_reference_file(const std::string& reference_file, faidx_t* &fai);
    void processRegionsForLongReadsInput();
    void processRegionsForAssemblyInput();
    template<typename T>
    T getArg(const std::unordered_map<std::string, std::string>& args, const std::string& shortArg, const std::string& longArg, T defaultValue);
    std::string generateRegionGenotypeResult(
    const std::vector<std::string>& motifs,
    const std::vector<std::vector<uint16_t>>& motif_ids_alleles,
    const std::string &region,
    std::vector<uint32_t> copy_numbers,
    uint16_t CN_reference_all_runs,
    uint32_t num_reads_covering_TR
    );
    // true if the reads are aligned to the consensus with AVX2 on this CPU (ConsensusAligner.cpp)
    static bool alignmentUsesAvx2();
    private:
        samFile* fp = NULL;
        bam_hdr_t* h = NULL;
        hts_idx_t* idx = NULL;
        faidx_t* fai = NULL;
        // command line arguments functions
        void through_error(std::unordered_map<std::string, std::string>& args, const std::string& error_message);
        bool isChrXorY(const std::string& chr);
        bool hasOneCopy(const std::string& chr, int64_t start, int64_t end, int64_t chr_length);
        bool openFile(const std::string& filename);
        std::tuple<std::string, std::string, std::string> parse_region(const std::vector<std::tuple<std::string,std::vector<std::string>>>& chunk ,size_t j);
        
        
        std::unordered_map<std::string, std::string> parseCommandLine(int argc, char** argv);

        // helper functions
        std::unordered_map<std::string, std::vector<std::tuple<std::string, std::vector<std::string>>>> regions_grouped_by_chr(std::string& regionFile,std::vector<std::string>& accepted_chromosome_names);
        std::vector<std::tuple<std::string, std::vector<std::string>>> regions_not_grouped(std::string& regionFile);
        void print_dashes_representation(const std::string& read_name, const std::string& cut_read, const std::vector<Interval>& path);
        std::vector<uint16_t> get_motif_ids(const std::vector<Interval>& path);
        std::string get_motif_ids_str(const std::vector<uint16_t>& motif_ids);
        // reference genotyper functions
        std::vector<Interval> genotype_reference(std::string &regionWithPadding, std::vector<std::string> & motif,  std::string &  seq, int len, faidx_t* fai, const std::vector<uint16_t> &lcp);
        void createVcfHeader();
        void writeRecordsToVcf(std::vector<vcfRecordInfoReads> & recordsInfo,std::string  vcf_file);
        void writeRecordsToVcfAssembly(std::vector<vcfRecordInfoAssembly> & recordsInfo,std::string  vcf_file);
        std::vector<uint16_t> computeLCP(const std::vector<std::string>& motifs);
        // assembly input functions 
        std::unordered_map< unsigned int , unsigned int> process_contig(size_t reference_start, uint32_t* cigar_data, size_t n_cigar, size_t stop_pos);
        std::vector<std::string> process_chunk_assembly(const std::vector<std::tuple<std::string,std::vector<std::string>>>& chunk,std::string chromosome,
                                                        hts_idx_t* idx, bam_hdr_t* h, samFile* fp, faidx_t *fai,std::vector<vcfRecordInfoAssembly> &vcfRecordInfoAssembly,std::string &cut_reads_fasta);
        std::vector<std::vector<std::unordered_map<std::string, std::vector<std::tuple<std::string, std::vector<std::string>>>>>> createIterators(unsigned int num_processes, unsigned int chunk_size);
        // ONT reads functions
        unsigned int getLastRegionPosInRead(unsigned int lastReadPos,const std::vector<std::tuple<std::string,std::vector<std::string>>>& chunk,unsigned int chunk_idx);

        // // Long reads  functions
        regionResult processLongReads(const std::vector<bam1_t*>& locus_reads, const size_t start_pos, const size_t end_pos, const std::string& region, 
                                    std::vector<std::string>& motifs,uint16_t motif_size, std::string &chr,
                                    std::vector<std::pair<uint32_t, uint32_t>> &tandem_runs,
                                    std::string &cut_reads_fasta, const std::vector<uint16_t>& lcp, faidx_t* fai,
                                    std::vector<tandemtwister::MoleculeRecord>* molecules = nullptr);
        void get_hp_tag(uint8_t *&hp_tag, bam1_t *reads, uint32_t &hp_value);
        void harmonizePhaseBlocks(std::vector<std::tuple<std::string, std::vector<Interval>, uint8_t>> &reads_intervals, const arma::mat &region_features,
                                  const std::unordered_map<std::string, int64_t> &read_phase_block, const std::string &region);

        //void process_chunk_ONT(const std::vector<std::tuple<std::string,std::string>>& chunk,  hts_idx_t* idx, bam_hdr_t* h, samFile* fp, faidx_t *fai);
        std::tuple<uint32_t, uint32_t, uint32_t> findMostOccurringCopyNumber(const std::vector<std::tuple<std::string, std::vector<Interval>, std::string>>& cluster);
        std::tuple<uint32_t, uint32_t, uint32_t> findMedianCopyNumber(const std::vector<std::pair<std::string, std::vector<Interval>>>& cluster);

        std::vector<std::pair<uint32_t, uint32_t>> cut_read_in_TR_region(const  uint32_t reference_start,  uint32_t* cigar_data, size_t cigar_length,
                                                                        const std::vector<std::pair<uint32_t,uint32_t> > &tandem_runs);
        //void update_feature_vector(std::vector<vecf>& region_features, char* &cut_read, const std::vector<Interval>& path);
        void update_feature_vector(arma::mat& region_features, char* &cut_read, const std::vector<Interval>& path);
        std::vector<vcfRecordInfoReads> process_chunk_reads(const std::vector<size_t>& locus_indices, samFile* fp, bam_hdr_t* h,
                                                            hts_idx_t* idx, faidx_t* fai, std::string & cut_reads_fasta, BGZF* molecule_file = nullptr,
                                                            std::vector<std::vector<tandemtwister::SomaticHaplotype>>* somatic_haplotypes = nullptr);
        bool find_mosaic_repeats(std::vector<std::vector<tandemtwister::SomaticHaplotype>>& parts);
        
        void cluster_by_features(bool one_copy, 
                                        std::vector<std::tuple<std::string, std::vector<Interval>, uint8_t>>& reads_intervals, 
                                        std::vector<std::vector<std::tuple<std::string, std::vector<Interval>, std::string>>>  & clusters, 
                                        std::vector<std::pair<std::string, std::vector<Interval>>>& noise_cluster, 
                                        arma::mat &region_features, 
                                        uint16_t motif_size,
                                        const arma::mat &extra_features = arma::mat());
        // Motif genotyper functions
        std::vector<Interval> findBestPath(std::string &seq, std::vector<std::string> &motifs, 
                                            uint16_t matchScore, int16_t mismatchPenalty, int16_t gapPenalty, const std::vector<uint16_t> &lcp);
     
        // abPOA functions (CLR/ONT): align a read to the consensus and get the read features from this alignment
        struct AlignResult {
            std::string aligned_ref;
            std::string aligned_read;
            int32_t score;
        };
        AlignResult alignToClosestConsensus(const std::vector<std::string>& consensus_seqs, const std::string& read,
                                            const AlignmentScores& scores, int32_t min_score, int& best_idx);

        struct RealignFeatures {
            std::vector<Interval> intervals;
            double cut_read_length;
            uint32_t CN_total;
            double path_purity;
            double path_total_score;
            std::unordered_map<std::string, uint16_t> motif_occurences;
        };
        RealignFeatures deriveFeaturesFromConsensusAlignment(const std::string& consensus, const std::vector<Interval>& consensus_path,
                                                             const AlignResult& alignment, const std::vector<std::string>& motifs);

        std::vector<Interval> findLongestTandemRun(const std::vector<Interval>& intervals, const uint16_t motif_size);
        std::vector<std::vector<Interval>> findAllTandemRuns(const std::vector<Interval>& intervals, const std::vector<std::string>& motifs, const std::string& sequence);
        bool IsMotifRun(const std::vector<Interval> & intervals, const std::vector<uint16_t>& motif_lengths); //, const unsigned int motif_size
        
 // local phasing functions (LocalPhasing.cpp)
        void collectFlankMismatches(bam1_t* read, const std::string& window_ref, uint32_t window_start,
                                    uint32_t tr_start, uint32_t tr_end, ReadSnvObservations& observations);
        std::vector<double> localPhaseScores(const std::vector<ReadSnvObservations>& observations, const std::string& region);

        // homopolymer model (HomopolymerModel.cpp)
        bool homopolymerObservation(const bam1_t* read, int64_t run_start, int64_t run_end, const std::string& context, int64_t context_start, HomopolymerRead& observation);
        void genotypeHomopolymers(std::vector<vcfRecordInfoReads>& records);
        void collectEmbeddedHomopolymers(vcfRecordInfoReads& record, const regionResult& region_results, const std::vector<bam1_t*>& locus_reads,
                                         int64_t reference_start, const std::string& context, int64_t context_start, bool one_copy);
        std::string applyHomopolymerChange(const std::string& reference_seq, char base, int32_t change);

        // stutter model (StutterModel.cpp)
        void genotypeStutter(std::vector<vcfRecordInfoReads>& records);

        // phasing functions 
        std::tuple<std::vector<std::vector<uint32_t>>, std::vector<uint32_t>> runDBSCAN(const arma::mat &features_matrix_stdandarized,float eps, uint16_t minPts);
        void cluster_reads(arma::mat &region_features,std::vector<std::tuple<std::string,std::vector<Interval>,uint8_t>> &reads_intervals,
                                                            std::vector<std::vector<std::tuple<std::string,std::vector<Interval>,std::string>>> &final_clusters ,
                                                            std::vector<std::pair<std::string,std::vector<Interval>>> & noise_cluster,
                                                            uint16_t motif_length,
                                                            const arma::mat &extra_features = arma::mat());
        arma::mat standardizeMatrix(arma::mat mmatrix);
        std::vector<uint32_t> removeOutlierReadsZScore(const arma::mat &data, float zThreshold, uint16_t columnIdx);
        float calculateFeatureMeanInCluster(const std::vector<uint32_t>& cluster, const arma::mat &region_features, uint16_t dataIndex);


};

#endif /* TandemTwister_hpp */