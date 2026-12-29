

#include "include/TandemTwister.hpp"


template<typename T>
T TandemTwister::getArg(const std::unordered_map<std::string, std::string>& args, const std::string& shortArg, const std::string& longArg, T defaultValue) {
    if (args.find(shortArg) != args.end()) {
        return static_cast<T>(std::stod(args.at(shortArg)));
    }
    else if (args.find(longArg) != args.end()) {
        return static_cast<T>(std::stod(args.at(longArg)));
    }
    else {
        return defaultValue;
    }
}

template<>

std::string TandemTwister::getArg<std::string>(const std::unordered_map<std::string, std::string>& args, const std::string& shortArg, const std::string& longArg, std::string defaultValue) {
    if (args.find(shortArg) != args.end()) {
        return args.at(shortArg);
    }
    else if (args.find(longArg) != args.end()) {
        return args.at(longArg);
    }
    else {
        return defaultValue;
    }
}

template<>
bool TandemTwister::getArg<bool>(const std::unordered_map<std::string, std::string>& args, const std::string& shortArg, const std::string& longArg, bool defaultValue) {
    if (args.find(shortArg) != args.end()) {
        return args.at(shortArg) == "true" || args.at(shortArg) == "1";
    }
    else if (args.find(longArg) != args.end()) {
        return args.at(longArg) == "true" || args.at(longArg) == "1";
    }
    else {
        return defaultValue;
    }
}




TandemTwister::TandemTwister(int argc, char *argv[]) {

    args = parseCommandLine(argc, argv);
    if (args.find("-h") != args.end() || args.find("--help") != args.end()) {
        printUsage(args);
        exit(0);
    }
    if (args.find("-b") != args.end() || args.find("--bam") != args.end()) {
        try {
            input_bam = args.at("-b");
        }
        catch (const std::out_of_range& oor) {
            input_bam = args.at("--bam");
        }
    }
    else {
        std::cerr << "Error: Missing input bam file" << std::endl;
        printUsage(args);
        exit(1);
    }

    if (args.find("-r") != args.end() || args.find("--ref") != args.end()) {
        try {
            input_reference = args.at("-r");
        }
        catch (const std::out_of_range& oor) {
            input_reference = args.at("--ref");
        }
    }
    else {
        std::cerr << "Error: Missing input reference file" << std::endl;
        printUsage(args);
        exit(1);
    }
    this->input_reference_fai = input_reference+".fai";

    if (args.find("-m") != args.end() || args.find("--motif_file") != args.end()) {
        try {
            region_file = args.at("-m");
        }
        catch (const std::out_of_range& oor) {
            region_file = args.at("--motif_file");
        }
    }
    else {
        std::cerr << "Error: Missing input motif file" << std::endl;
        printUsage(args);
        exit(1);
    }
    if (args.find("-s") !=   args.end() || args.find("--sex") != args.end()){
        try {
            sample_sex = std::stoi(args.at("-s"));

        }
        catch(const std::out_of_range& oor){
            sample_sex = std::stoi(args.at("--sex"));
        }
        if (sample_sex != 1 && sample_sex != 0){
            std::cerr << "Eroor: sample_sex should be either 0 or 1" << std::endl;
        }
    }
    else {
        std::cerr << "Error: Missing input sample sex" << std::endl;
        printUsage(args);
        exit(1);
    }
    std::string tmp_var = "";
    if (args.find("-o") != args.end() || args.find("--output_file") != args.end()) {
        try {
            tmp_var = args.at("-o");
        }
        catch (const std::out_of_range& oor) {
            tmp_var = args.at("--output_file");
        }
        // needed for the output folder (it is created if it does not exist) and the name of the cut reads file
        this->output_file = tmp_var;
        this->output_file_vcf = tmp_var +".vcf.gz";
        
    }
    else {
        std::cerr << "Error: Missing output file" << std::endl;
        printUsage(args);
        exit(1);
    }
    if (args.find("--somatic") != args.end() || args.find("--germline") != args.end()) {
        if (args.find("--somatic") != args.end() && args.find("--germline") != args.end()) {
            std::cerr << "Error: Please specify either somatic or germline analysis" << std::endl;
            printUsage(args);
            exit(1);
        }
        if (args.find("--somatic") != args.end()) {
            this->analysis_type = "somatic";
        }
        else {
            this->analysis_type = "germline";
        }
    }
    else if (args.find("--assembly") != args.end() && args.find("--germline") == args.end() && args.find("--somatic") == args.end()) {
        this->analysis_type = "assembly";
    }
    else {
        std::cerr << "Error: Missing type of analysis" << std::endl;
        printUsage(args);
        exit(1);
    }


    this->padding = getArg<uint16_t>(args,"-pad","--padding", 0);
    this->sampleName =  getArg<std::string>(args, "-sn", "--sample", "sample");
    
    // the rest of the arguments are optional
    this->reads_type = getArg<std::string>(args, "-rt", "--reads_type", "CCS");
    // allow for only CCS , ONT and CLR reads as value for reads_type
    if (reads_type != "CCS" && reads_type != "ONT" && reads_type != "CLR") {
        std::cerr << "Error: reads_type should be either CCS, ONT or CLR" << std::endl;
        printUsage(args);
        exit(1);
    }
    this->verbose = getArg<uint16_t>(args, "-v", "--verbose", 0);


   




    this->match_score = getArg<uint16_t>(args, "-ms", "--match_score", 10);
    this->mismatch_score = getArg<int16_t>(args, "-mp", "--mismatch_penalty", -1);
    this->gap_score = getArg<int16_t>(args, "-gp", "--gap_penalty", -3);
    this->num_threads = getArg<uint32_t>(args, "-t", "--threads", 1);
    this->minReadsInRegion = getArg<uint16_t>(args, "-minR", "--minReadsInRegion", 4);
    this->bamIsTagged = getArg<bool>(args, "-btg", "--bamIsTagged", false);
    this->quality_score = getArg<uint16_t>(args, "-qs", "--quality_score", 10);
    if (this->quality_score > 60 ) {
        std::cerr << "Error: quality score should be less than 60, it is capped at 60" << std::endl;
        this->quality_score = 60;
    }
    if (this->num_threads < 1){
        std::cerr  << "Error: number of threads should be bigger than 0" << std::endl;
    }
 
    size_t pos = this->output_file.find_last_of("/"); 
    this->output_path = (pos != std::string::npos) ? this->output_file.substr(0, pos + 1) : "";

    // check if the output directory exists and create it if it does not 
    if (!this->output_path.empty() && !std::filesystem::exists(this->output_path)) {
        // the return value is false for a path with "/" at the end, also if the folder was created
        std::error_code directory_error;
        std::filesystem::create_directories(this->output_path, directory_error);
        if (!std::filesystem::is_directory(this->output_path)) {
            std::cerr << "Error: could not create directory " << this->output_path << std::endl;
            exit(1);
        }
    }



    //std::ofstream outfile(this->output_file);
    //this->outfile = std::move(outfile);
    
    if (!openFile(this->input_bam) || !openFile(this->input_reference) || !openFile(this->region_file)) {
        std::cerr << "Error: could not open one of the input files" << std::endl;
        exit(1);
    }
    if (this->analysis_type == "somatic" || this->analysis_type == "germline") {
        if (this->analysis_type == "somatic") {
            this->manual_reclustering = true;
            this->somatic = true;
        }
        else {
            this->manual_reclustering = true;
            this->somatic = false;
        }
        // germline: 200 reads are more than enough for two alleles, somatic: every read counts for the rare alleles
        this->max_reads = getArg<uint32_t>(args, "-maxR", "--maxReadsInRegion", this->somatic ? 0 : 200);
        this->start_eps_str = getArg<float>(args, "-seps", "--start_eps_str", 0.2);
        if (this->start_eps_str < 0 ) {
            through_error(args,"Error: start_eps should be bigger than 0");
        }
        this->start_eps_vntr = getArg<float>(args, "-sepv", "--start_eps_vntr", 0.2);
        if (this->start_eps_vntr < 0) {
            through_error(args,"Error: start_eps should be bigger than 0");
        }

        this->minPts_vntr = getArg<uint16_t>(args, "-minPV", "--minPts_vntr", 2);
        
        this->noise_limit_vntr = getArg<float>(args, "-nlv", "--noise_limit_vntr", 0.3);
        if (this->noise_limit_vntr < 0 || this->noise_limit_vntr > 1) {
            through_error(args,"Error: noise_limit_vntr should be between 0 and 1");
        }
        this->cluster_iter = getArg<uint16_t>(args, "-ci", "--cluster_iter", 40);
        this->cluster_iter = this->cluster_iter == 0 ? 1 : this->cluster_iter;
        // abPOA is on by default for CLR and ONT reads (it is not used for CCS reads also if it is set)
        this->use_abpoa = getArg<bool>(args, "-abpoa", "--use_abpoa", (reads_type == "CLR" || reads_type == "ONT"));
        // local phasing with the SNVs in the flanks, the phase is one extra column for the clustering (LocalPhasing.cpp)
        // on by default for ONT and CLR in the germline mode: without HP tags it removes most of the stutter alleles of the STRs.
        // for CCS it is on when the bam has no HP tags (-btg 0): there it removes most of the
        // false second alleles, and with HP tags it changes nothing but takes time.
        // in the somatic mode it is on without HP tags, for all reads. it only sets the inherited alleles of the VCF, the test for mosaic repeats does not use it
        const bool is_ccs = reads_type != "CLR" && reads_type != "ONT";
        this->local_phasing = getArg<bool>(args, "-lp", "--local_phasing", !this->bamIsTagged || (!is_ccs && !this->somatic));
        this->local_phasing_window = getArg<uint32_t>(args, "-lpw", "--local_phasing_window", is_ccs ? 20000 : 10000); // a window longer than the CCS reads doesn't find more SNVs
        this->local_phasing_weight = getArg<float>(args, "-lpwt", "--local_phasing_weight", 4.0);
        if (this->local_phasing_weight < 0) {
            through_error(args,"Error: the weight of the local phasing should be positive");
        }
        // homopolymer model: the alleles of 1 bp motifs come from the length change of each read and an error profile that is
        // learned from the sample itself (HomopolymerModel.cpp), not from the consensus. on by default for ONT and CLR,
        // where the reads get the length of homopolymers wrong most often. it needs phased reads (-btg 1 or -lp), so in the
        // somatic mode it is off if both are off. I tested it only with ONT reads.
        // in the somatic mode it only sets the two inherited alleles of the VCF, the test for mosaic repeats does not use it
        this->homopolymer_model = getArg<bool>(args, "-hpm", "--homopolymer_model", !is_ccs && (!this->somatic || this->bamIsTagged || this->local_phasing));
        // stutter model: the heterozygous calls of the loci with a motif of 2 bp or more are tested again with the length of each
        // read and an error profile that is learned from the sample itself (StutterModel.cpp). on by default for ONT and CLR, where
        // stutter and the length errors of the reads split homozygous loci most often. only in the germline mode, the somatic mode
        // looks for more than two alleles on purpose. I tested it only with ONT reads.
        this->stutter_model = !this->somatic && getArg<bool>(args, "-stm", "--stutter_model", !is_ccs);
        this->abpoa_max_cons = getArg<int>(args, "-abpoa_cons", "--abpoa_max_cons", 2);
        if (this->abpoa_max_cons < 1) {
            this->abpoa_max_cons = 1;
        }
        if (this->abpoa_max_cons > 2) {
            this->abpoa_max_cons = 2;
        }
        this->keep_cut_sequence = getArg<bool>(args, "-kcr", "--keepCutReads", false);
        this->write_read_sequences = getArg<bool>(args, "-rs", "--readSequences", false);
        this->write_molecules = getArg<bool>(args, "-mol", "--molecules", false) || this->write_read_sequences; // -rs are more columns of this table
        if (this->somatic) {
            this->error_model_file = getArg<std::string>(args, "-em", "--error_model", "");
            this->normal_file = getArg<std::string>(args, "-nm", "--normal", "");
            std::istringstream files(getArg<std::string>(args, "-bg", "--background", ""));
            for (std::string file; std::getline(files, file, ',');) {
                this->background_files.push_back(file);
            }
            this->somatic_options.max_p = getArg<double>(args, "-sp", "--somatic_p", this->somatic_options.max_p);
            // ONT reads with a low quality in the repeat make most of the errors that come back in every run
            this->somatic_options.min_base_quality = this->reads_type == "CCS" ? 15 : 20;
            this->somatic_options.min_base_quality = getArg<double>(args, "-sbq", "--somatic_base_quality", this->somatic_options.min_base_quality);
            if (this->somatic_options.max_p <= 0 || this->somatic_options.max_p > 1) {
                through_error(args,"Error: the p-value limit of the somatic mode should be between 0 and 1");
            }
            if (this->reads_type != "CCS") {
                spdlog::warn("The somatic mode is experimental for ONT and CLR reads: many calls are sequencing errors that come back in every run");
            }
        }
        // methylation needs the MM/ML tags of the reads, so it is off by default
        this->methylation = getArg<bool>(args, "-meth", "--methylation", false);
        this->meth_flank = getArg<uint32_t>(args, "-mflank", "--meth_flank", 0);
        this->remove_outliers_zscore = getArg<bool>(args, "-roz", "--removeOutliersZscore", false);
        this->refineTrRegions = getArg<bool>(args, "-rtr", "--refineTrRegions", false);
        this->minPts_frac = getArg<float>(args, "-minPF", "--minPts_frac", 0.12);
        this->min_match_ratio_l = getArg<double>(args, "-mml", "--min_match_ratio_l", 0.5);
        this->min_match_ratio_s = getArg<double>(args, "-mms", "--min_match_ratio_s", 0);
        this->minReadsInCluster = 0.1; // this is redundant with the minPts_frac (remove later)
        if (reads_type != "CCS"){
            this->motif_threashold_size =4;
            this-> tanCon = getArg<uint16_t>(args, "-tanCon", "--tandem_run_threshold", 1);
            this->noise_limit_str = getArg<float>(args, "-nls", "--noise_limit_str", 0.2);
        }
        else{
            this->motif_threashold_size = 3;
            this-> tanCon = getArg<uint16_t>(args, "-tanCon", "--tandem_run_threshold", 1);
            this->noise_limit_str = getArg<float>(args, "-nls", "--noise_limit_str", 0.4);
        }
        if (this->noise_limit_str < 0 || this->noise_limit_str > 1) {
            through_error(args,"Error: noise_limit_str should be between 0 and 1");
        }
        if (this->min_match_ratio_l < 0 || this->min_match_ratio_l > 1) {
            through_error(args,"Error: min_match_ratio should be between 0 and 1");
        }
        


        this->TR_regions = regions_not_grouped(region_file);
        this->num_threads = this->num_threads > TR_regions.size() ? TR_regions.size(): this->num_threads;

    }
    else {
        this->min_match_ratio_l = getArg<double>(args, "-mml", "--min_match_ratio_l", 0.5);
        //this->outfile << "region\tmotif\tCN_assembly\tCN_ref\tmotif_ids" << std::endl;
        this->TR_regions_by_chr = regions_grouped_by_chr(region_file,accepted_chromosome_names);
        this->num_threads = this->num_threads > TR_regions_by_chr.size() ? TR_regions_by_chr.size(): this->num_threads;
        this->keep_cut_sequence = getArg<bool>(args, "-kcr", "--keepCutReads", false);
    }

    
    if (this->keep_cut_sequence == true){
        std::string outputFileCutReads = output_path + "cut_reads_" + this->sampleName  + "_" + output_file.substr(output_path.size()) + ".fasta";
        std::ofstream outfile_cutReads(outputFileCutReads);
        this->outfile_cutReads = std::move(outfile_cutReads);
    
    }
    createVcfHeader();

}



// define the destructor
TandemTwister::~TandemTwister() {
    if (this->fp != NULL) {
        sam_close(this->fp);
    }
    if (this->h != NULL) {
        bam_hdr_destroy(this->h);
    }
    if (this->idx != NULL) {
        hts_idx_destroy(this->idx);
    }
    if (this->fai != NULL) {
        fai_destroy(this->fai);
    }

}


