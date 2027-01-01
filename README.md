<a name="readme-top"></a>

<br />
<div align="center">
 <img width="443" alt="grafik" src="https://raw.githubusercontent.com/Lionward/tandemtwister/main/logo_tandemtwister.svg">
</div>
<br />
<div align="center">

  <p>TandemTwister is a fast tool for tandem repeat genotyping!</p>
  
  <p>
    <a href="https://anaconda.org/bioconda/tandemtwister">
      <img src="https://img.shields.io/conda/vn/bioconda/tandemtwister?label=conda%20%7C%20bioconda&logo=anaconda" alt="Conda Version" />
    </a>
  </p>
  
  <p>
    ·
    <a href="https://github.com/Lionward/TandemTwister/issues">Report Bug</a>
    ·
    <a href="https://github.com/Lionward/TandemTwister/pulls">Request Feature</a>
  </p>
</div>


## Table of Contents
- [Introducing TandemTwister](#introducing-tandemtwister)
- [Key features](#key-features)
- [Visualization Tool: ProleTRact](#visualization-tool-proletract)
- [Tandem Repeat Catalogs](#tandem-repeat-catalogs)
- [Installation](#installation)
- [Usage](#usage)
  - [Required Input](#required-input)
  - [Global Options](#global-options)
  - [Dynamic Programming Alignment Parameters](#dynamic-programming-alignment-parameters)
  - [Germline & Somatic Analysis Options](#germline--somatic-analysis-options)
  - [Help](#help)
  - [Example](#example)
- [Homopolymer Genotyping](#homopolymer-genotyping)
- [Stutter Model](#stutter-model)
- [VCF INFO and FORMAT Field Descriptions](#vcf-info-and-format-field-descriptions)
- [Example Output](#example-output)
- [Test data](#test-data)
- [Contributions](#contributions)
- [Upcoming Features](#upcoming-features)
- [Acknowledgements](#acknowledgements)



## Introducing TandemTwister 

<p style="font-family: Arial, sans-serif; font-size: 1.1em; line-height: 1.6; color: #333; margin: 1em 0;">
  TandemTwister is a user-friendly tool for genotyping tandem repeats that can handle
  long-read data from various technologies — like <strong>CLR</strong>, <strong>CCS</strong>,
  and ONT — as well as <strong>Somatic</strong> and <strong>aligned genomes</strong> as input.
</p>


## Key features
1. Versatile Compatibility: TandemTwister supports long-read sequencing data from CLR, CCS, and ONT technologies, ensuring adaptability to diverse genomic datasets.

2. Phasing Capabilities: The tool incorporates phasing algorithm, by leveraging distinctive features within TR regions.

3. Consensus Alleles for Noisy Reads: for CLR and ONT reads, TandemTwister builds each allele with abPOA from all reads of the haplotype cluster instead of using a single read, so the sequencing errors of single reads don't end up in the reported alleles.

4. Speed and Scalability: Optimized for efficiency, TandemTwister supports multi-processing and can complete genotyping analyses for approximately 1.2 Mio regions in under 20 minutes using 32 threads. The loci are processed in blocks of neighbouring loci whose reads are read in one sorted pass, so a read that covers several loci is decompressed only once. On CPUs with AVX2 (most x86 CPUs since 2013) the reads are aligned to the consensus with SIMD instructions, 8 or 16 cells of the alignment matrix at once; the same binary falls back to the plain alignment on other CPUs (e.g. Apple Silicon), with the same results.

5. Homopolymer Model: homopolymers (1 bp repeats), and runs of one base of at least 9 bp inside other repeats, are genotyped with a read length model that TandemTwister learns from each sample itself, so the frequent ±1 bp length errors of ONT and CLR reads don't end up in the genotypes. No training and no model file are needed (see <a href="https://github.com/Lionward/tandemtwister/blob/main/HOMOPOLYMER.md">HOMOPOLYMER.md</a>).

6. Stutter Model: a homozygous short tandem repeat whose stutter reads (one motif shorter or longer) were split into a second cluster is found with a read length model, also learned from each sample itself, and called homozygous (see <a href="https://github.com/Lionward/tandemtwister/blob/main/STUTTER.md">STUTTER.md</a>).
## Visualization Tool: ProleTRact

TandemTwister comes with a companion visualization tool, [**ProleTRact**](https://github.com/Lionward/ProleTRact), which enables interactive exploration and visualization of genotyped tandem repeats. After running TandemTwister, you can use PRoleTRact to visulize the regions you're analyzing.  
- For more information and usage instructions, visit the [ProleTRact repository](https://github.com/Lionward/ProleTRact).


    

## Tandem Repeat Catalogs

For comprehensive tandem repeat analyses, the following resources provide curated TR catalogs and annotations:

1. **[TRcompDB v1.0](https://zenodo.org/records/13263615)**: A global reference of tandem repeat variation with motif sets and TR annotations from 360 long-read assemblies. Available for GRCh38 and T2T-CHM13 reference genomes in VCF and TSV formats.

2. **[STRchive](https://strchive.org/loci/)**: A catalog of 75 disease-associated tandem repeat loci with detailed annotations including motif sequences, genomic positions, and disease associations. Compatible with multiple TR genotyping tools and available for hg19, hg38, and T2T-CHM13.

3. **[Project Adotto Tandem-Repeat Regions](https://zenodo.org/records/13987414)**: A catalog of tandem-repeat regions in human genomes, provided as BED format files with annotations for tandem repeat analysis.

<!-- Installation -->
##  Installation

**TandemTwister** can be installed via conda/bioconda (recommended), with pip or built from source.

### Option 1: Install via Conda/Bioconda (Recommended)

The easiest way to install TandemTwister is through conda/bioconda:

```bash
mamba install bioconda::tandemtwister
```

### Option 2: Install with pip

```bash
pip install tandemtwister
```

For Linux (x86_64 and ARM) and Mac (Apple chip, macOS 14 or newer). The libraries are built into the program, so conda is not needed. Files are read from the disk, not from web addresses.

### Option 3: Build from Source

Follow these steps to build **TandemTwister** from source.

### 1. Clone the repository
```bash
git clone https://github.com/Lionward/TandemTwist.git
cd TandemTwister
```

### 2. Create and activate a Conda (recommended: Mamba) environment
```bash
mamba create -n TandemTwist
mamba activate TandemTwist
```

### 3. Install dependencies
  
Please ensure that you have these tools installed and available in your PATH before proceeding with the build process.

> **Tip:** All dependencies can be installed using _mamba_ for speed, but regular _conda_ also works.

> **Note:**  
> Before building TandemTwister, please ensure all required tools are installed and available in your`PATH`.
```bash
mamba install -c conda-forge libdeflate=1.22
mamba install bioconda::htslib=1.22.1
mamba install -c conda-forge armadillo
mamba install make=4.4.1
mamba install gxx=14.3.0   # only on Linux
mamba install spdlog=1.15.3
mamba install bioconda::abpoa=1.5.7
mamba install -c conda-forge zlib
```

> **macOS (Apple Silicon and Intel):** the same commands work, only without `gxx`: the build uses Apple's own compiler (`xcode-select --install`). All dependencies in one command:
> ```bash
> mamba create -n tandemtwister -c conda-forge -c bioconda htslib=1.22.1 armadillo spdlog=1.15.3 abpoa=1.5.7 zlib make
> ```

> **Note:** the abPOA headers are already in `src/include/abpoa/` (the bioconda package of abpoa only contains the library `libabpoa.a`).

### 4. Build and install TandemTwister

To install TandemTwister in `/usr/local/bin`:
```bash
make install
```
If you only want to build the executable in the current directory, just use:
```bash
make
```

<!-- Usage -->
## Usage

Run `tandemtwister` from an activated environment using the command-first interface:

```bash
./tandemtwister [global options] <command> [command options]
```

**Commands**
- `germline` – Genotype germline tandem repeats from long-read alignments.
- `somatic` – Profile somatic tandem-repeat expansions from long-read alignments.
- `assembly` – Genotype tandem repeats from aligned genome or assembly input.


### Required Input

<ol>
  <li>
    <strong>Command</strong>
    <ul>
      <li><code>germline</code> / <code>somatic</code> / <code>assembly</code>: Selects the analysis workflow.</li>
      <li><p><span style="color: #e6b800; font-size: 1.3em;">&#9888;&#65039;</span> <strong>Warning:</strong> <em>The somatic mode is tested for PacBio HiFi whole genomes. For ONT it is experimental: many of its calls are ONT errors that come back in every run, so check them with HiFi reads.</em></p></li>
    </ul>
  </li>
  <li>
    <strong>Arguments</strong>
    <ul>
      <li><code>-b, --bam</code> &nbsp; Path to the BAM or CRAM file of the aligned reads to the reference genome (indexed). For CRAM, only the read fields TandemTwister uses are decoded (no tags unless <code>-btg</code> or <code>-meth</code> is set, no MD/NM rebuild); the calls are the same.</li>
      <li><code>-r, --ref</code> &nbsp; Path to the input reference file (e.g., .fa/.fna).</li>
      <li><code>-m, --motif_file</code> &nbsp; Path to the file containing reference coordinates and motif sequence (BED/TSV/CSV).</li>
      <li><code>-o, --output_file</code> &nbsp; Output file containing region, motif, hap1 and hap2 copy numbers.</li>
      <li><code>-s, --sex</code> &nbsp; Sample sex (0 = female, 1 = male). Males get one allele on chrX and chrY, but two in the pseudoautosomal regions at the chromosome ends (known for GRCh37, GRCh38 and T2T-CHM13).</li>
      <li><code>-sn, --sample</code> &nbsp; Name of the sample.</li>
      <li><code>-rt, --reads_type</code> &nbsp; Type of reads (Default: CCS).</li>
      <li><code>-bt, --bam_type</code> &nbsp; Type of BAM file (e.g., reads or assembly).</li>
       <li><code>-t, --threads</code>: Number of threads to use (Default: 1)</li>
    </ul>
  </li>
</ol>


### Global Options

- <code>-v, --verbose</code> &nbsp; Verbosity level (0 = error, 1 = critical, 2 = info, 3 = debug).
- <code>-h, --help</code> &nbsp; Display global help (or command-specific help when issued after a command).
- <code>--version</code> &nbsp; Print version information and exit.


### Dynamic Programming Alignment Parameters

<ul>
  <li><code>-mml, --min_match_ratio_l</code>: Minimum match ratio for long motifs (Default: 0.5)</li>
</ul>


### Germline &amp; Somatic Analysis Options


#### Read Extraction Parameters
<ul>
  <li><code>-pad, --padding</code>: Padding around the STR region to extract reads (Default: 0)</li>
  <li><code>-kcr, --keepCutReads</code>: Keep cut reads (Default: false)</li>
  <li><code>-mol, --molecules</code>: Write a table with one row for each read at a region to <code>&lt;output&gt;.molecules.tsv.gz</code> (Default: false). The regions are not sorted, but the rows of one region stay together. Columns: region, motifs, read, status, length of the repeat in bp, minimal length (for reads that end inside the repeat), number of motifs, motif path (e.g. <code>0x12,1x1</code>), HP tag, PS tag, local phase, strand, mapping quality, mean base quality in the repeat and read length. Status: <code>spanning</code> and <code>clipped_spanning</code> reads have a length; the others are not used: <code>ends_in_repeat</code>, <code>partial</code>, <code>low_mapq</code>, <code>not_sampled</code> (<code>-maxR</code>), <code>secondary</code>, <code>supplementary</code>, <code>duplicate</code>, <code>qc_fail</code>, <code>not_cut</code></li>
  <li><code>-rs, --readSequences</code>: Add what a read view needs to the table of <code>-mol</code> (and turn it on), for example to look at the reads in <a href="https://github.com/Lionward/ProleTRact">ProleTRact</a> (Default: false). The VCF does not change. Six more columns: <code>allele</code> (the allele of the VCF record that the read supports, in the order of <code>CN</code>: <code>1</code>, <code>2</code>, or <code>1,2</code> if all reads support one allele; <code>.</code> if the read was not used, or for homopolymers with <code>-hpm</code>), <code>sequence</code> (the bases of the read in the repeat, with the base in front of it like <code>REF</code> and <code>ALT</code>), <code>spans</code> (position of each motif in the sequence, like <code>SP</code>), <code>side</code>, <code>methylation</code> and <code>cpgs</code> (like <code>MF</code> and <code>MC</code>, only with <code>-meth</code>). Reads that end inside the repeat have only the bases in the repeat, without the base in front of it; <code>side</code> is the border they reach (<code>left</code> or <code>right</code>), and their motifs are in the motif path. The table is much larger with long repeats, so use it for a panel of repeats and not for a whole genome.</li>
  <li><code>-minR, --minReadsInRegion</code>: Minimum number of reads that should span the region (Default: 4)</li>
  <li><code>-maxR, --maxReadsInRegion</code>: Maximum number of reads used per region. If a region has more reads, a random sample is used (the same one in every run), 0 uses all reads (Default: 200 for germline, 0 for somatic)</li>
  <li><code>-btg, --bamIsTagged</code>: Reads in BAM are phased (Default: false). The HP tags are only compared inside one phase block (PS tag): if the reads of a region come from more than one phase block, the HP values of the blocks are matched by the read lengths. Reads without HP tag are put to the HP cluster with the closest median read length.</li>
  <li><code>-qs, --quality_score</code>: Minimum quality score for a read to be considered (Default: 10, Max: 60)</li>
  </ul>


#### Somatic Mode (only <code>somatic</code>)

The somatic mode finds **mosaic repeats**: repeats that have another length in some of the cells than the inherited one. One sample is enough, a normal sample (`-nm`) is optional. Use a phased BAM file with `-btg 1`:

```bash
tandemtwister somatic -b sample.bam -r ref.fa -m repeats.bed -o sample -sn sample -rt CCS -s 0 -btg 1 -t 8
```

The mosaic repeats are in `sample.somatic.tsv.gz`, the VCF has the two inherited alleles. **See [SOMATIC.md](https://github.com/Lionward/tandemtwister/blob/main/SOMATIC.md)** for tumour and normal samples, targeted data, all options and the columns of the table.

#### Correction Parameters
<div style="margin-left:2em">
  <p>The read-based correction (<code>-cor, --correct</code>, <code>-crs, --consensus_ratio_str</code>, <code>-crv, --consensus_ratio_vntr</code>) was removed in v0.3.0. For CLR/ONT reads the alleles are now built with abPOA (see Clustering Parameters).</p>

  <p><strong>Reference-based Correction Parameters</strong></p>
  <ul>
    <li><code>-rtr, --refineTrRegions</code>: Refine the coordinates of tandem repeat regions using the reference genome (Default: false)</li>
    <li><code>-tanCon, --tandem_run_threshold</code>: Maximum number of bases for merging tandem-repeat runs during reference-based refinement (Default: 1)</li>
  </ul>
</div>


#### Clustering Parameters
<ul>
  <li><code>-seps, --start_eps_str</code>: Start radian for clustering in STR regions (Default: 0.2)</li>
  <li><code>-sepv, --start_eps_vntr</code>: Start radian for clustering in VNTR regions (Default: 0.2)</li>
  <li><code>-minPF, --minPts_frac</code>: Min fraction of reads that should be in one cluster (Default: 0.12)</li>
  <li><code>-nls, --noise_limit_str</code>: Noise limit for clustering in STR regions (Default: 0.4 for CCS, 0.2 for CLR/ONT)</li>
  <li><code>-nlv, --noise_limit_vntr</code>: Noise limit for clustering in VNTR regions (Default: 0.3)</li>
  <li><code>-ci, --cluster_iter</code>: Number of iterations for clustering (Default: 40)</li>
  <li><code>-roz, --removeOutliersZscore</code>: Remove outlier reads for phasing based on Z-score (Default: false)</li>
  <li><code>-abpoa, --use_abpoa</code>: Build the alleles with abPOA (partial order alignment) from all reads of a cluster instead of using one read of the cluster as the allele. Only used for CLR/ONT reads (CLR/ONT Default: true)</li>
  <li><code>-abpoa_cons, --abpoa_max_cons</code>: Number of abPOA consensus sequences built from all reads of a region before the clustering, 1 or 2 (Default: 2)</li>
  <li><code>-lp, --local_phasing</code>: Phase the reads of each region with the heterozygous SNVs in the flanks of the tandem repeat and use the phase of each read as one more feature for the clustering. Stutter reads of the long reads come from both haplotypes and a real second allele only from one, so the clustering can tell them apart also without HP tags. Only used when the reads are clustered by their features (not with <code>-btg 1</code> in regions with HP tags). Regions with less than 2 SNVs in the flanks are clustered as before. Switch it off with <code>-lp false</code> (Default: true without <code>-btg 1</code>. With <code>-btg 1</code>: true for <code>germline</code> with CLR/ONT reads, false otherwise)</li>
  <li><code>-lpw, --local_phasing_window</code>: Size of each flank for the local phasing in bp (Default: 20000 for CCS, 10000 for CLR/ONT)</li>
  <li><code>-lpwt, --local_phasing_weight</code>: Weight of the phase in the clustering, the other features are standardized (Default: 4.0)</li>
  <li><code>-hpm, --homopolymer_model</code>: Genotype homopolymers (1 bp motifs), and runs of one base of at least 9 bp inside other repeats (germline mode), with a read length model that is learned from the sample itself, instead of the consensus of the reads (see <a href="https://github.com/Lionward/tandemtwister/blob/main/HOMOPOLYMER.md">HOMOPOLYMER.md</a>). Switch it off with <code>-hpm false</code> (Default: true for CLR/ONT reads, false for CCS)</li>
  <li><code>-stm, --stutter_model</code>: Test the heterozygous calls of repeats with a motif of 2 bp or more again with a read length model that is learned from the sample itself. A locus whose reads are better explained by one of its two alleles (the second cluster was only stutter) is called homozygous (see <a href="https://github.com/Lionward/tandemtwister/blob/main/STUTTER.md">STUTTER.md</a>). Only in the germline mode. Switch it off with <code>-stm false</code> (Default: true for CLR/ONT reads, false for CCS)</li>
</ul>

<p><strong>Homopolymers (<code>-hpm</code>):</strong> 1 bp repeats are genotyped with their own model, see <a href="https://github.com/Lionward/tandemtwister/blob/main/HOMOPOLYMER.md">HOMOPOLYMER.md</a>.</p>

<p><strong>How abPOA is used (CLR/ONT):</strong> all cut reads of a region are first assembled with abPOA into up to two consensus sequences. Each read is aligned to the closest consensus and the read features for the clustering (length, copy number, purity, score, motif occurrences) are taken from this alignment. After the clustering, each cluster is assembled again with abPOA only from its own reads, and this consensus is the reported allele (sequence, copy number and motif path). Each read is aligned to every consensus once, with AVX2 if the CPU has it, and the alignment of the closest one is kept. With phased reads (<code>-btg 1</code>) the clusters come from the HP tags, so the first consensus of all reads is skipped and only the consensus of each cluster is built (faster, same genotypes).</p>


#### Methylation Parameters
<ul>
  <li><code>-meth, --methylation</code>: Report the CpG methylation (5mC) of each allele in the VCF (fields <code>MF</code>, <code>MC</code>, <code>MR</code>). The reads need base modification tags (<code>MM</code>/<code>ML</code>, e.g. from dorado or from PacBio with 5mC calling) (Default: false)</li>
  <li><code>-mflank, --meth_flank</code>: Number of read bases on each side of the TR that are also used for the methylation, e.g. to include the CpGs next to a short STR (Default: 0)</li>
</ul>

<p><strong>How the methylation is computed:</strong> for each read, the 5mC calls (<code>C+m</code>) are read from the <code>MM</code>/<code>ML</code> tags with htslib. Only Cs in a CpG of the read are used, the other modifications (e.g. 5hmC <code>C+h</code> or 6mA <code>A+a</code>) are skipped. The window is the same part of the read that is cut for the genotyping (plus <code>--meth_flank</code> bases on each side). The calls of all reads of a haplotype cluster are pooled: <code>MF</code> is the mean 5mC probability of all CpG calls of the allele, <code>MC</code> the number of CpG calls (CpGs x reads) and <code>MR</code> the number of reads with at least one CpG call. With <code>.</code> mode in the <code>MM</code> tag a CpG that is not listed counts as unmethylated, with <code>?</code> mode it is not used. Both alleles are always written (same order as <code>CN</code>), also for homozygous loci, because the two haplotypes can have the same sequence but a different methylation (e.g. imprinted loci); this is most useful with phased reads (<code>-btg 1</code>).</p>


### Help
<ul>
  <li><code>tandemtwister --help</code>: Show the global overview with available commands and options.</li>
  <li><code>tandemtwister &lt;command&gt; --help</code>: Show command-specific options (e.g., <code>tandemtwister germline --help</code>).</li>
</ul>


### Example
<pre><code>
tandemtwister germline \
  -b sample.bam \
  -m motifs.bed \
  -r reference.fna \
  -o output.txt \
  -s 1 \
  -sn SampleName \
  -rt CCS \
  -t 4
</code></pre>


## Homopolymer Genotyping

Long reads, above all ONT and CLR, often get the length of a homopolymer (e.g. `AAAAAAAAAAAAAAA`) wrong by 1 bp. Since v0.5.0 TandemTwister genotypes homopolymers with a model of these length errors that it learns from each sample itself, and since v0.7.0 the same model also sets the length of the runs of one base of at least 9 bp inside other repeats. It is on by default for ONT and CLR reads (`-hpm`); a haplotagged BAM/CRAM with `-btg 1` gives the best results. **See [HOMOPOLYMER.md](https://github.com/Lionward/tandemtwister/blob/main/HOMOPOLYMER.md)** for how to use it, how it works and its limits.

## Stutter Model

Stutter reads (one motif shorter or longer than their allele) can form a second cluster at a homozygous short tandem repeat, which is then called heterozygous. Since v0.7.0 TandemTwister tests every such call again with a model of the read lengths that it learns from each sample itself, and calls the locus homozygous if one allele explains the reads better. It is on by default for ONT and CLR reads in the germline mode (`-stm`). **See [STUTTER.md](https://github.com/Lionward/tandemtwister/blob/main/STUTTER.md)** for how it works, how it works together with the homopolymer model, and its limits.

## VCF INFO and FORMAT Field Descriptions

`QUAL` is **not** a Phred score. It is a coverage value between 0 and 1: the number of used reads / 20, at most 1. `FILTER` is `LOWQUAL` if less than 8 reads support the alleles. `DP`, `CN`, `MI` and `SP` have the same allele order; a locus with only one allele has one value in `DP`, `MI` and `SP`.

<table>
  <thead>
    <tr>
      <th>Field</th>
      <th>Type</th>
      <th>Description</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td><code>REF_SPAN</code></td>
      <td>INFO</td>
      <td>Span intervals of the tandem repeat (TR) on the reference sequence.</td>
    </tr>
    <tr>
      <td><code>MOTIF_IDs_REF</code></td>
      <td>INFO</td>
      <td>Motif IDs for the reference sequence, representing identifiers for each unique motif in the reference.</td>
    </tr>
    <tr>
      <td><code>CN_ref</code></td>
      <td>INFO</td>
      <td>Number of repeat units (copy number) for the tandem repeat region in the reference sequence.</td>
    </tr>
    <tr>
      <td><code>HPM</code></td>
      <td>INFO</td>
      <td>Only for homopolymers genotyped with <code>-hpm</code>: the posterior of the genotype under the homopolymer model. Higher values are more often right, but it is not a calibrated probability (it is too high).</td>
    </tr>
    <tr>
      <td><code>HPM_RUNS</code></td>
      <td>INFO</td>
      <td>Runs of one base inside the repeat whose length was set by the homopolymer model (<code>-hpm</code>), for the two alleles in the order of <code>CN</code>. <code>A14&gt;15,.</code>: a run of 14 A in the consensus of allele 1 has 15 A in the VCF, allele 2 did not change. Two runs in one allele are joined with <code>&amp;</code>. Only written if a run changed.</td>
    </tr>
    <tr>
      <td><code>STM</code></td>
      <td>INFO</td>
      <td>Only if the stutter model (<code>-stm</code>) made two alleles one: the posterior of the homozygous genotype under the model.</td>
    </tr>
    <tr>
      <td><code>STM_LEN</code></td>
      <td>INFO</td>
      <td>Length in bp of the two alleles before the stutter model made them one. The first one was kept.</td>
    </tr>
    <tr>
      <td><code>STM_DP</code></td>
      <td>INFO</td>
      <td>Number of reads of these two alleles, in the same order as <code>STM_LEN</code>.</td>
    </tr>
    <tr>
      <td><code>NOT_SPANNING</code></td>
      <td>INFO</td>
      <td>Number of reads that are cut off inside the repeat. They are not used for the genotype, but an allele may be longer than reported. Only written if there are such reads.</td>
    </tr>
    <tr>
      <td><code>CN</code></td>
      <td>FORMAT</td>
      <td>Copy number of the TR for each called allele in the sample.</td>
    </tr>
    <tr>
      <td><code>MI</code></td>
      <td>FORMAT</td>
      <td>Motif IDs for the haplotype(s) of each allele in the sample.</td>
    </tr>
    <tr>
      <td><code>SP</code></td>
      <td>FORMAT</td>
      <td>Span of the TR for each allele.</td>
    </tr>
    <tr>
      <td><code>DP</code></td>
      <td>FORMAT</td>
      <td>Number of reads supporting each allele.</td>
    </tr>
    <tr>
      <td><code>MF</code></td>
      <td>FORMAT</td>
      <td>Mean 5mC probability of the CpGs in the TR for each allele (same order as <code>CN</code>, <code>.</code> if no CpG was called). Only with <code>-meth</code>.</td>
    </tr>
    <tr>
      <td><code>MC</code></td>
      <td>FORMAT</td>
      <td>Number of CpG calls (CpGs x reads) used for <code>MF</code> for each allele. Only with <code>-meth</code>.</td>
    </tr>
    <tr>
      <td><code>MR</code></td>
      <td>FORMAT</td>
      <td>Number of reads with at least one CpG call used for <code>MF</code> for each allele. Only with <code>-meth</code>.</td>
    </tr>
    <tr>
      <td><code>GT</code></td>
      <td>FORMAT</td>
      <td>Genotype; indicates which alleles are present for this sample (e.g., <code>0/1</code>).</td>
    </tr>
  </tbody>
</table>


## Example Output

Below is an example of the output in VCF format:

<pre><code>
chr1    60637   chr1:60636-60665        ATTGTAAAGTCAAACAATTATAAGTCAAAC  ATTGTAAAGTCAAACAATTATAAGTCAAAC,ATTGTAAAGTCAAACAATTATAAGTCAAAC   1       PASS    TR_type=VNTR;MOTIFS=AATTATAAGTCAAA,AATTATAAGTCAAAC,AATTGTAAGTCAAAC,ATTGTAAAGTCAAAC,TTGTAAAGTCAAAC;UNIT_LENGTH_AVG=14;MOTIF_IDs_REF=3_1;REF_SPAN=(1-15)_(16-30);CN_ref=2 GT:CN:MI:DP:SP  0/0:2,2:3_1:31:(1-15)_(16-30)
</code></pre>





## Test data

The test data is available in the test folder. The test data is in the form of a bam file, a reference file, and a motif file. The motif file is in the form of a bed file. The test data can be used to test the TandemTwister tool.

Run the following command to test the tool:

```bash
make test
```


## Contributions

We welcome contributions from the community! If you find any issues or have suggestions for improvement, please [open an issue](https://github.com/Lionward/tandemtwister/issues) or create a pull request.


## Citation

If you use TandemTwister in your research or analysis, please cite our work as follows:

> **TandemTwister: Scalable genotyping and advanced visualization of tandem repeats**  
> Al Raei LW, Ghareghani M, Moeinzadeh H, Vingron M  
> bioRxiv 2026.01.28.702315; doi: [https://doi.org/10.64898/2026.01.28.702315](https://doi.org/10.64898/2026.01.28.702315)  
> [Preprint](https://www.biorxiv.org/content/10.64898/2026.01.28.702315v1) | [GitHub Repository](https://github.com/Lionward/tandemtwister)

Thank you for acknowledging TandemTwister in your work!


## Upcoming Features


1. **Methylation per Motif:** the CpG methylation of each allele is already reported with <code>-meth</code>, next is the methylation of each motif span (<code>SP</code>), e.g. to report the CGG units and an AGG interruption separately.

2. **Add Trio-analysis mode** for better genotyping results in Trio samples.


## Acknowledgements

We would like to express our appreciation to the IT team at Max Planck Institute for Molecular Genetics for their support with technical aspects related to this project.

<!-- Anchor for Bottom of the README -->

<a name="readme-bottom"></a>

