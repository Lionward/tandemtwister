# Changelog

All notable changes to TandemTwister. The full notes of each version are on the [releases page](https://github.com/Lionward/TandemTwister/releases).

## [Unreleased]

### Added
- TandemTwister can be installed with pip on Linux and Mac: `pip install tandemtwister`.

## [v0.8.3]

### Fixed
- v0.8.2 did not compile, because the changes to a header file were missing. Everything listed under v0.8.2 is in this version.

## [v0.8.2]

Does not compile, use v0.8.3.

### Fixed
- The homopolymer model (`-hpm`) could make a run of one base inside a repeat too short or too long if another run is close to it, because the errors of the other run were counted too (e.g. 9 `A` became 7, although no read has 7). The run is now counted in the read itself. This changes some genotypes of ONT and CLR reads in the germline mode.

## [v0.8.1]

### Added
- The VCF says where a model changed an allele. `STM`, `STM_LEN` and `STM_DP`: the stutter model (`-stm`) made two alleles one, with the posterior, and the length and the reads of the two alleles before. `HPM_RUNS`: the homopolymer model (`-hpm`) set the length of a run of one base inside the repeat, e.g. `A14>15`. The fields are only written at these loci; everything else in the VCF is identical to v0.7.0.

### Fixed
- v0.8.0 did not compile, because the changes to two header files were missing. Everything listed under v0.8.0 is in this version.

## [v0.8.0]

Does not compile, use v0.8.1.

### Added
- `-rs`: the allele, the bases, the motif positions and the methylation of each read, as more columns in the table of `-mol`. ProleTRact 2.2.0 draws its read view from it. The VCF, and the table without `-rs`, are identical to v0.7.0.

### Fixed
- TandemTwister compiles again on ARM processors, for example Macs with an Apple chip. v0.7.0 stopped with `use of undeclared identifier 'kShortLimit'`.

## [v0.7.0]

### Added
- Stutter model (`-stm`, on by default for ONT/CLR in the germline mode): the heterozygous calls of repeats with a motif of 2 bp or more are tested again with a read length model learned from the sample itself. A homozygous locus whose stutter reads were split into a second cluster is now called homozygous.
- The homopolymer model (`-hpm`) also sets the length of the runs of one base of at least 9 bp inside other repeats (e.g. the poly-A of an Alu element in a VNTR), in the germline mode. The reads of such a run are phased by their cluster, and the called length replaces the length of the run in the consensus of each allele.

### Changed
- Faster: the reads are aligned to the abPOA consensus with AVX2 (8 or 16 cells at once) if the CPU has it, and each read is aligned to each consensus only once (before: a score pass and then a second alignment to the closest consensus). The genotypes are identical. The CPU is checked at the start, so the same binary still runs without AVX2.
- The homopolymer model and the stutter model are explained in [HOMOPOLYMER.md](HOMOPOLYMER.md) and [STUTTER.md](STUTTER.md), the README has a short summary of each.
- The error profile of the homopolymer model has one bin per 2 bp of run length (before: < 12, 12-17 and >= 18 bp), and the prior of the allele lengths is symmetric. Both fix a bias to alleles that were called 1 bp too short or too long.

## [v0.6.0]

### Added
- New somatic mode: each haplotype is tested for reads with another length than sequencing errors can explain. The error rates are learned from the sample itself. The mosaic repeats are in `<output>.somatic.tsv.gz`, the error rates in `<output>.error_model.tsv`. Still experimental. See [SOMATIC.md](SOMATIC.md).
- Reads with the wrong haplotype tag are a second kind of error in this test (status `like_other_copy` and `uneven_copies`).
- Options of the somatic mode: `-nm` (normal sample), `-bg` (tables of other people), `-em` (error model of another run), `-sp` (largest p-value), `-sbq` (minimum base quality).
- `-mol`: table with one row for each read, also in the germline mode.

### Changed
- The VCF of the somatic mode has only the two inherited alleles. The records of the germline mode are identical to v0.5.0.
- The homopolymer model (`-hpm`) also sets the inherited alleles in the VCF of the somatic mode (ONT/CLR), and local phasing (`-lp`) is on there without `-btg 1`. The test for mosaic repeats uses neither of them.

### Fixed
- macOS: no crash any more with CRAM files and two or more threads (`-t`). The threads had too little stack memory to decode CRAM.

## [v0.5.0]

### Added
- Homopolymer model (`-hpm`, on by default for germline ONT/CLR): homopolymers are genotyped from the length change of each read and an error profile that is learned from the sample itself with expectation-maximization, using the HP tags (`-btg 1`) or the flank SNV phase (`-lp`). See [Homopolymer Genotyping](README.md#homopolymer-genotyping).
- INFO field `HPM`: posterior of a homopolymer genotype under the model (ranks the calls, not calibrated).

### Changed
- Homopolymer alleles are the reference with the called length change. All other repeats are genotyped as in v0.4.4; with `-hpm false` the records are identical to v0.4.4.

## [v0.4.4]

### Changed
- HiFi (CCS) reads without HP tags: local phasing (`-lp`) is now on by default, with a 20 kb window on each side.

### Fixed
- HiFi (CCS) reads: the allele of a cluster is the most common read sequence of the most common length, not the first read with the most common copy number (that read could carry a sequencing error).

## [v0.4.3]

### Changed
- Faster: 37% shorter run time by default and 57% shorter with `-btg 1`. The VCF records are identical to v0.4.2.
- The reads of neighbouring loci are read in one sorted pass per block of loci instead of one index query per locus.
- CRAM input: only the fields TandemTwister uses are decoded, the tags only with `-btg` or `-meth`, no MD/NM rebuild.
- Faster motif search in the reads (start propagation instead of a traceback matrix).

## [v0.4.2]

### Fixed
- Male samples (`-s 1`): repeats in the pseudoautosomal regions of chrX and chrY are genotyped with two alleles (GRCh37, GRCh38, T2T-CHM13).
- `make test` works again; it genotypes the example regions in `test/` and checks the result.

## [v0.4.1]

### Added
- Long expansions: reads that the aligner soft-clips at the repeat are cut at the flank found in the clipped part; reads much longer than the found allele can form the second allele.
- INFO field `NOT_SPANNING`: reads that end inside the repeat (not used for the genotype).
- Option `-maxR`: at most 200 reads per region in the germline mode, chosen at random and the same in every run (`-maxR 0` uses all reads).
- Native build on macOS (Apple Silicon); DBSCAN is now part of TandemTwister, so `mlpack` and `cereal` are not needed anymore (`armadillo` is).

### Fixed
- `DP` had a different order than `CN` and `GT`.
- Homozygous regions with 4–6 reads could get a second allele with 0 copies; two alleles of ONT/CLR regions with 4 reads were merged.
- `CN` could be 0 for an allele with reads.
- chrX/chrY of male samples: a division by zero with one allele, and the longer instead of the larger cluster was reported.
- Assembly mode: wrong `CN` and missing `UNIT_LENGTH_AVG`.
- Runs in the same output folder overwrote each other's temporary file; failed threads, truncated BAM files and write errors ended with exit code 0; the output folder was not created; invalid `-sepv`, `-nls`, `-nlv` were not checked; a memory leak and an access behind the end of a read.
- Wrong defaults in the README and the help.

## [v0.4.0]

### Added
- Local phasing with the SNVs in the flanks (`-lp`, `-lpw`, `-lpwt`), on by default for germline ONT/CLR.
- CpG methylation of each allele (`-meth`, `-mflank`) with the FORMAT fields `MF`, `MC`, `MR`.

### Fixed
- VCF `POS` was one base too far right (since v0.1.0).
- Loci without reads were written as `1/1`, now `./.`.
- Header changes did not rebuild the object files.

## [v0.3.0]

### Added
- abPOA consensus alleles for ONT and CLR reads (`-abpoa`, `-abpoa_cons`); abPOA is a new dependency.
- The HP values of different phase blocks are matched in the phased mode (`-btg 1`).

### Fixed
- `GT` of heterozygous calls pointed to a copy of the reference in `ALT`; `ALT` now has only the alleles that differ from the reference.
- Reads without HP tag took the HP value of the read before them.

### Removed
- The read-based correction (`-cor`, `-crs`, `-crv`).

## [v0.2.0]

### Changed
- Multithreading instead of multiprocessing: about 70% less memory.

### Fixed
- The version shown on the command line.

## [v0.1.0]

- First release: genotyping of tandem repeats from long reads (CLR, CCS, ONT) and aligned assemblies, haplotype-resolved, with noise correction for short motifs in noisy reads.

[v0.8.3]: https://github.com/Lionward/TandemTwister/compare/v0.8.2...v0.8.3
[v0.8.2]: https://github.com/Lionward/TandemTwister/compare/v0.8.1...v0.8.2
[v0.8.1]: https://github.com/Lionward/TandemTwister/compare/v0.8.0...v0.8.1
[v0.8.0]: https://github.com/Lionward/TandemTwister/compare/v0.7.0...v0.8.0
[v0.7.0]: https://github.com/Lionward/TandemTwister/compare/v0.6.0...v0.7.0
[v0.6.0]: https://github.com/Lionward/TandemTwister/compare/v0.5.0...v0.6.0
[v0.5.0]: https://github.com/Lionward/TandemTwister/compare/v0.4.4...v0.5.0
[v0.4.4]: https://github.com/Lionward/TandemTwister/compare/v0.4.3...v0.4.4
[v0.4.3]: https://github.com/Lionward/TandemTwister/compare/v0.4.2...v0.4.3
[v0.4.2]: https://github.com/Lionward/TandemTwister/compare/v0.4.1...v0.4.2
[v0.4.1]: https://github.com/Lionward/TandemTwister/compare/v0.4.0...v0.4.1
[v0.4.0]: https://github.com/Lionward/TandemTwister/compare/v0.3.0...v0.4.0
[v0.3.0]: https://github.com/Lionward/TandemTwister/compare/v0.2.0...v0.3.0
[v0.2.0]: https://github.com/Lionward/TandemTwister/compare/v0.1.0...v0.2.0
[v0.1.0]: https://github.com/Lionward/TandemTwister/releases/tag/v0.1.0
