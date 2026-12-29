# Stutter model

[Back to the README](README.md)

Many reads of a short tandem repeat are one motif shorter or longer than their allele (stutter), and long reads (ONT, CLR) add small length errors of their own. At a homozygous locus these reads can end up in a second cluster, and the locus is then called heterozygous, with a second allele one motif away from the real one (e.g. 21/22 copies of `CA` where both haplotypes have 21). Since v0.7.0 TandemTwister tests every such call again with a model of the read lengths.

The model only decides **if there are one or two alleles**. The lengths of homopolymers and of the runs of one base inside the alleles are set by the [homopolymer model](HOMOPOLYMER.md).

## How to activate it

- **ONT and CLR reads: nothing to do.** The model is on by default (`-stm true`) in the germline mode. It needs no phase and no HP tags.
- **Genotype many loci in one run.** Like the homopolymer model, it is learned from all loci of the run together; with less than 200 loci a generic profile is used.
- **CCS (HiFi) reads:** off by default because it is not tested with them yet. Switch it on with `-stm true`.
- **Switch it off** with `-stm false`; the clusters are then used as they are (as in v0.6.0).
- It is not used in the somatic mode, which looks for more than two alleles on purpose (see [SOMATIC.md](SOMATIC.md)).

## Options

| Option | Use |
|---|---|
| `-stm, --stutter_model` | Switch the model on or off (Default: true for CLR/ONT reads in the germline mode, false for CCS) |

## Output

A locus that the model calls homozygous has the same allele twice: the sequence is the consensus of the cluster that explains the reads better, and all reads of both clusters are counted for it (`DP`). Heterozygous loci that the model keeps are not changed.

Since v0.8.1 the VCF says where this happened. These INFO fields are only written at the loci that the model changed:

| Field | Meaning |
|---|---|
| `STM` | Posterior of the homozygous genotype under the model |
| `STM_LEN` | Length in bp of the two alleles before, the kept one first |
| `STM_DP` | Reads of the two alleles before, in the same order |

E.g. `STM=0.978;STM_LEN=36,34;STM_DP=29,7`: the reads were split into an allele of 36 bp (29 reads) and one of 34 bp (7 reads), and the locus is now homozygous with 36 bp.

The log shows what the model learned, e.g. `Stutter model: 16297 loci, heterozygous share 0.835, 311 of 2251 tested heterozygous loci are homozygous, reads with the exact length (2 bp motif, 30-44 bp, no run of 4 bp) 0.687`. The last number is the share of reads without any length error in the cleanest group of repeats, so it shows how much stutter and noise the reads of the sample have.

## How it works

1. **One number per read.** The length of each cut read of the locus. The cut reads and the consensus of each cluster start at the same base, so a read can be compared with each allele: (read length) − (allele length) is the length error of the read if it comes from that allele.
2. **Error profile.** The probability that a read is 0, ±1, ±2, ... bp off (−20 to +20 bp). It depends on the smallest motif of the locus (2, 3, 4, 5, 6, 7 or more bp), on the length of the allele (9 steps from < 20 bp to ≥ 200 bp) and on the longest run of one base in the alleles (7 steps from < 4 bp to ≥ 15 bp), because long reads lose and gain bases mostly in such runs. It is not symmetric, so it learns that stutter reads are more often one motif shorter than longer.
3. **Three genotypes.** Only the two alleles of the clusters are tested, if they are at most 2 motifs apart: homozygous for the first allele, homozygous for the second allele, or heterozygous with each read from either allele.
4. **Learned from the sample itself.** The error profile and the share of heterozygous loci are learned from all loci with a motif of 2 bp or more, with expectation-maximization (10 rounds, a few seconds), after all loci are done.
5. **Call.** If the two homozygous genotypes together are more likely than the heterozygous one, the locus is homozygous for the allele that explains the reads better.

## Together with the homopolymer model

The [homopolymer model](HOMOPOLYMER.md) runs first, the stutter model after it. They don't correct the same thing twice:

| | Homopolymer model | Stutter model |
|---|---|---|
| Repeats | Homopolymers, and runs of one base of at least 9 bp inside other repeats | Repeats with a motif of 2 bp or more |
| One number per read | Length change of the run, between two anchors outside it | Length of the whole cut read |
| Decides | The length of the run on each allele | If the two alleles are really one |
| Changes | The allele lengths | Heterozygous to homozygous (one allele is copied to both) |

- Homopolymers (1 bp motifs) are skipped by the stutter model.
- When the stutter model runs, the runs of one base inside the alleles already have their called length. Two alleles that only differed by such a run are then already the same. If the model merges two alleles, it copies one of them, so the run keeps the length the homopolymer model called.
- The longest run of one base is only used to pick the error profile (reads of alleles with long runs have more ±1 and ±2 bp errors); the model does not change it.

## Limits

- It only turns heterozygous calls into homozygous ones. A heterozygous locus that was called homozygous is not changed.
- Alleles more than 2 motifs apart are not tested, and homopolymers (1 bp motifs) are left to the homopolymer model.
- A real heterozygous locus with very few reads of one allele can be called homozygous. This happens most often for very long alleles (several hundred bp), where one motif is small next to the length errors of the reads.
- Loci with more than two alleles (clusters) are not changed.
- Tested with ONT reads only.
