# Homopolymer model

[Back to the README](README.md)

Long reads, above all ONT and CLR, get the length of a homopolymer (a run of one base, e.g. `AAAAAAAAAAAAAAA`) wrong very often, mostly by 1 bp and more often too short than too long. The consensus of the reads of a haplotype is then often 1 bp off as well, and the two haplotypes of a homozygous locus get different lengths. Since v0.5.0 TandemTwister genotypes homopolymers with a model of these length errors. Since v0.7.0 the same model also sets the length of the runs of one base of at least 9 bp inside other repeats (e.g. the poly-A of an Alu element in a VNTR), where the consensus has the same problem.

The model sets **lengths**. For the question whether a repeat with a longer motif has one or two alleles, see the [stutter model](STUTTER.md).

## How to activate it

- **ONT and CLR reads: nothing to do.** The model is on by default (`-hpm true`), also in the somatic mode.
- **The reads need a phase**, and TandemTwister finds it on its own in one of two ways:
  - with a haplotagged BAM/CRAM (HP and PS tags, e.g. from WhatsHap or LongPhase) run with `-btg 1`. This gives the best results;
  - without HP tags the phase comes from the SNVs in the flanks of each homopolymer (`-lp`, on by default for ONT and CLR). Don't switch `-lp` off when you use the model without `-btg 1`.
- **Genotype many loci in one run.** The model is learned from all homopolymer loci and runs of the run together. With less than 200 of them (e.g. one small region) it can't be learned reliably and a generic profile is used instead. A genome-wide catalog has thousands of homopolymers; if you split a large catalog into jobs, keep the homopolymers of a sample in one job, or split by chromosome rather than into small pieces.
- **CCS (HiFi) reads:** the model is off by default because it is not tested with them yet. Switch it on with `-hpm true`.
- **Switch it off** with `-hpm false`; homopolymers are then genotyped like all other repeats (as in v0.4.4).
- In the somatic mode it is only used for the two inherited alleles of homopolymer loci in the VCF, not for runs inside other repeats and not to find mosaic repeats (see [SOMATIC.md](SOMATIC.md)).

## Example

ONT, haplotagged BAM, the model is on by default:

```bash
tandemtwister germline -b sample.haplotagged.bam -r GRCh38.fa -m catalog.bed -o sample -s 0 -sn sample -rt ONT -btg 1 -t 16
```

## Options

| Option | Use |
|---|---|
| `-hpm, --homopolymer_model` | Switch the model on or off (Default: true for CLR/ONT reads, false for CCS) |
| `-btg, --bamIsTagged` | Use the HP tags of a haplotagged BAM/CRAM as the phase (`-btg 1`, best results) |
| `-lp, --local_phasing` | Phase the reads with the SNVs in the flanks if there are no HP tags (Default: true for CLR/ONT) |

## Output

| Where | What changes |
|---|---|
| Homopolymer loci | The two alleles are the reference with the called length change. The INFO field `HPM` is the posterior of the genotype |
| Runs of at least 9 bp inside other repeats | Only the length of the run in each allele can change, the rest of the allele is the consensus as before. These loci have no `HPM`. Since v0.8.1 the INFO field `HPM_RUNS` has the changed runs of each allele, e.g. `A14>15,.`: 14 A in the consensus of allele 1 became 15 A, and allele 2 did not change |

`HPM` ranks the calls (higher is more often right), but it is not a calibrated probability: it is too high.

## How it works

1. **One number per read.** For each read the length change of the homopolymer against the reference is measured between two anchors, 5 bp outside the run on each side: (read bases between the anchors) − (reference bases between the anchors). Every insertion and deletion between the anchors counts, also the 1 bp ones, and it doesn't matter where the aligner put them. For each read the lowest base quality in the run and its haplotype (HP tag or flank SNV phase) are kept too.
2. **Error profile.** The probability that a read of an allele is 0, ±1, ±2, ... bp off. It depends on the length of the run in the reference (in steps of 2 bp, because the reads lose more bases the longer the run is) and on the base quality of the read, and it is not symmetric, so it can learn the deletion bias of ONT.
3. **Genotype likelihood.** For each possible pair of allele lengths (−12 to +12 bp around the reference), the reads of one haplotype come from one allele and the reads of the other haplotype from the other allele; unphased reads can come from either one. A prior gives the share of each allele length and of heterozygous loci. The prior is symmetric (an allele 1 bp longer than the reference is as common as one 1 bp shorter), so the deletion bias of the reads is learned by the error profile and not taken for shorter alleles.
4. **Learned from the sample itself.** The error profile, the share of each allele length and the share of heterozygous loci are not set by hand and not trained beforehand: after all loci of the run are done, TandemTwister learns them from the reads of all homopolymer loci together with expectation-maximization (8 rounds, a few seconds). A new chemistry or basecaller needs no new model.
5. **Call.** Each homopolymer gets the genotype with the highest posterior. The alleles are the reference with the length change. On chrX and chrY of male samples (`-s 1`, outside the pseudoautosomal regions) only one allele is called.
6. **Runs inside other repeats.** In every locus with a longer motif, each run of one base of at least 9 bp in the reference is one more locus of the model. Since v0.8.2 its length is counted in the read itself, where the 3 bases on each side of the run are the same as in the reference; the anchors are only used if the run is not found this way. Between the anchors there can be a part of another run, and its errors would be counted too. Its reads are phased by the cluster (allele) they belong to, so it needs no HP tags. The called length replaces the length of the run in the consensus of each allele; the run is found there by the 8 bases on each side of it. If these bases are found more than once (e.g. in every copy of a VNTR) or not at all, the allele is left as it is.

## Together with the stutter model

The homopolymer model runs first, the [stutter model](STUTTER.md) after it. Nothing is corrected twice:

- Homopolymers (1 bp motifs) are only genotyped by the homopolymer model; the stutter model skips them.
- In a repeat with a longer motif, the homopolymer model writes the called length of each run into the alleles. The stutter model then only decides if the two alleles are really one. If it merges them, it copies one of the two alleles, so the run keeps the length the homopolymer model called.

## Limits

- At some loci all reads are 1 bp off in the same direction, on both strands. The reads can't tell this apart from a real 1 bp allele, so some homopolymers with the reference length are still called 1 bp off. Homopolymer genotypes from long reads remain less reliable than those of other repeats.
- Runs longer than about 20 bp are still often 1 bp off: the reads of such runs are too noisy to tell the exact length.
- A run that is repeated in every copy of a VNTR can't be placed in the consensus and keeps the consensus length.
- Without any phase (no HP tags and no SNVs in the flanks) the model calls too many heterozygous homopolymers.
- Tested with ONT reads only.
