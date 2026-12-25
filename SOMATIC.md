# Somatic mode

[Back to the README](README.md)

The somatic mode finds **mosaic repeats**: repeats that have another length in some of the cells than the inherited one.

## What you need

One sample is enough. A normal sample or samples of other people are optional.

| You have | How to run it |
|---|---|
| One sample, whole genome | No extra option. The inherited length is the most common length of each of the two copies. |
| A tumour and a normal sample of the same person | Run the normal sample first, then the tumour with `-nm`. This is better than the tumour alone, because a change that is in most tumour cells looks like the inherited length without the normal sample. |
| Targeted data (only a few regions) | Add `-bg` with the tables of healthy people that were sequenced with the same kit. A few regions are not enough to learn the sequencing errors. |

For good results:

- **Use a phased BAM file** (HP tags, e.g. from WhatsHap or LongPhase) with `-btg 1`. Without tags, the two copies can only be separated by their lengths, and more repeats can't be tested.
- **Each copy needs at least 10 reads.** This is about 30x for a whole genome.
- **Use PacBio HiFi reads if you can.** The mode is experimental for ONT and CLR reads.

## Examples

```bash
# one sample
tandemtwister somatic -b sample.bam -r ref.fa -m repeats.bed -o sample -sn sample -rt CCS -s 0 -btg 1 -t 8

# tumour and normal: run the normal sample first, then the tumour
tandemtwister somatic -b normal.bam -r ref.fa -m repeats.bed -o normal -sn normal -rt CCS -s 0 -btg 1 -t 8
tandemtwister somatic -b tumour.bam -r ref.fa -m repeats.bed -o tumour -sn tumour -rt CCS -s 0 -btg 1 -t 8 -nm normal.somatic.tsv.gz -em normal.error_model.tsv
```

## Options

All of them are optional.

| Option | Use |
|---|---|
| `-nm, --normal` | Somatic table of the normal sample of the same person |
| `-bg, --background` | Somatic tables of other healthy people, separated by commas (same technology and kit, 4 people are enough). Repeats that vary in everybody are then called less often |
| `-em, --error_model` | Error model of another run with the same technology, for targeted data also with the same kit |
| `-sp, --somatic_p` | Largest p-value of a mosaic repeat (Default: 0.001) |
| `-sbq, --somatic_base_quality` | Minimum mean base quality of the repeat in a read (Default: 15 for CCS, 20 for CLR/ONT) |

## Output

| File | Content |
|---|---|
| `<output>.somatic.tsv.gz` | The result: one row for each copy of each repeat |
| `<output>.vcf.gz` | The two inherited alleles, not the mosaic ones |
| `<output>.error_model.tsv` | The learned sequencing errors, for `-em` |

To see only the mosaic repeats:

```bash
gzip -dc sample.somatic.tsv.gz | awk -F'\t' 'NR == 1 || $6 == "mosaic"'
```

### Columns

The most important columns of `<output>.somatic.tsv.gz`:

| Column | Meaning |
|---|---|
| `status` | `mosaic`, `not_mosaic`, or why there is no clear answer (see [Status](#status)) |
| `inherited_length` | Inherited length of this copy in bp |
| `direction` | Are the changed reads `longer` or `shorter`? |
| `changed_reads` | Number of reads with the new length |
| `fraction` | Part of the reads of this copy with the new length. `fraction_low` and `fraction_high` are the 95% interval |
| `p`, `q` | p-value, and the same corrected for the number of tested repeats (false discovery rate). Calls with a small `q` are the most certain ones |
| `lengths` | All lengths with their number of reads, e.g. `81:10,99:5` = 10 reads with 81 bp and 5 with 99 bp |

### Status

| Status | Meaning |
|---|---|
| `mosaic` | More reads have a new length than errors can explain |
| `not_mosaic` | Errors can explain all changed reads |
| **Not tested** | |
| `few_reads` | Less than 10 reads of this copy |
| `not_phased` | The reads could not be separated into the two copies |
| `high_depth` | Far more reads than usual, so they probably come from several places of the genome |
| `no_model` | Not enough data to know the errors of such a repeat, mostly for very long alleles |
| `no_normal` | The normal sample has not enough reads here (only with `-nm`) |
| **Changed reads, but probably not mosaic** | |
| `in_normal` | The normal sample has the new length as well (only with `-nm`) |
| `like_other_copy` | The new length is the length of the other copy: the reads can have the wrong haplotype tag |
| `uneven_copies` | One copy has far more reads than the other: the reads of both copies are probably mixed |
| `both_copies` | Both copies have the same new length: a wrong tag or a typical error (only CLR/ONT) |
| `irregular` | Many reads have lengths that don't differ by whole motifs: errors (only CLR/ONT) |

## How it works

1. The reads are separated into the two inherited copies.
2. TandemTwister learns from all repeats of the run how often sequencing errors change the length. This depends on the motif size, the length of the repeat, and the size and direction of the change. It also learns how often reads have the wrong haplotype tag.
3. A copy is called mosaic if it has more reads with a new length than these errors can explain.

The column `phasing` shows how the reads were separated: `HP` (haplotype tags), `length` (two clearly different lengths), `close` (two lengths less than 3 motifs apart), `same` (both copies have the same length), `haploid` (only one copy, e.g. chrX of a male sample) or `none`.

For ONT and CLR reads, the homopolymer model (`-hpm`) sets the two inherited alleles of homopolymers in the VCF. It is not used to find mosaic repeats: these are compared with the most common length of the reads, because ONT reads of a homopolymer can all be wrong by the same 1 bp. So `inherited_length` can differ a bit from the length in the VCF, mostly by 1 bp.

Local phasing (`-lp`) is on by default for reads without `-btg 1`. It makes the two inherited alleles in the VCF better, but the test for mosaic repeats does not use it. So it does not replace the haplotype tags.
