# tandemtwister_v.0.8.1

## See Where a Model Changed an Allele

**Use this version instead of v0.8.0, which does not compile.** v0.8.1 has everything that was announced for v0.8.0, and it writes to the VCF where the stutter model or the homopolymer model changed an allele.

---

## What Changed

### Fixed: v0.8.0 did not compile

**Problem:** The changes to two header files were missing in v0.8.0. The compiler stopped with `no member named 'write_read_sequences'`.

**Fix:** The files are included.

### New: the VCF shows what the models changed

**Problem:** Since v0.7.0, two models can change an allele of ONT and CLR reads after the reads are clustered. The VCF had only the result, so a changed genotype could not be told from an unchanged one.

**Fix:** Four INFO fields. They are only written at the loci that a model changed:

| Field | Meaning | Example |
|---|---|---|
| `STM` | The stutter model (`-stm`) made two alleles one: posterior of the homozygous genotype | `0.978` |
| `STM_LEN` | Length in bp of the two alleles before, the kept one first | `36,34` |
| `STM_DP` | Reads of the two alleles before | `29,7` |
| `HPM_RUNS` | The homopolymer model (`-hpm`) set the length of a run of one base inside the repeat, for allele 1 and allele 2 | `A14>15,.` |

In a test with 800 repeats of an ONT sample, the stutter model changed 9 and the homopolymer model 23.

### New option `-rs`: the sequence of each read (announced for v0.8.0)

**Problem:** The VCF shows the alleles, but not the reads they come from. The table of the reads (`-mol`) has the length of each read, but not its sequence and not the allele it was used for.

**Fix:** With `-rs true`, the table `<output>.molecules.tsv.gz` has six more columns:

| Column | Meaning |
|---|---|
| `allele` | The allele in the VCF that the read was used for: `1`, `2`, or `1,2` if there is only one allele. `.` if it was used for none |
| `sequence` | The bases of the read in the repeat, with the base before it, as in REF and ALT. A read that ends inside the repeat has only its bases in the repeat |
| `spans` | The position of each motif copy, as in `SP` of the VCF |
| `side` | For a read that ends inside the repeat: the border that it reaches (`left` or `right`) |
| `methylation` | Mean 5mC probability of the CpG sites (only with `-meth`) |
| `cpgs` | Number of CpG sites (only with `-meth`) |

`-rs` also turns `-mol` on. It is off by default, because the table becomes larger, and because ProleTRact 2.1.0 and older cannot read the new columns.

### Fixed: compiling on ARM processors (announced for v0.8.0)

v0.7.0 did not compile on ARM processors, for example on Macs with an Apple chip. It stopped with `use of undeclared identifier 'kShortLimit'`.

---

## Nothing Else Changes

The genotypes and all other fields of the VCF are the same as in v0.7.0. The table of `-mol` without `-rs` is also the same.

---

## How to Use It

The new VCF fields need no option. For the reads:

```bash
tandemtwister germline -b sample.bam -r ref.fa -m repeats.bed -o sample -sn sample -rt CCS -s 0 -rs true -t 8
```

[ProleTRact](https://github.com/Lionward/ProleTRact) 2.2.0 shows the reads below their allele, and marks the loci that a model changed. Keep `sample.molecules.tsv.gz` next to `sample.vcf.gz`.

---

## Known Limitations

- The table is much larger with long repeats. Use `-rs` for a panel of repeats, not for a whole genome.
- With the homopolymer model (`-hpm`), the reads of a homopolymer are not assigned to an allele. Their `allele` is `.`.
- If the stutter model made two alleles one, all their reads have the allele `1,2`. The reads are not marked with the allele they had before.
- In noisy reads (ONT, CLR), the position of a motif copy can very rarely be behind the end of the read: 9 of about 25,000 reads in our test.
