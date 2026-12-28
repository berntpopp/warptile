# Dosage layer (`.wdos`), version 1

Imputation gives the expected number of copies of an allele, its **dosage**, besides the most likely genotype.
The layer has the difference between both for every genotype where there is one. It is optional and kept beside
the genotypes in `warptile_meta/dosages/<number>.wdos`: no genotype refers to it, and a store without it is read
as before. `gwas` and `prs` use it. The files name people by subject and callset identifier and are not encrypted.

An import (`warptile ingest --dosages`) writes one or more files with ascending numbers, each up to about 256 MB,
and marks the last one. Files without a marked last one come from an interrupted import: they do not count, and the
next change removes them. A window can be in several files, an allele of an import is in one.

## File

The parts are those of the [annotation layer](wann-layer-v1.md), with the magic `WDOS\x01\0\0\0` for the file
and `WDOB\x01\0\0\0` for the blocks. The count in the directory is the number of alleles in the block. Header,
directory and every block have a CRC32, and readers refuse damaged and newer files. Alleles for which nobody has a
difference are left out.

## Header

JSON:

| Key | Content |
|---|---|
| `warptile` | version of the writer |
| `field` | `DS` or `GP`, the `FORMAT` field that was read; only in the last file of an import |
| `first` | number of the first file of the import |
| `files` | number of files of the import; only in the last one |
| `people` | list of `[subject, callset, count]`: runs of people in which both identifiers ascend by one |

The people are the **columns** of the blocks, counted from 0. A callset is in one import only.

## Block

For each allele, ascending by digest:

1. 24 bytes: digest of the allele (`AlleleUid`), which covers its position,
2. `u8` flags: 1 if the columns are a bitmap, 2 if the unit is a thousandth of a copy and not 1/32,768,
3. `varint` number of differences, `varint` length of the columns, `varint` length of the values.

Then, in the same order, the columns and the values of each allele, both compressed with Zstd, so that one allele can
be decoded on its own. A difference `v` is written as `2v - 1` if it is positive and as `-2v` if it is negative.

| | Columns | Values |
|---|---|---|
| list, if fewer than a quarter of the people have a difference | `varint` distance to the column after the previous one | `varint` |
| bitmap | `u64` words, one bit per column | the low bytes of all values, then the middle and the high bytes |

A difference is never 0 and at most 2 copies. Thousandths are used if every dosage of the allele is one. Other
dosages are rounded to a multiple of 1/16,384, the resolution of `PGEN`, or of 1/32,768 if the genotype has one
allele. Analyses round thousandths likewise, so that they use the same numbers as `plink2`.

## Reading a genotype

The dosage is the number of copies in the stored genotype plus the difference, or the number of copies without one.
A missing genotype stays missing. A result below 0 or above the number of alleles of the person at this locus is an
error: the layer and the genotypes do not belong together. A haploid genotype has a dosage from 0 to 1.

Only the dosages of the current callset of a person count. If another callset becomes current, its own dosages are
used, or its whole copies if it has none.

## Erasure

Callsets that are deleted, and that cannot become current again, are taken out of all files when their genotypes are
erased; so are those of removed people. A file is rewritten for this, one without people is removed. A new
callset with the identifier of an older one never gets its dosages. Releases before this layer do not know it: a
person whom they erase stays in the layer, without use, until the next deletion by a newer release.

## Size

Bytes per allele of 100,000 people, simulated dosages with three decimals. The layer is in addition to the
genotypes, which take 0.1 to 17 kB per allele.

| R2 | Frequency | Layer | `PGEN` with dosages | `BGEN` with 8 bits |
|---|---|---|---|---|
| 0.99 | 0.005 | 467 | 2,318 | 3,221 |
| 0.99 | 0.3 | 11,128 | 51,657 | 43,106 |
| 0.9 | 0.005 | 3,155 | 7,084 | 5,660 |
| 0.9 | 0.05 | 21,767 | 60,139 | 32,253 |
| 0.9 | 0.3 | 71,929 | 167,413 | 93,342 |
| 0.6 | 0.05 | 63,089 | 131,406 | 64,930 |
| 0.3 | 0.05 | 98,113 | 198,950 | 86,966 |
| 0.3 | 0.3 | 146,554 | 296,610 | 159,339 |

`BGEN` with 8 bits rounds to 1/255 per probability; the layer keeps the three decimals. A difference in thousandths
takes a quarter less than in 1/16,384, as zeros and rounded values repeat.
