# Compatibility with bcftools and PLINK 2

[← Documentation index](README.md)

Warptile has no command-line emulation of `bcftools` or `plink2`. Pipe an export into them instead:

```bash
# One callset of a lossless store
warptile export --store "$STORE" --callset-id 1 --format vcf --output - | bcftools view -i 'QUAL>30' -Oz -o s1.vcf.gz

# A cohort, with one record per allele
warptile export --store "$STORE" --split-alleles --format vcf --output - | bcftools view -i 'AC>10' -Ob -o common.bcf

# PLINK 2
warptile export --store "$STORE" --format pgen --output-prefix cohort
plink2 --pfile cohort --sort-vars --make-pgen --out cohort_sorted
```

Compared with `bcftools 1.21` and `plink2` on public data (1000 Genomes `chr22`, GIAB) and, for some
statistics, on simulated traits.

## One callset (`--callset-id`, profile `clinical-dual`, without `--bulk-load`)

| | |
| --- | --- |
| Equal | The header byte for byte; `CHROM` to `FILTER`, `INFO` and all sample values. `view -h`, `view -H -G`, filters on `INFO`, `QUAL` and `FORMAT`, `query`, `stats`, `index -s`, `fill-tags` and `norm` of sites print the same bytes as on the source. |
| Different | The order of the `FORMAT` keys; a key without any value is left out. So the output of `view` with samples differs in its bytes. |
| Lost | gVCF reference blocks: `REF` becomes `N`, `DP` and `PL` are missing. Joint genotyping needs the source gVCF. |

`biobank-dual` keeps rounded (quantized) values, and `locus-*` stores keep no single callsets: there,
`--callset-id` exports the genotypes of its person from the cohort data, one record per allele, merged with other
callsets of the same person.

## Cohort exports

**Equal**: every genotype of `chr22` (1,066,557 records, 3,202 people), also with 2 % missing, compared after
`bcftools norm -m -any`. Of 13 `plink2` result files, 12 had the same lines on source and export.

**Different**, because a store keeps alleles and genotypes, not the records of a file:

- Alleles with the same `POS` and `REF` share a record where the genotypes allow it, with the `ID` of the
  first. Which ones depends on the chosen samples; `--split-alleles` avoids this.
- The store keeps one state of a person per position. A missing haploid call `.` becomes `./.`. Where a position
  has several records and a person is haploid or half-called in only some of them, the called alleles stay
  the same, but missing copies and their order can differ.
- `INFO` has only the tags that Warptile computes. `FILTER` becomes `PASS` where the source had `.`, and contigs have
  a length only if the genome build is known. `GQ` is `.` where the source had none.
- `plink2 --indep-pairwise` can keep other variants, because it depends on the order of variants at one
  position. Run `plink2 --sort-vars` on both sides.
- `plink2` writes BGEN files with `REF` last by default, and Warptile reads the first allele as `REF`. Export with
  `plink2 --export bgen-1.2 ref-first`.

## Several callers of one person

`--modality srs-wes`, `sv-rd` and `sv-sr` of one person are read together, as one genotype per allele. An allele that
one file carries is never lost. From the weakest to the strongest call: `./.`, `0/.`, `0/0`, `./1`, `0/1`, `1/1`. The
stronger one wins:

| One file | Other file | Result |
| --- | --- | --- |
| any call | `./.` | the call |
| `0/0`, `0/1` or `1/1` | `0/.` | the complete call |
| `0/1` or `1/1` | `./1` | the complete call |
| `0/0` or `0/.` | `./1` | `./1` |
| `0/0` | `0/1` | `0/1` |
| `0/0` or `0/1` | `1/1` | `1/1` |
| `0` | `0/.` or `0/0` | `0` |
| `0` | `./1`, `0/1`, `1/1` or `1` | `1` |
| `1` | any call | `1` |

As in `plink --merge-mode 1`, calls win over missing ones; for two different complete calls `plink` gives no call. A
reference block counts as `0/0` for alleles without a record in the same file. A position has one number of copies: if
several files call it and one has a haploid call there, of whichever allele, it is haploid for all alleles of the
person, so `./1` of A>G in one file and `0` for A>T in the other give `1` for A>G. Inside one file, `./.` on the
record of an allele wins over a block. In `clinical-dual` and `biobank-dual` stores, removing one file gives what the
other says alone; `locus-*` stores keep only the joined genotype and refuse to remove one of them.

Two details can differ although genotypes and counts do not:

- After `--bulk-load`, and after a compaction, calls without an allele can be written phased where a file mixes phased
  and unphased calls or two files of a person differ in phase: `0|0` for `0/0`, `0|.` for `0/.`.
- In `locus-gt` stores, an allele that two callers report for one person can have `WARP_NONPASS` instead of `PASS` in
  `FILTER`, or the other way round, depending on how and when it was imported.

## Statistics

| Command | Against | Result |
| --- | --- | --- |
| `gwas`, quantitative | `plink2 --glm` | `BETA`, `SE` and `T_STAT` equal at 6 digits in 25,403 of 25,403 alleles, `P` in 25,255 (others differ in the last digit) |
| `gwas --case-control` | `plink2 --glm firth` | `BETA` and `SE` match where `TEST` is `FIRTH`. `SCORE` rows hold one-step estimates: use their `P`, not their `BETA` |
| `gwas --case-control --model genotypic` | `plink2 --glm genotypic` | Different tests: Warptile uses Firth's likelihood ratio at small p-values |
| `qc --site-out` | `plink2 --freq`, `--hardy` | `AC` and `AN` equal; mid-P of HWE within 2.2e-6 in log10, `NA` at positions with more than one `ALT` allele |
| `ld --indep-pairwise` | `plink2 --indep-pairwise` | The same alleles where every position occurs once; can differ elsewhere |
| `relatedness` | `plink2 --make-king-table` | 162,615 pairs within 1e-6 where every position occurs once; up to 0.0017 apart with many positions that occur twice |
| `prs` | `plink2 --score` | The same sums at 6 digits for 3,202 of 3,202 people. Weights of the `REF` allele count for single bases; insertions and deletions with `REF` and `ALT` exchanged are left out with a warning |
| `pca` | `plink2 --pca` | `\|r\|` 1.000000 for PC 1 to 10 with complete genotypes, 0.9999 with missing ones |
| `stats --by-sample` | `bcftools stats` (`PSC`) | Transitions, transversions and missing calls equal. Heterozygous and homozygous calls differ, because `PSC` counts only SNVs; singletons and indels are defined differently |

Alleles with neither carriers nor dosages have no row in `gwas`.
