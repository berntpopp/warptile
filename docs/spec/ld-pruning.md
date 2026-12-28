# Nearly independent alleles (`ld --indep-pairwise`)

`warptile ld` lists common alleles of which no two neighbours are strongly correlated, for principal
components and other methods that count an allele only once. This file defines the list. It is the one of
`plink2 --indep-pairwise` with the same numbers.

```bash
warptile ld --store "$STORE" --keep unrelated.txt --indep-pairwise 1000kb 1 0.1 --out independent.tsv
```

## Sites

- Used are positions on autosomes with one alternate allele, where at least `--min-call-rate` (0.95) of the
  people have a genotype and the rarer allele has a frequency of at least `--min-maf` (0.01). With `--where`,
  the other alleles of the store do not exist.
- Half-called and haploid genotypes and those with `*` are missing.
- All people count, or those of `--keep`. `plink2` looks at founders only: people whose parents are in the
  `.fam` file are left out there.

## Correlation

`r2` of two alleles is the squared Pearson correlation of the numbers of copies (0, 1, 2) over the people who
have a genotype at both. It is above the limit if `cov^2 > R2 * var_1 * var_2`. An allele that does not vary
among these people is correlated with none.

## Rule

`i` and `j` are positions of the list of usable sites of a chromosome, ascending. The window moves:

- `WINDOWkb 1`: it holds the sites up to `WINDOW` * 1000 base pairs after its first, which moves by one site.
- `WINDOW STEP`: it holds `WINDOW` sites, and its first moves by `STEP`.

At each place of the window, the pairs `i < j` are compared of which `j` was not in the window before:

1. `i` descends from the last site but one, and for each `i`, `j` descends from the last site to `i + 1`.
2. Pairs with a removed site are passed over, with one exception: a site that was removed as `i` at this place
   of the window still counts as `j` for the `i` that follow.
3. If `r2` is above `R2`, the site whose rarer allele has the lower frequency is removed. If both are equal,
   `j` is removed. If `i` is removed, the next `i` follows.

The frequencies are those of all people with a genotype at the site, not only of those with both.

## What follows

- No two kept alleles that shared a window have an `r2` above the limit.
- The list is not the largest possible one, and it depends on the order and on the window.
- Long haplotypes, such as those of the MHC or of common inversions, still leave many alleles that vary
  together over a longer distance than the window. Leave such regions out with `--where`, or the first
  components may show them instead of ancestry.

## File of `--indep-pairwise`

A line `##alleles-chosen-by=` with the rule, then a table with the columns `CHROM`, `POS`, `REF` and `ALT`.

## Groups of associated alleles (`--clump`)

```bash
warptile ld --store "$STORE" --clump gwas.tsv --clump-p1 5e-8 --clump-r2 0.1 --out clumps.tsv
```

The groups are those of `plink2 --clump --clump-unphased`, whose defaults are also used. (Without
`--clump-unphased`, `plink2` estimates the correlation of haplotypes.) The table needs the columns `CHROM`,
`POS`, `REF`, `ALT` and `P`; one of several traits is chosen with `--trait`.

1. The allele with the smallest `P` that is in no group yet names a group, up to `--clump-p1` (1e-4). Of equal
   ones, the first in the store does.
2. All alleles that are in no group yet join it if `P` is at most `--clump-p2` (0.01), they are less than
   `--clump-kb` (250) * 1000 base pairs away, and their `r2` with it is above `--clump-r2` (0.5).
3. This is repeated until no allele is left.

Alleles at positions with several alternate alleles are used one by one. Only autosomes are used, and alleles
on other chromosomes are counted in the status (`alleles_left_out`). The output has the columns `CHROM`, `POS`,
`REF`, `ALT` and `P` of the allele that names the group, the number of the others (`MEMBERS`), and these as
`chr:pos:ref:alt` with commas (`MEMBER_ALLELES`, or `.`).
