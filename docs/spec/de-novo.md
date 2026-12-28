# New alleles of children (`de-novo`)

`warptile de-novo` finds alleles that a child has and the parents do not, for all trios in one pass over the
store. This file defines the result.

```bash
warptile de-novo --store "$STORE" --pedigree families.ped --out new.tsv --counts trios.tsv
warptile de-novo --store "$STORE" --where 'impact >= MODERATE and rare(gnomADe_AF, 0.0001)' --out new.tsv
```

A trio is a child with both parents in the store, by `--pedigree` or the columns `father` and `mother` of the
sample table. Other children are counted in the status. `--samples` chooses children.

## Whose genotypes must lack the allele

| Locus | Parents who are asked (`PARENTS`) |
|---|---|
| autosomes, pseudoautosomal regions of `chrX` | `both` |
| rest of `chrX`, son (XY, XYY) | `mother` |
| rest of `chrX`, others and children of unknown sex | `both` |
| `chrY` outside the pseudoautosomal regions | `father` |
| `chrM` | `mother` |

The pseudoautosomal regions of `chrY` are left out and counted (`on_chr_y_par_left_out`), as callers write
them to `chrX`. A parent who is not asked can have the allele.

Each allele of a multiallelic site is looked at by itself: for a child `1/2` with a parent `0/1`, allele 2 can
be new. `*` is never reported. A parent `0/*` lacks the alleles of the site.

A parent who is asked must have a whole genotype without the allele. Missing and half-called genotypes, a
quality below `--parent-gq`, too few reads by the coverage layer (`--min-depth`), and positions that are only
known to lie in a deletion of the parent count as not called, never as new. A parent with the allele at any
quality has it.

## What becomes of an allele

Only alleles that no asked parent has are counted. The first that applies:

| Name | Meaning | In `--out` |
|---|---|---|
| `parent_not_called` | an asked parent has no whole genotype of `--parent-gq` | no |
| `heterozygous_on_one_copy` | `0/1` where the child has one copy; not on `chrM` | no |
| `child_low_quality` | `GQ` of the child is below `--child-gq` | no |
| `child_few_reads` | `DP` of the child is below `--child-dp`, or `AD` / `DP` below `--child-ab` (not on `chrM`) | no |
| `parent_low_depth` | `DP` of an asked parent is below `--parent-dp` | no |
| `possible_mosaic` | an asked parent has more than `--parent-reads` reads of the allele | yes |
| `reads_unknown` | the store does not know the reads of the allele of an asked parent | yes |
| `new` | none of these | yes |

`--counts` has these numbers for each trio. Many `parent_not_called` or very many `new` alleles point to a poor
sample or a wrong parent. A value that the store does not know is `NA` and passes its limit.

## Which reads a store knows

| Import | Child | Parents |
|---|---|---|
| `clinical-dual` | exact | exact |
| `clinical-dual` with `--bulk-load` | exact | with 2 reads or 3 % and more exact, else `<2` and no `DP` |
| `biobank-dual` | exact up to a `DP` of 254 | as above with `--bulk-load`, else only those with 2 reads or 3 % and more |
| `locus-bcf` | none | as `biobank-dual` |
| `locus-gt` | none, and no `GQ` | none: every allele is `reads_unknown` |

All need `AD` in the imported files. The command warns if the profile lacks reads, and if alleles are
`reads_unknown`. Without `DP` of the parents, `--parent-dp` has no effect; `--min-depth` then helps. In raw calls of
602 trios of the 1000 Genomes Project (0.9 Mb), 161 of 1,455 listed alleles had a parent with fewer than 10 reads
that the store did not know of.

## Limits

- `--child-ab` compares `AD` with `DP`. In some files `DP` also counts reads that `AD` leaves out, such as those of
  other data sets in the benchmark calls of Genome in a Bottle: there 0.25 leaves out 1,188 of 1,427 new alleles.
  The command warns if `--child-ab` alone leaves out more than it lists (`left_out_by_child_ab`); lower it then.
- Alleles are compared as they are stored. If the files of child and parent write one change differently, such
  as `AC>GT` and two single bases, it looks new. Call families together or normalize the files.
- If the child is `1/1` and one parent has the allele, a second new copy, a deletion and uniparental disomy look
  the same. Such alleles are not reported.
- If a person has genotypes from several technologies, the preferred one counts, as in `query`.
