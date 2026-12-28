# Mitochondrial alleles of child and mother (`heteroplasmy`)

`warptile heteroplasmy` shows the fraction of each mitochondrial allele in a child beside that in the mother.

```bash
warptile heteroplasmy --store "$STORE" --pedigree families.ped --min-fraction 0.02 --out chrm.tsv
```

A child needs only its mother in the store, by `--pedigree` or the column `mother` of the sample table. An allele
is listed if one of the two has at least `--min-fraction` (0.01) of it, whatever the genotypes are.

| Column | Meaning |
|---|---|
| `CHILD_FRACTION`, `MOTHER_FRACTION` | fraction of the allele; `0` if there were no reads of it; `NA` if it is not known |
| `CHILD_HAS_ALLELE`, `MOTHER_HAS_ALLELE` | whether the genotype has the allele; `NA` without a genotype |
| `CHILD_DP`, `MOTHER_DP` | read depth, where the store keeps it |

The fraction is `HF` of the file, else `VAF`, else `AD / DP`. The store keeps it in one byte on a logarithmic
scale from 0.01 % to 100 %, in steps of 3.7 % of the value: 0.5 can be shown as 0.5021. Where the store has the
reads and they agree, their exact quotient is shown and compared with `--min-fraction`.

All profiles keep fractions, but `locus-gt` only for genotypes that have the allele. The command then warns, as a
small fraction in the mother is `NA`, or not listed at all.

The command shows numbers and does not judge them. A small fraction can also come from contamination, from
nuclear copies of mitochondrial genes, or from errors. The fraction in blood changes with age and can differ
from that in other tissues. For alleles that the genotype of the mother lacks, see [`de-novo`](de-novo.md).
