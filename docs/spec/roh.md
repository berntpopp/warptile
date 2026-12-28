# Runs of homozygosity (`roh`)

`warptile roh` finds segments where a person has the same copy from both parents, for all persons in one
pass over the store. This file defines the result.

```bash
warptile roh --store "$STORE" --where 'type == snv and af >= 0.05' --out runs.tsv --totals persons.tsv
warptile roh --store "$STORE" --samples CHILD --where 'gnomADe_AF >= 0.05' --fixed-af 0.4 --out runs.tsv
```

## Sites

- A site is a position with an alternate allele, whatever the number of alleles. `0/2` and `1/2` are
  heterozygous. If `--where` selects only some alleles, the others count as one with the reference.
- Frequencies are `AC / AN` of the whole store without `*`, as `query` shows them. Positions where all alleles
  but the most frequent one are rarer than `--min-af` (0.01) are left out.
- A person's missing, half-called and haploid genotypes and those with `*` say nothing.
- On `chrX` outside the pseudoautosomal regions, only persons with a known karyotype of two X count. A male
  whose X is written as `1/1` would else look homozygous. `chrY` and `chrM` are left out.

## Model

A hidden Markov model with two states, and the most likely path (Viterbi), as described for `bcftools roh` by
[Narasimhan et al. 2016](https://doi.org/10.1093/bioinformatics/btw044). With allele frequencies `p` and an
error rate `e` (`--error-rate`, 0.002), a genotype of probability `P` without errors has
`O(P) = (1 - e) P + e / 2 (1 - P)`:

| Genotype | `P` outside a run | `P` in a run |
|---|---|---|
| homozygous for allele `k` | `p_k^2` | `p_k` |
| heterozygous | `1 - sum of all p_k^2` | 0 |

Outside, `5e-9` runs begin per base pair, and in a run `1e-7` end, one in 10 Mb. Over `d` base pairs, a run
begins with probability `c / 21` and ends with `20 c / 21`, where `c = 1 - exp(-1.05e-7 d)`. After `--max-gap`
(3 Mb) without a genotype of the person, such as at a centromere, the model starts again, so that no run spans
the gap.

A run goes from its first to its last site. Runs shorter than `--min-length` (1 Mb) or with fewer sites than
`--min-sites` (10) are not reported. Neighbouring alleles are inherited together, and the model does not know
it, so short runs are common in everybody; runs from 1 Mb on are mostly due to common ancestors.
`QUALITY` is `10 log10` of how much more likely the genotypes are in a run than outside.

### Stores without homozygous-reference records

Files that list only the variants of a person leave everybody else without a genotype, and `warptile` does not
take that for homozygous-reference. A position counts as such if

- it has one alternate allele, and is not on `chrX` outside the pseudoautosomal regions,
- some person has no genotype, and
- `AN <= 2 x` the persons with a copy, both of the whole store and without `*`.

Then `AC / AN` is `1 / (2 - p)` and not `p`, so `p = 2 - AN / AC` (0 if negative) is used for `--min-af` and the
model. The genotypes that are there belong to carriers, so each `O(P)` is divided by `1 - O(P of 0/0)` of its
state.

## What to know

- `--totals` appends `F_ROH` (`AUTOSOMAL_LENGTH` divided by the gap-excluded autosomal covered span, where
  gaps wider than `--max-gap` are omitted from the denominator, or divided by `--autosome-length` when
  provided; `NA` if the denominator is 0, error if `--autosome-length 0` or numerator exceeds denominator).
- `--preset wgs|exome|short-run` selects tuned defaults (`wgs`: `min-length 1 Mb`, `max-gap 3 Mb`, no LD
  weighting; `exome`: `min-length 500 kb`, `min-sites 20`, `max-gap 1 Mb`, 50 kb LD weighting; `short-run`:
  `min-length 500 kb`, `min-sites 8`, `max-gap 2 Mb`, 25 kb LD weighting). Explicit flags override presets.
- `--ld-window-bp BP` enables pairwise linkage-disequilibrium composite-likelihood weighting
  `w_i = clamp(1 - max r^2_adj, 0.05, 1.0)` over a fixed store-wide cohort panel (up to 4,096 live subjects,
  invariant to `--samples`) using a lookback of 4 preceding sites within `BP` and finite-sample `1/(n-1)`
  bias-corrected diploid `r^2`. Requires at least 20 live subjects in the store (`--ld-window-bp 0` disables).
- With few persons, the frequencies of the store are poor. The command warns below 50. Then choose common
  alleles by the frequency of an annotation and give `--fixed-af 0.4`.
- A deletion of one copy looks like a run of homozygosity if the caller writes `1/1`.
- In exomes, sites are rare between genes. Runs often reach too far there, see below. With
  `--min-sites 50`, about 1 % more of the length is correct, and 0.4 % less is found.

## Comparison with `bcftools roh`

Simulated genotypes of 200 persons on 100 Mb, with a random genealogy of 40 to 200 ancestors in each 50 kb
(linkage disequilibrium), 0.5 % missing genotypes, and planted runs of 0.5 to 15 Mb. Each value is the mean of 8
simulations that were not used to choose the parameters. `bcftools` 1.25 ran with `-G30 -e GT,-`. "Found" and
"correct" are parts of the length of the planted runs from 1 Mb on and of the reported ones. The last column is
F_ROH as reported / as planted.

| Sites, errors | `warptile` found / correct | `bcftools` found / correct | F_ROH, `warptile`, `bcftools` |
|---|---|---|---|
| 20,000, 0.1 % | 99.6 % / 98.9 % | 99.6 % / 98.9 % | 1.01, 1.01 |
| 20,000, 1 % | 99.0 % / 99.0 % | 99.0 % / 99.0 % | 1.00, 1.00 |
| 4,000, 0.1 % | 97.6 % / 97.4 % | 97.7 % / 97.4 % | 1.01, 1.01 |
| 4,000, 0.5 % | 97.3 % / 97.8 % | 97.3 % / 97.8 % | 1.00, 1.00 |
| 4,000, 1 % | 96.2 % / 97.9 % | 96.2 % / 97.9 % | 0.98, 0.99 |
| 4,000, 0.5 %, 20 persons | 97.1 % / 98.1 % | 97.0 % / 98.1 % | 0.99, 0.99 |
| 6,000 in genes, 0.5 % | 89.2 % / 92.4 % | 89.4 % / 92.2 % | 0.97, 0.98 |
| 20,000, 0.1 %, without `0/0` | 98.8 % / 99.3 % | 97.2 % / 99.6 % | 1.00, 0.98 |
| 4,000, 0.5 %, without `0/0` | 92.0 % / 98.9 % | 68.6 % / 99.7 % | 0.93, 0.69 |
| 6,000 in genes, 0.5 %, without `0/0` | 84.6 % / 95.5 % | 59.2 % / 99.4 % | 0.89, 0.60 |

With 4,000 sites, runs of 1 to 1.5 Mb are the hard ones: about 80 % of their length is found. Runs reach a little
too far, up to the next heterozygous site.
