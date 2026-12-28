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

A hidden Markov model with two states, and the most likely path (Viterbi). With allele frequencies `p` and an
error rate `e` (`--error-rate`), a genotype of probability `P` without errors has `(1 - e) P + e / 2 (1 - P)`:

| Genotype | `P` outside a run | `P` in a run |
|---|---|---|
| homozygous for allele `k` | `p_k^2` | `p_k` |
| heterozygous | `1 - sum of all p_k^2` | 0 |

Over `d` base pairs, a run begins with probability `0.01 (1 - exp(-2e-8 d))` and ends with
`0.99 (1 - exp(-2e-8 d))`. After `--max-gap` base pairs without a genotype of the person, such as at a
centromere, the model starts again, so that no run spans the gap.

A run goes from its first to its last site. Runs shorter than `--min-length` (1 Mb) or with fewer sites than
`--min-sites` (50) are not reported. Neighbouring alleles are inherited together, and the model does not know
it, so short runs are common in everybody; runs from 1 Mb on are mostly due to common ancestors.
`QUALITY` is `10 log10` of how much more likely the genotypes are in a run than outside.

## What to know

- With few persons, the frequencies of the store are poor. The command warns below 50. Then choose common
  alleles by the frequency of an annotation and give `--fixed-af 0.4`.
- A deletion of one copy looks like a run of homozygosity if the caller writes `1/1`.
- In exomes, sites are rare between genes. Use a larger `--max-gap` and a smaller `--min-sites`.

## Comparison with `bcftools roh`

Simulated genotypes of 200 persons on 100 Mb with planted runs of 0.7 to 12 Mb and errors, runs from 1 Mb on.
`bcftools` 1.25 ran with `-G30 -e GT,-`. "Found" and "correct" are parts of the total length.

| Sites, errors | `warptile` found / correct | `bcftools` found / correct |
|---|---|---|
| 20,000, 0.1 % | 99.3 % / 99.7 % | 99.8 % / 99.2 % |
| 20,000 from 40 founders, 0.1 % | 99.3 % / 99.5 % | 99.8 % / 98.9 % |
| 4,000, 0.5 % | 95.1 % / 98.0 % | 98.5 % / 97.5 % |

More than 99.9 % of what `warptile` reports is also in the runs of `bcftools`, whose runs reach a little
further: by default it goes into runs more easily (`6.7e-8` per base pair) and leaves them less easily
(`5e-9`).
