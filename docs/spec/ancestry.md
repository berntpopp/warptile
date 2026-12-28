# Similarity to reference groups (`ancestry`)

```bash
scripts/ancestry/build_reference.sh reference.tsv            # once, GRCh38
warptile ancestry --store "$STORE" --reference reference.tsv --out ancestry.tsv --save ancestry
warptile gwas --store "$STORE" --samples 'ancestry == EUR' ...
```

The result says to which reference people a genome is most similar. **It is not the ethnicity, nationality or
identity of a person.** The groups are labels that the reference project chose for the people it sampled. Many
people of the world are similar to none of them, and many have ancestors in several.

## Reference file

It is a [file of loadings, version 1](pca-loadings-v1.md), with these lines in the header:

| Line | Meaning |
|---|---|
| `##reference-labels=` | Names of the labels with tabs, from the widest group to the narrowest |
| `##reference=` | For each person: name, labels and the score of each component, with tabs |

A reader of loadings that does not know them ignores them. `warptile pca --loadings FILE --labels TABLE` writes
such a file from any store. The people are those of the calculation who have all labels. `ancestry` uses the
first label (`ancestry`, `P_...`) and the last (`nearest_population`).

## Calculation

1. The components that are used are the first ones, up to the last before one of which less than half of the
   variance lies between the populations of the reference. Such a component describes something else, such as
   relatives, a long haplotype or noise.
2. Each sample is placed among them as by `pca --project`, with the correction. The place has an expected squared
   error `f^2 r / v (1 / m - 1 / M)`, which comes from missing genotypes.
3. Each population is a multivariate normal distribution. Its covariance is that of its `n` people, mixed with
   the mean covariance of all populations as if this came from 30 more people. A new person of the population
   follows a Student t distribution with `n + 29` degrees of freedom and `1 + 1 / n` times this covariance, to
   which the squared error of step 2 is added.
4. The probability of a population is its density divided by the sum of all. All groups are equally likely
   before, and so are the populations of a group. That of a group is the sum over its populations.
5. `typical` is the share of the people of a population who would lie as far from its middle as the sample, or
   farther (an F distribution), in the population of the best group where it is largest.
6. A sample gets the best group if its probability is at least 0.9 (`--min-probability`) and `typical` at least
   0.001 (`--min-typical`), and is `unassigned` otherwise.

**A probability assumes that the person belongs to one of the groups.** It is close to 1 also for somebody far
from all groups, if one is less far than the others. `typical` is what tells them apart.

## Output

| Column | Meaning |
|---|---|
| `sample`, `ancestry` | Name, and the group or `unassigned` |
| `probability`, `typical` | Of the best group, whether it is assigned or not |
| `nearest_population`, `population_probability` | The most probable population. Neighbouring populations overlap, see below |
| `basis` | `projected`, or as below |
| `genotypes` | Share of the alleles of the reference with a genotype |
| `P_...` | Probability of each group |

`--save COLUMN` also stores `ancestry` in the sample table, where `--samples`, `--group` and `--covariates` find it.

| `basis` | |
|---|---|
| `reference` | The sample has the name of a reference person and is most similar to the same group. It gets the label of the reference: a person of the calculation must not be projected. If the group differs, it is treated like any other, with a warning |
| `too_few_genotypes` | Genotypes at less than 1 % of the alleles |
| `reference_genotypes_missing` | The mean of the scaled genotypes is further than 0.3 from 0. This happens if a VCF file lists only the variants of a person, so that nothing says where there are two copies of `REF`. Import gVCF files, or genotypes of all samples at all sites |

