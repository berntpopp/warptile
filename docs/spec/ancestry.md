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

## Measured with 1000 Genomes people who were left out

The reference of the script has 2,311 unrelated people, 24 populations in 5 groups and 61,783 alleles, and
takes 7.7 MB compressed (20 MB as text). ACB and ASW are not in it, as they have ancestors in several groups. Five times, a
fifth of each population was left out, the components were calculated without it, and it was placed among
them. The alleles and the unrelated people had been chosen once with everybody, but without the labels. The
limits (0.9, 0.001, 30 people, half of the variance) were set before the results were known and not changed.

| | |
|---|---|
| Assigned a group | 2,297 of 2,311 (99.4 %) |
| Assigned a wrong group | 3 (AMR as EUR, with probabilities 0.93, 0.93 and 0.99) |
| Unassigned | 14: 9 of AMR, 4 of EAS, 1 of EUR |
| Most probable population is right | 87 % |
| ACB `unassigned`, five references | 65 to 78 of 96, the others AFR |
| ASW `unassigned`, five references | 59 or 60 of 61, the others AFR or AMR |

**Populations are only a hint.** Neighbouring ones overlap: GBR and CEU (46 % and 63 % right), ITU and STU (42 %
for ITU), CHB and CHS (76 %). Their probabilities are too high in the middle: with 0.7 to 0.9, 71 % were right
(mean probability 0.81), and with 0.9 to 1, 97 % (0.99). Those of groups were at least 0.95 for all but 6 people.

With fewer alleles, for the 452 people of the first fifth and 157 of ACB and ASW:

| Alleles with genotypes | Assigned | Wrong group | Right population | ACB and ASW `unassigned` |
|---|---|---|---|---|
| All | 448 | 1 | 87 % | 137 |
| 50 % | 448 | 1 | 83 % | 126 |
| 20 % | 448 | 1 | 81 % | 116 |
| Coding exons (20 %) | 448 | 1 | 81 % | 110 |
| 5 % | 446 | 2 | 74 % | 78 |
| 1 % | 430 | 4 | 53 % | 16 |
| All, `REF` and `ALT` swapped | 448 | 1 | 87 % | 137 |
| Only variants, no hom-ref | 0 | 0 | | 157 |

With 5 % of the alleles or fewer, uncertain places make the groups so wide that **many people with mixed ancestry
get a group**. The 609 people took 0.6 to 3.2 s of CPU time and 130 to 220 MB.

## Measured with other people: HGDP

916 people of the Human Genome Diversity Project (gnomAD's phased HGDP and 1000 Genomes set, version 2, not used for
any choice), none of them a reference person. It took 7.1 s of CPU time and 360 MB. **Nobody got the group of another region.**

| Region in HGDP | People | Assigned | `unassigned` |
|---|---|---|---|
| Africa | 103 | 54 AFR | Biaka, Mbuti, San, Bantu of South Africa |
| America | 61 | 58 AMR | 3 |
| Central and South Asia | 183 | 86 SAS | Burusho, Hazara, most Makrani, half of Balochi and Brahui |
| East Asia | 231 | 138 EAS | Yakut, Oroqen, Daur, Hezhen, Xibo, Uygur, most Mongolians and Tu |
| Europe | 151 | 103 EUR | Sardinian, Adygei, 5 Russians |
| Middle East | 157 | 0 | all |
| Oceania | 30 | 0 | all |

## Coordinate harmonization, sparse assays, and neighbouring populations

- **GRCh37 / hg19 / b37 harmonization**: `warptile ancestry` (via `pca_loadings::read_loadings`) treats
  coordinate-system aliases from `warptile_core::assembly_names` (`GRCh37` = `hg19` = `b37`, `GRCh38` =
  `hg38`) as equivalent and harmonizes `1..22` <-> `chr1..chr22` contig prefixes against the store, while
  still rejecting cross-assembly mismatches (`GRCh37` vs `GRCh38`).
- **`--hierarchical`**: Applies per-population leave-one-out NLL-calibrated temperature scaling within
  each superpopulation group so overlapping neighbouring populations (such as GBR/CEU or ITU/STU) receive
  calibrated probabilities while well-separated siblings (such as FIN) keep temperature `1.0`.
- **`--assay wgs|exome|array` & `--min-sites`**: For sparse exome/array projections (`genotypes < 0.25`),
  `exome` and `array` enforce a variance-adjusted Mahalanobis group separation ratio guard (`>= 1.25` /
  `>= 1.35`) and stricter group probability (`>= 0.92` / `>= 0.95`) to reject admixed samples while
  preserving sensitivity on true sparse group members. `--min-sites` sets an absolute called-site floor
  (errors if larger than the reference allele count).

## Limits

- All data in the 1000 Genomes / HGDP benchmarks above were whole genomes; real capture/array biases
  vary by kit and should be validated with `--assay exome|array`.
- People of a region without reference people, or whose population drifted apart, are mostly `unassigned`
  although they have a clear origin.
- A person of the reference is recognised by the name of the sample.

## Sources of the reference

The script reads public files only. The reference holds names, labels and places of 1000 Genomes people and is
therefore not part of this repository.

A file that the script built on 28 December 2026 (2,311 unrelated people, 24 populations, 61,783 alleles, 20
components) is an asset of the release `ancestry-reference-grch38-v1`:

```bash
URL=https://github.com/berntpopp/warptile/releases/download/ancestry-reference-grch38-v1
curl -fLO "$URL/ancestry-reference-grch38.tsv.gz" -O "$URL/SHA256SUMS"
sha256sum -c SHA256SUMS && gunzip ancestry-reference-grch38.tsv.gz
```

| File | Terms |
|---|---|
| 1000 Genomes, 30x, phased panel of 2022, and populations | Available without embargo (IGSR). Cite Byrska-Bishop et al. 2022 and, for the cell lines, the text in `20200526_1000G_2504plus698_high_cov_data_reuse_README.txt` next to the data |
| Positions of HapMap 3 and Omni 2.5 | Public resource bundle of the Broad Institute |
| `ccdsGene` | UCSC Genome Browser |

IGSR does not guarantee that nobody else has rights in the data. Check the terms before you pass a reference on.
