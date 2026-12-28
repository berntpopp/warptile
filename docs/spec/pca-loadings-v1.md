# Principal components, loadings and projection (`pca`)

```bash
warptile relatedness --store "$STORE" --out pairs.tsv --unrelated unrelated.txt
warptile pca --store "$STORE" --keep unrelated.txt --out pcs.tsv --loadings loadings.tsv
warptile gwas --store "$STORE" --covariates pcs.tsv ...
warptile pca --store "$OTHER" --project loadings.tsv --out other.tsv
```

## Components

With `N` people (`--keep`, or all), `M` alleles, `c` copies of an allele and its frequency `p` among these
people, `x = (c - 2p) / sqrt(2p (1 - p))`, and 0 without a genotype. The components are the eigenvectors of
length 1 of `A = X X' / M` with the largest eigenvalues, as those of `plink2 --pca meanimpute`. (Without
`meanimpute`, `plink2` divides by the number of alleles that a pair has in common.) The value furthest from
0 is positive.

The alleles are those of `--alleles`, or chosen as by [`ld`](ld-pruning.md). One that does not vary among the
people is left out.

They are found by a block Krylov method with restarts (Musco and Musco 2015; Halko, Martinsson and Tropp 2011):
each pass over the genotypes multiplies `A` by 16 vectors, and the first 16 have random signs from a fixed
seed. It ends when `|A u - v u| <= tolerance * v` for every component `u` with the eigenvalue `v`
(`--tolerance`, 1e-4), and fails after 200 passes. The angle between a component and the exact one is at most
about `tolerance * v / gap`, where `gap` is the distance to the next eigenvalue: components with nearly the same
eigenvalue can be mixed. The result does not depend on the number of threads or on `--keep-genotypes`.

Neither `X` nor `A` is held. Genotypes that would be read again in each pass are kept in memory, 3 bits for a
person and an allele, up to `--keep-genotypes` (1024 MiB) and a quarter of the free memory. What does not fit is
read in each pass.

Cost with 20,000 simulated people of five populations, 500 of them children, and 19,618 alleles, in seconds of
CPU time (`plink2` v2.0.0-b.1.4 with the same alleles):

| Calculation | `--keep-genotypes 0` | `--keep-genotypes 2000` | `plink2 --pca approx` | `plink2 --pca` |
|---|---|---|---|---|
| 4 components, 1 thread | 65 s, 0.11 GB | | 457 s, 0.19 GB | |
| 10 components, 19,500 people, several threads | 1,211 s, 0.52 GB | 159 s, 0.69 GB | 607 s, 1.3 GB | 10,300 s, 3.8 GB |

Only four components are real there. The other six have nearly the same eigenvalues as the noise (4.28 to 4.22),
so that 63 passes were needed, most of the time to read the store again. The ten agree with `plink2 --pca
meanimpute` (1 - |r| below 1e-5), whereas `approx` stops early and does not find the last six. The second line
was measured on a busy machine, so its times are rough.

## File of loadings, version 1

Text with tabs. The first line is `##warptile-pca-loadings=1`; a reader refuses another number. Then:

| Line | Meaning |
|---|---|
| `##coordinates=` | Coordinate system of the positions, such as `GRCh38` |
| `##people=` | `N` |
| `##alleles=` | `M`, also the number of lines of the table |
| `##alleles-chosen-by=` | Rule of the pruning, or `a list of the user` |
| `##sum-of-all-eigenvalues=` | Trace of `A` |
| `##eigenvalues=` | Of each component, with commas |

Further `##` lines are allowed and ignored. Those of `pca --labels` have the places and labels of the reference
people for [`ancestry`](ancestry.md).

The table has the columns `CHROM`, `POS`, `REF`, `ALT`, `COUNTED` (the allele that `c` counts, `ALT` or `REF`),
`FREQUENCY` (`p` of the counted allele, for the mean and the scale) and a loading `w = X' u / sqrt(M v)` for each
component (`PC1`, ...), of which the squares add up to 1. The file needs nothing else from its store.

## Projection

People of the store who are not in `--keep` are placed in the same table, and those of any store with
`--project`. With the sums over the alleles for which the person has a genotype:

1. `b = sum(x w) / sum(w^2)`. The division makes up for missing genotypes.
2. `t = b / sqrt(M v)`, the plain projection (`--uncorrected`).
3. `t / (1 - r / v)`, where `r = sum(x^2) / called - sum of all b^2 / M` is the mean square of what the
   components do not explain.

Step 3 is needed because the people of the calculation pulled the components towards their own genotypes. For
somebody else this pull is missing, and the plain projection lies too close to 0 (Lee, Zou and Wright 2010;
Zhang, Dey and Lee 2020). If the person were one of them, `t v = b sqrt(v / M) + t r` would hold, which gives
step 3. **So corrected values are on the scale of the reference people** in the table of `--out`, where each
component has length 1, and both can be compared directly. The formula neglects changes of the order of `1 / N`
and that similar components turn. The factor is at most 10; the status counts how often it would have been
larger. Such components are noise.

Measured with 41 of the 2,626 people left out, against their values in a calculation with everybody (slope, and
the root mean square error in standard deviations):

| | PC1 | PC3 | PC5 | PC7 | PC8 | PC9 | PC10 |
|---|---|---|---|---|---|---|---|
| Eigenvalue | 183 | 26 | 4.4 | 3.7 | 3.5 | 2.2 | 1.9 |
| Plain: slope | 0.999 | 0.978 | 0.802 | 0.784 | 0.748 | 0.652 | 0.618 |
| Plain: error | 0.002 | 0.022 | 0.18 | 0.24 | 0.27 | 0.14 | 0.43 |
| Corrected: slope | 1.004 | 1.004 | 1.003 | 1.000 | 1.001 | 0.936 | 0.954 |
| Corrected: error | 0.005 | 0.005 | 0.007 | 0.013 | 0.012 | 0.032 | 0.074 |

Do not project people of the calculation themselves: they have the pull already.

## Another store

- The coordinate systems must have the same name.
- An allele that the store has with `REF` and `ALT` the other way round (`alleles_swapped`) is counted as the
  other one. Alleles on the other strand are not recognised, and do not occur with the same `REF`.
- If the store does not list an allele, people with a hom-ref genotype or block at the position have two copies
  of `REF`, and all others have no genotype: "looked at and not found" is not "not looked at". A store of
  a VCF file without hom-ref blocks therefore has no genotypes there. If any allele is swapped, `REF` cannot be
  relied on, and alleles that are not listed are left out.
- The status has the number of alleles of the file, of those listed, swapped, and with a genotype of anybody
  (`alleles_with_genotypes`).

Fewer alleles make the place of a person less certain. With genotypes at `m` of the `M` alleles, the expected
error of a component, as a part of its standard deviation among the `N` reference people, is
`f sqrt(N r / v (1 / m - 1 / M))`, where `f = 1 / (1 - r / v)`. The status has it as `expected_error`. The command
fails if it is above 0.5 for the first component, and warns of others above 0.25. Measured with 2,626 reference
people of the 1000 Genomes Project, 62,294 alleles and 824 further people (`v` = 187, 90, 26, 20 for the first
four components and 4.4 for the fifth), against the same people with all alleles:

| Alleles missing | PC1 | PC2 | PC3 | PC4 | PC5 |
|---|---|---|---|---|---|
| 50 % | 0.015 | 0.023 | 0.045 | 0.050 | 0.12 |
| 80 % | 0.029 | 0.042 | 0.086 | 0.092 | 0.33 |
| 95 % | 0.064 | 0.095 | 0.18 | 0.21 | 0.69 |
| 99 % | 0.16 | 0.21 | 0.39 | 0.52 | 1.2 |

There is no trend towards 0: regressed on the values with all alleles, the slopes of the first four components
are 0.99 to 1.00 with 95 % missing.
