SKAT p-values of the R package SKAT 2.2.5 (`method = "davies"`, `r.corr = 0`, no small-sample adjustment,
weights `dbeta(MAF, 1, 25)`) for simulated cohorts: columns are the trait `y`, covariates `x*` and dosages
`g*`. From the test fixtures of scholl-lab/variantcentrifuge (MIT), which also has the R scripts. In `missing_quantitative`,
SKAT leaves out alleles with more than 15% missing genotypes and replaces the others by the mean dosage,
its default for quantitative traits.

`skato_reference.csv`: SKAT-O of the same cohorts, after `added_burden` times the sum of the dosages was added to the
trait. `p_value` was calculated for this repository by importance sampling of the scores (seeded; 20 million, and 60
million from 22 distributions for `n300`, where a first run with 4 missed part of the far tail) with quantiles from
Ruben's series; `r_package` is `SKAT(method = "SKATO")` of SKAT 2.2.5, which approximates.
