SKAT p-values of the R package SKAT 2.2.5 (`method = "davies"`, `r.corr = 0`, no small-sample adjustment,
weights `dbeta(MAF, 1, 25)`) for simulated cohorts: columns are the trait `y`, covariates `x*` and dosages
`g*`. From the test fixtures of scholl-lab/variantcentrifuge (MIT), which also has the R scripts. In `missing_quantitative`,
SKAT leaves out alleles with more than 15% missing genotypes and replaces the others by the mean dosage,
its default for quantitative traits.
