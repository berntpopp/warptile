//! Phenotypes and covariates of linear regressions as numbers, with `NaN` for missing values.

use warptile_core::CoreError;

use crate::analytics_linalg::subtract_mean;

/// Phenotype and covariate values of one GWAS; `NaN` marks a missing value.
pub(crate) struct Table {
    pub(crate) n_subjects: usize,
    pub(crate) phenotypes: Vec<Vec<f64>>,
    pub(crate) covariates: Vec<Vec<f64>>,
}

pub(crate) fn dense_columns(
    what: &str,
    columns: &[Vec<Option<f64>>],
    n_subjects: usize,
) -> Result<Vec<Vec<f64>>, CoreError> {
    let dense = |(i, column): (usize, &Vec<Option<f64>>)| {
        if column.len() != n_subjects {
            return Err(CoreError::Codec(format!(
                "{what} {i} length {} does not match live subject count {n_subjects}",
                column.len()
            )));
        }
        if let Some(bad) = column.iter().flatten().find(|v| !v.is_finite()) {
            return Err(CoreError::Codec(format!(
                "non-finite value {bad} in {what} {i}"
            )));
        }
        Ok(column.iter().map(|v| v.unwrap_or(f64::NAN)).collect())
    };
    columns.iter().enumerate().map(dense).collect()
}

pub(crate) fn value(column: &[f64], subject: usize) -> f64 {
    column.get(subject).copied().unwrap_or(f64::NAN)
}

pub(crate) fn is_constant(column: &[f64], members: &[usize]) -> bool {
    let mut values = members.iter().map(|&s| value(column, s));
    let first = values.next();
    values.all(|v| Some(v) == first)
}

/// Values of `members`, shifted to mean zero.
pub(crate) fn centred(column: &[f64], members: &[usize]) -> Vec<f64> {
    let mut out: Vec<f64> = members.iter().map(|&s| value(column, s)).collect();
    subtract_mean(&mut out);
    out
}
