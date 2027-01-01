//! Offending covariate diagnosis for logistic null-model separation (`#84.4`).

use std::sync::Arc;

use super::Trait;
use crate::analytics_null::Null;

/// Whether a covariate has two values among the subjects of a trait.
pub(super) fn varies(column: &[Option<f64>], y: &[Option<f64>]) -> bool {
    let mut vals = column.iter().zip(y).filter_map(|(x, y)| y.and(*x));
    vals.next()
        .is_some_and(|first| vals.any(|x| (x - first).abs() > 0.0))
}

/// Formats a clear separation error naming the offending covariate column(s).
pub(super) fn format_separation_error(
    y: &[f64],
    columns: &[Vec<f64>],
    names: &[&str],
    taking_part: &[bool],
) -> String {
    let offenders = diagnose_separating_covariates(y, columns, names, taking_part);
    if !offenders.is_empty() {
        return format!(
            "covariate(s) [{}] separate cases from controls (almost) completely, so an \
             association cannot be tested; remove the separating covariate or pass \
             --skip-failed-traits",
            offenders.join(", ")
        );
    }
    if !names.is_empty() {
        return format!(
            "covariates [{}] jointly separate cases from controls (almost) completely, so an \
             association cannot be tested; remove a separating covariate or pass \
             --skip-failed-traits",
            names.join(", ")
        );
    }
    "the covariates separate cases from controls (almost) completely, so an association cannot be \
     tested; remove the covariate that does"
        .to_owned()
}

/// Identifies covariate column name(s) causing complete or quasi-complete separation.
/// Checks univariate range separation (including binary `0/1` indicators with zero cases or zero
/// controls in one level) first, then falls back to leave-one-out logistic refits when `<= 32`
/// covariates are present.
fn diagnose_separating_covariates(
    y: &[f64],
    columns: &[Vec<f64>],
    names: &[&str],
    taking_part: &[bool],
) -> Vec<String> {
    let mut offenders = Vec::new();
    for (col, &name) in columns.iter().zip(names) {
        if is_univariate_separator(y, col, taking_part) {
            offenders.push(name.to_owned());
        }
    }
    if !offenders.is_empty() || columns.len() <= 1 || columns.len() > 32 {
        return offenders;
    }
    // Leave-one-out check for multivariate / quasi-complete separation.
    let n = y.len();
    let reduced_width = columns.len(); // intercept + (P - 1) covariates
    let mut rows = Vec::with_capacity(n.saturating_mul(reduced_width));
    let start = vec![0.0; reduced_width];
    for (drop_idx, &name) in names.iter().enumerate() {
        rows.clear();
        for s in 0..n {
            rows.push(1.0);
            for (c_idx, col) in columns.iter().enumerate() {
                if c_idx != drop_idx
                    && let Some(&v) = col.get(s)
                {
                    rows.push(v);
                }
            }
        }
        if Null::fit(y, &rows, None, &start, taking_part).is_some() {
            offenders.push(name.to_owned());
        }
    }
    offenders
}

/// Returns `true` if `col` separates cases (`y > 0.5`) from controls (`y <= 0.5`) univariately:
/// either `max_case <= min_ctrl`, `max_ctrl <= min_case`, or a binary covariate has a level with
/// only cases or only controls (quasi-complete separation, e.g. `15/0` on an indicator column).
fn is_univariate_separator(y: &[f64], col: &[f64], taking_part: &[bool]) -> bool {
    let (mut min_case, mut max_case) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut min_ctrl, mut max_ctrl) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut distinct: Vec<f64> = Vec::with_capacity(3);
    for ((&yi, &xi), &active) in y.iter().zip(col).zip(taking_part) {
        if !active || yi.is_nan() || !xi.is_finite() {
            continue;
        }
        if yi > 0.5 {
            min_case = min_case.min(xi);
            max_case = max_case.max(xi);
        } else {
            min_ctrl = min_ctrl.min(xi);
            max_ctrl = max_ctrl.max(xi);
        }
        if distinct.len() <= 2 && !distinct.iter().any(|&v| (v - xi).abs() <= 1e-12) {
            distinct.push(xi);
        }
    }
    if !min_case.is_finite() || !min_ctrl.is_finite() {
        return false;
    }
    if max_case <= min_ctrl + 1e-12 || max_ctrl <= min_case + 1e-12 {
        return true;
    }
    if distinct.len() == 2 {
        for &val in &distinct {
            let (mut c_cases, mut c_ctrls) = (0_u64, 0_u64);
            for ((&yi, &xi), &active) in y.iter().zip(col).zip(taking_part) {
                if active && !yi.is_nan() && (xi - val).abs() <= 1e-12 {
                    if yi > 0.5 {
                        c_cases = c_cases.saturating_add(1);
                    } else {
                        c_ctrls = c_ctrls.saturating_add(1);
                    }
                }
            }
            if (c_cases > 0 && c_ctrls == 0) || (c_ctrls > 0 && c_cases == 0) {
                return true;
            }
        }
    }
    false
}

/// Traits with the same subjects and covariates need the predictors only once.
pub(super) fn share_rows(traits: &mut [Trait]) {
    for nth in 1..traits.len() {
        let (before, rest) = traits.split_at_mut(nth);
        if let Some(t) = rest.first_mut()
            && let Some(same) = before.iter().find(|other| other.rows == t.rows)
        {
            (t.rows, t.views) = (Arc::clone(&same.rows), Arc::clone(&same.views));
        }
    }
}
