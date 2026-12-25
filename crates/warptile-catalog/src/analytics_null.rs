//! Regression of a trait on the covariates alone, from which allele tests start.

use std::sync::OnceLock;

use crate::analytics_firth::{logistic, softplus};
use crate::analytics_linalg::{
    cholesky, dot, inverse_from_factor, quadratic_form, solve_lower, solve_lower_transposed,
};
use crate::analytics_relatives::Precision;

const MAX_ITERATIONS: usize = 100;

/// Fit without the allele.
#[derive(Clone)]
pub(crate) struct Null {
    pub(crate) coefficients: Vec<f64>,
    /// Lower rows of the information matrix, and its Cholesky factor.
    pub(crate) information: Vec<Vec<f64>>,
    pub(crate) lower: Vec<Vec<f64>>,
    /// Linear predictor, `NaN` for subjects left out.
    pub(crate) eta: Vec<f64>,
    /// `y - mu`, 0 for subjects left out.
    pub(crate) residual: Vec<f64>,
    /// `mu (1 - mu)`, 0 for subjects left out.
    pub(crate) weight: Vec<f64>,
    /// Whether the coefficients are at a maximum, which few cases or controls may not have.
    pub(crate) fitted: bool,
    /// Made when first needed.
    pub(crate) penalty: OnceLock<Penalty>,
    /// In a cohort with relatives, how the trait varies together between them.
    pub(crate) relatives: Option<Box<Precision>>,
}

/// First derivative of Firth's penalty for the covariates alone.
#[derive(Clone)]
pub(crate) struct Penalty {
    /// By the linear predictor of each subject.
    pub(crate) slopes: Vec<f64>,
    /// By the coefficients.
    pub(crate) gradient: Vec<f64>,
}

/// Marks the subjects with a phenotype that are not in `excluded` (ascending).
pub(crate) fn taking_part(y: &[f64], excluded: &[u32]) -> Vec<bool> {
    let excluded = excluded.iter().filter_map(|&s| usize::try_from(s).ok());
    let mut excluded = excluded.peekable();
    let subjects = y.iter().enumerate();
    subjects
        .map(|(s, y)| excluded.next_if_eq(&s).is_none() && !y.is_nan())
        .collect()
}

fn offset_of(offset: Option<&[f64]>, subject: usize) -> f64 {
    offset.and_then(|o| o.get(subject)).copied().unwrap_or(0.0)
}

impl Null {
    /// Newton's method from `start`, with a known part `offset` of the linear predictor of each
    /// subject. `None` if there is no finite maximum.
    pub(crate) fn fit(
        y: &[f64],
        rows: &[f64],
        offset: Option<&[f64]>,
        start: &[f64],
        taking_part: &[bool],
    ) -> Option<Self> {
        let width = start.len();
        let subjects = || {
            let all = rows.chunks_exact(width).zip(y).zip(taking_part);
            let all = all.enumerate().filter(|(_, (_, part))| **part);
            all.map(|(s, (subject, _))| (subject, offset_of(offset, s)))
        };
        let mut coefficients = start.to_vec();
        let mut previous = f64::NEG_INFINITY;
        let mut step = vec![0.0; width];
        for _ in 0..MAX_ITERATIONS {
            let mut gradient = vec![0.0; width];
            let mut information: Vec<Vec<f64>> = (1..=width).map(|len| vec![0.0; len]).collect();
            let (mut likelihood, mut weights) = (0.0, 0.0);
            for ((row, &y), offset) in subjects() {
                let eta = dot(row, &coefficients) + offset;
                let mu = logistic(eta);
                let weight = mu * (1.0 - mu);
                weights += weight;
                likelihood += y.mul_add(eta, -softplus(eta));
                let lines = information.iter_mut().zip(&mut gradient);
                for ((line, gradient), x) in lines.zip(row) {
                    *gradient += (y - mu) * x;
                    let weighted = weight * x;
                    for (sum, x) in line.iter_mut().zip(row) {
                        *sum += weighted * x;
                    }
                }
            }
            if likelihood < previous - 1e-9 * previous.abs() {
                for (coefficient, step) in coefficients.iter_mut().zip(&mut step) {
                    *step *= 0.5;
                    *coefficient -= *step;
                }
                continue;
            }
            previous = likelihood;
            let lower = cholesky(&information, 1e-8 * weights)?;
            step = solve_lower_transposed(&lower, &solve_lower(&lower, &gradient));
            if step.iter().all(|s| s.abs() < 1e-9) {
                let mut out = Self::at(coefficients, y, rows, offset, taking_part);
                (out.information, out.lower, out.fitted) = (information, lower, true);
                return Some(out);
            }
            for (coefficient, step) in coefficients.iter_mut().zip(&step) {
                *coefficient += step;
            }
        }
        None
    }

    /// Least squares, with a weight of 1 for everyone. `None` without subjects.
    pub(crate) fn linear(
        y: &[f64],
        rows: &[f64],
        width: usize,
        taking_part: &[bool],
    ) -> Option<Self> {
        let mut information: Vec<Vec<f64>> = (1..=width).map(|len| vec![0.0; len]).collect();
        let mut products = vec![0.0; width];
        let subjects = || {
            let all = rows.chunks_exact(width).zip(y).zip(taking_part);
            all.filter(|(_, part)| **part).map(|(subject, _)| subject)
        };
        let mut n = 0.0_f64;
        for (row, y) in subjects() {
            n += 1.0;
            for ((line, product), x) in information.iter_mut().zip(&mut products).zip(row) {
                *product += x * y;
                for (sum, other) in line.iter_mut().zip(row) {
                    *sum += x * other;
                }
            }
        }
        let lower = cholesky(&information, (1e-8 * n).max(f64::MIN_POSITIVE))?;
        let coefficients = solve_lower_transposed(&lower, &solve_lower(&lower, &products));
        let mut out = Self::at(coefficients, y, rows, None, taking_part);
        let subjects = y.iter().zip(&out.eta);
        let values = subjects.zip(out.residual.iter_mut().zip(&mut out.weight));
        for ((y, eta), (residual, weight)) in values.filter(|((_, eta), _)| !eta.is_nan()) {
            (*residual, *weight) = (y - eta, 1.0);
        }
        (out.information, out.lower, out.fitted) = (information, lower, true);
        Some(out)
    }

    /// The likelihood at `start`, for subjects among whom it has no maximum.
    pub(crate) fn unfitted(
        y: &[f64],
        rows: &[f64],
        start: &[f64],
        taking_part: &[bool],
    ) -> Option<Self> {
        let mut out = Self::at(start.to_vec(), y, rows, None, taking_part);
        out.information = (1..=start.len()).map(|len| vec![0.0; len]).collect();
        for (row, weight) in rows.chunks_exact(start.len()).zip(&out.weight) {
            for (line, x) in out.information.iter_mut().zip(row) {
                for (sum, other) in line.iter_mut().zip(row) {
                    *sum += weight * x * other;
                }
            }
        }
        out.lower = cholesky(&out.information, 1e-8 * out.weight.iter().sum::<f64>())?;
        Some(out)
    }

    /// Values per subject, without the information.
    pub(crate) fn at(
        coefficients: Vec<f64>,
        y: &[f64],
        rows: &[f64],
        offset: Option<&[f64]>,
        taking_part: &[bool],
    ) -> Self {
        let mut out = Self {
            eta: vec![f64::NAN; y.len()],
            residual: vec![0.0; y.len()],
            weight: vec![0.0; y.len()],
            fitted: false,
            penalty: OnceLock::new(),
            relatives: None,
            coefficients,
            information: Vec::new(),
            lower: Vec::new(),
        };
        let values = out.eta.iter_mut().zip(&mut out.residual);
        let values = values.zip(&mut out.weight);
        let subjects = rows.chunks_exact(out.coefficients.len()).zip(y);
        let subjects = subjects.zip(taking_part).zip(values).enumerate();
        for (s, (((row, y), part), ((eta, residual), weight))) in subjects {
            if !part {
                continue;
            }
            *eta = dot(row, &out.coefficients) + offset_of(offset, s);
            let mu = logistic(*eta);
            *residual = y - mu;
            *weight = mu * (1.0 - mu);
        }
        out
    }

    pub(crate) fn penalty(&self, rows: &[f64]) -> &Penalty {
        self.penalty.get_or_init(|| {
            let inverse = inverse_from_factor(&self.lower);
            let mut gradient = vec![0.0; self.coefficients.len()];
            let subjects = rows.chunks_exact(self.coefficients.len()).zip(&self.eta);
            let slopes = subjects
                .zip(&self.weight)
                .map(|((row, &eta), &weight)| {
                    if eta.is_nan() {
                        return 0.0;
                    }
                    let slope = weight * quadratic_form(&inverse, row) * (0.5 - logistic(eta));
                    for (sum, x) in gradient.iter_mut().zip(row) {
                        *sum += slope * x;
                    }
                    slope
                })
                .collect();
            Penalty { slopes, gradient }
        })
    }
}
