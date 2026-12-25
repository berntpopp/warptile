//! Firth's penalised likelihood ratio test of one allele in a logistic regression.

use crate::analytics_linalg::{
    cholesky, dot, inverse_from_factor, quadratic_form, solve_lower, solve_lower_transposed,
};

const MAX_ITERATIONS: usize = 100;
/// Largest change of a coefficient in one iteration of Firth's method.
const MAX_STEP: f64 = 5.0;

pub(crate) fn logistic(eta: f64) -> f64 {
    1.0 / (1.0 + (-eta).exp())
}

/// `ln(1 + exp(x))`.
pub(crate) fn softplus(x: f64) -> f64 {
    x.max(0.0) + (-x.abs()).exp().ln_1p()
}

/// Effect of an allele on the log odds.
pub(crate) struct Estimate {
    pub(crate) beta: f64,
    pub(crate) se: f64,
    pub(crate) z: f64,
}

/// Log likelihood of changes to the covariate effects and of the allele's effect, the last
/// coefficient, with Firth's penalty: half the log determinant of the information.
pub(crate) struct Penalised {
    pub(crate) width: usize,
    /// Per visited subject, the predictors and the dosage.
    pub(crate) predictors: Vec<f64>,
    /// Per visited subject, the linear predictor without the allele and the trait.
    pub(crate) subjects: Vec<(f64, f64)>,
    /// Gradient and information, without the allele, of the subjects that are not visited.
    pub(crate) rest_gradient: Vec<f64>,
    pub(crate) rest_information: Vec<Vec<f64>>,
}

/// A [`Penalised`] likelihood at one point.
struct Slope {
    /// Up to a constant.
    value: f64,
    gradient: Vec<f64>,
    /// Cholesky factor of the curvature. The information alone is a poor guide to the maximum when
    /// an allele has few carriers: with one carrier it is half the curvature.
    lower: Vec<Vec<f64>>,
}

impl Penalised {
    fn at(&self, change: &[f64]) -> Option<Slope> {
        let mut information = self.rest_information.clone();
        let mut gradient = self.rest_gradient.clone();
        let mut value = dot(&gradient, change);
        for ((line, gradient), x) in information.iter().zip(&mut gradient).zip(change) {
            // The matrix is symmetric and only its lower half is kept.
            let row = dot(line, change);
            value -= x * (row - 0.5 * line.last()? * x);
            *gradient -= row;
        }
        for (line, x) in information.iter().zip(change) {
            let before = line.split_last().map_or(&[][..], |(_, before)| before);
            for (gradient, v) in gradient.iter_mut().zip(before) {
                *gradient -= v * x;
            }
        }
        let mut visited = Vec::with_capacity(self.subjects.len());
        for (row, &(eta, y)) in self.predictors.chunks_exact(self.width).zip(&self.subjects) {
            let shift = dot(row, change);
            let mu = logistic(eta + shift);
            let weight = mu * (1.0 - mu);
            value += y * shift - (softplus(eta + shift) - softplus(eta));
            for (line, x) in information.iter_mut().zip(row) {
                let weighted = weight * x;
                for (sum, x) in line.iter_mut().zip(row) {
                    *sum += weighted * x;
                }
            }
            visited.push((y - mu, weight, 0.5 - mu));
        }
        let lower = cholesky(&information, f64::MIN_POSITIVE)?;
        let inverse = inverse_from_factor(&lower);
        value += lower
            .iter()
            .filter_map(|l| l.last())
            .map(|d| d.ln())
            .sum::<f64>();
        for (row, (residual, weight, skew)) in self.predictors.chunks_exact(self.width).zip(visited)
        {
            // The curvature has this weight once more for the penalty.
            let penalty = weight * quadratic_form(&inverse, row);
            let slope = penalty.mul_add(skew, residual);
            for ((line, gradient), x) in information.iter_mut().zip(&mut gradient).zip(row) {
                *gradient += slope * x;
                let weighted = weight * penalty * x;
                for (sum, x) in line.iter_mut().zip(row) {
                    *sum += weighted * x;
                }
            }
        }
        let lower = cholesky(&information, f64::MIN_POSITIVE)?;
        Some(Slope {
            value,
            gradient,
            lower,
        })
    }

    /// Maximum over the first `free` coefficients from `change`, which holds the result.
    fn climb(&self, free: usize, change: &mut [f64]) -> Option<Slope> {
        let mut now = self.at(change)?;
        for _ in 0..MAX_ITERATIONS {
            // The factor of the leading part of a matrix is the leading part of its factor.
            let lower = now.lower.get(..free)?;
            let scaled = solve_lower(lower, now.gradient.get(..free)?);
            let gain = dot(&scaled, &scaled);
            if gain.is_nan() {
                return None;
            }
            if gain < 1e-16 {
                return Some(now);
            }
            let mut step = solve_lower_transposed(lower, &scaled);
            let largest = step.iter().fold(0.0_f64, |m, s| m.max(s.abs()));
            if largest > MAX_STEP {
                for s in &mut step {
                    *s *= MAX_STEP / largest;
                }
            }
            for (x, s) in change.iter_mut().zip(&step) {
                *x += s;
            }
            let mut next = self.at(change);
            // Near the maximum the change is below the rounding of the value.
            let floor = now.value - 1e-10 * now.value.abs().max(1.0);
            let mut halvings = 0..30;
            while next
                .as_ref()
                .is_none_or(|n| n.value.is_nan() || n.value < floor)
            {
                halvings.next()?;
                for (x, s) in change.iter_mut().zip(&mut step) {
                    *s *= 0.5;
                    *x -= *s;
                }
                next = self.at(change);
            }
            now = next?;
        }
        None
    }

    /// Estimate and signed root of the likelihood ratio statistic.
    pub(crate) fn maximise(&self) -> Option<Estimate> {
        let mut change = vec![0.0; self.width];
        let without = self.climb(self.width.saturating_sub(1), &mut change)?;
        let with = self.climb(self.width, &mut change)?;
        let beta = change.last().copied()?;
        let ratio = 2.0 * (with.value - without.value);
        Some(Estimate {
            beta,
            se: with.lower.last()?.last()?.recip(),
            z: ratio.max(0.0).sqrt().copysign(beta),
        })
    }
}
