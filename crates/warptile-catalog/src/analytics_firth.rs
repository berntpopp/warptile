//! Firth's penalised likelihood ratio test of one allele in a logistic regression.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use crate::analytics_blocks::{self, Block, LANES, Lanes, times, vectorised};
use crate::analytics_linalg::{
    cholesky, dot, inverse_from_factor, solve_lower, solve_lower_transposed,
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

/// When the last step to a maximum needs no evaluation of where it leads. `gain` is the squared length
/// of the step in standard errors.
#[derive(Clone, Copy)]
struct Precise {
    /// Limit for the gain of the last step.
    gain: f64,
    /// Limit for the gain that the step after it would have. Gains shrink by the same factor each
    /// time or faster.
    left: f64,
}

/// The maximum is only needed for its value, whose error is that of the gain.
const VALUE: Precise = Precise {
    gain: 1e-9,
    left: 1e-13,
};
/// The coefficients are needed, too.
const COEFFICIENTS: Precise = Precise {
    gain: 1e-14,
    left: 1e-16,
};

/// Visited subjects of a [`Penalised`] likelihood.
struct Visited {
    predictors: Block,
    eta: Lanes,
    y: Lanes,
    /// Sum of `ln(1 + exp(eta))`.
    softplus: f64,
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
    fn visited(&self) -> Vec<Visited> {
        let rows = self.predictors.chunks(LANES.saturating_mul(self.width));
        rows.zip(self.subjects.chunks(LANES))
            .map(|(rows, subjects)| {
                let (mut eta, mut y) = ([0.0; LANES], [0.0; LANES]);
                for ((eta, y), subject) in eta.iter_mut().zip(&mut y).zip(subjects) {
                    (*eta, *y) = *subject;
                }
                Visited {
                    predictors: Block::new(rows, self.width),
                    softplus: analytics_blocks::logistic(&eta).1,
                    eta,
                    y,
                }
            })
            .collect()
    }

    fn at(&self, visited: &[Visited], change: &[f64]) -> Option<Slope> {
        vectorised(
            #[inline(always)]
            || self.at_with(visited, change),
        )
    }

    #[inline(always)]
    fn at_with(&self, visited: &[Visited], change: &[f64]) -> Option<Slope> {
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
        let mut points = Vec::with_capacity(visited.len());
        for block in visited {
            let mut eta = block.predictors.linear(change);
            for ((eta, y), start) in eta.iter_mut().zip(&block.y).zip(&block.eta) {
                value += y * *eta;
                *eta += start;
            }
            let (mu, softplus) = analytics_blocks::logistic(&eta);
            value -= softplus - block.softplus;
            let mut weights = mu;
            for weight in &mut weights {
                *weight *= 1.0 - *weight;
            }
            block.predictors.add_squares(&weights, &mut information);
            points.push((mu, weights));
        }
        let lower = cholesky(&information, f64::MIN_POSITIVE)?;
        let inverse = inverse_from_factor(&lower);
        value += lower
            .iter()
            .filter_map(|l| l.last())
            .map(|d| d.ln())
            .sum::<f64>();
        for (block, (mu, weights)) in visited.iter().zip(points) {
            let penalties = times(&weights, &block.predictors.quadratic_form(&inverse));
            let mut slopes = penalties;
            for ((slope, y), mu) in slopes.iter_mut().zip(&block.y).zip(&mu) {
                *slope = *slope * (0.5 - mu) + (y - mu);
            }
            block.predictors.add_products(&slopes, &mut gradient);
            // The curvature has this weight once more for the penalty.
            let weights = times(&weights, &penalties);
            block.predictors.add_squares(&weights, &mut information);
        }
        let lower = cholesky(&information, f64::MIN_POSITIVE)?;
        Some(Slope {
            value,
            gradient,
            lower,
        })
    }

    /// Maximum over the first `free` coefficients from `change`, which holds the result.
    fn climb(
        &self,
        visited: &[Visited],
        free: usize,
        change: &mut [f64],
        precise: Precise,
    ) -> Option<Slope> {
        let mut now = self.at(visited, change)?;
        let mut before = f64::INFINITY;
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
            let shrinks = before.is_finite() && gain * (gain / before) < precise.left;
            if gain < precise.gain && shrinks && largest <= MAX_STEP {
                now.value += 0.5 * gain;
                return Some(now);
            }
            before = gain;
            let mut next = self.at(visited, change);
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
                next = self.at(visited, change);
            }
            now = next?;
        }
        None
    }

    /// Estimate and signed root of the likelihood ratio statistic. `start` are changes of the
    /// covariate effects close to the maximum without the allele.
    pub(crate) fn maximise(&self, start: &[f64]) -> Option<Estimate> {
        let mut change = vec![0.0; self.width];
        for (change, start) in change.iter_mut().zip(start) {
            *change = *start;
        }
        let visited = self.visited();
        let without = self.climb(&visited, self.width.saturating_sub(1), &mut change, VALUE)?;
        let with = self.climb(&visited, self.width, &mut change, COEFFICIENTS)?;
        let beta = change.last().copied()?;
        let ratio = 2.0 * (with.value - without.value);
        Some(Estimate {
            beta,
            se: with.lower.last()?.last()?.recip(),
            z: ratio.max(0.0).sqrt().copysign(beta),
        })
    }
}
