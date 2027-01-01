//! Firth's penalised likelihood ratio test of one allele in a logistic regression.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use fearless_simd::Simd;

use crate::analytics_blocks::{self, Block, LANES, Lanes, Squares, times, with_vectors};
use crate::analytics_linalg::{
    cholesky, dot, inverse_from_factor, solve_lower, solve_lower_transposed,
};
use crate::analytics_null::Null;

const MAX_ITERATIONS: usize = 100;
/// Most maxima are found earlier, and faster without [learning](Precise::learns_from).
const LEARNS_FROM: usize = 10;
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
#[derive(Debug, Clone, Copy, PartialEq)]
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

impl Penalised {
    pub(crate) fn new(width: usize) -> Self {
        Self {
            width,
            predictors: Vec::new(),
            subjects: Vec::new(),
            rest_gradient: vec![0.0; width],
            rest_information: (1..=width).map(|len| vec![0.0; len]).collect(),
        }
    }

    /// Visits a subject that is part of the rest until now, with this weight and slope.
    pub(crate) fn visit_apart(
        &mut self,
        row: &[f64],
        dosage: f64,
        subject: (f64, f64),
        weight: f64,
        slope: f64,
    ) {
        let rest = self
            .rest_information
            .iter_mut()
            .zip(&mut self.rest_gradient);
        for ((line, gradient), x) in rest.zip(row) {
            *gradient -= slope * x;
            for (sum, other) in line.iter_mut().zip(row) {
                *sum -= weight * x * other;
            }
        }
        self.predictors.extend_from_slice(row);
        self.predictors.push(dosage);
        self.subjects.push(subject);
    }
}

/// When the last step to a maximum needs no evaluation of where it leads. `gain` is the squared length
/// of the step in standard errors.
#[derive(Clone, Copy)]
pub(crate) struct Precise {
    /// Limit for the gain of the last step.
    gain: f64,
    /// Limit for the gain that the step after it would have. Gains shrink by the same factor each
    /// time or faster.
    left: f64,
    /// Largest error of the value from rounding, relative to it. A smaller fall is none.
    rounding: f64,
    /// From which iteration on the curvature is corrected by how the gradient changed along earlier steps.
    /// Without this, the steps get tiny if all cases and hardly any control have the allele.
    learns_from: usize,
}

impl Precise {
    /// For [`Screen::exact`](crate::analytics_screen::Screen::exact), whose sums are partly in single
    /// precision.
    pub(crate) const fn near(self) -> Self {
        Self {
            rounding: 1e-8,
            learns_from: 0,
            ..self
        }
    }
}

/// A start within this squared distance of a maximum, in standard errors, leads to the same one.
pub(crate) const SAME_MAXIMUM: f64 = 0.25;

/// The maximum is only needed for its value, whose error is that of the gain.
pub(crate) const VALUE: Precise = Precise {
    gain: 1e-7,
    left: 1e-11,
    rounding: 1e-10,
    learns_from: LEARNS_FROM,
};
/// The coefficients are needed, too.
pub(crate) const COEFFICIENTS: Precise = Precise {
    gain: 1e-10,
    left: 1e-14,
    rounding: 1e-10,
    learns_from: LEARNS_FROM,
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
pub(crate) struct Slope {
    /// Up to a constant.
    pub(crate) value: f64,
    pub(crate) gradient: Vec<f64>,
    /// Cholesky factor of the curvature. The information alone is a poor guide to the maximum when
    /// an allele has few carriers: with one carrier it is half the curvature.
    pub(crate) lower: Vec<Vec<f64>>,
}

impl Slope {
    /// Whether this is another maximum, and not the same one with a rounding error.
    pub(crate) fn differs_from(&self, other: &Self) -> bool {
        (self.value - other.value).abs() > 1e-7
    }

    /// Whether a point at the distance `x` leads to the same maximum.
    pub(crate) fn is_close(&self, x: impl Iterator<Item = f64>) -> bool {
        squared_length(&self.lower, x) < SAME_MAXIMUM
    }

    /// The test from the maximum with the allele and its effect `beta` there, and the largest value without.
    pub(crate) fn estimate(&self, beta: f64, without: f64) -> Option<Estimate> {
        let ratio = 2.0 * (self.value - without);
        Some(Estimate {
            beta,
            se: self.lower.last()?.last()?.recip(),
            z: ratio.max(0.0).sqrt().copysign(beta),
        })
    }
}

/// Squared length of `L' x`, the distance `x` in standard errors.
fn squared_length(lower: &[Vec<f64>], x: impl Iterator<Item = f64>) -> f64 {
    let mut scaled = vec![0.0; lower.len()];
    for (line, x) in lower.iter().zip(x) {
        for (sum, l) in scaled.iter_mut().zip(line) {
            *sum += l * x;
        }
    }
    dot(&scaled, &scaled)
}

/// `L L' x` for a triangular `L` given by its rows and an `x` that is 0 beyond its end.
fn product_with_square(lower: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    let mut scaled = vec![0.0; lower.len()];
    for (line, x) in lower.iter().zip(x) {
        for (sum, l) in scaled.iter_mut().zip(line) {
            *sum += l * x;
        }
    }
    lower.iter().map(|line| dot(line, &scaled)).collect()
}

/// Steps and the changes of the gradient that they led to.
#[derive(Default)]
struct Learned(Vec<(Vec<f64>, Vec<f64>)>);

impl Learned {
    /// The step for the curvature `L L'`, corrected so that it explains all earlier
    /// changes of the gradient (the two loops of the BFGS method).
    fn step(&self, lower: &[Vec<f64>], gradient: &[f64]) -> Vec<f64> {
        let mut rest = gradient.to_vec();
        let mut shares = Vec::with_capacity(self.0.len());
        for (step, change) in self.0.iter().rev() {
            let share = dot(step, &rest) / dot(step, change);
            for (rest, change) in rest.iter_mut().zip(change) {
                *rest -= share * change;
            }
            shares.push(share);
        }
        let mut out = solve_lower_transposed(lower, &solve_lower(lower, &rest));
        for ((step, change), share) in self.0.iter().zip(shares.iter().rev()) {
            let more = share - dot(change, &out) / dot(step, change);
            for (out, step) in out.iter_mut().zip(step) {
                *out += more * step;
            }
        }
        out
    }

    fn add(&mut self, step: Vec<f64>, before: &[f64], after: &[f64]) {
        let change: Vec<f64> = before.iter().zip(after).map(|(a, b)| a - b).collect();
        // Otherwise the likelihood bends the other way.
        if dot(&step, &change) > 0.0 {
            self.0.push((step, change));
        }
    }
}

/// Maximum over the first `free` coefficients from `change`, which holds the result. `now` is the
/// likelihood there, and `at` gives it anywhere.
pub(crate) fn climb(
    at: impl Fn(&[f64]) -> Option<Slope>,
    free: usize,
    change: &mut [f64],
    mut now: Slope,
    precise: Precise,
) -> Option<Slope> {
    let mut before = f64::INFINITY;
    let mut learned = Learned::default();
    for nth in 0..MAX_ITERATIONS {
        // The factor of the leading part of a matrix is the leading part of its factor.
        let lower = now.lower.get(..free)?;
        let gradient = now.gradient.get(..free)?;
        let (mut step, gain) = if learned.0.is_empty() {
            let scaled = solve_lower(lower, gradient);
            (
                solve_lower_transposed(lower, &scaled),
                dot(&scaled, &scaled),
            )
        } else {
            let step = learned.step(lower, gradient);
            let gain = dot(&step, gradient);
            (step, gain)
        };
        if gain.is_nan() {
            return None;
        }
        if gain < 1e-16 {
            return Some(now);
        }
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
            let lost = product_with_square(&now.lower, &step);
            for (gradient, lost) in now.gradient.iter_mut().zip(lost) {
                *gradient -= lost;
            }
            return Some(now);
        }
        before = gain;
        let mut next = at(change);
        // Near the maximum the change is below the rounding of the value.
        let floor = now.value - precise.rounding * now.value.abs().max(1.0);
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
            next = at(change);
        }
        let next = next?;
        if nth >= precise.learns_from {
            learned.add(step, now.gradient.get(..free)?, &next.gradient);
        }
        now = next;
    }
    None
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
                    softplus: with_vectors!(simd => analytics_blocks::logistic(simd, &eta)).1,
                    eta,
                    y,
                }
            })
            .collect()
    }

    fn at(&self, visited: &[Visited], change: &[f64]) -> Option<Slope> {
        with_vectors!(simd => self.at_with(simd, visited, change))
    }

    #[inline(always)]
    fn at_with<S: Simd>(&self, simd: S, visited: &[Visited], change: &[f64]) -> Option<Slope> {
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
        let mut squares = Squares::new(self.width);
        let mut points = Vec::with_capacity(visited.len());
        for block in visited {
            let mut eta = block.predictors.linear(simd, change);
            for ((eta, y), start) in eta.iter_mut().zip(&block.y).zip(&block.eta) {
                value += y * *eta;
                *eta += start;
            }
            let (mu, softplus) = analytics_blocks::logistic(simd, &eta);
            value -= softplus - block.softplus;
            let mut weights = mu;
            for weight in &mut weights {
                *weight *= 1.0 - *weight;
            }
            block.predictors.add_squares(simd, &weights, &mut squares);
            points.push((mu, weights));
        }
        squares.add_to(&mut information);
        let lower = cholesky(&information, f64::MIN_POSITIVE)?;
        let inverse = inverse_from_factor(&lower);
        value += lower
            .iter()
            .filter_map(|l| l.last())
            .map(|d| d.ln())
            .sum::<f64>();
        let mut squares = Squares::new(self.width);
        for (block, (mu, weights)) in visited.iter().zip(points) {
            let penalties = times(&weights, &block.predictors.quadratic_form(simd, &inverse));
            let mut slopes = penalties;
            for ((slope, y), mu) in slopes.iter_mut().zip(&block.y).zip(&mu) {
                *slope = *slope * (0.5 - mu) + (y - mu);
            }
            block.predictors.add_products(simd, &slopes, &mut gradient);
            // The curvature has this weight once more for the penalty.
            let weights = times(&weights, &penalties);
            block.predictors.add_squares(simd, &weights, &mut squares);
        }
        squares.add_to(&mut information);
        let lower = cholesky(&information, f64::MIN_POSITIVE)?;
        Some(Slope {
            value,
            gradient,
            lower,
        })
    }

    /// Covariates without an allele, for the subjects of `null`.
    pub(crate) fn of_covariates(null: &Null, y: &[f64], rows: &[f64]) -> Self {
        let width = null.coefficients.len();
        let mut out = Self {
            width,
            predictors: Vec::with_capacity(rows.len()),
            subjects: Vec::with_capacity(y.len()),
            rest_gradient: vec![0.0; width],
            rest_information: (1..=width).map(|len| vec![0.0; len]).collect(),
        };
        let subjects = null.eta.iter().zip(y).zip(rows.chunks(width));
        for ((&eta, &y), row) in subjects.filter(|((eta, _), _)| !eta.is_nan()) {
            out.predictors.extend_from_slice(row);
            out.subjects.push((eta, y));
        }
        out
    }

    /// The coefficients at the maximum, from `start`.
    pub(crate) fn coefficients(&self, start: &[f64]) -> Option<Vec<f64>> {
        let mut change = start.to_vec();
        let visited = self.visited();
        let at = |change: &[f64]| self.at(&visited, change);
        let now = at(&change)?;
        climb(at, self.width, &mut change, now, COEFFICIENTS)?;
        Some(change)
    }

    /// Likelihood ratio statistic of all coefficients behind the first `covariates`, together.
    pub(crate) fn likelihood_ratio(&self, covariates: usize) -> Option<f64> {
        let visited = self.visited();
        let at = |change: &[f64]| self.at(&visited, change);
        let mut change = vec![0.0; self.width];
        let now = at(&change)?;
        let without = climb(at, covariates, &mut change, now, VALUE)?;
        let value = without.value;
        let with = climb(at, self.width, &mut change, without, VALUE)?;
        Some((2.0 * (with.value - value)).max(0.0))
    }

    /// Estimate and signed root of the likelihood ratio statistic. `starts` are changes of the
    /// covariate effects that may be close to the maximum without the allele.
    ///
    /// With few cases there can be two maxima, for example if a covariate marks people without any
    /// case. The highest one that the starts lead to counts, with and without the allele.
    pub(crate) fn maximise(&self, starts: &[&[f64]]) -> Option<Estimate> {
        let visited = self.visited();
        let at = |change: &[f64]| self.at(&visited, change);
        let covariates = self.width.saturating_sub(1);
        let mut without: Vec<(Vec<f64>, Slope)> = Vec::with_capacity(starts.len());
        for start in starts {
            let mut change = vec![0.0; self.width];
            for (change, start) in change.iter_mut().zip(*start) {
                *change = *start;
            }
            let is_close = |(found, slope): &(Vec<f64>, Slope)| {
                slope.is_close(change.iter().zip(found).map(|(a, b)| a - b))
            };
            if without.iter().any(is_close) {
                continue;
            }
            let found = at(&change).and_then(|now| climb(at, covariates, &mut change, now, VALUE));
            if let Some(found) = found
                && without.iter().all(|(_, w)| w.differs_from(&found))
            {
                without.push((change, found));
            }
        }
        let value = without.iter().map(|(_, w)| w.value).reduce(f64::max)?;
        let mut with: Option<(f64, Slope)> = None;
        for (mut change, start) in without {
            let found = climb(at, self.width, &mut change, start, COEFFICIENTS);
            if let Some(found) = found
                && with.as_ref().is_none_or(|(_, w)| found.value > w.value)
            {
                with = Some((change.last().copied()?, found));
            }
        }
        let (beta, with) = with?;
        with.estimate(beta, value)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn the_higher_of_two_maxima_counts() {
        // Subjects, covariate, dosage and cases. Most subjects with a high value of the covariate have
        // no case, so that its effect may be small or large.
        let groups = [
            (10, 0.0, 0.0, 2),
            (6, 0.0, 1.0, 0),
            (81, 11.0, 0.0, 0),
            (25, 1.0, 0.0, 1),
        ];
        let mut all = Penalised {
            width: 3,
            predictors: Vec::new(),
            subjects: Vec::new(),
            rest_gradient: vec![0.0; 3],
            rest_information: (1..=3).map(|len| vec![0.0; len]).collect(),
        };
        for (subjects, covariate, dosage, cases) in groups {
            for nth in 0..subjects {
                all.predictors.extend([1.0, covariate, dosage]);
                all.subjects.push((0.0, f64::from(u8::from(nth < cases))));
            }
        }
        let (small, large): (&[f64], &[f64]) = (&[-2.0, 0.0], &[-1.6, -1.1]);
        let z = |starts: &[&[f64]]| all.maximise(starts).unwrap().z;
        assert!((z(&[small]) - z(&[large])).abs() > 0.1);
        for both in [[small, large], [large, small]] {
            assert!((z(&both) - z(&[small])).abs() < 1e-6);
        }
    }
}
