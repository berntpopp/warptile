//! Regression of a trait on the covariates alone, from which allele tests start.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use std::borrow::Cow;
use std::sync::OnceLock;

use fearless_simd::Simd;

use crate::analytics_blocks::{self, Block, LANES, lanes, with_vectors};
use crate::analytics_firth::{logistic, softplus};
use crate::analytics_linalg::{
    cholesky, dot, inverse_from_factor, is_explained, quadratic_form, solve_lower,
    solve_lower_transposed,
};
use crate::analytics_orders::Faster;
use crate::analytics_planes::{Coded, commonest};
use crate::analytics_relatives::Precision;
use crate::analytics_singles::{CHUNK, Singles, put};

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
    /// The step of the coefficients towards the maximum with the penalty.
    pub(crate) step: Vec<f64>,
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

    /// This fit without the few subjects of `excluded` (ascending), from the information of the
    /// others. `None` if this does not lead to the maximum quickly; [`Null::fit`] may find it.
    pub(crate) fn without(
        &self,
        y: &[f64],
        rows: &[f64],
        faster: &Faster,
        excluded: &[u32],
    ) -> Option<Self> {
        with_vectors!(simd => self.without_with(simd, y, rows, faster, excluded))
    }

    #[inline(always)]
    fn without_with<S: Simd>(
        &self,
        simd: S,
        y: &[f64],
        rows: &[f64],
        faster: &Faster,
        excluded: &[u32],
    ) -> Option<Self> {
        let width = self.coefficients.len();
        if !self.fitted || self.relatives.is_some() {
            return None;
        }
        let mut out = Self {
            coefficients: self.coefficients.clone(),
            information: Vec::new(),
            lower: Vec::new(),
            eta: self.eta.clone(),
            residual: self.residual.clone(),
            weight: self.weight.clone(),
            fitted: true,
            penalty: OnceLock::new(),
            relatives: None,
        };
        // Information of the others at the old fit.
        let mut others = self.information.clone();
        let mut gradient = vec![0.0; width];
        for &s in excluded {
            let s = usize::try_from(s).ok()?;
            let start = s.checked_mul(width)?;
            let row = rows.get(start..start.checked_add(width)?)?;
            let (weight, residual) = (*self.weight.get(s)?, *self.residual.get(s)?);
            for ((line, gradient), x) in others.iter_mut().zip(&mut gradient).zip(row) {
                *gradient -= residual * x;
                for (sum, other) in line.iter_mut().zip(row) {
                    *sum -= weight * x * other;
                }
            }
            *out.eta.get_mut(s)? = f64::NAN;
            (*out.residual.get_mut(s)?, *out.weight.get_mut(s)?) = (0.0, 0.0);
        }
        let smallest = |out: &Self| 1e-8 * out.weight.iter().sum::<f64>();
        let least = smallest(&out);
        // The information along a step is that in its middle. This leads so close to the maximum that
        // one visit of the subjects is enough for most sites.
        let mut step = vec![0.0; width];
        for _ in 0..3 {
            let mut middle = others.clone();
            faster.add_change(&step, 0.5, &mut middle);
            let lower = cholesky(&middle, least)?;
            step = solve_lower_transposed(&lower, &solve_lower(&lower, &gradient));
        }
        let mut before = 1.0;
        loop {
            let largest = step.iter().fold(0.0_f64, |m, s| m.max(s.abs()));
            // The square of this one does not count, so that its effect is linear. Residuals have to
            // cancel for alleles that almost everybody has.
            if !out.information.is_empty() && largest < 1e-6 {
                break;
            }
            // Far from the maximum, the curvature changes and the steps do not shrink.
            if largest.is_nan() || largest > 0.25 * before {
                return None;
            }
            before = largest;
            for (coefficient, step) in out.coefficients.iter_mut().zip(&step) {
                *coefficient += step;
            }
            out.information.clone_from(&others);
            gradient.fill(0.0);
            out.visit(simd, y, faster, &self.weight, &mut gradient);
            out.lower = cholesky(&out.information, smallest(&out))?;
            step = solve_lower_transposed(&out.lower, &solve_lower(&out.lower, &gradient));
        }
        for (coefficient, step) in out.coefficients.iter_mut().zip(&step) {
            *coefficient += step;
        }
        out.shift(simd, y, &faster.views.blocks, &step);
        faster.add_change(&step, 1.0, &mut out.information);
        out.lower = cholesky(&out.information, smallest(&out))?;
        Some(out)
    }

    /// Values per subject and the gradient at the coefficients. Adds the change of the information since
    /// the weights were `old`.
    #[inline(always)]
    fn visit<S: Simd>(
        &mut self,
        simd: S,
        y: &[f64],
        faster: &Faster,
        old: &[f64],
        gradient: &mut [f64],
    ) {
        let values = self.eta.chunks_mut(LANES).zip(y.chunks(LANES));
        let values = values.zip(self.residual.chunks_mut(LANES));
        let values = values.zip(self.weight.chunks_mut(LANES).zip(old.chunks(LANES)));
        let mut values = faster.views.blocks.iter().zip(values);
        for columns in &faster.views.columns {
            let mut changed: Singles = [0.0; CHUNK];
            for (changed, (block, (((eta, y), residual), (weight, old)))) in changed
                .as_chunks_mut::<LANES>()
                .0
                .iter_mut()
                .zip(values.by_ref())
            {
                let linear = block.linear(simd, &self.coefficients);
                let (mu, _) = analytics_blocks::logistic(simd, &linear);
                // Arrays of a known length and choices without a jump, so that the compiler can use
                // vector instructions.
                let (present, traits) = (lanes(eta, f64::NAN), lanes(y, 0.0));
                let (mut slopes, mut weights) = ([0.0; LANES], [0.0; LANES]);
                let values = slopes.iter_mut().zip(&mut weights).zip(&mu);
                for (((slope, weight), mu), (eta, y)) in values.zip(present.iter().zip(&traits)) {
                    *slope = if eta.is_nan() { 0.0 } else { y - mu };
                    *weight = if eta.is_nan() { 0.0 } else { mu * (1.0 - mu) };
                }
                for (eta, linear) in eta.iter_mut().zip(&linear) {
                    *eta = if eta.is_nan() { f64::NAN } else { *linear };
                }
                let mut more = weights;
                for (more, (old, eta)) in more.iter_mut().zip(lanes(old, 0.0).iter().zip(&present))
                {
                    *more -= if eta.is_nan() { 0.0 } else { *old };
                }
                residual.copy_from_slice(slopes.get(..residual.len()).unwrap_or_default());
                weight.copy_from_slice(weights.get(..weight.len()).unwrap_or_default());
                block.add_products(simd, &slopes, gradient);
                put(changed, &more);
            }
            columns.add_squares(simd, &changed, &mut self.information);
        }
    }

    /// Changes the values per subject for a tiny `step` of the coefficients.
    #[inline(always)]
    fn shift<S: Simd>(&mut self, simd: S, y: &[f64], blocks: &[Block], step: &[f64]) {
        let values = self.eta.chunks_mut(LANES).zip(y.chunks(LANES));
        let values = values.zip(
            self.residual
                .chunks_mut(LANES)
                .zip(self.weight.chunks_mut(LANES)),
        );
        for (block, ((eta, y), (residual, weight))) in blocks.iter().zip(values) {
            // For subjects left out, both products are 0 and `eta` stays `NaN`.
            let changes = block.linear(simd, step);
            let mut more = lanes(weight, 0.0);
            for (more, change) in more.iter_mut().zip(&changes) {
                *more *= change;
            }
            let from = lanes(y, 0.0).into_iter().zip(lanes(residual, 0.0));
            let values = weight.iter_mut().zip(from).zip(&more);
            for ((weight, (y, residual)), more) in values {
                let slope = more * (1.0 - 2.0 * (y - residual));
                *weight += if *weight > 0.0 { slope } else { 0.0 };
            }
            for ((eta, residual), (change, more)) in
                eta.iter_mut().zip(residual).zip(changes.iter().zip(&more))
            {
                *eta += change;
                *residual -= more;
            }
        }
    }

    /// Codes a dosage by the commonest one, for as few subjects as possible.
    pub(crate) fn recode<'a>(&self, carriers: &'a [(usize, f64)]) -> Coded<'a> {
        let count = |copies: f64| {
            let carriers = carriers.iter().filter(|c| c.1 >= copies);
            u64::try_from(carriers.count()).unwrap_or(u64::MAX)
        };
        let subjects = self.residual.len();
        let zero = subjects.saturating_sub(carriers.len());
        let two = count(2.0);
        let one = count(1.0).saturating_sub(two);
        let common = commonest(u64::try_from(zero).unwrap_or(u64::MAX), one, two);
        // Residuals add up to 0 only at the maximum.
        if common == 0.0 || !self.fitted {
            return Coded {
                common: 0.0,
                others: Cow::Borrowed(carriers),
            };
        }
        let mut others = vec![-common; subjects];
        for &(s, dosage) in carriers {
            if let Some(other) = others.get_mut(s) {
                *other = dosage - common;
            }
        }
        let others = others.into_iter().enumerate().filter(|(_, x)| *x != 0.0);
        Coded {
            common,
            others: Cow::Owned(others.collect()),
        }
    }

    /// Least squares, with a weight of 1 for everyone. `None` without subjects. All residuals are 0 if
    /// the trait [is explained](is_explained).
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
        let fitted = y.iter().zip(&out.eta);
        let values = fitted.zip(out.residual.iter_mut().zip(&mut out.weight));
        for ((y, eta), (residual, weight)) in values.filter(|((_, eta), _)| !eta.is_nan()) {
            (*residual, *weight) = (y - eta, 1.0);
        }
        if is_explained(
            dot(&out.residual, &out.residual),
            subjects().map(|(_, y)| *y),
        ) {
            out.residual.fill(0.0);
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
            let step = solve_lower_transposed(&self.lower, &solve_lower(&self.lower, &gradient));
            Penalty {
                slopes,
                gradient,
                step,
            }
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn leaving_out_subjects_equals_a_fit_without_them() {
        let value = |i: u32| f64::from(i * 7_919 % 1_009) / 504.0 - 1.0;
        let rows: Vec<f64> = (0..300)
            .flat_map(|i| [1.0, value(i), value(i * 3 + 1)])
            .collect();
        let mut y: Vec<f64> = (0..300)
            .map(|i| f64::from(u8::from(value(i) + 2.0 * value(i * 5 + 2) > 0.4)))
            .collect();
        y[17] = f64::NAN;
        let all = Null::fit(&y, &rows, None, &[0.0; 3], &taking_part(&y, &[])).unwrap();
        for excluded in [vec![0], vec![3, 40, 41, 299], (100..130).collect()] {
            let quick = all
                .without(&y, &rows, &Faster::alone(&all, &rows), &excluded)
                .unwrap();
            let part = taking_part(&y, &excluded);
            let full = Null::fit(&y, &rows, None, &[0.0; 3], &part).unwrap();
            let pairs = quick.eta.iter().zip(&full.eta);
            let pairs = pairs.chain(quick.residual.iter().zip(&full.residual));
            let pairs = pairs.chain(quick.weight.iter().zip(&full.weight));
            let lines = quick.lower.iter().zip(&full.lower);
            let pairs = pairs.chain(lines.flat_map(|(a, b)| a.iter().zip(b)));
            for (a, b) in pairs.chain(quick.coefficients.iter().zip(&full.coefficients)) {
                assert!(a.is_nan() && b.is_nan() || (a - b).abs() < 1e-7, "{a} {b}");
            }
        }
    }
}
