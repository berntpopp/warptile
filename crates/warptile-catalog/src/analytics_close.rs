//! Covariates fitted without a few subjects, from sums over all of them.
//!
//! Most sites lack the genotypes of a few people, others at every site. Without these, the coefficients
//! change so little that the weights of the others follow from a few derivatives. Sums of these over all
//! subjects are made once per trait, so that a fit visits only the subjects left out, and a score test only
//! those with the allele.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use fearless_simd::Simd;

use crate::analytics::usize_to_f64;
use crate::analytics_blocks::{LANES, lanes, vectorised, with_vectors};
use crate::analytics_case_control::{CaseControlTest, Effort, Trait, TraitKind, score_test};
use crate::analytics_firth::{Estimate, Penalised, logistic};
use crate::analytics_linalg::{
    cholesky, dot, inverse_from_factor, quadratic_form, solve_lower, solve_lower_transposed,
};
use crate::analytics_null::{Null, taking_part};
use crate::analytics_orders::{Faster, Orders, Packed, add, derivatives, lines, times};
use crate::analytics_planes::Coded;
use crate::analytics_projection::Projection;
use crate::analytics_screen::Screen;
use crate::analytics_singles::{CHUNK, Singles, put};

/// Limit for the first term left out, in standard errors of the coefficients and for a typical subject.
/// Unusual subjects add up to thirty times as much.
const PRECISE: f64 = 3e-10;
/// Limit for the first term left out of the information, relative to it.
const ROUGH: f64 = 2e-8;
/// Largest change of a linear predictor for which its derivatives are used.
const MOST: f64 = 0.1;
/// Limit for the first term left out of a likelihood, far below that of [`VALUE`](crate::analytics_firth::VALUE).
const TINY: f64 = 1e-8;
/// With more predictors, the sums over all fours of them need more time than they save.
const MOST_PREDICTORS: usize = 24;
const MOST_STEPS: usize = 20;
/// With fewer subjects, there is nothing to gain from a start at the fit of the covariates.
const MIN_TO_START_NEAR: usize = 1000;

/// A subject left out: predictors, linear predictor and trait.
type Gone<'a> = (&'a [f64], f64, f64);

/// A fit without a few subjects, as the difference to the one with everybody.
pub(crate) struct Close<'a> {
    null: &'a Null,
    rows: &'a [f64],
    faster: &'a Faster,
    gone: Vec<Gone<'a>>,
    /// Changes of the coefficients.
    pub(crate) step: Vec<f64>,
    /// Information, and its Cholesky factor.
    information: Vec<Vec<f64>>,
    pub(crate) lower: Vec<Vec<f64>>,
    /// The typical change of a linear predictor.
    size: f64,
}

impl<'a> Close<'a> {
    /// `None` if the change is too large for a precise result.
    pub(crate) fn new(
        null: &'a Null,
        y: &[f64],
        rows: &'a [f64],
        faster: &'a Faster,
        excluded: &[u32],
    ) -> Option<Self> {
        if !null.fitted || null.relatives.is_some() {
            return None;
        }
        let width = null.coefficients.len();
        let mut gone: Vec<Gone<'a>> = Vec::with_capacity(excluded.len());
        for &s in excluded {
            let s = usize::try_from(s).ok()?;
            let start = s.checked_mul(width)?;
            let row = rows.get(start..start.checked_add(width)?)?;
            gone.push((row, *null.eta.get(s)?, *y.get(s)?));
        }
        // The weights add up to the first value of the information.
        let weights = *null.information.first()?.first()?;
        let mut out = Self {
            null,
            rows,
            faster,
            gone: Vec::new(),
            step: vec![0.0; width],
            information: Vec::new(),
            lower: Vec::new(),
            size: 0.0,
        };
        let information = null.information.concat();
        out.climb(&information, &gone, faster, &[])?;
        // The typical change of a linear predictor, to the power that the sums lack.
        let size = (dot(&out.step, &times(&information, &out.step)) / weights).sqrt();
        let (error, mut is_exact) = (weights.sqrt() * size.powi(3) / 6.0, true);
        if error > PRECISE {
            if width > MOST_PREDICTORS {
                return None;
            }
            let bends = faster.orders.bends(null, rows, &faster.views);
            out.climb(&information, &gone, faster, bends)?;
            is_exact = error * size / 4.0 <= PRECISE;
            if error * size * size / 20.0 > PRECISE || size.powi(3) / 6.0 > ROUGH {
                return None;
            }
        }
        (out.gone, out.size) = (gone, size);
        let largest = out.step.iter().zip(&faster.views.largest);
        let largest: f64 = largest.map(|(step, x)| step.abs() * x).sum();
        if is_exact && largest < MOST {
            return Some(out);
        }
        // A quick visit of everybody tells more than these limits.
        let (gradient, largest) = with_vectors!(simd => out.next_order(simd, y));
        let step = solve_lower_transposed(&out.lower, &solve_lower(&out.lower, &gradient));
        for (sum, step) in out.step.iter_mut().zip(&step) {
            *sum -= step;
        }
        (largest < MOST).then_some(out)
    }

    /// The part of the gradient with the fourth power of the step, which the sums lack, and the largest change
    /// of a linear predictor.
    #[inline(always)]
    fn next_order<S: Simd>(&self, simd: S, y: &[f64]) -> (Vec<f64>, f64) {
        let mut gradient = vec![0.0; self.step.len()];
        let mut largest = [0.0_f64; LANES];
        let Null {
            weight, residual, ..
        } = self.null;
        let mut values = y.chunks(LANES).zip(weight.chunks(LANES));
        let mut residuals = residual.chunks(LANES);
        for columns in &self.faster.views.columns {
            let changes = columns.linear(simd, &self.step);
            let mut parts: Singles = [0.0; CHUNK];
            let to = parts.as_chunks_mut::<LANES>().0.iter_mut();
            let from = values.by_ref().zip(residuals.by_ref());
            for ((to, changes), ((y, weight), residual)) in
                to.zip(changes.as_chunks::<LANES>().0).zip(from)
            {
                let (y, weight, residual) =
                    (lanes(y, 0.0), lanes(weight, 0.0), lanes(residual, 0.0));
                let mut part = [0.0; LANES];
                let subjects = y.iter().zip(&weight).zip(&residual);
                let subjects = subjects.zip(changes.iter().zip(&mut largest));
                for (part, (((y, weight), residual), (change, largest))) in
                    part.iter_mut().zip(subjects)
                {
                    let change = f64::from(*change);
                    let is_present = *weight > 0.0;
                    let third = derivatives(*weight, y - residual).2;
                    let square = change * change;
                    *part = if is_present {
                        third * square * square / 24.0
                    } else {
                        0.0
                    };
                    let size = if is_present { change.abs() } else { 0.0 };
                    *largest = if size > *largest { size } else { *largest };
                }
                put(to, &part);
            }
            columns.add_products(simd, &parts, &mut gradient);
        }
        (gradient, largest.iter().fold(0.0, |m, x| m.max(*x)))
    }

    /// Finds the step at which the gradient of the others is 0, from sums over everybody.
    fn climb(
        &mut self,
        information: &[f64],
        gone: &[Gone<'_>],
        faster: &Faster,
        bends: &[Packed],
    ) -> Option<()> {
        vectorised(
            #[inline(always)]
            || self.climb_with(information, gone, faster, bends),
        )
    }

    #[inline(always)]
    fn climb_with(
        &mut self,
        information: &[f64],
        gone: &[Gone<'_>],
        faster: &Faster,
        bends: &[Packed],
    ) -> Option<()> {
        let width = self.step.len();
        let weights = *information.first()?;
        let mut before = f64::INFINITY;
        for _ in 0..MOST_STEPS {
            // How the information of everybody changes along the step.
            let (linear, square) = faster.orders.along(bends, &self.step);
            // The mean information over the step tells how the gradient changes. The residuals of
            // everybody cancel at the old fit.
            let mut mean = information.to_vec();
            add(&mut mean, 0.5, &linear);
            add(&mut mean, 1.0 / 6.0, &square);
            let mut gradient = times(&mean, &self.step);
            let mut others = information.to_vec();
            add(&mut others, 1.0, &linear);
            add(&mut others, 0.5, &square);
            let mut others: Vec<Vec<f64>> = lines(&others, width).map(<[f64]>::to_vec).collect();
            for (row, eta, y) in gone {
                let mu = logistic(eta + dot(row, &self.step));
                let weight = mu * (1.0 - mu);
                for ((line, gradient), x) in others.iter_mut().zip(&mut gradient).zip(*row) {
                    *gradient += (y - mu) * x;
                    add(line, -weight * x, row);
                }
            }
            self.lower = cholesky(&others, 1e-8 * weights)?;
            self.information = others;
            let step = solve_lower_transposed(&self.lower, &solve_lower(&self.lower, &gradient));
            let largest = step.iter().fold(0.0_f64, |m, s| m.max(s.abs()));
            for (sum, step) in self.step.iter_mut().zip(&step) {
                *sum -= step;
            }
            // The next step would be about the square of this one.
            if largest < 1e-8 {
                return Some(());
            }
            if largest.is_nan() || largest > 0.25 * before {
                return None;
            }
            before = largest;
        }
        None
    }

    /// Products of a dosage that no subject left out has.
    pub(crate) fn project(&self, y: &[f64], carriers: &[(usize, f64)]) -> Option<Projection> {
        vectorised(
            #[inline(always)]
            || self.project_with(y, carriers),
        )
    }

    #[inline(always)]
    fn project_with(&self, y: &[f64], carriers: &[(usize, f64)]) -> Option<Projection> {
        let width = self.step.len();
        let mut along = vec![0.0; width];
        let (mut score, mut total) = (0.0, 0.0);
        for &(s, dosage) in carriers {
            let start = s.saturating_mul(width);
            let row = self.rows.get(start..start.saturating_add(width))?;
            let (old, residual) = (*self.null.weight.get(s)?, *self.null.residual.get(s)?);
            let mut change = 0.0;
            for (x, step) in row.iter().zip(&self.step) {
                change += x * step;
            }
            let (less, more) = derivatives(old, *y.get(s)? - residual).along(old, change);
            score += (residual - less) * dosage;
            let weighted = (old + more) * dosage;
            total += weighted * dosage;
            for (sum, x) in along.iter_mut().zip(row) {
                *sum += weighted * x;
            }
        }
        Some(Projection {
            score,
            total,
            explained: solve_lower(&self.lower, &along),
        })
    }
}

impl Close<'_> {
    /// Whether second-order sums give the likelihood of the covariates as exactly as a visit of everybody.
    pub(crate) fn is_tiny(&self) -> bool {
        usize_to_f64(self.step.len()) * self.size.powi(3) / 6.0 < TINY
    }

    /// The likelihood of a rare allele from its carriers. The others are all subjects less the carriers and
    /// those left out.
    fn likelihood(&self, y: &[f64], dosage: &Coded<'_>) -> Option<Penalised> {
        let width = self.step.len();
        let inverse = inverse_from_factor(&self.lower);
        let trace = |of: &[f64]| {
            let lines = lines(of, width).zip(&inverse);
            let parts = lines.map(|(a, b)| {
                let last = a.last().zip(b.last()).map_or(0.0, |(a, b)| a * b);
                2.0 * dot(a, b) - last
            });
            parts.sum::<f64>()
        };
        // The gradient of the penalty is half the trace of the inverse times the derivative of the
        // information.
        let mut out = Penalised::new(width.saturating_add(1));
        let changes = self.faster.orders.changes.iter();
        for (sum, change) in out.rest_gradient.iter_mut().zip(changes) {
            *sum = 0.5 * trace(change);
        }
        let Faster { views, orders } = self.faster;
        let mut bends = orders.bends(self.null, self.rows, views).iter();
        for (nth, a) in self.step.iter().enumerate() {
            for (other, b) in self.step.iter().take(nth.saturating_add(1)).enumerate() {
                let half = 0.5 * trace(bends.next()?);
                *out.rest_gradient.get_mut(nth)? += half * b;
                if other < nth {
                    *out.rest_gradient.get_mut(other)? += half * a;
                }
            }
        }
        // With some more missing, the square of the step counts as well.
        let slopes = orders.slopes(self.null, self.rows, views);
        for (step, slopes) in self.step.iter().zip(slopes) {
            add(
                &mut out.rest_gradient,
                0.25 * step,
                &times(slopes, &self.step),
            );
        }
        // Of the residuals, only those of the carriers count: all others cancel them at the fit.
        let slope = |row: &[f64], eta: f64| {
            let mu = logistic(eta);
            let weight = mu * (1.0 - mu);
            let slope = weight * quadratic_form(&inverse, row) * (0.5 - mu);
            (mu, weight, slope)
        };
        for (row, eta, _) in &self.gone {
            let (_, _, slope) = slope(row, eta + dot(row, &self.step));
            add(&mut out.rest_gradient, -slope, row);
        }
        for (line, all) in out.rest_information.iter_mut().zip(&self.information) {
            line.copy_from_slice(all);
        }
        for &(s, dosage) in dosage.others.iter() {
            let start = s.checked_mul(width)?;
            let row = self.rows.get(start..start.checked_add(width)?)?;
            let eta = self.null.eta.get(s)? + dot(row, &self.step);
            let (mu, weight, slope) = slope(row, eta);
            let y = *y.get(s)?;
            out.visit_apart(row, dosage, (eta, y), weight, y - mu + slope);
        }
        Some(out)
    }
}

impl Trait {
    /// Whether the trait has fits from sums, instead of a new one without some subjects.
    pub(crate) fn can_be_close(&self) -> bool {
        self.kind == TraitKind::CaseControl && self.relatives.is_none()
    }

    /// The fit without the few subjects of `gone` (ascending). `None` if it is not close to that of
    /// everybody.
    pub(crate) fn close(&self, gone: &[u32]) -> Option<Close<'_>> {
        let faster = self.can_be_close().then(|| self.faster())?;
        Close::new(&self.null, &self.y, &self.rows, faster, gone)
    }

    /// Sums at the fit of `screen`.
    fn orders_at(&self, screen: &Screen) -> Option<Orders> {
        let coefficients = self.null.coefficients.iter().zip(&screen.step);
        let coefficients = coefficients.map(|(all, step)| all + step).collect();
        let everyone = taking_part(&self.y, &[]);
        let mut fit = Null::at(coefficients, &self.y, &self.rows, None, &everyone);
        // With relatives, the linear predictor has more than the covariates.
        let subjects = screen.subjects.iter().flat_map(|s| s.eta.iter().zip(&s.mu));
        let values = fit.eta.iter_mut().zip(&mut fit.weight);
        for ((eta, weight), (now, mu)) in values.zip(subjects).filter(|((eta, _), _)| !eta.is_nan())
        {
            (*eta, *weight) = (*now, mu * (1.0 - mu));
        }
        fit.lower = cholesky(&screen.information, f64::MIN_POSITIVE)?;
        Some(Orders::complete(&fit, &self.rows, &self.faster().views))
    }

    /// Firth's test from the fit of the covariates, without the subjects of `gone`. `None` if only
    /// [`Penalised`] can tell.
    pub(crate) fn near(
        &self,
        dosage: &Coded<'_>,
        gone: &[u32],
        close: Option<&Close<'_>>,
    ) -> Option<Estimate> {
        let usable = self.null.fitted && self.y.len() >= MIN_TO_START_NEAR;
        let screen = self.screen().filter(|_| usable)?;
        let orders = || {
            let orders = || self.orders_at(screen);
            self.orders.get_or_init(orders).as_ref()
        };
        let largest = &self.faster().views.largest;
        if self.width <= MOST_PREDICTORS
            && let Some(estimate) = screen.exact_rare(orders, largest, &self.rows, dosage, gone)
        {
            return Some(estimate);
        }
        let allele = screen.allele(&self.faster().views.blocks, &self.rows, dosage, gone)?;
        let other = &self.null.penalty(&self.rows).step;
        let close = close.filter(|close| close.is_tiny());
        screen.exact(
            &self.faster().views,
            &allele,
            &self.rows,
            gone,
            other,
            close.and_then(|close| {
                let orders = orders()?;
                let is_exact = orders.left_out(&close.step)?.abs() < TINY;
                is_exact.then_some((&*close.step, orders))
            }),
        )
    }

    /// The test of [`Trait::test`] without the subjects of `gone`, if the fit without them is not close to that of
    /// everybody. `found` makes that fit and its products, which traits with few cases do not need. `None` if only
    /// [`Trait::test`] can tell.
    pub(crate) fn test_apart(
        &self,
        gone: &[u32],
        dosage: &Coded<'_>,
        effort: Effort,
        found: impl FnOnce() -> Option<Projection>,
    ) -> Option<(CaseControlTest, Estimate)> {
        if !self.can_be_close() || !(effort.visit_all || dosage.common > 0.0) {
            return None;
        }
        if !effort.always_firth {
            let found = found()?;
            if let Some(estimate) = score_test(effort, found.score, found.variance()?) {
                return Some((CaseControlTest::Score, estimate));
            }
        }
        let estimate = self.near(dosage, gone, None)?;
        Some((CaseControlTest::Firth, estimate))
    }

    /// The test of [`Trait::test`] without the subjects of `gone`, from the fit `close` without them.
    /// `None` if only a new fit can tell.
    pub(crate) fn test_without(
        &self,
        close: &Close<'_>,
        gone: &[u32],
        dosage: &Coded<'_>,
        effort: Effort,
        found: Option<Projection>,
    ) -> Option<(CaseControlTest, Estimate)> {
        let found = found.or_else(|| close.project(&self.y, &dosage.others))?;
        if let Some(estimate) = score_test(effort, found.score, found.variance()?) {
            return Some((CaseControlTest::Score, estimate));
        }
        let estimate = if effort.visit_all || dosage.common > 0.0 {
            self.near(dosage, gone, Some(close))
        } else {
            let all = close.likelihood(&self.y, dosage)?;
            all.maximise(&[&self.null.penalty(&self.rows).step])
        };
        Some((CaseControlTest::Firth, estimate?))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn tests_equal_those_of_a_fit_without_the_subjects() {
        let noise = |seed: u32| (f64::from(seed) * 12.9898).sin() * 43_758.545;
        let noise = |seed: u32| noise(seed).fract().abs() * 2.0 - 1.0;
        let subjects = 6_000;
        let rows: Vec<f64> = (0..subjects)
            .flat_map(|s| [1.0, noise(s), noise(s + 10_000), noise(s + 20_000)])
            .collect();
        let case = |s: u32| noise(s + 30_000) + noise(s) * 0.4 > 0.7;
        let mut y: Vec<f64> = (0..subjects)
            .map(|s| f64::from(u8::from(case(s))))
            .collect();
        y[5] = f64::NAN;
        let fit =
            |gone: &[u32]| Null::fit(&y, &rows, None, &[0.0; 4], &taking_part(&y, gone)).unwrap();
        let all = fit(&[]);
        let faster = Faster::alone(&all, &rows);
        let some = |n: u32| (0..n).map(|s| s * 41 + 7).collect::<Vec<u32>>();
        for gone in [some(1), some(3), some(6), some(20)] {
            let close = Close::new(&all, &y, &rows, &faster, &gone).unwrap();
            let full = fit(&gone);
            let carriers: Vec<(usize, f64)> = (0..subjects)
                .filter(|s| noise(s + 50_000) > 0.2 && *s != 5 && !gone.contains(s))
                .map(|s| (usize::try_from(s).unwrap(), f64::from(1 + s % 2)))
                .collect();
            let quick = close.project(&y, &carriers).unwrap();
            let exact = full.project_without_relatives(&carriers, &rows).unwrap();
            let (a, b) = (quick.variance().unwrap(), exact.variance().unwrap());
            assert!((a / b - 1.0).abs() < 1e-7, "{a} {b}");
            assert!((quick.score / a.sqrt() - exact.score / b.sqrt()).abs() < 1e-7);
        }
        // Too many to be close.
        let many = |s: &u32| case(*s) && s.is_multiple_of(2) && *s != 5;
        let many: Vec<u32> = (0..subjects).filter(many).collect();
        assert!(Close::new(&all, &y, &rows, &faster, &many).is_none());
    }

    /// 300 cases of 1,201 people give 300.5 / 1,202 = 1/4 with the penalty. The weight is then w = 3/16 and
    /// its third derivative w (1 - 2/4) (1 - 12 w) = -0.625 w. A step of 0.1 leaves out half of
    /// -0.625 * 0.1^3 / 6 of the logarithm.
    #[test]
    fn what_the_penalty_leaves_out_is_known() {
        let y: Vec<Option<f64>> = (0..1_201)
            .map(|s| Some(f64::from(u8::from(s < 300))))
            .collect();
        let kind = crate::analytics_case_control::TraitKind::CaseControl;
        let model = Trait::new(kind, &y, &[], &[]).unwrap();
        let orders = model.orders_at(model.screen().unwrap()).unwrap();
        let left_out = orders.left_out(&[0.1]).unwrap();
        assert!((left_out + 0.625e-3 / 12.0).abs() < 1e-12, "{left_out}");
    }
}
