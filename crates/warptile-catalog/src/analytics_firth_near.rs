//! The exact Firth test of an allele from the fit of the covariates, for cohorts of some size.
//!
//! [`Penalised`](crate::analytics_firth::Penalised) forms the information of all predictors, their
//! leverages and the curvature anew at every point it visits. Here the same likelihood is written as the
//! difference to the fit of the covariates in [`Screen`], which is made once per trait:
//!
//! - The allele's dosage is taken less what the covariates explain. Its effect and theirs then hardly
//!   depend on each other, and the effect that [`Screen`] finds is a start close to the maximum.
//! - The information of the covariates is that of their fit and the sum over the changes of the weights.
//!   Only the changes are added up in single precision.
//!
//! The search for a maximum and the rule to end it are those of the other form.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use std::cell::RefCell;

use fearless_simd::Simd;

use crate::analytics::usize_to_f64;
use crate::analytics_blocks::{Block, LANES, Lanes, Softplus, add_times, times, with_vectors};
use crate::analytics_firth::{COEFFICIENTS, Estimate, SAME_MAXIMUM, Slope, VALUE, climb, logistic};
use crate::analytics_linalg::{
    cholesky, dot, inverse_from_factor, solve_lower, solve_lower_transposed,
};
use crate::analytics_orders::{Orders, Views};
use crate::analytics_screen::{Allele, Screen, Subjects};
use crate::analytics_singles::{CHUNK, Columns, Form, Singles, put};

const BLOCKS: usize = CHUNK / LANES;

/// Limit for the error of a likelihood that is taken as linear in the information, far below that of
/// [`VALUE`].
const LINEAR: f64 = 1e-8;

/// An allele and the covariates close to their fit.
struct Near<'a> {
    screen: &'a Screen,
    columns: &'a [Columns],
    /// The same covariates in double precision.
    blocks: &'a [Block],
    allele: &'a Allele,
    /// Lower rows of the information of the covariates at their fit, from the subjects that take part.
    information: Vec<Vec<f64>>,
    is_complete: bool,
    /// Predictors and trait's sums that give the information after small changes of the covariates' effects.
    drift: Option<Drift<'a>>,
    last: RefCell<Curvature>,
}

/// The information of the covariates after a small change of their effects.
struct Drift<'a> {
    orders: &'a Orders,
    /// Predictors, linear predictor at the fit, and weight there of the subjects left out.
    gone: Vec<(&'a [f64], f64, f64)>,
}

impl Drift<'_> {
    fn add(&self, step: &[f64], information: &mut [Vec<f64>]) {
        self.orders.add_drift(step, information);
        for (row, eta, before) in &self.gone {
            let mu = logistic(eta + dot(row, step));
            let change = mu * (1.0 - mu) - before;
            for (line, x) in information.iter_mut().zip(*row) {
                for (sum, other) in line.iter_mut().zip(*row) {
                    *sum -= change * x * other;
                }
            }
        }
    }
}

/// What the curvature at the last visited point is made of.
#[derive(Default)]
struct Curvature {
    /// Changes of the weights since the fit.
    changed: Vec<Singles>,
    /// The row of the allele.
    line: Vec<f64>,
}

/// Values of the subjects of a block at one point.
struct Point {
    /// The trait less the probability of being a case. 0 for subjects left out.
    residual: Lanes,
    mu: Lanes,
    weight: Lanes,
}

/// Subjects of a chunk: covariates, their fit, dosages and who takes part.
type Part<'a> = (&'a Columns, &'a [Subjects], &'a [Lanes], &'a [Lanes]);

/// Sums over the subjects that need one visit of each, from which the information follows.
struct Sums {
    /// Log likelihood, less that at the fit.
    value: f64,
    /// Sum of the changes of the weights times the leverages at the fit.
    moved: f64,
    /// Weighted products of the allele with the covariates and with itself.
    along: Vec<f64>,
    total: f64,
    points: Vec<Point>,
}

impl Near<'_> {
    /// The likelihood at changes of the covariate effects, and the allele's effect as the last one. A
    /// `rough` one lacks the changes of the information on the covariates: its gradient leads close to the
    /// maximum, and its value has no meaning.
    fn at(&self, change: &[f64], rough: bool) -> Option<Slope> {
        with_vectors!(simd => self.at_with(simd, change, rough))
    }

    fn parts(&self) -> impl Iterator<Item = Part<'_>> {
        let subjects = self.screen.subjects.chunks(BLOCKS);
        let dosages = self.allele.dosages.chunks(BLOCKS);
        let present = self.allele.present.chunks(BLOCKS);
        let parts = self.columns.iter().zip(subjects);
        let parts = parts.zip(dosages.zip(present));
        parts.map(|((columns, subjects), (dosages, present))| (columns, subjects, dosages, present))
    }

    /// Whether changes of the covariate effects are so small that the information on them changes in
    /// proportion. If no weight changes by more than its share `e`, half the log determinant of the
    /// information of `p` predictors differs from its first two terms by less than `p e^2`.
    #[inline(always)]
    fn is_linear<S: Simd>(&self, simd: S, shift: &[f64]) -> bool {
        let mut largest = [0.0_f32; LANES];
        for columns in self.columns {
            for part in columns.linear(simd, shift).as_chunks::<LANES>().0 {
                for (largest, x) in largest.iter_mut().zip(part) {
                    *largest = largest.max(x.abs());
                }
            }
        }
        let largest = largest.iter().fold(0.0_f64, |m, x| m.max(f64::from(*x)));
        // A weight changes by a factor of at most `exp(x)`.
        let share = largest.exp_m1();
        usize_to_f64(shift.len()) * share * share < LINEAR
    }

    #[inline(always)]
    fn at_with<S: Simd>(&self, simd: S, change: &[f64], rough: bool) -> Option<Slope> {
        let (effect, shift) = change.split_last()?;
        let rough = rough || (*effect == 0.0 && self.is_complete && self.is_linear(simd, shift));
        let mut information = self.information.clone();
        // Without the allele, sums that are known replace those over all pairs of predictors.
        let drift = self.drift.as_ref().filter(|_| *effect == 0.0);
        let sums = if change.iter().all(|x| *x == 0.0) {
            self.sums_at_fit(simd)
        } else {
            let more = if rough || drift.is_some() {
                &mut [][..]
            } else {
                &mut *information
            };
            self.sums(simd, shift, *effect, more)
        };
        if let Some(drift) = drift {
            drift.add(shift, &mut information);
        }
        let mut value = sums.value;
        let mut curvature = self.allele.curvature.clone();
        // `ln |A + E|` is `ln |A| + tr(A^-1 E)` and terms with the square of `E`. In single precision the
        // trace would not be good enough to compare likelihoods close to the maximum.
        let mut trace = sums.moved;
        let lines = information.iter().zip(&self.information);
        let lines = lines.zip(self.screen.inverse.iter().zip(&mut curvature));
        for ((line, before), (inverse, curvature)) in lines {
            let last = inverse.len().saturating_sub(1);
            let values = line.iter().zip(before).zip(inverse.iter().zip(curvature));
            for (nth, ((now, before), (inverse, curvature))) in values.enumerate() {
                let more = now - before;
                trace -= if nth == last { 1.0 } else { 2.0 } * more * inverse;
                *curvature += more;
            }
        }
        // Sums in double precision need no correction.
        if drift.is_none() {
            value += 0.5 * trace;
        }
        // The information on the allele that is left when the covariates are known.
        let lower = cholesky(&information, f64::MIN_POSITIVE)?;
        let scaled = solve_lower(&lower, &sums.along);
        let left = sums.total - dot(&scaled, &scaled);
        if left.is_nan() || left <= 0.0 {
            return None;
        }
        let explained = solve_lower_transposed(&lower, &scaled);
        let diagonal = lower.iter().filter_map(|line| line.last());
        value += 0.5_f64.mul_add(left.ln(), diagonal.map(|d| d.ln()).sum::<f64>());
        // The information from sums is exact, so that leverages follow the subjects left out as well.
        // Leverages are those at the fit and a form of the change of the inverse.
        let same = rough || (self.is_complete && change.iter().all(|x| *x == 0.0));
        let form = (!same).then(|| {
            let mut inverse = inverse_from_factor(&lower);
            for (line, before) in inverse.iter_mut().zip(&self.screen.inverse) {
                for (x, before) in line.iter_mut().zip(before) {
                    *x -= before;
                }
            }
            Form::new(&inverse)
        });
        let gradient = self.slopes(simd, &sums.points, form.as_ref(), &explained, left);
        curvature.push(self.last.borrow().line.clone());
        Some(Slope {
            value,
            gradient,
            lower: cholesky(&curvature, f64::MIN_POSITIVE)?,
        })
    }

    /// Without a change, only sums with the allele are needed.
    #[inline(always)]
    fn sums_at_fit<S: Simd>(&self, simd: S) -> Sums {
        let mut out = self.no_sums();
        let mut total = [0.0; LANES];
        for (columns, subjects, dosages, present) in self.parts() {
            let mut weighted: Singles = [0.0; CHUNK];
            let blocks = subjects.iter().zip(dosages).zip(present);
            for (((subjects, dosages), present), weighted) in
                blocks.zip(weighted.as_chunks_mut::<LANES>().0)
            {
                let point = Point::new(subjects.mu, subjects, present);
                let products = times(&point.weight, dosages);
                put(weighted, &products);
                add_times(&mut total, &products, dosages);
                out.points.push(point);
            }
            columns.add_products(simd, &weighted, &mut out.along);
        }
        out.total = total.iter().sum();
        out
    }

    fn no_sums(&self) -> Sums {
        Sums {
            value: 0.0,
            moved: 0.0,
            along: vec![0.0; self.information.len()],
            total: 0.0,
            points: Vec::with_capacity(self.screen.subjects.len()),
        }
    }

    /// Adds the change of the information on the covariates to the rows of `information`.
    #[inline(always)]
    fn sums<S: Simd>(
        &self,
        simd: S,
        shift: &[f64],
        effect: f64,
        information: &mut [Vec<f64>],
    ) -> Sums {
        let mut out = self.no_sums();
        let (mut total, mut moved, mut value) = ([0.0; LANES], [0.0; LANES], [0.0; LANES]);
        let mut softplus = 0.0;
        for (columns, subjects, dosages, present) in self.parts() {
            let shifts = columns.linear(simd, shift);
            let mut changed: Singles = [0.0; CHUNK];
            let mut weighted: Singles = [0.0; CHUNK];
            let mut apart = Softplus::new();
            let to = changed
                .as_chunks_mut::<LANES>()
                .0
                .iter_mut()
                .zip(weighted.as_chunks_mut::<LANES>().0);
            let from = subjects.iter().zip(dosages).zip(present);
            let from = from.zip(shifts.as_chunks::<LANES>().0);
            for ((((subjects, dosages), present), shifts), (changed, weighted)) in from.zip(to) {
                let mut linear = [0.0; LANES];
                let lanes = linear.iter_mut().zip(shifts);
                for ((linear, shift), (dosage, present)) in lanes.zip(dosages.iter().zip(present)) {
                    *linear = (f64::from(*shift) + effect * dosage) * present;
                }
                let mut eta = subjects.eta;
                for (eta, linear) in eta.iter_mut().zip(&linear) {
                    *eta += linear;
                }
                add_times(&mut value, &subjects.y, &linear);
                let point = Point::new(apart.logistic(simd, &eta), subjects, present);
                let mut more = point.weight;
                for ((change, mu), present) in more.iter_mut().zip(&subjects.mu).zip(present) {
                    *change -= mu * (1.0 - mu) * present;
                }
                put(changed, &more);
                add_times(&mut moved, &more, &subjects.leverage);
                let products = times(&point.weight, dosages);
                put(weighted, &products);
                add_times(&mut total, &products, dosages);
                out.points.push(point);
            }
            softplus += apart.sum();
            if !information.is_empty() {
                columns.add_squares(simd, &changed, information);
            }
            columns.add_products(simd, &weighted, &mut out.along);
        }
        out.total = total.iter().sum();
        out.moved = moved.iter().sum();
        out.value = value.iter().sum::<f64>() - (softplus - self.screen.softplus);
        out
    }

    /// The gradient. `form` gives the changes of the covariates' leverages, `explained` what they explain
    /// of the allele at this point, and `left` the information on the rest.
    #[inline(always)]
    fn slopes<S: Simd>(
        &self,
        simd: S,
        points: &[Point],
        form: Option<&Form>,
        explained: &[f64],
        left: f64,
    ) -> Vec<f64> {
        let width = explained.len();
        let mut gradient = vec![0.0; width];
        let mut line = vec![0.0; width];
        let (mut slope, mut own) = ([0.0; LANES], [0.0; LANES]);
        let mut last = self.last.borrow_mut();
        last.changed.clear();
        let points = points.chunks(BLOCKS).zip(self.blocks.chunks(BLOCKS));
        for ((columns, subjects, dosages, _), (points, blocks)) in self.parts().zip(points) {
            // Not in a closure for `map_or`: the compiler may leave that function without the vector
            // instructions, and every product becomes a call.
            let mut more: Singles = [0.0; CHUNK];
            if let Some(form) = form {
                more = columns.quadratic_form(simd, form);
            }
            let explained = columns.linear(simd, explained);
            let mut changed: Singles = [0.0; CHUNK];
            let mut weighted: Singles = [0.0; CHUNK];
            let to = changed
                .as_chunks_mut::<LANES>()
                .0
                .iter_mut()
                .zip(weighted.as_chunks_mut::<LANES>().0);
            let from = subjects.iter().zip(dosages).zip(points.iter().zip(blocks));
            let forms = more.as_chunks::<LANES>().0.iter();
            let from = from.zip(forms.zip(explained.as_chunks::<LANES>().0));
            for ((((subjects, dosages), (point, block)), (more, explained)), to) in from.zip(to) {
                let mut leverages = subjects.leverage;
                let lanes = leverages.iter_mut().zip(more);
                for ((leverage, more), (dosage, explained)) in
                    lanes.zip(dosages.iter().zip(explained))
                {
                    let rest = dosage - f64::from(*explained);
                    *leverage += f64::from(*more) + rest * rest / left;
                }
                // The penalty is half the sum of the leverages times the change of the weights.
                let penalties = times(&point.weight, &leverages);
                let mut slopes = penalties;
                for ((lane, residual), mu) in slopes.iter_mut().zip(&point.residual).zip(&point.mu)
                {
                    *lane = *lane * (0.5 - mu) + residual;
                }
                block.add_products(simd, &slopes, &mut gradient);
                add_times(&mut slope, &slopes, dosages);
                // The curvature has the weight once more for the penalty.
                let mut weights = point.weight;
                for (weight, penalty) in weights.iter_mut().zip(&penalties) {
                    *weight += *weight * penalty;
                }
                let products = times(&weights, dosages);
                put(to.1, &products);
                add_times(&mut own, &products, dosages);
                for ((weight, before), now) in weights
                    .iter_mut()
                    .zip(&subjects.curvature)
                    .zip(&point.weight)
                {
                    // Subjects left out have no weight.
                    *weight -= if *now > 0.0 { *before } else { 0.0 };
                }
                put(to.0, &weights);
            }
            columns.add_products(simd, &weighted, &mut line);
            last.changed.push(changed);
        }
        gradient.push(slope.iter().sum());
        line.push(own.iter().sum());
        last.line = line;
        gradient
    }

    /// A point close to the maximum with the allele, from the maximum without it and the `effect` for
    /// fixed covariates. `None` if it is not close or its likelihood not above `value`.
    fn ahead(&self, without: &[f64], effect: f64, value: f64) -> Option<(Vec<f64>, Slope)> {
        let mut change = without.to_vec();
        *change.last_mut()? = effect;
        let rough = self.at(&change, true)?;
        let scaled = solve_lower(&rough.lower, &rough.gradient);
        if dot(&scaled, &scaled) >= SAME_MAXIMUM {
            return None;
        }
        let step = solve_lower_transposed(&rough.lower, &scaled);
        for (x, step) in change.iter_mut().zip(step) {
            *x += step;
        }
        let start = self.at(&change, false)?;
        let scaled = solve_lower(&start.lower, &start.gradient);
        let is_close = dot(&scaled, &scaled) < SAME_MAXIMUM && start.value >= value;
        is_close.then_some((change, start))
    }

    /// Factor of the curvature at the last visited point. The visit has only an approximate one, which is
    /// good enough for the way to the maximum but not for the standard error.
    fn curvature(&self) -> Option<Vec<Vec<f64>>> {
        let last = self.last.borrow();
        let mut curvature = self.allele.curvature.clone();
        with_vectors!(simd => {
            for (columns, changed) in self.columns.iter().zip(&last.changed) {
                columns.add_squares(simd, changed, &mut curvature);
            }
        });
        curvature.push(last.line.clone());
        cholesky(&curvature, f64::MIN_POSITIVE)
    }
}

impl Point {
    #[inline(always)]
    fn new(mu: Lanes, subjects: &Subjects, present: &Lanes) -> Self {
        let mut out = Self {
            residual: [0.0; LANES],
            weight: [0.0; LANES],
            mu,
        };
        let to = out.residual.iter_mut().zip(&mut out.weight).zip(&mu);
        for (((residual, weight), mu), (y, present)) in to.zip(subjects.y.iter().zip(present)) {
            *residual = (y - mu) * present;
            *weight = mu * (1.0 - mu) * present;
        }
        out
    }
}

impl Screen {
    /// The exact test. `gone` are the subjects to leave out, for lack of a genotype. `other` are changes of
    /// the covariate effects that may be close to another maximum without the allele. `without` is the change of the fit without `gone`, if it is
    /// tiny, with the sums for others like it. `None` if it leads to
    /// one, or if there is no solution: only [`Penalised`](crate::analytics_firth::Penalised) can tell.
    pub(crate) fn exact(
        &self,
        views: &Views,
        allele: &Allele,
        rows: &[f64],
        gone: &[u32],
        other: &[f64],
        without: Option<(&[f64], &Orders)>,
    ) -> Option<Estimate> {
        let width = self.information.len();
        let mut near = Near {
            screen: self,
            columns: &views.columns,
            blocks: &views.blocks,
            allele,
            information: self.information.clone(),
            is_complete: gone.is_empty(),
            last: RefCell::default(),
            drift: None,
        };
        let mut left_out = Vec::with_capacity(gone.len());
        for &s in gone {
            let s = usize::try_from(s).ok()?;
            let block = self.subjects.get(s / LANES)?;
            let (mu, present) = (block.mu.get(s % LANES)?, block.present.get(s % LANES)?);
            let weight = mu * (1.0 - mu) * present;
            let start = s.checked_mul(width)?;
            let row = rows.get(start..start.checked_add(width)?)?;
            left_out.push((row, *block.eta.get(s % LANES)?, weight));
            for (line, x) in near.information.iter_mut().zip(row) {
                for (sum, other) in line.iter_mut().zip(row) {
                    *sum -= weight * x * other;
                }
            }
        }
        let mut change = vec![0.0; width.saturating_add(1)];
        if let Some((step, orders)) = without {
            near.drift = Some(Drift {
                orders,
                gone: left_out,
            });
            for (change, step) in change.iter_mut().zip(step) {
                *change = *step;
            }
        }
        let at = |change: &[f64]| near.at(change, false);
        let start = at(&change)?;
        let without = climb(at, width, &mut change, start, VALUE.near())?;
        let shifts = other
            .iter()
            .zip(&self.step)
            .map(|(other, step)| other - step);
        let shifts: Vec<f64> = shifts.chain([0.0]).collect();
        if !without.is_close(shifts.iter().zip(&change).map(|(a, b)| a - b)) {
            // Almost always, this one leads to the same maximum.
            let mut change = shifts;
            let start = at(&change)?;
            let second = climb(at, width, &mut change, start, VALUE.near())?;
            if without.differs_from(&second) {
                return None;
            }
        }
        let value = without.value;
        let ahead = self
            .test(allele)
            .and_then(|estimate| near.ahead(&change, estimate.beta, value));
        // A strong effect moves the covariates, so that the way starts without it.
        let (mut change, start) = ahead.unwrap_or((change, without));
        let mut found = climb(
            at,
            width.saturating_add(1),
            &mut change,
            start,
            COEFFICIENTS.near(),
        )?;
        found.lower = near.curvature()?;
        found.estimate(*change.last()?, value)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::borrow::Cow;

    use super::*;
    use crate::analytics_firth::Penalised;
    use crate::analytics_null::{Null, taking_part};
    use crate::analytics_planes::Coded;

    /// Z of the search near the fit, and of the one from two starts. Groups are subjects, covariate,
    /// dosage and cases.
    fn both(groups: &[(u32, f64, f64, u32)]) -> (Option<f64>, f64) {
        let (mut rows, mut y, mut dosages) = (Vec::new(), Vec::new(), Vec::new());
        for (subjects, covariate, dosage, cases) in groups {
            for nth in 0..*subjects {
                rows.extend([1.0, *covariate]);
                y.push(f64::from(u8::from(nth < *cases)));
                dosages.push(*dosage);
            }
        }
        let null = Null::fit(&y, &rows, None, &[0.0; 2], &taking_part(&y, &[])).unwrap();
        let screen = Screen::new(&null, &y, &rows).unwrap();
        let views = Views::new(&rows, 2);
        let others = dosages.iter().copied().enumerate();
        let coded = Coded {
            common: 0.0,
            others: Cow::Owned(others.filter(|(_, x)| *x != 0.0).collect()),
        };
        let other = &null.penalty(&rows).step;
        let near = screen
            .allele(&views.blocks, &rows, &coded, &[])
            .and_then(|allele| screen.exact(&views, &allele, &rows, &[], other, None));
        let predictors = rows.chunks(2).zip(&dosages);
        let predictors = predictors.flat_map(|(row, x)| [row[0], row[1], *x]);
        let all = Penalised {
            width: 3,
            predictors: predictors.collect(),
            subjects: null.eta.iter().copied().zip(y.iter().copied()).collect(),
            rest_gradient: vec![0.0; 3],
            rest_information: (1..=3).map(|len| vec![0.0; len]).collect(),
        };
        let exact = all.maximise(&[&screen.step, other]).unwrap();
        (near.map(|near| near.z), exact.z)
    }

    #[test]
    fn finds_the_same_maximum_or_none() {
        let mut found = 0;
        let many = |cases: [u32; 4]| {
            let [a, b, c, d] = cases;
            both(&[
                (400, -1.0, 0.0, a),
                (200, 1.0, 1.0, b),
                (300, 1.0, 0.0, c),
                (90, 0.5, 2.0, d),
            ])
        };
        let second = [
            (10, 0.0, 0.0, 2),
            (6, 0.0, 1.0, 0),
            (81, 11.0, 0.0, 0),
            (25, 1.0, 0.0, 1),
        ];
        // Weak and strong effects, carriers without a case or without a control, few cases, and a
        // likelihood with a second maximum.
        let tests = [
            many([40, 30, 40, 12]),
            many([40, 150, 30, 80]),
            many([40, 0, 40, 0]),
            many([200, 200, 100, 90]),
            many([3, 4, 2, 1]),
            both(&second),
        ];
        for (near, exact) in tests {
            if let Some(near) = near {
                found += 1;
                assert!((near - exact).abs() < 1e-6, "{near} {exact}");
            }
        }
        // An allele that no case has, and one with an extreme effect, are left to the other search.
        assert!(found >= 4, "{found}");
    }
}
