//! The exact Firth test of a rare allele from its carriers alone.
//!
//! An allele that few subjects carry hardly moves the effects of the covariates. The likelihood of all
//! others with its penalty then follows from sums of the derivatives over everybody at the fit of
//! [`Screen`], which are made once per trait ([`Orders`]). Those with the allele and those without a genotype
//! are taken out of these sums at the same point and visited one by one.
//!
//! The first terms that the sums lack are the fifth power of the change of a linear predictor in the
//! likelihood and the fourth in the penalty. If they could count, the test visits everybody instead.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use fearless_simd::Simd;

use crate::analytics::usize_to_f64;
use crate::analytics_blocks::{self, Block, LANES, Lanes, Squares, add_times, times, with_vectors};
use crate::analytics_firth::{COEFFICIENTS, Estimate, Slope, climb};
use crate::analytics_linalg::{
    cholesky, dot, inverse_from_factor, solve_lower, solve_lower_transposed,
};
use crate::analytics_orders::{self, Orders, Packed, add, lines};
use crate::analytics_planes::Coded;
use crate::analytics_screen::Screen;

/// With more subjects to visit than one in so many, a visit of everybody in single precision is as fast.
const SUBJECTS_PER_VISIT: usize = 6;
/// Limit for the first terms that the sums lack, for a typical subject. Unusual subjects add up to thirty
/// times as much.
const LEFT_OUT: f64 = 3e-11;
/// Largest change of a linear predictor for which its derivatives are used.
const MOST: f64 = 0.1;

/// The likelihood with an allele as the difference to the fit of the covariates.
struct Rare<'a> {
    screen: &'a Screen,
    orders: &'a Orders,
    information: Packed,
    parts: Vec<Part>,
}

/// Visited subjects. Lanes without one are 0.
struct Part {
    covariates: Block,
    dosages: Lanes,
    /// 1 for those with a genotype.
    present: Lanes,
    eta: Lanes,
    y: Lanes,
}

/// Values of visited subjects at one point, without and with the effect of the allele.
struct Point {
    mu: [Lanes; 2],
    weight: [Lanes; 2],
}

/// Everybody at one point, without the allele.
struct Everybody {
    /// Log likelihood, less that at the fit.
    value: f64,
    gradient: Vec<f64>,
    information: Vec<Vec<f64>>,
}

/// The inverse information with an allele.
struct Inverse {
    /// For the covariates alone.
    known: Vec<Vec<f64>>,
    /// What they explain of the allele, and the information on it that is left.
    explained: Vec<f64>,
    left: f64,
    /// The part for the covariates with the allele, for traces.
    with_allele: Packed,
}

fn weights(mu: &Lanes, factor: &Lanes) -> Lanes {
    let mut out = *mu;
    for (out, factor) in out.iter_mut().zip(factor) {
        *out *= (1.0 - *out) * factor;
    }
    out
}

impl Part {
    #[inline(always)]
    fn at<S: Simd>(&self, simd: S, shift: &[f64], effect: f64) -> (Point, f64) {
        let mut without = self.covariates.linear(simd, shift);
        let mut with = [0.0; LANES];
        let mut value = 0.0;
        let subjects = without.iter_mut().zip(&mut with).zip(&self.eta);
        let others = self.dosages.iter().zip(&self.present).zip(&self.y);
        for (((without, with), eta), ((dosage, present), y)) in subjects.zip(others) {
            *without += eta;
            *with = (*without + effect * dosage) * present;
            value += y * (*with - *without);
        }
        let (mu, softplus) = analytics_blocks::logistic(simd, &without);
        let (mu_with, softplus_with) = analytics_blocks::logistic(simd, &with);
        let point = Point {
            weight: [
                weights(&mu, &self.taking_part()),
                weights(&mu_with, &self.present),
            ],
            mu: [mu, mu_with],
        };
        (point, value - (softplus_with - softplus))
    }

    /// 1 for lanes with a subject. The first covariate is the intercept.
    #[inline(always)]
    fn taking_part(&self) -> Lanes {
        self.covariates.first()
    }
}

/// A symmetric matrix as the factors of the lower rows of others in the trace of their product.
fn for_trace(rows: &[Vec<f64>]) -> Packed {
    let mut out = Packed::new();
    for row in rows {
        if let Some((diagonal, before)) = row.split_last() {
            out.extend(before.iter().map(|x| 2.0 * x));
            out.push(*diagonal);
        }
    }
    out
}

impl Inverse {
    /// From the factor of the information on the covariates and the allele's products with them and itself.
    fn new(lower: &[Vec<f64>], along: &[f64], total: f64) -> Option<Self> {
        let scaled = solve_lower(lower, along);
        let left = total - dot(&scaled, &scaled);
        if left.is_nan() || left <= 0.0 {
            return None;
        }
        let explained = solve_lower_transposed(lower, &scaled);
        let known = inverse_from_factor(lower);
        let mut all = known.clone();
        for (line, x) in all.iter_mut().zip(&explained) {
            add(line, x / left, &explained);
        }
        Some(Self {
            with_allele: for_trace(&all),
            known,
            explained,
            left,
        })
    }
}

impl Rare<'_> {
    fn at(&self, change: &[f64]) -> Option<Slope> {
        with_vectors!(simd => self.at_with(simd, change))
    }

    #[inline(always)]
    fn at_with<S: Simd>(&self, simd: S, change: &[f64]) -> Option<Slope> {
        let (&effect, shift) = change.split_last()?;
        let width = shift.len();
        let Everybody {
            mut value,
            mut gradient,
            mut information,
        } = self.everybody(shift);
        let mut squares = Squares::new(width);
        let mut along = vec![0.0; width];
        let mut total = [0.0; LANES];
        let mut points = Vec::with_capacity(self.parts.len());
        for part in &self.parts {
            let (point, more) = part.at(simd, shift, effect);
            value += more;
            let [before, now] = &point.weight;
            let mut changed = *now;
            for (changed, before) in changed.iter_mut().zip(before) {
                *changed -= before;
            }
            part.covariates.add_squares(simd, &changed, &mut squares);
            let products = times(now, &part.dosages);
            part.covariates.add_products(simd, &products, &mut along);
            add_times(&mut total, &products, &part.dosages);
            points.push(point);
        }
        squares.add_to(&mut information);
        let lower = cholesky(&information, f64::MIN_POSITIVE)?;
        let inverse = Inverse::new(&lower, &along, total.iter().sum())?;
        let diagonal = lower.iter().filter_map(|line| line.last());
        let diagonal = diagonal.map(|d| d.ln()).sum::<f64>();
        value += 0.5_f64.mul_add(inverse.left.ln(), diagonal) + self.orders.left_out(shift)?;
        self.add_penalty(shift, &inverse.with_allele, &mut gradient)?;
        self.add_curvature(shift, &inverse.with_allele, &mut information)?;
        self.add_slopes(simd, &points, &inverse, &mut gradient, &mut information);
        Some(Slope {
            value,
            gradient,
            lower: cholesky(&information, f64::MIN_POSITIVE)?,
        })
    }

    fn everybody(&self, shift: &[f64]) -> Everybody {
        let (linear, square) = self.orders.along(self.orders.known_bends(), shift);
        let sum = |factors: [f64; 3]| {
            let mut out = vec![0.0; self.information.len()];
            for (factor, part) in factors.iter().zip([&self.information, &linear, &square]) {
                add(&mut out, *factor, part);
            }
            out
        };
        // The information, its mean on the way to this point, and that of the means.
        let information = sum([1.0, 1.0, 0.5]);
        let mean = analytics_orders::times(&sum([1.0, 0.5, 1.0 / 6.0]), shift);
        let halves = analytics_orders::times(&sum([0.5, 1.0 / 6.0, 1.0 / 24.0]), shift);
        let gradient = self.screen.gradient.iter().zip(&mean);
        Everybody {
            value: dot(&self.screen.gradient, shift) - dot(&halves, shift),
            gradient: gradient.map(|(all, less)| all - less).collect(),
            information: lines(&information, shift.len())
                .map(<[f64]>::to_vec)
                .collect(),
        }
    }

    /// Adds the slope of the penalty for everybody without the allele.
    fn add_penalty(&self, shift: &[f64], inverse: &Packed, gradient: &mut [f64]) -> Option<()> {
        let changes = self.orders.changes.iter().zip(self.orders.known_slopes());
        for ((change, slopes), gradient) in changes.zip(&mut *gradient) {
            let cubic = dot(shift, &analytics_orders::times(slopes, shift));
            *gradient += 0.5_f64.mul_add(dot(inverse, change), 0.25 * cubic);
        }
        let mut bends = self.orders.known_bends().iter();
        for (nth, a) in shift.iter().enumerate() {
            for (other, b) in shift.iter().take(nth.saturating_add(1)).enumerate() {
                let half = 0.5 * dot(inverse, bends.next()?);
                *gradient.get_mut(nth)? += half * b;
                if other < nth {
                    *gradient.get_mut(other)? += half * a;
                }
            }
        }
        Some(())
    }

    /// Adds the part of the curvature that comes from the penalty for everybody without the allele, to first
    /// order. The curvature has the weight once more for it.
    fn add_curvature(
        &self,
        shift: &[f64],
        inverse: &Packed,
        information: &mut [Vec<f64>],
    ) -> Option<()> {
        let fit = self.screen.curvature.iter().zip(&self.screen.information);
        for (line, (curvature, before)) in information.iter_mut().zip(fit) {
            add(line, 1.0, curvature);
            add(line, -1.0, before);
        }
        let penalties = self.orders.penalties.as_ref()?;
        let before = for_trace(&self.screen.inverse);
        let pairs = inverse
            .iter()
            .zip(&before)
            .map(|(now, before)| now - before);
        let pairs = pairs.zip(&penalties.by_pair);
        for (share, change) in pairs.chain(shift.iter().copied().zip(&penalties.by_step)) {
            for (line, change) in information.iter_mut().zip(lines(change, shift.len())) {
                add(line, share, change);
            }
        }
        Some(())
    }

    /// Adds the slopes and the curvature of the visited subjects, and the row of the allele.
    #[inline(always)]
    fn add_slopes<S: Simd>(
        &self,
        simd: S,
        points: &[Point],
        inverse: &Inverse,
        gradient: &mut Vec<f64>,
        curvature: &mut Vec<Vec<f64>>,
    ) {
        let width = gradient.len();
        let mut squares = Squares::new(width);
        let mut along = vec![0.0; width];
        let (mut slope, mut own) = ([0.0; LANES], [0.0; LANES]);
        for (part, point) in self.parts.iter().zip(points) {
            let leverages = part.covariates.quadratic_form(simd, &inverse.known);
            let explained = part.covariates.linear(simd, &inverse.explained);
            let mut values = [[0.0; LANES]; 4];
            for lane in 0..LANES {
                let of = |lanes: &Lanes| lanes.get(lane).copied().unwrap_or(0.0);
                let (dosage, present, y) = (of(&part.dosages), of(&part.present), of(&part.y));
                let [mu, mu_with] = point.mu.each_ref().map(of);
                let [weight, weight_with] = point.weight.each_ref().map(of);
                let (leverage, explained) = (of(&leverages), of(&explained));
                let rest = dosage - explained;
                let penalty = weight * (leverage + explained * explained / inverse.left);
                let penalty_with = weight_with * (leverage + rest * rest / inverse.left);
                let slope = penalty.mul_add(0.5 - mu, y - mu);
                let slope_with = (y - mu_with).mul_add(present, penalty_with * (0.5 - mu_with));
                let bent = weight_with * penalty_with;
                let subject = [
                    slope_with - slope,
                    slope_with * dosage,
                    bent - weight * penalty,
                    (weight_with + bent) * dosage,
                ];
                for (lanes, value) in values.iter_mut().zip(subject) {
                    if let Some(to) = lanes.get_mut(lane) {
                        *to = value;
                    }
                }
            }
            let [slopes, with_dosage, bent, weighted] = &values;
            part.covariates.add_products(simd, slopes, gradient);
            for (sum, x) in slope.iter_mut().zip(with_dosage) {
                *sum += x;
            }
            part.covariates.add_squares(simd, bent, &mut squares);
            part.covariates.add_products(simd, weighted, &mut along);
            add_times(&mut own, weighted, &part.dosages);
        }
        gradient.push(slope.iter().sum());
        squares.add_to(curvature);
        along.push(own.iter().sum());
        curvature.push(along);
    }

    /// The maximum over the first `free` coefficients, from `change`, which holds the result.
    fn maximise(&self, change: &mut [f64], free: usize) -> Option<Slope> {
        let start = self.at(change)?;
        climb(|x| self.at(x), free, change, start, COEFFICIENTS)?;
        // Another visit costs little here, and gives the value and the curvature at the maximum.
        for _ in 0..2 {
            let now = self.at(change)?;
            let (lower, gradient) = (now.lower.get(..free)?, now.gradient.get(..free)?);
            let step = solve_lower_transposed(lower, &solve_lower(lower, gradient));
            for (x, step) in change.iter_mut().zip(step) {
                *x += step;
            }
        }
        self.at(change)
    }
}

impl Screen {
    /// The exact test of an allele with few carriers. `rows` are the covariates by subject, `largest` their
    /// largest absolute values, and `gone` the subjects to leave out, for lack of a genotype. `None` if the
    /// covariates move too much for a precise result, or if there is no solution.
    pub(crate) fn exact_rare<'o>(
        &self,
        orders: impl FnOnce() -> Option<&'o Orders>,
        largest: &[f64],
        rows: &[f64],
        dosage: &Coded<'_>,
        gone: &[u32],
    ) -> Option<Estimate> {
        let width = self.information.len();
        let visits = dosage.others.len().saturating_add(gone.len());
        let subjects = self.subjects.len().saturating_mul(LANES);
        if visits.saturating_mul(SUBJECTS_PER_VISIT) > subjects {
            return None;
        }
        let weights = *self.information.first()?.first()?;
        let furthest = (120.0 * LEFT_OUT / weights).powf(0.2);
        let furthest = furthest.min((48.0 * LEFT_OUT / usize_to_f64(width)).powf(0.25));

        let mut visited: Vec<(usize, f64, f64)> = Vec::with_capacity(visits);
        visited.extend(dosage.others.iter().map(|(s, x)| (*s, *x, 1.0)));
        for &s in gone {
            visited.push((usize::try_from(s).ok()?, 0.0, 0.0));
        }
        let mut parts = Vec::with_capacity(visits.div_ceil(LANES));
        let (mut score, mut total, mut shared) = (0.0, 0.0, 0.0);
        let mut covariates = Vec::with_capacity(LANES.saturating_mul(width));
        for visited in visited.chunks(LANES) {
            covariates.clear();
            let empty = [0.0; LANES];
            let [mut dosages, mut present, mut etas, mut ys] = [empty; 4];
            for (lane, &(s, x, is_present)) in visited.iter().enumerate() {
                let start = s.checked_mul(width)?;
                let row = rows.get(start..start.checked_add(width)?)?;
                let block = self.subjects.get(s / LANES)?;
                let of = |lanes: &Lanes| lanes.get(s % LANES).copied();
                let (mu, y, part) = (of(&block.mu)?, of(&block.y)?, of(&block.present)?);
                // Those without the trait or a covariate are in no sum.
                if part == 0.0 {
                    covariates.resize(covariates.len().saturating_add(width), 0.0);
                    continue;
                }
                covariates.extend_from_slice(row);
                let weight = mu * (1.0 - mu);
                for (to, value) in [
                    (&mut dosages, x),
                    (&mut present, is_present),
                    (&mut etas, of(&block.eta)?),
                    (&mut ys, y),
                ] {
                    *to.get_mut(lane)? = value;
                }
                score += (y - mu) * x;
                shared += weight * x;
                total += weight * x * x;
            }
            parts.push(Part {
                covariates: Block::new(&covariates, width),
                dosages,
                present,
                eta: etas,
                y: ys,
            });
        }
        // Before the search, the first step tells how far most alleles lead.
        if (score / total * shared / weights).abs() > 2.0 * furthest {
            return None;
        }
        let rare = Rare {
            screen: self,
            orders: orders()?,
            information: self.information.concat(),
            parts,
        };
        let is_near = |change: &[f64]| {
            let size = dot(change, &analytics_orders::times(&rare.information, change));
            let far = change
                .iter()
                .zip(largest)
                .map(|(x, largest)| x.abs() * largest);
            (size / weights).sqrt() < furthest && far.sum::<f64>() < MOST
        };
        let mut change = vec![0.0; width.saturating_add(1)];
        let without = rare.maximise(&mut change, width)?;
        if !is_near(change.get(..width)?) {
            return None;
        }
        let found = rare.maximise(&mut change, width.saturating_add(1))?;
        let (effect, shift) = change.split_last()?;
        is_near(shift).then(|| found.estimate(*effect, without.value))?
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::borrow::Cow;

    use super::*;
    use crate::analytics_firth::Penalised;
    use crate::analytics_null::{Null, taking_part};
    use crate::analytics_orders::Views;

    const WIDTH: usize = 4;
    const SUBJECTS: usize = 40_000;

    /// A number from -1 to 1 without a pattern.
    fn noise(seed: usize) -> f64 {
        let seed = f64::from(u32::try_from(seed).unwrap());
        ((seed * 12.9898).sin() * 43_758.545).fract().abs() * 2.0 - 1.0
    }

    /// The exact test of a visit of everybody.
    fn visit_all(
        screen: &Screen,
        null: &Null,
        (rows, y): (&[f64], &[f64]),
        dosages: &[f64],
        gone: &[u32],
    ) -> Estimate {
        let kept = taking_part(y, gone);
        let kept: Vec<usize> = (0..SUBJECTS).filter(|s| kept[*s]).collect();
        let row = |s: &usize| {
            let row = &rows[s * WIDTH..(s + 1) * WIDTH];
            row.iter().copied().chain([dosages[*s]]).collect::<Vec<_>>()
        };
        let mut visited = Penalised {
            width: WIDTH + 1,
            predictors: kept.iter().flat_map(row).collect(),
            subjects: kept.iter().map(|&s| (null.eta[s], y[s])).collect(),
            rest_gradient: vec![0.0; WIDTH + 1],
            rest_information: (1..=WIDTH + 1).map(|len| vec![0.0; len]).collect(),
        };
        let exact = visited.maximise(&[&screen.step]).unwrap();
        // The search ends with a step to a point that it does not visit. Another one from there gives the
        // curvature at the maximum.
        let fit = visited.coefficients(&[&*screen.step, &[exact.beta]].concat());
        let fit = fit.unwrap();
        let rows = visited.predictors.chunks(WIDTH + 1);
        for ((eta, _), row) in visited.subjects.iter_mut().zip(rows) {
            *eta += dot(row, &fit);
        }
        let rest = visited.maximise(&[&[]]).unwrap();
        Estimate {
            beta: fit[WIDTH] + rest.beta,
            se: rest.se,
            z: exact.z,
        }
    }

    #[test]
    fn few_carriers_give_the_test_of_a_visit_of_everybody() {
        let rows: Vec<f64> = (0..SUBJECTS)
            .flat_map(|s| [1.0, noise(s), noise(s + 100_000), noise(s + 200_000) * 1.7])
            .collect();
        for (threshold, least) in [(0.7, 8), (1.2, 4)] {
            let case = |s: usize| noise(s + 300_000) + noise(s) * 0.4 > threshold;
            let mut y: Vec<f64> = (0..SUBJECTS)
                .map(|s| f64::from(u8::from(case(s))))
                .collect();
            y[5] = f64::NAN;
            let all = taking_part(&y, &[]);
            let null = Null::fit(&y, &rows, None, &[0.0; WIDTH], &all).unwrap();
            let screen = Screen::new(&null, &y, &rows).unwrap();
            let views = Views::new(&rows, WIDTH);
            let fit = null
                .coefficients
                .iter()
                .zip(&screen.step)
                .map(|(a, b)| a + b);
            let mut fit = Null::at(fit.collect(), &y, &rows, None, &all);
            fit.lower = cholesky(&screen.information, f64::MIN_POSITIVE).unwrap();
            let orders = Orders::complete(&fit, &rows, &views);
            let mut found = 0;
            // Everybody else, cases only, controls only; without and with missing genotypes.
            for (nth, (every, group, missing)) in [
                (4_000, None, 0),
                (900, None, 0),
                (900, None, 7),
                (200, None, 3),
                (3_000, Some(1.0), 0),
                (2_500, Some(1.0), 5),
                (2_500, Some(0.0), 0),
                (300, Some(0.0), 9),
                (40, None, 4),
            ]
            .into_iter()
            .enumerate()
            {
                let mut dosages = vec![0.0; SUBJECTS];
                for s in (nth + 11..SUBJECTS).step_by(every) {
                    let same = |s: &usize| *s != 5 && group.is_none_or(|g| (y[*s] - g).abs() < 0.5);
                    if let Some(s) = (s..SUBJECTS).find(same) {
                        dosages[s] = if noise(s + 7) > 0.8 { 2.0 } else { 1.0 };
                    }
                }
                let gone = (0..missing)
                    .map(|n| n * 701 + 90)
                    .filter(|s| dosages[*s] == 0.0);
                let gone: Vec<u32> = gone.map(|s| u32::try_from(s).unwrap()).collect();
                let carriers = dosages
                    .iter()
                    .copied()
                    .enumerate()
                    .filter(|(_, x)| *x > 0.0);
                let coded = Coded {
                    common: 0.0,
                    others: Cow::Owned(carriers.collect()),
                };
                let orders = || Some(&orders);
                let Some(quick) = screen.exact_rare(orders, &views.largest, &rows, &coded, &gone)
                else {
                    continue;
                };
                found += 1;
                let exact = visit_all(&screen, &null, (&rows, &y), &dosages, &gone);
                for (quick, exact, least) in [
                    (quick.beta, exact.beta, 2e-8),
                    (quick.se, exact.se, 2e-8),
                    (quick.z, exact.z, 1e-8),
                ] {
                    let error = (quick - exact).abs() / (1.0 + exact.abs());
                    assert!(error < least, "{nth} {quick} {exact}");
                }
            }
            assert!(found >= least, "{found}");
        }
    }
}
