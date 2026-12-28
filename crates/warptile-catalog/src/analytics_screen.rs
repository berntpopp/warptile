//! Firth's test of one allele with fixed covariate effects, for traits with few cases.
//!
//! With few cases, a score test is off by tenths of a standard error, and the exact test of
//! [`crate::analytics_firth`] visits everybody about ten times. Most alleles have no effect, so this
//! approximation comes first and leaves only promising alleles to the exact test:
//!
//! - The covariate effects are fitted once, with Firth's penalty. The part of the dosage that the
//!   covariates explain is removed in the metric of that fit, so that a change of their effects
//!   would not change the allele's to first order.
//! - What is left is one coefficient. Its penalty is half the logarithm of the allele's own
//!   information, and half the change of the weights times the leverages of the covariates, which is
//!   the first-order change of the log determinant of their information.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use fearless_simd::Simd;

use crate::analytics_blocks::{self, Block, LANES, Lanes, with_vectors};
use crate::analytics_firth::{Estimate, Penalised, logistic};
use crate::analytics_linalg::{
    MAX_INFLATION, cholesky, dot, inverse_from_factor, quadratic_form, solve_lower,
    solve_lower_transposed,
};
use crate::analytics_null::Null;
use crate::analytics_planes::Coded;

const MAX_ITERATIONS: usize = 50;
/// Largest change of the allele's effect in one iteration.
const MAX_STEP: f64 = 5.0;
/// A step of fewer standard errors is the last one. The one after it would have about its square, far
/// less than the error of the approximation.
const LAST_STEP: f64 = 0.01;
/// With more subjects without a genotype than one in so many, the covariate effects of all subjects
/// are not good enough.
const SUBJECTS_PER_MISSING: usize = 20;

/// Subjects of a [`Block`].
pub(crate) struct Subjects {
    /// Linear predictor of the covariates; 0 for subjects left out.
    pub(crate) eta: Lanes,
    pub(crate) y: Lanes,
    /// Probability of being a case at `eta`.
    pub(crate) mu: Lanes,
    /// 1 for subjects that take part, 0 for others.
    pub(crate) present: Lanes,
    /// `x' (X' W X)^-1 x` of the covariates.
    pub(crate) leverage: Lanes,
    /// Curvature of the likelihood with its penalty by the linear predictor.
    pub(crate) curvature: Lanes,
}

/// A trait and its covariates, fitted with Firth's penalty.
pub(crate) struct Screen {
    pub(crate) subjects: Vec<Subjects>,
    /// Lower rows of the information on the covariate effects, and of its inverse.
    pub(crate) information: Vec<Vec<f64>>,
    pub(crate) inverse: Vec<Vec<f64>>,
    /// Lower rows of the curvature by the covariate effects.
    pub(crate) curvature: Vec<Vec<f64>>,
    /// Sum of the residuals times the covariates.
    pub(crate) gradient: Vec<f64>,
    /// Changes of the covariate effects of [`Null`] to the maximum with the penalty.
    pub(crate) step: Vec<f64>,
    /// Sum of `ln(1 + exp(eta))`.
    pub(crate) softplus: f64,
}

/// An allele in the subjects of a [`Screen`].
pub(crate) struct Allele {
    /// Dosages less what the covariates explain, 0 for subjects left out.
    pub(crate) dosages: Vec<Lanes>,
    /// 1 for subjects that take part, 0 for others.
    pub(crate) present: Vec<Lanes>,
    /// Lower rows of the curvature by the covariate effects, from the subjects that take part.
    pub(crate) curvature: Vec<Vec<f64>>,
    /// Largest change of the effect in one iteration.
    largest_step: f64,
}

/// Sums over the subjects at one effect of the allele.
struct Sums {
    /// Log likelihood, with the covariates' part of the penalty.
    value: f64,
    slope: f64,
    /// Negative second derivative of `value`.
    curvature: f64,
    /// Sums of the weight and its first two derivatives by the linear predictor times the second to
    /// fourth power of the dosage.
    powers: [f64; 3],
    /// The curvature that the exact test takes for its standard error, without the allele's leverage,
    /// and what that adds in units of the inverse information.
    precision: f64,
    leverage: f64,
}

impl Screen {
    /// `None` if the covariates cannot be fitted. `rows` are the covariates by subject.
    pub(crate) fn new(null: &Null, y: &[f64], rows: &[f64]) -> Option<Self> {
        let width = null.coefficients.len();
        let step =
            Penalised::of_covariates(null, y, rows).coefficients(&null.penalty(rows).step)?;
        let shifted = |(eta, row): (&f64, &[f64])| eta + dot(row, &step);
        let eta: Vec<f64> = null
            .eta
            .iter()
            .zip(rows.chunks(width))
            .map(shifted)
            .collect();
        let weight = |eta: f64| {
            let mu = logistic(eta);
            mu * (1.0 - mu)
        };
        let gram = |weight: &dyn Fn(f64, &[f64]) -> f64| {
            let mut out: Vec<Vec<f64>> = (1..=width).map(|len| vec![0.0; len]).collect();
            let subjects = eta.iter().zip(rows.chunks(width));
            for (&eta, row) in subjects.filter(|(eta, _)| !eta.is_nan()) {
                let weight = weight(eta, row);
                for (line, x) in out.iter_mut().zip(row) {
                    for (sum, other) in line.iter_mut().zip(row) {
                        *sum += weight * x * other;
                    }
                }
            }
            out
        };
        let information = gram(&|eta, _| weight(eta));
        let inverse = inverse_from_factor(&cholesky(&information, f64::MIN_POSITIVE)?);
        let mut gradient = vec![0.0; width];
        let subjects = eta.iter().zip(y).zip(rows.chunks(width));
        for ((eta, y), row) in subjects.filter(|((eta, _), _)| !eta.is_nan()) {
            for (sum, x) in gradient.iter_mut().zip(row) {
                *sum += (y - logistic(*eta)) * x;
            }
        }
        let penalised = |eta: f64, row: &[f64]| {
            let weight = weight(eta);
            weight * weight.mul_add(quadratic_form(&inverse, row), 1.0)
        };
        let block = |((eta, y), rows): ((&[f64], &[f64]), &[f64])| {
            let mut out = Subjects {
                eta: [0.0; LANES],
                y: [0.0; LANES],
                mu: [0.0; LANES],
                present: [0.0; LANES],
                leverage: [0.0; LANES],
                curvature: [0.0; LANES],
            };
            let from = eta.iter().zip(y).zip(rows.chunks(width)).enumerate();
            for (lane, ((&eta, &y), row)) in from.filter(|(_, ((eta, _), _))| !eta.is_nan()) {
                let values = [
                    (&mut out.eta, eta),
                    (&mut out.y, y),
                    (&mut out.mu, logistic(eta)),
                    (&mut out.present, 1.0),
                    (&mut out.leverage, quadratic_form(&inverse, row)),
                    (&mut out.curvature, penalised(eta, row)),
                ];
                for (lanes, value) in values {
                    if let Some(to) = lanes.get_mut(lane) {
                        *to = value;
                    }
                }
            }
            out
        };
        let blocks = eta.chunks(LANES).zip(y.chunks(LANES));
        let blocks = blocks.zip(rows.chunks(LANES.saturating_mul(width)));
        let subjects: Vec<Subjects> = blocks.map(block).collect();
        let softplus =
            |s: &Subjects| with_vectors!(simd => analytics_blocks::logistic(simd, &s.eta)).1;
        Some(Self {
            softplus: subjects.iter().map(softplus).sum(),
            subjects,
            curvature: gram(&penalised),
            gradient,
            information,
            inverse,
            step,
        })
    }

    /// Prepares a dosage. `gone` are the subjects to leave out, for lack of a genotype. `None` if the
    /// covariates explain too much of it or too many subjects lack a genotype.
    pub(crate) fn allele(
        &self,
        blocks: &[Block],
        rows: &[f64],
        dosage: &Coded<'_>,
        gone: &[u32],
    ) -> Option<Allele> {
        with_vectors!(simd => self.allele_with(simd, blocks, rows, dosage, gone))
    }

    /// Tests an allele. `None` if only the exact test can tell.
    pub(crate) fn test(&self, allele: &Allele) -> Option<Estimate> {
        with_vectors!(simd => {
            self.climb(simd, &allele.dosages, &allele.present, allele.largest_step)
        })
    }

    #[inline(always)]
    fn allele_with<S: Simd>(
        &self,
        simd: S,
        blocks: &[Block],
        rows: &[f64],
        dosage: &Coded<'_>,
        gone: &[u32],
    ) -> Option<Allele> {
        let width = self.curvature.len();
        let subjects = self.subjects.len().saturating_mul(LANES);
        if gone.len().saturating_mul(SUBJECTS_PER_MISSING) > subjects {
            return None;
        }
        let row = |s: usize| {
            let start = s.checked_mul(width)?;
            rows.get(start..start.checked_add(width)?)
        };
        let of = |s: usize| {
            let block = self.subjects.get(s / LANES)?;
            block.curvature.get(s % LANES).copied()
        };
        let mut present: Vec<Lanes> = self.subjects.iter().map(|b| b.present).collect();
        let mut curvature = self.curvature.clone();
        for &s in gone {
            let s = usize::try_from(s).ok()?;
            let present = present.get_mut(s / LANES)?.get_mut(s % LANES)?;
            if *present == 0.0 {
                continue;
            }
            *present = 0.0;
            let (row, weight) = (row(s)?, of(s)?);
            for (line, x) in curvature.iter_mut().zip(row) {
                for (sum, other) in line.iter_mut().zip(row) {
                    *sum -= weight * x * other;
                }
            }
        }
        let mut left = vec![[0.0; LANES]; blocks.len()];
        let mut along = vec![0.0; width];
        let mut total = 0.0;
        for &(s, dosage) in dosage.others.iter() {
            *left.get_mut(s / LANES)?.get_mut(s % LANES)? = dosage;
            let weighted = of(s)? * dosage;
            total += weighted * dosage;
            for (sum, x) in along.iter_mut().zip(row(s)?) {
                *sum += weighted * x;
            }
        }
        let lower = cholesky(&curvature, f64::MIN_POSITIVE)?;
        let scaled = solve_lower(&lower, &along);
        // Stricter than a `Projection`, which decides close to its limits.
        let variance = total - dot(&scaled, &scaled);
        let first = scaled.first().copied().unwrap_or(0.0);
        let centred = first.mul_add(-first, total);
        if variance <= 1e-6 * total || variance * 0.8 * MAX_INFLATION < centred {
            return None;
        }
        let explained = solve_lower_transposed(&lower, &scaled);
        let mut largest = 0.0_f64;
        for ((left, block), present) in left.iter_mut().zip(blocks).zip(&present) {
            let explained = block.linear(simd, &explained);
            for ((left, explained), present) in left.iter_mut().zip(explained).zip(present) {
                *left = (*left - explained) * present;
                largest = largest.max(left.abs());
            }
        }
        Some(Allele {
            dosages: left,
            present,
            curvature,
            largest_step: MAX_STEP / largest.max(1.0),
        })
    }

    /// Newton's method from an effect of 0.
    #[inline(always)]
    fn climb<S: Simd>(
        &self,
        simd: S,
        dosages: &[Lanes],
        present: &[Lanes],
        largest: f64,
    ) -> Option<Estimate> {
        let (mut beta, mut step) = (0.0, 0.0);
        let mut start = None;
        let mut before = f64::NEG_INFINITY;
        for _ in 0..MAX_ITERATIONS {
            let sums = self.at(simd, dosages, present, beta);
            let [information, skewness, kurtosis] = sums.powers;
            if information.is_nan() || information <= 0.0 {
                return None;
            }
            let value = 0.5_f64.mul_add(information.ln(), sums.value);
            if value.is_nan() {
                return None;
            }
            if value < before - 1e-10 * before.abs().max(1.0) {
                step *= 0.5;
                beta -= step;
                continue;
            }
            before = value;
            let start = *start.get_or_insert(value);
            let ratio = skewness / information;
            let slope = 0.5_f64.mul_add(ratio, sums.slope);
            let curvature = sums.curvature - 0.5 * (kurtosis / information - ratio * ratio);
            // Far from the maximum the penalty can bend the other way.
            let curvature = curvature.max(0.5 * information);
            step = (slope / curvature).clamp(-largest, largest);
            beta += step;
            if step * step * curvature < LAST_STEP * LAST_STEP {
                let value = (0.5 * step).mul_add(slope, value);
                return Some(Estimate {
                    beta,
                    se: (sums.precision + sums.leverage / information)
                        .sqrt()
                        .recip(),
                    z: (2.0 * (value - start)).max(0.0).sqrt().copysign(beta),
                });
            }
        }
        None
    }

    #[inline(always)]
    fn at<S: Simd>(&self, simd: S, dosages: &[Lanes], present: &[Lanes], beta: f64) -> Sums {
        let mut softplus = if beta == 0.0 { self.softplus } else { 0.0 };
        // Sums stay apart by lane, so that the compiler can use vector instructions.
        let mut lanes = [[0.0; LANES]; 8];
        for ((block, dosages), present) in self.subjects.iter().zip(dosages).zip(present) {
            let mut eta = block.eta;
            for (eta, x) in eta.iter_mut().zip(dosages) {
                *eta += beta * x;
            }
            let mu = if beta == 0.0 {
                block.mu
            } else {
                // Subjects left out keep their linear predictor and so do not change the value.
                let (mu, more) = analytics_blocks::logistic(simd, &eta);
                softplus += more;
                mu
            };
            let [
                value,
                slope,
                curvature,
                two,
                three,
                four,
                precision,
                leverage,
            ] = &mut lanes;
            let subjects = eta.iter().zip(&mu).zip(dosages).zip(present);
            let subjects = subjects.zip(block.y.iter().zip(&block.leverage));
            let sums = value.iter_mut().zip(slope).zip(curvature);
            let sums = sums.zip(two.iter_mut().zip(three).zip(four));
            let sums = sums.zip(precision.iter_mut().zip(leverage));
            for (subject, sums) in subjects.zip(sums) {
                let ((((eta, mu), x), present), (y, h)) = subject;
                let ((((value, slope), curvature), ((two, three), four)), (precision, leverage)) =
                    sums;
                let weight = mu * (1.0 - mu) * present;
                let first = weight * (1.0 - 2.0 * mu);
                let second = weight * (1.0 - 6.0 * weight);
                let square = x * x;
                *value += present * y * eta + 0.5 * weight * h;
                *slope += x * ((y - mu) * present + 0.5 * first * h);
                *curvature += square * (weight - 0.5 * second * h);
                *two += weight * square;
                *three += first * square * x;
                *four += second * square * square;
                *precision += weight * square * (1.0 + weight * h);
                *leverage += weight * weight * square * square;
            }
        }
        let [
            value,
            slope,
            curvature,
            two,
            three,
            four,
            precision,
            leverage,
        ] = lanes.map(|lanes| lanes.iter().sum::<f64>());
        Sums {
            value: value - softplus,
            slope,
            curvature,
            powers: [two, three, four],
            precision,
            leverage,
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::borrow::Cow;

    use super::*;
    use crate::analytics_null::taking_part;
    use crate::analytics_orders::Views;

    /// A number between 0 and 1 without a pattern.
    fn noise(seed: usize) -> f64 {
        let seed = f64::from(u32::try_from(seed).unwrap());
        ((seed * 12.9898).sin() * 43_758.545).fract().abs()
    }

    /// The exact test of `dosages`, the difference to `common`, without the subjects of `gone`.
    fn exact(null: &Null, y: &[f64], rows: &[f64], dosages: &[f64], gone: &[u32]) -> Estimate {
        let width = null.coefficients.len() + 1;
        let kept = |s: &usize| !y[*s].is_nan() && !gone.contains(&u32::try_from(*s).unwrap());
        let kept: Vec<usize> = (0..y.len()).filter(kept).collect();
        let row = |s: &usize| {
            let row = &rows[s * (width - 1)..(s + 1) * (width - 1)];
            row.iter().copied().chain([dosages[*s]]).collect::<Vec<_>>()
        };
        let all = Penalised {
            width,
            predictors: kept.iter().flat_map(row).collect(),
            subjects: kept.iter().map(|&s| (null.eta[s], y[s])).collect(),
            rest_gradient: vec![0.0; width],
            rest_information: (1..=width).map(|len| vec![0.0; len]).collect(),
        };
        all.maximise(&[&vec![0.0; width - 1]]).unwrap()
    }

    #[test]
    fn close_to_the_exact_test() {
        const SUBJECTS: usize = 2_000;
        const WIDTH: usize = 6;
        let covariate = |s: usize, c: usize| noise(s * WIDTH + c + 11) * 3.0 - 1.5;
        let rows: Vec<f64> = (0..SUBJECTS)
            .flat_map(|s| (0..WIDTH).map(move |c| if c == 0 { 1.0 } else { covariate(s, c) }))
            .collect();
        let mut y: Vec<f64> = (0..SUBJECTS)
            .map(|s| f64::from(u8::from(noise(s + 70_001) + 0.01 * covariate(s, 1) > 0.975)))
            .collect();
        y[77] = f64::NAN;
        let null = Null::fit(&y, &rows, None, &[0.0; WIDTH], &taking_part(&y, &[])).unwrap();
        let screen = Screen::new(&null, &y, &rows).unwrap();
        let blocks = Block::all(&rows, WIDTH);
        let views = Views::new(&rows, WIDTH);
        let other = null.penalty(&rows).step.clone();
        let mut found = 0;
        for (nth, frequency) in [0.004, 0.02, 0.1, 0.4, 0.8].into_iter().enumerate() {
            for gone in [vec![], vec![3, 90, 1_999], (100..190).collect()] {
                let copies = |s: usize| {
                    let copy = |k: usize| noise(s * 2 + k + 10_000 * (nth + 9)) < frequency;
                    f64::from(u8::from(copy(0))) + f64::from(u8::from(copy(1)))
                };
                let common = if frequency > 0.5 { 2.0 } else { 0.0 };
                let dosages: Vec<f64> = (0..SUBJECTS).map(copies).collect();
                let others = dosages.iter().map(|x| x - common).enumerate();
                let coded = Coded {
                    common,
                    others: Cow::Owned(others.filter(|(_, x)| *x != 0.0).collect()),
                };
                let allele = screen.allele(&blocks, &rows, &coded, &gone).unwrap();
                let quick = screen.test(&allele).unwrap();
                let exact = exact(&null, &y, &rows, &dosages, &gone);
                assert!((quick.z - exact.z).abs() < 0.05, "{} {}", quick.z, exact.z);
                let near = screen.exact(&views, &allele, &rows, &gone, &other, None);
                if let Some(near) = near {
                    found += 1;
                    // Close to 0, z is the root of a tiny difference of likelihoods.
                    let squares = near.z * near.z - exact.z * exact.z;
                    assert!(squares.abs() < 1e-6, "{} {}", near.z, exact.z);
                    assert!((near.beta - exact.beta).abs() < 1e-6 * exact.se);
                    assert!((near.se / exact.se - 1.0).abs() < 1e-5);
                }
                // Beyond this, the exact test follows.
                if quick.z.abs() < 1.64 {
                    assert!((quick.beta - exact.beta).abs() < 0.05 * exact.se);
                    assert!((quick.se / exact.se - 1.0).abs() < 0.05);
                }
            }
            let many: Vec<u32> = (0..150).collect();
            let dosage = Coded {
                common: 0.0,
                others: Cow::Owned(vec![(200, 1.0), (300, 1.0)]),
            };
            assert!(screen.allele(&blocks, &rows, &dosage, &many).is_none());
        }
        // Others need the search from further away.
        assert!(found >= 12, "{found}");
    }
}
