//! Sums of the derivatives of the weights over all subjects, for fits close to a known one.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use std::panic::resume_unwind;
use std::sync::{Arc, OnceLock};

use crate::analytics_blocks::{Block, LANES, Squares, with_vectors};
use crate::analytics_firth::logistic;
use crate::analytics_linalg::{dot, inverse_from_factor, quadratic_form};
use crate::analytics_null::Null;
use crate::analytics_singles::Columns;

/// Lower rows of a symmetric matrix, one after the other.
pub(crate) type Packed = Vec<f64>;

/// The predictors in the order that vector instructions need. Traits with the same ones share them.
pub(crate) struct Views {
    pub(crate) blocks: Vec<Block>,
    /// The same in single precision.
    pub(crate) columns: Vec<Columns>,
    /// Largest absolute value of each predictor.
    pub(crate) largest: Vec<f64>,
}

impl Views {
    pub(crate) fn new(rows: &[f64], width: usize) -> Self {
        let mut largest = vec![0.0_f64; width];
        for row in rows.chunks_exact(width.max(1)) {
            for (largest, x) in largest.iter_mut().zip(row) {
                *largest = largest.max(x.abs());
            }
        }
        Self {
            blocks: Block::all(rows, width),
            columns: Columns::all(rows, width),
            largest,
        }
    }
}

/// The predictors of a trait, prepared for fits without a few of its subjects.
pub(crate) struct Faster {
    pub(crate) views: Arc<Views>,
    pub(crate) orders: Orders,
}

/// How the information of everybody changes with the coefficients close to a fit.
pub(crate) struct Orders {
    /// By coefficient.
    pub(crate) changes: Vec<Packed>,
    /// By pair of coefficients, how `changes` change, made when first needed.
    bends: OnceLock<Vec<Packed>>,
    /// By coefficient, third derivatives of the penalty, made when first needed.
    slopes: OnceLock<Vec<Packed>>,
    /// How the part of the curvature that comes from the penalty changes, after [`Orders::complete`].
    pub(crate) penalties: Option<Penalties>,
}

/// Changes of the sum of the squared weights times the leverages and the squares of the predictors.
pub(crate) struct Penalties {
    /// By pair of coefficients, with the inverse information.
    pub(crate) by_pair: Vec<Packed>,
    /// By coefficient.
    pub(crate) by_step: Vec<Packed>,
}

/// First to third derivative of a weight by the linear predictor.
#[derive(Clone, Copy)]
pub(crate) struct Derivatives(f64, f64, pub(crate) f64);

#[inline(always)]
pub(crate) fn derivatives(weight: f64, mu: f64) -> Derivatives {
    let first = weight * (1.0 - 2.0 * mu);
    let second = weight * (1.0 - 6.0 * weight);
    Derivatives(first, second, first * (1.0 - 12.0 * weight))
}

impl Derivatives {
    /// How much `mu` and the `weight` grow with a small change of the linear predictor.
    #[inline(always)]
    pub(crate) fn along(self, weight: f64, change: f64) -> (f64, f64) {
        let Self(first, second, third) = self;
        let more = change * (first + change * (second / 2.0 + change * third / 6.0));
        let mean = first / 2.0 + change * (second / 6.0 + change * third / 24.0);
        (change * (weight + change * mean), more)
    }
}

/// Adds `factor` times a matrix.
#[inline(always)]
pub(crate) fn add(to: &mut [f64], factor: f64, from: &[f64]) {
    for (to, from) in to.iter_mut().zip(from) {
        *to += factor * from;
    }
}

/// The lower rows of a matrix, one after the other.
pub(crate) fn lines(packed: &[f64], width: usize) -> impl Iterator<Item = &[f64]> {
    let mut left = packed;
    (1..=width).map_while(move |len| {
        let (line, rest) = left.split_at_checked(len)?;
        left = rest;
        Some(line)
    })
}

/// Product of a symmetric matrix with `x`.
pub(crate) fn times(packed: &[f64], x: &[f64]) -> Vec<f64> {
    let mut out: Vec<f64> = lines(packed, x.len()).map(|line| dot(line, x)).collect();
    for (nth, (line, own)) in lines(packed, x.len()).zip(x).enumerate() {
        for (out, value) in out.iter_mut().zip(line).take(nth) {
            *out += value * own;
        }
    }
    out
}

impl Faster {
    pub(crate) fn new(null: &Null, rows: &[f64], views: Arc<Views>) -> Self {
        Self {
            orders: Orders::new(null, rows, &views),
            views,
        }
    }

    #[cfg(test)]
    pub(crate) fn alone(null: &Null, rows: &[f64]) -> Self {
        Self::new(
            null,
            rows,
            Arc::new(Views::new(rows, null.coefficients.len())),
        )
    }

    /// Adds the change of the information that a small `step` leads to, times `share`.
    pub(crate) fn add_change(&self, step: &[f64], share: f64, information: &mut [Vec<f64>]) {
        let width = step.len();
        for (change, step) in self.orders.changes.iter().zip(step) {
            for (to, from) in information.iter_mut().zip(lines(change, width)) {
                add(to, share * step, from);
            }
        }
    }
}

impl Orders {
    fn new(null: &Null, rows: &[f64], views: &Views) -> Self {
        let probabilities = probabilities(null);
        let changes = on_threads(null.coefficients.len(), |nth| {
            weighted_squares(
                null,
                &probabilities,
                rows,
                &views.blocks,
                |weight, mu, row| derivatives(weight, mu).0 * row.get(nth).copied().unwrap_or(0.0),
            )
        });
        Self {
            changes,
            bends: OnceLock::new(),
            slopes: OnceLock::new(),
            penalties: None,
        }
    }

    /// The same with all orders, after which `null` is no longer needed.
    pub(crate) fn complete(null: &Null, rows: &[f64], views: &Views) -> Self {
        let width = null.coefficients.len();
        let inverse = inverse_from_factor(&null.lower);
        let probabilities = probabilities(null);
        let pairs: Vec<(usize, usize)> = pairs(width).collect();
        let sum = |value: &dyn Fn(f64, f64, &[f64]) -> f64| {
            weighted_squares(null, &probabilities, rows, &views.blocks, value)
        };
        let of = |row: &[f64], nth: usize| row.get(nth).copied().unwrap_or(0.0);
        // Other tests wait for these sums, so that every thread can help.
        let mut by_step = on_threads(width, |nth| {
            [
                sum(&|weight, mu, row| derivatives(weight, mu).0 * of(row, nth)),
                sum(&|weight, mu, row| {
                    derivatives(weight, mu).2 * quadratic_form(&inverse, row) * of(row, nth)
                }),
                sum(&|weight, mu, row| {
                    let slope = 2.0 * weight * derivatives(weight, mu).0;
                    slope * quadratic_form(&inverse, row) * of(row, nth)
                }),
            ]
        });
        let mut by_pair = on_threads(pairs.len(), |nth| {
            let (a, b) = pairs.get(nth).copied().unwrap_or_default();
            [
                sum(&|weight, mu, row| derivatives(weight, mu).1 * (of(row, a) * of(row, b))),
                sum(&|weight, _, row| weight * weight * of(row, a) * of(row, b)),
            ]
        });
        Self {
            changes: take(&mut by_step, 0),
            bends: OnceLock::from(take(&mut by_pair, 0)),
            slopes: OnceLock::from(take(&mut by_step, 1)),
            penalties: Some(Penalties {
                by_pair: take(&mut by_pair, 1),
                by_step: take(&mut by_step, 2),
            }),
        }
    }

    /// Adds the change of the information of everybody after a small `step`, to the highest known order.
    pub(crate) fn add_drift(&self, step: &[f64], information: &mut [Vec<f64>]) {
        let (linear, square) = self.along(self.known_bends(), step);
        for (to, from) in information.iter_mut().zip(lines(&linear, step.len())) {
            add(to, 1.0, from);
        }
        for (to, from) in information.iter_mut().zip(lines(&square, step.len())) {
            add(to, 0.5, from);
        }
    }

    /// The first term of the penalty after a small `step` that [`Orders::add_drift`] leaves out. It is larger than
    /// for typical subjects if some have much influence. `None` before [`Orders::complete`].
    pub(crate) fn left_out(&self, step: &[f64]) -> Option<f64> {
        let cubes = self.slopes.get()?.iter().zip(step);
        let cubes = cubes.map(|(slopes, own)| own * dot(step, &times(slopes, step)));
        Some(cubes.sum::<f64>() / 12.0)
    }

    /// Second-order sums after [`Orders::complete`].
    pub(crate) fn known_bends(&self) -> &[Packed] {
        self.bends.get().map_or(&[][..], Vec::as_slice)
    }

    /// Third derivatives after [`Orders::complete`].
    pub(crate) fn known_slopes(&self) -> &[Packed] {
        self.slopes.get().map_or(&[][..], Vec::as_slice)
    }

    /// First and, from `bends`, second order of a change of the information.
    #[inline(always)]
    pub(crate) fn along(&self, bends: &[Packed], step: &[f64]) -> (Packed, Packed) {
        let size = self.changes.first().map_or(0, Vec::len);
        let mut linear = vec![0.0; size];
        for (change, step) in self.changes.iter().zip(step) {
            add(&mut linear, *step, change);
        }
        let mut square = vec![0.0; size];
        let mut left = bends.iter();
        for (nth, a) in step.iter().enumerate() {
            for (b, bend) in step.iter().take(nth).zip(left.by_ref()) {
                add(&mut square, 2.0 * a * b, bend);
            }
            if let Some(bend) = left.next() {
                add(&mut square, a * a, bend);
            }
        }
        (linear, square)
    }

    /// Third derivatives of twice the penalty, with the inverse information of the fit.
    pub(crate) fn slopes(&self, null: &Null, rows: &[f64], views: &Views) -> &[Packed] {
        self.slopes.get_or_init(|| {
            let inverse = inverse_from_factor(&null.lower);
            let probabilities = probabilities(null);
            on_threads(null.coefficients.len(), |nth| {
                weighted_squares(
                    null,
                    &probabilities,
                    rows,
                    &views.blocks,
                    |weight, mu, row| {
                        let x = row.get(nth).copied().unwrap_or(0.0);
                        derivatives(weight, mu).2 * quadratic_form(&inverse, row) * x
                    },
                )
            })
        })
    }

    pub(crate) fn bends(&self, null: &Null, rows: &[f64], views: &Views) -> &[Packed] {
        self.bends.get_or_init(|| {
            let pairs: Vec<(usize, usize)> = pairs(null.coefficients.len()).collect();
            let probabilities = probabilities(null);
            on_threads(pairs.len(), |nth| {
                let (a, b) = pairs.get(nth).copied().unwrap_or_default();
                weighted_squares(
                    null,
                    &probabilities,
                    rows,
                    &views.blocks,
                    |weight, mu, row| {
                        let product = row.get(a).zip(row.get(b)).map_or(0.0, |(a, b)| a * b);
                        derivatives(weight, mu).1 * product
                    },
                )
            })
        })
    }
}

/// The results for `0..count` in order. The threads are not those of the pool: a waiting thread of the pool could
/// begin a test that needs the very sums that it is making.
fn on_threads<T: Send>(count: usize, make: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let threads = rayon::current_num_threads().clamp(1, count.max(1));
    if threads == 1 {
        return (0..count).map(make).collect();
    }
    let make = &make;
    std::thread::scope(|scope| {
        let share = |first: usize| move || (first..count).step_by(threads).map(make).collect();
        let shares: Vec<_> = (0..threads)
            .map(|first| scope.spawn(share(first)))
            .collect();
        let mut shares: Vec<std::vec::IntoIter<T>> = shares
            .into_iter()
            .map(|share| share.join().unwrap_or_else(|panic| resume_unwind(panic)))
            .map(Vec::into_iter)
            .collect();
        let mut out = Vec::with_capacity(count);
        while out.len() < count {
            let before = out.len();
            out.extend(shares.iter_mut().filter_map(Iterator::next));
            if out.len() == before {
                break;
            }
        }
        out
    })
}

/// Takes one kind of sums out of all.
fn take<const N: usize>(sums: &mut [[Packed; N]], kind: usize) -> Vec<Packed> {
    let sums = sums.iter_mut().filter_map(|sums| sums.get_mut(kind));
    sums.map(std::mem::take).collect()
}

/// Lower half of a symmetric matrix, row by row.
fn pairs(width: usize) -> impl Iterator<Item = (usize, usize)> {
    (0..width).flat_map(|a| (0..=a).map(move |b| (a, b)))
}

/// Probabilities of being a case, `NaN` for subjects left out.
fn probabilities(null: &Null) -> Vec<f64> {
    null.eta.iter().map(|eta| logistic(*eta)).collect()
}

/// Sums the squares of the predictors, each times a value from the weight, `mu` and the predictors.
fn weighted_squares(
    null: &Null,
    probabilities: &[f64],
    rows: &[f64],
    blocks: &[Block],
    value: impl Fn(f64, f64, &[f64]) -> f64,
) -> Packed {
    let width = null.coefficients.len();
    let mut squares = Squares::new(width);
    let subjects = probabilities.chunks(LANES).zip(null.weight.chunks(LANES));
    let rows = rows.chunks(width.saturating_mul(LANES).max(1));
    for (block, ((mu, weight), rows)) in blocks.iter().zip(subjects.zip(rows)) {
        let mut values = [0.0; LANES];
        let subjects = mu.iter().zip(weight).zip(rows.chunks_exact(width.max(1)));
        for (to, ((mu, weight), row)) in values.iter_mut().zip(subjects) {
            if !mu.is_nan() {
                *to = value(*weight, *mu, row);
            }
        }
        with_vectors!(simd => block.add_squares(simd, &values, &mut squares));
    }
    let mut out: Vec<Vec<f64>> = (1..=width).map(|len| vec![0.0; len]).collect();
    squares.add_to(&mut out);
    out.concat()
}

#[cfg(test)]
mod tests {
    use super::on_threads;

    #[test]
    fn threads_keep_the_order_of_the_results() {
        for count in [0, 1, 2, 7, 100] {
            let expected: Vec<usize> = (0..count).map(|nth| nth * nth).collect();
            assert_eq!(on_threads(count, |nth| nth * nth), expected);
        }
    }
}
