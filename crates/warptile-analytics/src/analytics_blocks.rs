//! Sums over the predictors of a regression for many subjects at once.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use fearless_simd::{Level, Simd, SimdBase as _, SimdFrom as _, dispatch, f64x8};

/// Subjects in a block.
pub(crate) const LANES: usize = 32;
/// One value per subject.
pub(crate) type Lanes = [f64; LANES];

/// Runs `task` with the widest vector instructions that this processor has. The result does not depend
/// on them. Only what is inlined into `task` uses them.
pub(crate) fn vectorised<R>(task: impl FnOnce() -> R) -> R {
    dispatch!(Level::new(), simd => simd.vectorize(
        task
    ))
}

/// The same for a call that takes the vector instructions as its first argument.
macro_rules! with_vectors {
    ($simd:ident => $task:expr) => {
        fearless_simd::dispatch!(fearless_simd::Level::new(), $simd => {
            fearless_simd::Simd::vectorize($simd, #[inline(always)] || $task)
        })
    };
}
pub(crate) use with_vectors;

/// Subjects per vector, and values per tile of a matrix.
const VECTOR: usize = 8;
const TILE: usize = 4;
type Values = [f64; VECTOR];
/// Four predictors of eight subjects.
type Step = [Values; TILE];

/// Predictors of up to [`LANES`] subjects. Lanes without a subject are 0, so that they add nothing to
/// any sum, and so are predictors beyond the last.
pub(crate) struct Block {
    /// Four predictors after the other, with the subjects in steps of eight.
    groups: Vec<[Step; LANES / VECTOR]>,
}

/// Sums of `weight * x x'`, not yet added up over the subjects of a vector.
pub(crate) struct Squares(Vec<[[Values; TILE]; TILE]>);

impl Squares {
    pub(crate) fn new(width: usize) -> Self {
        let groups = width.div_ceil(TILE);
        let tiles = groups.saturating_mul(groups.saturating_add(1)) / 2;
        Self(vec![[[[0.0; VECTOR]; TILE]; TILE]; tiles])
    }

    /// Adds the sums to a symmetric matrix given by its lower rows.
    pub(crate) fn add_to(&self, lines: &mut [Vec<f64>]) {
        let mut tiles = self.0.iter();
        for (nth, group) in lines.chunks_mut(TILE).enumerate() {
            for (part, tile) in tiles.by_ref().take(nth.saturating_add(1)).enumerate() {
                for (line, sums) in group.iter_mut().zip(tile) {
                    let line = line.iter_mut().skip(part.saturating_mul(TILE));
                    for (value, sums) in line.zip(sums) {
                        *value += sums.iter().sum::<f64>();
                    }
                }
            }
        }
    }
}

impl Block {
    /// From the rows of the subjects, each with `width` predictors.
    pub(crate) fn new(rows: &[f64], width: usize) -> Self {
        let empty = [[[0.0; VECTOR]; TILE]; LANES / VECTOR];
        let mut groups = vec![empty; width.div_ceil(TILE)];
        for (lane, row) in rows.chunks_exact(width.max(1)).enumerate() {
            for (group, x) in groups.iter_mut().zip(row.chunks(TILE)) {
                let step = group.get_mut(lane / VECTOR);
                for (values, x) in step.into_iter().flatten().zip(x) {
                    if let Some(value) = values.get_mut(lane % VECTOR) {
                        *value = *x;
                    }
                }
            }
        }
        Self { groups }
    }

    /// Blocks of all subjects.
    pub(crate) fn all(rows: &[f64], width: usize) -> Vec<Self> {
        let rows = rows.chunks(LANES.saturating_mul(width).max(1));
        rows.map(|rows| Self::new(rows, width)).collect()
    }

    /// The first predictor.
    #[inline(always)]
    pub(crate) fn first(&self) -> Lanes {
        let mut out = [0.0; LANES];
        let steps = self
            .groups
            .iter()
            .take(1)
            .flatten()
            .filter_map(|step| step.first());
        for (out, values) in out.as_chunks_mut::<VECTOR>().0.iter_mut().zip(steps) {
            *out = *values;
        }
        out
    }

    /// `x' b` per subject.
    #[inline(always)]
    pub(crate) fn linear<S: Simd>(&self, simd: S, coefficients: &[f64]) -> Lanes {
        let mut out = [0.0; LANES];
        let sums = self.sums(simd, coefficients);
        for (out, sum) in out.as_chunks_mut::<VECTOR>().0.iter_mut().zip(sums) {
            *out = sum.into();
        }
        out
    }

    #[inline(always)]
    fn sums<S: Simd>(&self, simd: S, coefficients: &[f64]) -> [f64x8<S>; LANES / VECTOR] {
        let mut sums = [f64x8::splat(simd, 0.0); LANES / VECTOR];
        for (group, b) in self.groups.iter().zip(coefficients.chunks(TILE)) {
            for (sum, step) in sums.iter_mut().zip(group) {
                for (x, b) in step.iter().zip(b) {
                    *sum += f64x8::simd_from(simd, *x) * *b;
                }
            }
        }
        sums
    }

    /// Adds `value * x` of every subject to `sums`.
    #[inline(always)]
    pub(crate) fn add_products<S: Simd>(&self, simd: S, values: &Lanes, sums: &mut [f64]) {
        for (group, sums) in self.groups.iter().zip(sums.chunks_mut(TILE)) {
            let mut products = [f64x8::splat(simd, 0.0); TILE];
            for (step, values) in group.iter().zip(values.as_chunks::<VECTOR>().0) {
                let values = f64x8::simd_from(simd, *values);
                for (product, x) in products.iter_mut().zip(step) {
                    *product += f64x8::simd_from(simd, *x) * values;
                }
            }
            for (sum, product) in sums.iter_mut().zip(products) {
                let product: Values = product.into();
                *sum += product.iter().sum::<f64>();
            }
        }
    }

    /// Adds `weight * x x'` of every subject.
    #[inline(always)]
    pub(crate) fn add_squares<S: Simd>(&self, simd: S, weights: &Lanes, squares: &mut Squares) {
        let mut tiles = squares.0.iter_mut();
        for (nth, group) in self.groups.iter().enumerate() {
            let mut weighted = [[f64x8::splat(simd, 0.0); TILE]; LANES / VECTOR];
            let weights = weights.as_chunks::<VECTOR>().0;
            for ((out, step), weights) in weighted.iter_mut().zip(group).zip(weights) {
                let weights = f64x8::simd_from(simd, *weights);
                for (out, x) in out.iter_mut().zip(step) {
                    *out = f64x8::simd_from(simd, *x) * weights;
                }
            }
            let others = self.groups.iter().take(nth.saturating_add(1));
            // A tile has as many sums as the processor adds while it waits for the first.
            for (other, tile) in others.zip(tiles.by_ref()) {
                let mut sums = [[f64x8::splat(simd, 0.0); TILE]; TILE];
                for (sums, start) in sums.iter_mut().zip(&*tile) {
                    for (sum, start) in sums.iter_mut().zip(start) {
                        *sum = f64x8::simd_from(simd, *start);
                    }
                }
                for (weighted, step) in weighted.iter().zip(other) {
                    let mut x = [f64x8::splat(simd, 0.0); TILE];
                    for (x, values) in x.iter_mut().zip(step) {
                        *x = f64x8::simd_from(simd, *values);
                    }
                    for (sums, weighted) in sums.iter_mut().zip(weighted) {
                        for (sum, x) in sums.iter_mut().zip(&x) {
                            *sum += *weighted * *x;
                        }
                    }
                }
                for (out, sums) in tile.iter_mut().zip(sums) {
                    for (out, sum) in out.iter_mut().zip(sums) {
                        *out = sum.into();
                    }
                }
            }
        }
    }

    /// `x' A x` per subject for a symmetric `A` given by its lower rows.
    #[inline(always)]
    pub(crate) fn quadratic_form<S: Simd>(&self, simd: S, matrix: &[Vec<f64>]) -> Lanes {
        let mut sums = [f64x8::splat(simd, 0.0); LANES / VECTOR];
        for (group, lines) in self.groups.iter().zip(matrix.chunks(TILE)) {
            for (nth, line) in lines.iter().enumerate() {
                let Some((diagonal, before)) = line.split_last() else {
                    continue;
                };
                let row = self.sums(simd, before);
                for ((sum, row), step) in sums.iter_mut().zip(row).zip(group) {
                    let Some(x) = step.get(nth) else { continue };
                    let x = f64x8::simd_from(simd, *x);
                    *sum += (row * 2.0 + x * *diagonal) * x;
                }
            }
        }
        let mut out = [0.0; LANES];
        for (out, sum) in out.as_chunks_mut::<VECTOR>().0.iter_mut().zip(sums) {
            *out = sum.into();
        }
        out
    }
}

#[inline(always)]
pub(crate) fn times(a: &Lanes, b: &Lanes) -> Lanes {
    let mut out = *a;
    for (a, b) in out.iter_mut().zip(b) {
        *a *= b;
    }
    out
}

/// Adds products by lane, so that the compiler can use vector instructions.
#[inline(always)]
pub(crate) fn add_times(sums: &mut Lanes, a: &Lanes, b: &Lanes) {
    for ((sum, a), b) in sums.iter_mut().zip(a).zip(b) {
        *sum += a * b;
    }
}

/// Values of a block. Lanes without a subject have the value `rest`.
#[inline(always)]
pub(crate) fn lanes(values: &[f64], rest: f64) -> Lanes {
    let mut out = [rest; LANES];
    if let Ok(all) = values.try_into() {
        return all;
    }
    for (to, from) in out.iter_mut().zip(values) {
        *to = *from;
    }
    out
}

/// Taylor coefficients of the exponential function, from the 13th to the first.
const EXPONENTIAL: [f64; 13] = {
    let mut out = [1.0; 13];
    let (mut n, mut factorial) = (1, 1.0);
    let mut count = 1.0;
    while n <= 13 {
        factorial *= count;
        #[allow(clippy::indexing_slicing, reason = "evaluated by the compiler")]
        {
            out[13 - n] = 1.0 / factorial;
        }
        count += 1.0;
        n += 1;
    }
    out
};

/// `exp(x)` for `x` of at most 0, with an error of about one unit in the last place. Below -700 it is
/// `exp(-700)`.
#[inline(always)]
fn exponential<S: Simd>(simd: S, x: f64x8<S>) -> f64x8<S> {
    // Adding this moves the integer part to the lowest bits.
    const SHIFT: f64 = 6_755_399_441_055_744.0;
    // ln 2 in two parts, the first of which has zeros at the end.
    const LN_2: [f64; 2] = [6.931_471_803_691_238e-1, 1.908_214_929_270_587_7e-10];
    let x = x.max(f64x8::splat(simd, -700.0));
    let shifted = x * std::f64::consts::LOG2_E + SHIFT;
    let whole = shifted - SHIFT;
    let rest = x - whole * LN_2[0] - whole * LN_2[1];
    let mut sum = f64x8::splat(simd, 0.0);
    for coefficient in EXPONENTIAL {
        sum = sum * rest + coefficient;
    }
    let mut power: Values = shifted.into();
    for power in &mut power {
        *power = f64::from_bits(power.to_bits().wrapping_add(1023) << 52);
    }
    let power = f64x8::simd_from(simd, power);
    sum * rest * power + power
}

/// Probabilities at linear predictors, and the sum of `ln(1 + exp(x))` over them.
#[inline(always)]
pub(crate) fn logistic<S: Simd>(simd: S, eta: &Lanes) -> (Lanes, f64) {
    let mut mu = [0.0; LANES];
    let (mut positive, mut product) = (0.0, 1.0);
    let vectors = mu.as_chunks_mut::<VECTOR>().0.iter_mut();
    for (mu, eta) in vectors.zip(eta.as_chunks::<VECTOR>().0) {
        let size = f64x8::simd_from(simd, eta.map(|eta| -eta.abs()));
        let small: Values = exponential(simd, size).into();
        for ((mu, eta), small) in mu.iter_mut().zip(eta).zip(small) {
            *mu = if *eta >= 0.0 { 1.0 } else { small } / (1.0 + small);
            positive += eta.max(0.0);
            // Every factor is at most 2.
            product *= 1.0 + small;
        }
    }
    (mu, positive + product.ln())
}

/// Parts of a sum of `ln(1 + exp(x))`, by lane.
pub(crate) struct Softplus {
    positive: Values,
    product: Values,
}

impl Softplus {
    pub(crate) const fn new() -> Self {
        Self {
            positive: [0.0; VECTOR],
            product: [1.0; VECTOR],
        }
    }

    pub(crate) fn sum(&self) -> f64 {
        self.positive.iter().sum::<f64>() + self.product.iter().product::<f64>().ln()
    }

    /// Probabilities as from [`logistic`]. At most 1,000 subjects may go into one sum.
    #[inline(always)]
    pub(crate) fn logistic<S: Simd>(&mut self, simd: S, eta: &Lanes) -> Lanes {
        let mut mu = [0.0; LANES];
        let vectors = mu.as_chunks_mut::<VECTOR>().0.iter_mut();
        for (mu, eta) in vectors.zip(eta.as_chunks::<VECTOR>().0) {
            let size = f64x8::simd_from(simd, eta.map(|eta| -eta.abs()));
            let small: Values = exponential(simd, size).into();
            for ((mu, eta), small) in mu.iter_mut().zip(eta).zip(&small) {
                *mu = if *eta >= 0.0 { 1.0 } else { *small } / (1.0 + small);
            }
            for (sum, eta) in self.positive.iter_mut().zip(eta) {
                *sum += eta.max(0.0);
            }
            for (product, small) in self.product.iter_mut().zip(small) {
                *product *= 1.0 + small;
            }
        }
        mu
    }
}

#[cfg(test)]
#[allow(clippy::float_cmp, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use crate::analytics_firth::softplus;
    use crate::analytics_linalg;

    #[test]
    fn sums_equal_those_by_subject() {
        let width = 6;
        let value = |i: u32| f64::from(i * 37 % 101) / 25.0 - 2.0;
        let rows: Vec<f64> = (0..35 * 6).map(value).collect();
        let weights: Vec<f64> = (0..35).map(|i| value(i + 7)).collect();
        let matrix: Vec<Vec<f64>> = (1..=6)
            .map(|n| {
                (1..=n)
                    .map(|i| if i == n { 4.0 } else { value(n * i) / 4.0 })
                    .collect()
            })
            .collect();
        let b = [0.5, -1.5, 0.75, 0.25, -0.125, 1.0];
        let mut squares: Vec<Vec<f64>> = (1..=6).map(|n| vec![0.0; n]).collect();
        let mut products = vec![0.0; 6];
        let (mut expected_squares, mut expected_products) = (squares.clone(), products.clone());
        for (rows, weights) in rows.chunks(LANES * width).zip(weights.chunks(LANES)) {
            let block = Block::new(rows, width);
            let mut lanes = [9.0; LANES];
            lanes[..weights.len()].copy_from_slice(weights);
            let mut sums = Squares::new(width);
            let (linear, form, (mu, sum)) = with_vectors!(simd => {
                block.add_squares(simd, &lanes, &mut sums);
                block.add_products(simd, &lanes, &mut products);
                let linear = block.linear(simd, &b);
                (linear, block.quadratic_form(simd, &matrix), logistic(simd, &linear))
            });
            sums.add_to(&mut squares);
            let mut expected_sum = 0.0;
            for (lane, row) in rows.chunks(width).enumerate() {
                let eta = analytics_linalg::dot(row, &b);
                assert!((linear[lane] - eta).abs() < 1e-12);
                assert!((mu[lane] - 1.0 / (1.0 + (-eta).exp())).abs() < 1e-14);
                expected_sum += softplus(eta);
                let expected = analytics_linalg::quadratic_form(&matrix, row);
                assert!((form[lane] - expected).abs() < 1e-11);
                for i in 0..width {
                    expected_products[i] += weights[lane] * row[i];
                    for j in 0..=i {
                        expected_squares[i][j] += weights[lane] * row[i] * row[j];
                    }
                }
            }
            for lane in rows.len() / width..LANES {
                assert_eq!((linear[lane], form[lane]), (0.0, 0.0));
                expected_sum += softplus(0.0);
            }
            assert!((sum - expected_sum).abs() < 1e-11);
            let mut apart = Softplus::new();
            assert_eq!(with_vectors!(simd => apart.logistic(simd, &linear)), mu);
            assert!((apart.sum() - expected_sum).abs() < 1e-11);
        }
        let all = squares.iter().flatten().chain(&products);
        for (a, b) in all.zip(expected_squares.iter().flatten().chain(&expected_products)) {
            assert!((a - b).abs() < 1e-10);
        }
    }

    #[test]
    fn exponentials_are_those_of_the_standard_library() {
        for nth in 0..200_000_u32 {
            let x = -f64::from(nth) * 0.003_517;
            let values: Values =
                with_vectors!(simd => exponential(simd, f64x8::splat(simd, x)).into());
            let expected = x.max(-700.0).exp();
            assert!((values[3] / expected - 1.0).abs() < 5e-16, "{x}");
        }
    }
}
