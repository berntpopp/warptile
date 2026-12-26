//! Sums over the predictors of a regression for many subjects at once.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use fearless_simd::{Level, Simd as _, dispatch};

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

/// Predictors of up to [`LANES`] subjects by column. Lanes without a subject are 0, so that they add
/// nothing to any sum.
pub(crate) struct Block(Vec<Lanes>);

impl Block {
    /// From the rows of the subjects, each with `width` predictors.
    pub(crate) fn new(rows: &[f64], width: usize) -> Self {
        let mut columns = vec![[0.0; LANES]; width];
        for (lane, row) in rows.chunks_exact(width.max(1)).enumerate() {
            for (column, x) in columns.iter_mut().zip(row) {
                if let Some(value) = column.get_mut(lane) {
                    *value = *x;
                }
            }
        }
        Self(columns)
    }

    /// Blocks of all subjects.
    pub(crate) fn all(rows: &[f64], width: usize) -> Vec<Self> {
        let rows = rows.chunks(LANES.saturating_mul(width).max(1));
        rows.map(|rows| Self::new(rows, width)).collect()
    }

    /// `x' b` per subject.
    #[inline(always)]
    pub(crate) fn linear(&self, coefficients: &[f64]) -> Lanes {
        let mut out = [0.0; LANES];
        for (column, b) in self.0.iter().zip(coefficients) {
            add_scaled(&mut out, *b, column);
        }
        out
    }

    /// Adds `value * x` of every subject to `sums`.
    #[inline(always)]
    pub(crate) fn add_products(&self, values: &Lanes, sums: &mut [f64]) {
        for (column, sum) in self.0.iter().zip(sums) {
            *sum += dot(column, values);
        }
    }

    /// Adds `weight * x x'` of every subject to a symmetric matrix given by its lower rows.
    #[inline(always)]
    pub(crate) fn add_squares(&self, weights: &Lanes, lines: &mut [Vec<f64>]) {
        for (column, line) in self.0.iter().zip(lines) {
            let weighted = times(column, weights);
            for (other, sum) in self.0.iter().zip(line) {
                *sum += dot(&weighted, other);
            }
        }
    }

    /// `x' A x` per subject for a symmetric `A` given by its lower rows.
    #[inline(always)]
    pub(crate) fn quadratic_form(&self, matrix: &[Vec<f64>]) -> Lanes {
        let mut out = [0.0; LANES];
        for (line, column) in matrix.iter().zip(&self.0) {
            let Some((diagonal, before)) = line.split_last() else {
                continue;
            };
            let mut row = self.linear(before);
            for (value, x) in row.iter_mut().zip(column) {
                *value = (2.0 * *value + diagonal * x) * x;
            }
            add_scaled(&mut out, 1.0, &row);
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

#[inline(always)]
fn add_scaled(sums: &mut Lanes, scale: f64, values: &Lanes) {
    for (sum, value) in sums.iter_mut().zip(values) {
        *sum += scale * value;
    }
}

/// Sums every eighth lane separately, which lets the compiler use vector instructions.
#[inline(always)]
fn dot(a: &Lanes, b: &Lanes) -> f64 {
    let mut sums = [0.0; 8];
    for (a, b) in a.as_chunks::<8>().0.iter().zip(b.as_chunks::<8>().0) {
        for ((sum, a), b) in sums.iter_mut().zip(a).zip(b) {
            *sum += a * b;
        }
    }
    sums.iter().sum()
}

/// Probabilities at linear predictors, and the sum of `ln(1 + exp(x))` over them.
#[inline(always)]
pub(crate) fn logistic(eta: &Lanes) -> (Lanes, f64) {
    let mut mu = [0.0; LANES];
    let (mut positive, mut product) = (0.0, 1.0);
    for (mu, eta) in mu.iter_mut().zip(eta) {
        let small = (-eta.abs()).exp();
        *mu = if *eta >= 0.0 { 1.0 } else { small } / (1.0 + small);
        positive += eta.max(0.0);
        // Every factor is at most 2.
        product *= 1.0 + small;
    }
    (mu, positive + product.ln())
}

#[cfg(test)]
#[allow(clippy::float_cmp, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use crate::analytics_firth::softplus;
    use crate::analytics_linalg;

    #[test]
    fn sums_equal_those_by_subject() {
        let width = 3;
        let value = |i: u32| f64::from(i * 37 % 101) / 25.0 - 2.0;
        let rows: Vec<f64> = (0..35 * 3).map(value).collect();
        let weights: Vec<f64> = (0..35).map(|i| value(i + 7)).collect();
        let matrix = vec![vec![2.0], vec![0.5, 3.0], vec![-1.0, 0.25, 4.0]];
        let b = [0.5, -1.5, 0.75];
        let mut squares: Vec<Vec<f64>> = (1..=3).map(|n| vec![0.0; n]).collect();
        let mut products = vec![0.0; 3];
        let (mut expected_squares, mut expected_products) = (squares.clone(), products.clone());
        for (rows, weights) in rows.chunks(LANES * width).zip(weights.chunks(LANES)) {
            let block = Block::new(rows, width);
            let mut lanes = [9.0; LANES];
            lanes[..weights.len()].copy_from_slice(weights);
            block.add_squares(&lanes, &mut squares);
            block.add_products(&lanes, &mut products);
            let (linear, form) = (block.linear(&b), block.quadratic_form(&matrix));
            let (mu, sum) = logistic(&linear);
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
        }
        let all = squares.iter().flatten().chain(&products);
        for (a, b) in all.zip(expected_squares.iter().flatten().chain(&expected_products)) {
            assert!((a - b).abs() < 1e-10);
        }
    }
}
