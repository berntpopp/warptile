//! Dense symmetric systems of some hundred unknowns.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use std::ops::Range;

use fearless_simd::{Simd, SimdBase as _, SimdFrom as _, f32x16, f64x8};
use rayon::prelude::*;

use crate::analytics_blocks::with_vectors;

/// Values that are added up apart from each other, so that the compiler can use vector instructions.
const LANES: usize = 16;

/// A matrix in the order of its rows.
pub(crate) struct Matrix {
    width: usize,
    values: Vec<f64>,
}

impl Matrix {
    pub(crate) fn new(height: usize, width: usize) -> Self {
        Self {
            width,
            values: vec![0.0; height.saturating_mul(width)],
        }
    }

    pub(crate) const fn width(&self) -> usize {
        self.width
    }

    pub(crate) fn rows(&self) -> impl Iterator<Item = &[f64]> {
        self.values.chunks_exact(self.width.max(1))
    }

    pub(crate) fn rows_mut(&mut self) -> impl Iterator<Item = &mut [f64]> {
        self.values.chunks_exact_mut(self.width.max(1))
    }

    pub(crate) fn par_rows_mut(&mut self) -> impl IndexedParallelIterator<Item = &mut [f64]> {
        self.values.par_chunks_exact_mut(self.width.max(1))
    }

    #[inline(always)]
    pub(crate) fn row(&self, nth: usize) -> &[f64] {
        let start = nth.saturating_mul(self.width);
        let row = self.values.get(start..start.saturating_add(self.width));
        row.unwrap_or_default()
    }

    #[inline(always)]
    pub(crate) fn get(&self, row: usize, column: usize) -> f64 {
        self.row(row).get(column).copied().unwrap_or(0.0)
    }

    pub(crate) fn minus(&self, other: &Self) -> Self {
        let values = self.values.iter().zip(&other.values);
        Self {
            width: self.width,
            values: values.map(|(a, b)| a - b).collect(),
        }
    }

    /// Keeps the first rows and columns of a square matrix.
    pub(crate) fn truncate(&mut self, size: usize) {
        let rows = self.rows().take(size);
        let values = rows.flat_map(|row| row.iter().take(size)).copied();
        *self = Self {
            values: values.collect(),
            width: size,
        };
    }

    pub(crate) fn add_to_diagonal(&mut self, value: f64) {
        for (nth, row) in self.rows_mut().enumerate() {
            if let Some(x) = row.get_mut(nth) {
                *x += value;
            }
        }
    }

    pub(crate) fn values(&self) -> &[f64] {
        &self.values
    }

    pub(crate) fn values_mut(&mut self) -> &mut [f64] {
        &mut self.values
    }
}

#[inline(always)]
#[allow(
    clippy::cast_possible_truncation,
    reason = "seven digits are enough for predictions"
)]
pub(crate) const fn single(x: f64) -> f32 {
    x as f32
}

pub(crate) fn to_single(values: &[f64]) -> Vec<f32> {
    values.iter().map(|x| single(*x)).collect()
}

macro_rules! dot {
    ($name:ident, $number:ty) => {
        /// Sum of products.
        #[inline(always)]
        pub(crate) fn $name(a: &[$number], b: &[$number]) -> $number {
            let (a, a_rest) = a.as_chunks::<LANES>();
            let (b, b_rest) = b.as_chunks::<LANES>();
            let mut sums = [0.0; LANES];
            for (a, b) in a.iter().zip(b) {
                for ((sum, a), b) in sums.iter_mut().zip(a).zip(b) {
                    *sum += a * b;
                }
            }
            let rest = a_rest.iter().zip(b_rest);
            sums.iter().sum::<$number>() + rest.map(|(a, b)| a * b).sum::<$number>()
        }
    };
}
dot!(dot, f64);
dot!(dot_single, f32);

/// Sum of products with all digits. The predictions of a block are so alike that rounding could make
/// their products impossible.
#[inline(always)]
pub(crate) fn dot_wide(a: &[f32], b: &[f32]) -> f64 {
    let (a, a_rest) = a.as_chunks::<LANES>();
    let (b, b_rest) = b.as_chunks::<LANES>();
    let mut sums = [0.0; LANES];
    for (a, b) in a.iter().zip(b) {
        for ((sum, a), b) in sums.iter_mut().zip(a).zip(b) {
            *sum += f64::from(*a) * f64::from(*b);
        }
    }
    let rest = a_rest.iter().zip(b_rest);
    let rest = rest.map(|(a, b)| f64::from(*a) * f64::from(*b));
    sums.iter().sum::<f64>() + rest.sum::<f64>()
}

/// Rows of a factor that are updated together, so that their sums fill the vector registers.
pub(crate) const ROWS: usize = 6;
/// Columns whose products are added at once, so that they stay in the fastest cache.
pub(crate) const BEFORE: usize = 256;

macro_rules! cholesky {
    ($factorise:ident, $columns:ident, $update:ident, $products:ident, $solve:ident, $dot:ident, $number:ty, $vector:ident, $width:literal) => {
        /// Replaces the lower half of a positive definite matrix by its Cholesky factor `L`,
        /// `A = L L'`. The upper half is not used.
        pub(crate) fn $factorise(values: &mut [$number], width: usize) {
            with_vectors!(simd => {
                // Some columns of the factor at a time, by row.
                let mut strip: Vec<[$number; $width]> = Vec::with_capacity(width);
                for start in (0..width).step_by($width) {
                    let end = start.saturating_add($width).min(width);
                    let first = start.saturating_mul(width);
                    strip.clear();
                    strip.resize(start, [0.0; $width]);
                    let own = values.get(first..end.saturating_mul(width));
                    for (nth, row) in own.unwrap_or_default().chunks_exact(width).enumerate() {
                        for (strip, x) in strip.iter_mut().zip(row) {
                            if let Some(to) = strip.get_mut(nth) {
                                *to = *x;
                            }
                        }
                    }
                    let below = values.get_mut(first..).unwrap_or_default();
                    let before = (0..start).step_by(BEFORE);
                    for (before, strip) in before.zip(strip.chunks(BEFORE)) {
                        for rows in below.chunks_mut(ROWS.saturating_mul(width)) {
                            $update(simd, rows, width, start..end, (before, strip));
                        }
                    }
                    $columns(simd, below, width, start..end);
                }
            });
        }

        /// Calculates some columns of a factor, whose products with those before are already gone.
        #[inline(always)]
        fn $columns<S: Simd>(
            simd: S,
            rows: &mut [$number],
            width: usize,
            columns: Range<usize>,
        ) {
            let own = columns.len();
            let (diagonal, below) = rows
                .split_at_mut_checked(own.saturating_mul(width))
                .unwrap_or_default();
            let mut factor = [[0.0; $width]; $width];
            for (nth, row) in diagonal.chunks_exact_mut(width).enumerate() {
                let row = row.get_mut(columns.clone()).unwrap_or_default();
                for j in 0..=nth {
                    let pivots = factor.get(j).copied().unwrap_or_default();
                    let (before, rest) = row.split_at_mut_checked(j).unwrap_or_default();
                    let Some(x) = rest.first_mut() else {
                        return;
                    };
                    if j < nth {
                        let left = before.iter().zip(&pivots).map(|(a, b)| a * b);
                        let pivot = pivots.get(j).copied().unwrap_or(1.0);
                        *x = (*x - left.sum::<$number>()) / pivot;
                    } else {
                        let left = before.iter().map(|x| x * x).sum::<$number>();
                        *x = (*x - left).max(<$number>::MIN_POSITIVE).sqrt();
                    }
                }
                let keep = factor.get_mut(nth).into_iter().flatten();
                for (to, x) in keep.zip(row.iter()).take(nth.saturating_add(1)) {
                    *to = *x;
                }
            }
            if below.is_empty() {
                return;
            }
            // The rows below are multiplied by the inverse of the factor, whose columns are in
            // `inverse`.
            let mut inverse = [[0.0; $width]; $width];
            for (j, column) in inverse.iter_mut().enumerate() {
                for (l, row) in factor.iter().enumerate().skip(j) {
                    let left = column.iter().zip(row).take(l).map(|(a, b)| a * b);
                    let left = left.sum::<$number>();
                    let one = if l == j { 1.0 } else { 0.0 };
                    if let (Some(x), Some(pivot)) = (column.get_mut(l), row.get(l)) {
                        *x = (one - left) / pivot;
                    }
                }
            }
            let inverse = inverse.map(|column| $vector::simd_from(simd, column));
            for row in below.chunks_exact_mut(width) {
                let row = row.get_mut(columns.clone()).unwrap_or_default();
                let mut sum = $vector::splat(simd, 0.0);
                for (column, x) in inverse.iter().zip(row.iter()) {
                    sum += *column * *x;
                }
                let sum: [$number; $width] = sum.into();
                for (x, sum) in row.iter_mut().zip(sum) {
                    *x = sum;
                }
            }
        }

        /// Products of some rows, which can be missing, with a strip of columns.
        #[inline(always)]
        pub(crate) fn $products<S: Simd>(
            simd: S,
            factors: [&[$number]; ROWS],
            strip: &[[$number; $width]],
        ) -> [[$number; $width]; ROWS] {
            let mut sums = [$vector::splat(simd, 0.0); ROWS];
            let [a, b, c, d, e, f] = factors;
            if f.len() == strip.len() {
                let factors = a.iter().zip(b).zip(c.iter().zip(d)).zip(e.iter().zip(f));
                for (strip, (((a, b), (c, d)), (e, f))) in strip.iter().zip(factors) {
                    let strip = $vector::simd_from(simd, *strip);
                    for (sum, factor) in sums.iter_mut().zip([*a, *b, *c, *d, *e, *f]) {
                        *sum += strip * factor;
                    }
                }
            } else {
                for (sum, factors) in sums.iter_mut().zip(factors) {
                    for (strip, factor) in strip.iter().zip(factors) {
                        *sum += $vector::simd_from(simd, *strip) * *factor;
                    }
                }
            }
            sums.map(Into::into)
        }

        /// Takes products with columns before `columns` from some rows. `strip` starts with the column
        /// `before`.
        #[inline(always)]
        fn $update<S: Simd>(
            simd: S,
            rows: &mut [$number],
            width: usize,
            columns: Range<usize>,
            (before, strip): (usize, &[[$number; $width]]),
        ) {
            let mut parts = rows.chunks_exact(width);
            let factors: [&[$number]; ROWS] = std::array::from_fn(|_| {
                let part = parts.next().and_then(|row| row.get(before..)?.get(..strip.len()));
                part.unwrap_or_default()
            });
            let sums = $products(simd, factors, strip);
            for (row, sums) in rows.chunks_exact_mut(width).zip(sums) {
                let row = row.get_mut(columns.clone()).unwrap_or_default();
                for (x, sum) in row.iter_mut().zip(sums) {
                    *x -= sum;
                }
            }
        }

        /// Solves `L L' x = b` in place.
        #[inline(always)]
        pub(crate) fn $solve(lower: &[$number], right: &mut [$number]) {
            let width = right.len().max(1);
            for (i, row) in lower.chunks_exact(width).enumerate() {
                let before = right.get(..i).unwrap_or_default();
                let left = $dot(row.get(..i).unwrap_or_default(), before);
                if let (Some(x), Some(pivot)) = (right.get_mut(i), row.get(i)) {
                    *x = (*x - left) / pivot;
                }
            }
            for (i, row) in lower.chunks_exact(width).enumerate().rev() {
                let (Some(x), Some(pivot)) = (right.get_mut(i), row.get(i)) else {
                    return;
                };
                *x /= pivot;
                let solved = *x;
                for (x, v) in right.iter_mut().zip(row).take(i) {
                    *x -= solved * v;
                }
            }
        }
    };
}
cholesky!(
    factorise, columns, update, products, solve, dot, f64, f64x8, 8
);
cholesky!(
    factorise_single,
    columns_single,
    update_single,
    products_single,
    solve_single,
    dot_single,
    f32,
    f32x16,
    16
);

#[cfg(test)]
#[allow(clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn a_factor_solves_the_system() {
        for width in [1, 3, 16, 17, 45, 66] {
            let number = |x: usize| crate::analytics::usize_to_f64(x);
            let value = |i: usize, j: usize| {
                let (low, high) = (i.min(j), i.max(j));
                let off = (number(low * 31 + high * 17)).sin();
                off + if i == j { number(width) } else { 0.0 }
            };
            let expected: Vec<f64> = (0..width).map(|i| number(i % 7) - 2.5).collect();
            let row = |i: usize| (0..width).map(move |j| value(i, j));
            let right = (0..width).map(|i| row(i).zip(&expected).map(|(a, x)| a * x).sum());
            let right: Vec<f64> = right.collect();
            // What is above the diagonal does not count.
            let lower = (0..width).flat_map(|i| (0..width).map(move |j| (i, j)));
            let lower = lower.map(|(i, j)| if j > i { f64::NAN } else { value(i, j) });
            let mut lower: Vec<f64> = lower.collect();
            let (mut single, mut x) = (to_single(&lower), right.clone());
            factorise(&mut lower, width);
            solve(&lower, &mut x);
            assert!(x.iter().zip(&expected).all(|(a, b)| (a - b).abs() < 1e-9));
            let mut x = to_single(&right);
            factorise_single(&mut single, width);
            solve_single(&single, &mut x);
            let mut pairs = x.iter().zip(&expected);
            assert!(pairs.all(|(a, b)| (f64::from(*a) - b).abs() < 1e-3));
        }
    }
}
