//! Dense symmetric systems of some hundred unknowns.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use rayon::prelude::*;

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

/// Replaces the lower half of a positive definite matrix by its Cholesky factor `L`, `A = L L'`.
#[inline(always)]
pub(crate) fn factorise(matrix: &mut Matrix) {
    let width = matrix.width;
    for i in 0..width {
        let (before, rest) = matrix.values.split_at_mut(i.saturating_mul(width));
        let Some(own) = rest.get_mut(..width) else {
            return;
        };
        for (j, other) in before.chunks_exact(width.max(1)).enumerate() {
            let (Some(own_before), Some(other_before)) = (own.get(..j), other.get(..j)) else {
                return;
            };
            let left = dot(own_before, other_before);
            if let (Some(x), Some(pivot)) = (own.get_mut(j), other.get(j)) {
                *x = (*x - left) / pivot;
            }
        }
        let own_before = own.get(..i).unwrap_or_default();
        let left = dot(own_before, own_before);
        if let Some(x) = own.get_mut(i) {
            *x = (*x - left).max(f64::MIN_POSITIVE).sqrt();
        }
    }
}

/// Solves `L L' x = b` in place.
#[inline(always)]
pub(crate) fn solve(lower: &Matrix, right: &mut [f64]) {
    for (i, row) in lower.rows().enumerate() {
        let before = right.get(..i).unwrap_or_default();
        let left = dot(row.get(..i).unwrap_or_default(), before);
        if let (Some(x), Some(pivot)) = (right.get_mut(i), row.get(i)) {
            *x = (*x - left) / pivot;
        }
    }
    for i in (0..lower.width).rev() {
        let row = lower.row(i);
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
