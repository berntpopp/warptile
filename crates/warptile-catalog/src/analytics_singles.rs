//! Covariates of many subjects in single precision, for sums of small differences.
//!
//! Close to a point where a sum over all subjects is known, only its difference is needed. That is
//! small, so that seven digits of it are more than enough, and vectors hold twice as many of them.
//!
//! Products are added without rounding in between. Results are the same on every processor, but one
//! from before 2013, which has no instruction for this, needs much longer.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use fearless_simd::{Simd, SimdBase as _, SimdFloat as _, SimdFrom as _, f32x8};

use crate::analytics_blocks::{LANES, Lanes};
use crate::analytics_dense::single;

/// Subjects in a chunk. Sums over one are made in single precision, those over chunks in double.
pub(crate) const CHUNK: usize = 256;
/// One value per subject.
pub(crate) type Singles = [f32; CHUNK];

const VECTOR: usize = 8;
/// Columns per side of a tile. The nine sums of a tile fit the registers of any processor, and are as
/// many as it adds while it waits for the first.
const TILE: usize = 3;

/// The covariates of up to [`CHUNK`] subjects by column, without the intercept. The last tile is filled
/// up with zeros.
pub(crate) struct Columns(Vec<[Singles; TILE]>);

/// Smaller values count as 0. Subjects without weight would have numbers so small that the processor is a
/// hundred times slower with them.
const TINY: f64 = 1e-25;

#[inline(always)]
pub(crate) fn put(to: &mut [f32; LANES], from: &Lanes) {
    for (to, from) in to.iter_mut().zip(from) {
        *to = if from.abs() < TINY {
            0.0
        } else {
            single(*from)
        };
    }
}

/// Subjects whose sums the processor makes at the same time, for a sum without a tile.
const GROUP: usize = 64;

#[inline(always)]
fn load<S: Simd>(simd: S, values: &[f32; GROUP]) -> [f32x8<S>; GROUP / VECTOR] {
    let mut out = [f32x8::splat(simd, 0.0); GROUP / VECTOR];
    for (out, values) in out.iter_mut().zip(values.as_chunks::<VECTOR>().0) {
        *out = f32x8::simd_from(simd, *values);
    }
    out
}

#[inline(always)]
fn add_up<S: Simd>(sums: f32x8<S>) -> f64 {
    let lanes: [f32; VECTOR] = sums.into();
    lanes.iter().map(|x| f64::from(*x)).sum()
}

/// Splits off the coefficient of the intercept.
fn split(line: &[f64]) -> (f64, &[f64]) {
    line.split_first()
        .map_or((0.0, &[][..]), |(first, rest)| (*first, rest))
}

impl Columns {
    /// Chunks of all subjects. `rows` start with 1 for the intercept.
    pub(crate) fn all(rows: &[f64], width: usize) -> Vec<Self> {
        let chunks = rows.chunks(CHUNK.saturating_mul(width).max(1));
        chunks.map(|rows| Self::new(rows, width)).collect()
    }

    fn new(rows: &[f64], width: usize) -> Self {
        let tiles = width.saturating_sub(1).div_ceil(TILE);
        let mut tiles = vec![[[0.0; CHUNK]; TILE]; tiles];
        for (s, row) in rows.chunks_exact(width.max(1)).enumerate() {
            let columns = tiles.iter_mut().flatten();
            for (column, x) in columns.zip(row.iter().skip(1)) {
                if let Some(value) = column.get_mut(s) {
                    *value = single(*x);
                }
            }
        }
        Self(tiles)
    }

    /// `x' b` per subject.
    #[inline(always)]
    pub(crate) fn linear<S: Simd>(&self, simd: S, coefficients: &[f64]) -> Singles {
        let (first, rest) = split(coefficients);
        let mut out = [single(first); CHUNK];
        for (tile, b) in self.0.iter().zip(rest.chunks(TILE)) {
            for (column, b) in tile.iter().zip(b) {
                let b = f32x8::splat(simd, single(*b));
                let values = column.as_chunks::<VECTOR>().0;
                for (out, x) in out.as_chunks_mut::<VECTOR>().0.iter_mut().zip(values) {
                    let sum = f32x8::simd_from(simd, *out);
                    *out = f32x8::simd_from(simd, *x).mul_add_precise(b, sum).into();
                }
            }
        }
        out
    }

    /// Adds `value * x` of every subject to `sums`.
    #[inline(always)]
    pub(crate) fn add_products<S: Simd>(&self, simd: S, values: &Singles, sums: &mut [f64]) {
        let fours = values.as_chunks::<VECTOR>().0.as_chunks::<4>().0;
        let Some((first, rest)) = sums.split_first_mut() else {
            return;
        };
        let mut sum = [f32x8::splat(simd, 0.0); 4];
        for values in fours {
            for (sum, values) in sum.iter_mut().zip(values) {
                *sum += f32x8::simd_from(simd, *values);
            }
        }
        *first += sum.into_iter().map(add_up).sum::<f64>();
        for (tile, sums) in self.0.iter().zip(rest.chunks_mut(TILE)) {
            let mut products = [[f32x8::splat(simd, 0.0); TILE]; 4];
            let [a, b, c] = tile
                .each_ref()
                .map(|x| x.as_chunks::<VECTOR>().0.as_chunks::<4>().0);
            for ((values, a), (b, c)) in fours.iter().zip(a).zip(b.iter().zip(c)) {
                let steps = products.iter_mut().zip(values);
                for ((products, v), ((a, b), c)) in steps.zip(a.iter().zip(b).zip(c)) {
                    let v = f32x8::simd_from(simd, *v);
                    for (product, x) in products.iter_mut().zip([a, b, c]) {
                        *product = f32x8::simd_from(simd, *x).mul_add_precise(v, *product);
                    }
                }
            }
            for products in products {
                for (sum, product) in sums.iter_mut().zip(products) {
                    *sum += add_up(product);
                }
            }
        }
    }

    /// Adds `weight * x x'` of every subject to the lower rows of a symmetric matrix.
    #[inline(always)]
    pub(crate) fn add_squares<S: Simd>(&self, simd: S, weights: &Singles, lines: &mut [Vec<f64>]) {
        let mut along = vec![0.0; lines.len()];
        self.add_products(simd, weights, &mut along);
        for (line, sum) in lines.iter_mut().zip(along) {
            if let Some(first) = line.first_mut() {
                *first += sum;
            }
        }
        let weights = weights.as_chunks::<VECTOR>().0;
        let groups = lines.get_mut(1..).unwrap_or_default().chunks_mut(TILE);
        for (nth, (tile, lines)) in self.0.iter().zip(groups).enumerate() {
            let [a, b, c] = tile.each_ref().map(|x| x.as_chunks::<VECTOR>().0);
            let own = || weights.iter().zip(a).zip(b.iter().zip(c));
            for (part, others) in self.0.iter().take(nth.saturating_add(1)).enumerate() {
                let mut sums = [[f32x8::splat(simd, 0.0); TILE]; TILE];
                let [a, b, c] = others.each_ref().map(|x| x.as_chunks::<VECTOR>().0);
                let others = a.iter().zip(b.iter().zip(c));
                for (((w, x), (y, z)), (a, (b, c))) in own().zip(others) {
                    let w = f32x8::simd_from(simd, *w);
                    let mut others = [w; TILE];
                    for (other, x) in others.iter_mut().zip([a, b, c]) {
                        *other = f32x8::simd_from(simd, *x);
                    }
                    for (sums, x) in sums.iter_mut().zip([x, y, z]) {
                        let weighted = f32x8::simd_from(simd, *x) * w;
                        for (sum, other) in sums.iter_mut().zip(others) {
                            *sum = weighted.mul_add_precise(other, *sum);
                        }
                    }
                }
                for (line, sums) in lines.iter_mut().zip(sums) {
                    let line = line
                        .iter_mut()
                        .skip(part.saturating_mul(TILE).saturating_add(1));
                    for (value, sum) in line.zip(sums) {
                        *value += add_up(sum);
                    }
                }
            }
        }
    }

    /// `x' A x` per subject.
    #[inline(always)]
    pub(crate) fn quadratic_form<S: Simd>(&self, simd: S, form: &Form) -> Singles {
        let mut out = [0.0; CHUNK];
        for (nth, group) in out.as_chunks_mut::<GROUP>().0.iter_mut().enumerate() {
            let columns = || {
                let columns = self.0.iter().flatten();
                columns.filter_map(|x| x.as_chunks::<GROUP>().0.get(nth))
            };
            let mut total = [f32x8::splat(simd, form.constant); GROUP / VECTOR];
            for (own, (start, line)) in columns().zip(&form.lines) {
                let mut sums = [f32x8::splat(simd, *start); GROUP / VECTOR];
                for (b, x) in line.iter().zip(columns()) {
                    let b = f32x8::splat(simd, *b);
                    for (sum, x) in sums.iter_mut().zip(load(simd, x)) {
                        *sum = x.mul_add_precise(b, *sum);
                    }
                }
                for ((total, sum), x) in total.iter_mut().zip(sums).zip(load(simd, own)) {
                    *total = x.mul_add_precise(sum, *total);
                }
            }
            for (to, from) in group.as_chunks_mut::<VECTOR>().0.iter_mut().zip(total) {
                *to = from.into();
            }
        }
        out
    }
}

/// A symmetric matrix `A` for [`Columns::quadratic_form`].
pub(crate) struct Form {
    constant: f32,
    /// Per covariate, twice the value beside the intercept, and the values up to the diagonal, twice
    /// those before it.
    lines: Vec<(f32, Vec<f32>)>,
}

impl Form {
    /// From the lower rows of the matrix.
    pub(crate) fn new(matrix: &[Vec<f64>]) -> Self {
        let mut lines = matrix.iter().map(|line| {
            let last = line.len().saturating_sub(1);
            let values = line.iter().enumerate();
            let mut values = values.map(|(nth, x)| single(if nth == last { *x } else { 2.0 * x }));
            (values.next().unwrap_or(0.0), values.collect())
        });
        Self {
            constant: lines.next().map_or(0.0, |line| line.0),
            lines: lines.collect(),
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use crate::analytics_blocks::with_vectors;
    use crate::analytics_linalg::{dot, quadratic_form};

    #[test]
    fn sums_equal_those_by_subject() {
        let value = |i: u32| f64::from(i * 37 % 101) / 25.0 - 2.0;
        for width in 1..=9_usize {
            let subjects = 300;
            let covariate = |i: usize| value(u32::try_from(i * 7 + width).unwrap());
            let mut rows: Vec<f64> = (0..subjects * width).map(covariate).collect();
            rows.iter_mut().step_by(width).for_each(|x| *x = 1.0);
            let weights: Vec<f64> = (0..subjects).map(|s| covariate(s + 3)).collect();
            let matrix: Vec<Vec<f64>> = (0..width)
                .map(|i| (0..=i).map(|j| covariate(i * 5 + j)).collect())
                .collect();
            let b: Vec<f64> = (0..width).map(covariate).collect();
            let mut squares = matrix.clone();
            let mut products = b.clone();
            let (mut expected_squares, mut expected_products) = (matrix.clone(), b.clone());
            let chunks = Columns::all(&rows, width);
            assert_eq!(chunks.len(), 2);
            let mut subject = rows.chunks(width).zip(&weights);
            for (chunk, part) in chunks.iter().zip(weights.chunks(CHUNK)) {
                let mut singles = [0.0; CHUNK];
                for (to, from) in singles.iter_mut().zip(part) {
                    *to = single(*from);
                }
                let (linear, form) = with_vectors!(simd => {
                    chunk.add_products(simd, &singles, &mut products);
                    chunk.add_squares(simd, &singles, &mut squares);
                    (chunk.linear(simd, &b), chunk.quadratic_form(simd, &Form::new(&matrix)))
                });
                for (nth, (row, weight)) in subject.by_ref().take(part.len()).enumerate() {
                    assert!((f64::from(linear[nth]) - dot(row, &b)).abs() < 1e-5);
                    let form = f64::from(form[nth]);
                    assert!((form - quadratic_form(&matrix, row)).abs() < 1e-4);
                    for i in 0..width {
                        expected_products[i] += weight * row[i];
                        for j in 0..=i {
                            expected_squares[i][j] += weight * row[i] * row[j];
                        }
                    }
                }
            }
            let all = squares.iter().flatten().chain(&products);
            for (a, b) in all.zip(expected_squares.iter().flatten().chain(&expected_products)) {
                assert!((a - b).abs() < 1e-3, "{a} {b}");
            }
        }
    }
}
