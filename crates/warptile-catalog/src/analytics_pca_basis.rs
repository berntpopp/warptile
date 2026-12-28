//! The largest eigenvalues and their vectors of a symmetric matrix that is only known by its products.
//!
//! A random block of vectors is multiplied by the matrix again and again, and all products span the
//! space in which eigenvectors are looked for: a block Krylov method (Musco and Musco 2015) in the form
//! of a block Lanczos iteration with full orthogonalisation. If the space has too many dimensions, it
//! is replaced by its best vectors (thick restart, Wu and Simon 2000).
//!
//! All sums are made in parts whose borders depend only on the number of people, so that the result
//! is the same for any number of threads.

use rayon::prelude::*;
use warptile_core::CoreError;

use crate::analytics::usize_to_f64;
use crate::analytics_dense::single;
use crate::analytics_subset_sums::{COLUMNS, Row};

/// The same as [`Row`] with all digits.
pub(crate) type Wide = [f64; COLUMNS];
/// Parts of the people that are added up on their own.
const PARTS: usize = 64;
/// A vector whose part outside of the space is below this part of its length is rounding noise, and
/// so are eigenvalues below this part of the largest one.
const NOISE: f64 = 1e-6;
/// Starts the random numbers.
const SEED: u64 = 0x5741_5250_5043_4131;

/// People in a part, a multiple of 64.
pub(crate) fn people_per_part(people: usize) -> usize {
    people.div_ceil(PARTS).max(1_024).next_multiple_of(64)
}

/// What to look for.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Search {
    pub(crate) people: usize,
    pub(crate) components: usize,
    /// Largest length of `A u - value u` as a part of `value`.
    pub(crate) tolerance: f64,
    pub(crate) most_products: usize,
}

impl Search {
    /// Vectors that stay at a restart.
    const fn kept(&self) -> usize {
        self.components.saturating_mul(2).saturating_add(4)
    }

    /// Most dimensions of the space.
    pub(crate) const fn dimensions(&self) -> usize {
        self.components.saturating_mul(4).saturating_add(64)
    }
}

/// Eigenvalues in descending order.
#[derive(Debug)]
pub(crate) struct Leading {
    pub(crate) values: Vec<f64>,
    /// By person, one value for each eigenvalue. Each vector has length 1.
    pub(crate) vectors: Vec<f64>,
    /// Products with the matrix.
    pub(crate) products: usize,
    /// Largest length of `A u - value u` as a part of `value`.
    pub(crate) residual: f64,
}

/// Orthogonal vectors of length 1, by person.
struct Basis {
    most: usize,
    used: usize,
    values: Vec<f32>,
}

/// Adds up `sum` over parts of the people, in order.
fn over_parts<T: Send>(
    parts: impl IndexedParallelIterator<Item = Vec<T>>,
    add: impl Fn(&mut T, T),
) -> Vec<T> {
    // The parts are few and small.
    let parts: Vec<Vec<T>> = parts.collect();
    let mut parts = parts.into_iter();
    let mut out = parts.next().unwrap_or_default();
    for part in parts {
        for (to, more) in out.iter_mut().zip(part) {
            add(to, more);
        }
    }
    out
}

fn add_wide(to: &mut Wide, more: Wide) {
    for (to, more) in to.iter_mut().zip(more) {
        *to += more;
    }
}

fn add_times(to: &mut Wide, factor: f64, row: &Wide) {
    for (to, x) in to.iter_mut().zip(row) {
        *to += factor * x;
    }
}

impl Basis {
    fn rows(&self, people: usize) -> impl IndexedParallelIterator<Item = &[f32]> {
        let size = people_per_part(people).saturating_mul(self.most);
        self.values.par_chunks(size)
    }

    /// Products of all vectors with those of `block`.
    fn onto(&self, block: &[Wide]) -> Vec<Wide> {
        let size = people_per_part(block.len());
        let parts = self.rows(block.len()).zip(block.par_chunks(size));
        let parts = parts.map(|(rows, block)| {
            let mut sums = vec![[0.0; COLUMNS]; self.used];
            for (row, wide) in rows.chunks_exact(self.most).zip(block) {
                for (sum, x) in sums.iter_mut().zip(row) {
                    add_times(sum, f64::from(*x), wide);
                }
            }
            sums
        });
        over_parts(parts, add_wide)
    }

    /// Takes the part that lies in the space from `block`, and returns its coordinates.
    fn remove_from(&self, block: &mut [Wide]) -> Vec<Wide> {
        let along = self.onto(block);
        let size = people_per_part(block.len());
        let parts = self.rows(block.len()).zip(block.par_chunks_mut(size));
        parts.for_each(|(rows, block)| {
            for (row, wide) in rows.chunks_exact(self.most).zip(block) {
                for (along, x) in along.iter().zip(row) {
                    add_times(wide, -f64::from(*x), along);
                }
            }
        });
        along
    }

    /// Adds the vectors of `block`.
    fn push(&mut self, block: &[Wide]) {
        let used = self.used;
        let rows = self.values.par_chunks_exact_mut(self.most);
        rows.zip(block).with_min_len(1_024).for_each(|(row, wide)| {
            for (to, x) in row.iter_mut().skip(used).zip(wide) {
                *to = single(*x);
            }
        });
        self.used = self.used.saturating_add(COLUMNS);
    }

    /// Combinations of the vectors with the first `count` of `weights`, for a person.
    fn combine<'a>(
        &self,
        row: &'a [f32],
        weights: &'a [Vec<f64>],
        count: usize,
    ) -> impl Iterator<Item = f64> + 'a {
        let used = self.used;
        weights.iter().take(count).map(move |weights| {
            let products = weights.iter().zip(row.iter().take(used));
            products.map(|(w, x)| w * f64::from(*x)).sum()
        })
    }

    /// Replaces the vectors by combinations of them.
    fn replace(&mut self, weights: &[Vec<f64>], count: usize) {
        let mut values = std::mem::take(&mut self.values);
        let rows = values.par_chunks_exact_mut(self.most).with_min_len(256);
        rows.for_each(|row| {
            let new: Vec<f64> = self.combine(row, weights, count).collect();
            for (to, x) in row.iter_mut().zip(new) {
                *to = single(x);
            }
        });
        self.values = values;
        self.used = count;
    }
}

/// Replaces the vectors of `block` by orthogonal ones of length 1 and returns `r` with
/// `before = after * r`. A vector becomes 0 if what the others do not explain of it is below the
/// `least` square of a length.
fn orthogonalise(block: &mut [Wide], least: f64) -> [Wide; COLUMNS] {
    let size = people_per_part(block.len());
    let parts = block.par_chunks(size).map(|block| {
        let mut sums = vec![[0.0; COLUMNS]; COLUMNS];
        for row in block {
            for (sum, x) in sums.iter_mut().zip(row) {
                add_times(sum, *x, row);
            }
        }
        sums
    });
    // The upper rows of the Cholesky factor of the products.
    let mut left = over_parts(parts, add_wide);
    let mut factor = [[0.0; COLUMNS]; COLUMNS];
    for (nth, row) in factor.iter_mut().enumerate() {
        let own = left.get(nth).copied().unwrap_or_default();
        let pivot = own.get(nth).copied().unwrap_or(0.0);
        if pivot > least && pivot > 0.0 {
            for (to, x) in row.iter_mut().zip(own).skip(nth) {
                *to = x / pivot.sqrt();
            }
            for (row_left, x) in left.iter_mut().zip(*row) {
                add_times(row_left, -x, row);
            }
        }
    }
    block.par_iter_mut().with_min_len(1_024).for_each(|values| {
        for (nth, row) in factor.iter().enumerate() {
            let pivot = row.get(nth).copied().unwrap_or(0.0);
            let Some(x) = values.get_mut(nth) else {
                return;
            };
            *x = if pivot > 0.0 { *x / pivot } else { 0.0 };
            let x = *x;
            for (to, r) in values.iter_mut().zip(row).skip(nth.saturating_add(1)) {
                *to -= x * r;
            }
        }
    });
    factor
}

/// Random signs that depend only on the number of the person.
fn start(people: usize) -> Vec<Wide> {
    let of_person = |person: u64| {
        // SplitMix64 (Steele, Lea and Flood 2014).
        let mut x = SEED.wrapping_add(person.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        x = (x ^ x >> 30).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x = (x ^ x >> 27).wrapping_mul(0x94D0_49BB_1331_11EB);
        x ^= x >> 31;
        std::array::from_fn(|column| if x >> column & 1 == 1 { 1.0 } else { -1.0 })
    };
    (0_u64..).take(people).map(of_person).collect()
}

/// Finds the largest eigenvalues of a symmetric matrix `A` without negative ones. `multiply` returns
/// `A` times some vectors.
///
/// # Errors
/// Returns the errors of `multiply`, and [`CoreError::Codec`] if the matrix has fewer eigenvalues
/// above 0, or if the search does not end.
pub(crate) fn leading(
    search: Search,
    mut multiply: impl FnMut(&[Row]) -> Result<Vec<Wide>, CoreError>,
) -> Result<Leading, CoreError> {
    let Search {
        people, components, ..
    } = search;
    let most = search.dimensions();
    let mut basis = Basis {
        most,
        used: 0,
        values: vec![0.0; people.saturating_mul(most)],
    };
    let mut last = start(people);
    orthogonalise(&mut last, usize_to_f64(people) * 1e-9);
    // Products of the vectors with the matrix and each other.
    let mut inner: Vec<Vec<f64>> = Vec::new();
    let mut worst = f64::INFINITY;
    for products in 1..=search.most_products {
        basis.push(&last);
        let singles: Vec<Row> = last.par_iter().map(|row| row.map(single)).collect();
        let mut block = multiply(&singles)?;
        drop(singles);
        let along = basis.remove_from(&mut block);
        extend(&mut inner, &along);
        let (values, weights) = eigen(inner.clone());
        let largest = values.first().copied().unwrap_or(0.0);
        // Once more, because rounding leaves a part.
        basis.remove_from(&mut block);
        let first = orthogonalise(&mut block, (largest * NOISE).powi(2));
        basis.remove_from(&mut block);
        let second = orthogonalise(&mut block, 0.25);
        // What the product of an eigenvector has outside of the space, in terms of the next block.
        let outside = |weights: &[f64]| {
            let own = weights.iter().skip(weights.len().saturating_sub(COLUMNS));
            let own: Vec<f64> = own.copied().collect();
            let times = |r: &[Wide; COLUMNS], x: &[f64]| -> Vec<f64> {
                let row = |r: &Wide| r.iter().zip(x).map(|(a, b)| a * b).sum();
                r.iter().map(row).collect()
            };
            let left = times(&second, &times(&first, &own));
            left.iter().map(|x| x * x).sum::<f64>().sqrt()
        };
        let found = values.iter().zip(&weights).take(components);
        worst = found
            .map(|(value, weights)| outside(weights) / value.max(largest * NOISE))
            .fold(0.0, f64::max);
        if values.len() >= components && worst <= search.tolerance {
            let above = values.iter().filter(|v| **v > largest * NOISE).count();
            if above < components {
                return Err(CoreError::Codec(format!(
                    "the genotypes of these {people} people have only {above} components"
                )));
            }
            let rows = basis.values.par_chunks_exact(most);
            let vectors = rows.flat_map_iter(|row| basis.combine(row, &weights, components));
            return Ok(Leading {
                vectors: vectors.collect(),
                values: values.into_iter().take(components).collect(),
                products,
                residual: worst,
            });
        }
        if basis.used.saturating_add(COLUMNS) > most {
            let kept = search.kept();
            basis.replace(&weights, kept);
            inner = (0..kept).map(|i| vec![0.0; i.saturating_add(1)]).collect();
            for (row, value) in inner.iter_mut().zip(&values) {
                if let Some(x) = row.last_mut() {
                    *x = *value;
                }
            }
        }
        last = block;
    }
    Err(CoreError::Codec(format!(
        "{components} components were not found in {} passes over the genotypes: the error is {worst:.1e} \
         instead of {:.1e}. The last ones are probably noise: ask for fewer, or allow a larger error",
        search.most_products, search.tolerance
    )))
}

/// Adds a block of vectors to a symmetric matrix given by its lower rows. `along` has the products of
/// all vectors with the new ones, which are the last of them.
fn extend(inner: &mut Vec<Vec<f64>>, along: &[Wide]) {
    let before = inner.len();
    for new in 0..COLUMNS {
        let count = before.saturating_add(new).saturating_add(1);
        let row = along.iter().take(count);
        inner.push(row.filter_map(|row| row.get(new).copied()).collect());
    }
}

/// Eigenvalues in descending order, and their vectors, of a symmetric matrix given by its lower rows,
/// by Jacobi's rotations.
fn eigen(lower: Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let width = lower.len();
    let mut rows = lower;
    for i in 0..width {
        let more: Vec<f64> = rows
            .iter()
            .skip(i.saturating_add(1))
            .filter_map(|row| row.get(i).copied())
            .collect();
        if let Some(row) = rows.get_mut(i) {
            row.extend(more);
        }
    }
    let unit = |i: usize| (0..width).map(move |j| if i == j { 1.0 } else { 0.0 });
    let mut vectors: Vec<Vec<f64>> = (0..width).map(|i| unit(i).collect()).collect();
    let at = |rows: &[Vec<f64>], i: usize, j: usize| {
        let value = rows.get(i).and_then(|row| row.get(j));
        value.copied().unwrap_or(0.0)
    };
    let all: f64 = rows.iter().flatten().map(|x| x * x).sum();
    for _ in 0..60 {
        let diagonal: f64 = (0..width).map(|i| at(&rows, i, i).powi(2)).sum();
        if all - diagonal <= 0.0 || off_diagonal(&rows) <= all * 1e-30 {
            break;
        }
        for p in 0..width {
            for q in p.saturating_add(1)..width {
                let off = at(&rows, p, q);
                if off * off <= all * 1e-34 {
                    continue;
                }
                let ratio = (at(&rows, q, q) - at(&rows, p, p)) / (2.0 * off);
                let tangent = 1.0_f64.copysign(ratio) / (ratio.abs() + ratio.hypot(1.0));
                let cosine = 1.0 / tangent.hypot(1.0);
                let sine = tangent * cosine;
                rotate(&mut rows, (p, q), cosine, sine);
                for row in &mut rows {
                    if let Ok([a, b]) = row.get_disjoint_mut([p, q]) {
                        (*a, *b) = (cosine * *a - sine * *b, sine * *a + cosine * *b);
                    }
                }
                rotate(&mut vectors, (p, q), cosine, sine);
            }
        }
    }
    let values = (0..width).map(|i| at(&rows, i, i));
    let mut found: Vec<(f64, Vec<f64>)> = values.zip(vectors).collect();
    found.sort_by(|a, b| b.0.total_cmp(&a.0));
    found.into_iter().unzip()
}

/// Sum of the squares beside the diagonal.
fn off_diagonal(rows: &[Vec<f64>]) -> f64 {
    let rows = rows.iter().enumerate();
    let of_row = rows.map(|(i, row)| {
        let others = row.iter().enumerate().filter(|(j, _)| *j != i);
        others.map(|(_, x)| x * x).sum::<f64>()
    });
    of_row.sum()
}

/// Turns two rows into each other.
fn rotate(rows: &mut [Vec<f64>], (p, q): (usize, usize), cosine: f64, sine: f64) {
    if let Ok([first, second]) = rows.get_disjoint_mut([p, q]) {
        for (a, b) in first.iter_mut().zip(second) {
            (*a, *b) = (cosine * *a - sine * *b, sine * *a + cosine * *b);
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    /// `A = Q D Q'` with `Q = I - 2 v v'`, whose eigenvectors are the columns of `Q`.
    fn known(size: usize, value: impl Fn(usize) -> f64) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
        let v: Vec<f64> = (0..size).map(|i| (usize_to_f64(i) * 1.7).sin()).collect();
        let square: f64 = v.iter().map(|x| x * x).sum();
        let q = |i: usize, j: usize| f64::from(u8::from(i == j)) - 2.0 * v[i] * v[j] / square;
        let rows = (0..size).map(|i| (0..size).map(|j| q(i, j)).collect::<Vec<f64>>());
        let q: Vec<Vec<f64>> = rows.collect();
        let entry = |i: usize, j: usize| (0..size).map(|l| q[i][l] * value(l) * q[j][l]).sum();
        let a = (0..size).map(|i| (0..size).map(|j| entry(i, j)).collect());
        (a.collect(), q)
    }

    fn times(a: &[Vec<f64>], block: &[Row]) -> Vec<Wide> {
        let row = |row: &Vec<f64>| {
            let mut out = [0.0; COLUMNS];
            for (x, b) in row.iter().zip(block) {
                add_times(&mut out, *x, &b.map(f64::from));
            }
            out
        };
        a.iter().map(row).collect()
    }

    #[test]
    fn known_eigenvectors_are_found_also_after_restarts() {
        // Three large values, and others close to each other as those of noise are.
        let value = |i: usize| match i {
            0..3 => 40.0 / usize_to_f64(i + 1),
            _ => 2.0 - usize_to_f64(i) / 400.0,
        };
        let (a, q) = known(400, value);
        let search = Search {
            people: 400,
            components: 6,
            tolerance: 1e-5,
            most_products: 100,
        };
        let found = leading(search, |block| Ok(times(&a, block))).unwrap();
        assert!(found.products > search.dimensions() / COLUMNS, "no restart");
        for c in 0..6 {
            assert!((found.values[c] - value(c)).abs() < 1e-6 * value(c));
            let own = found.vectors.iter().skip(c).step_by(6);
            let cosine: f64 = own.zip(&q).map(|(x, row)| x * row[c]).sum();
            assert!(cosine.abs() > 1.0 - 1e-6, "{c}: {cosine}");
        }
    }

    #[test]
    fn a_matrix_of_low_rank_has_no_more_components() {
        let (a, _) = known(90, |i| if i < 5 { 9.0 - usize_to_f64(i) } else { 0.0 });
        let search = |components| Search {
            people: 90,
            components,
            tolerance: 1e-4,
            most_products: 30,
        };
        let found = leading(search(5), |block| Ok(times(&a, block))).unwrap();
        assert!((found.values[4] - 5.0).abs() < 1e-5);
        let error = leading(search(6), |block| Ok(times(&a, block))).unwrap_err();
        assert!(error.to_string().contains("only 5 components"), "{error}");
        // Fewer people than vectors in a block.
        let (a, _) = known(7, |i| usize_to_f64(9 - i));
        let few = Search {
            people: 7,
            ..search(3)
        };
        let found = leading(few, |block| Ok(times(&a, block))).unwrap();
        assert!((found.values[2] - 7.0).abs() < 1e-5);
    }
}
