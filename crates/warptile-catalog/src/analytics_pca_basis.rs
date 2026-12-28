//! Leading eigenvalues and eigenvectors of a symmetric matrix via block Lanczos with full
//! orthogonalisation and thick restarts (Musco and Musco 2015; Wu and Simon 2000).
//!
//! Sums are partitioned deterministically by subject count so results are thread-count invariant.

use rayon::prelude::*;
use warptile_core::CoreError;

use crate::analytics::usize_to_f64;
use crate::analytics_blocks::vectorised;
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
    people.div_ceil(PARTS).max(256).next_multiple_of(64)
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
    let parts: Vec<Vec<T>> = parts.collect();
    parts
        .into_iter()
        .reduce(|mut out, part| {
            for (to, more) in out.iter_mut().zip(part) {
                add(to, more);
            }
            out
        })
        .unwrap_or_default()
}

fn add_wide(to: &mut Wide, more: Wide) {
    to.iter_mut().zip(more).for_each(|(a, b)| *a += b);
}

#[allow(clippy::inline_always, reason = "part of the vectorised caller")]
#[inline(always)]
fn add_times(to: &mut Wide, factor: f64, row: &Wide) {
    for (to, x) in to.iter_mut().zip(row) {
        *to += factor * x;
    }
}

impl Basis {
    /// Products of all vectors with those of `block`.
    fn onto(&self, block: &[Wide]) -> Vec<Wide> {
        let size = people_per_part(block.len());
        let rows = self.values.par_chunks(size.saturating_mul(self.most));
        let parts = rows.zip(block.par_chunks(size)).map(|(rows, block)| {
            vectorised(
                #[inline(always)]
                || {
                    let mut sums = vec![[0.0; COLUMNS]; self.used];
                    for (row, wide) in rows.chunks_exact(self.most).zip(block) {
                        for (sum, x) in sums.iter_mut().zip(row) {
                            add_times(sum, f64::from(*x), wide);
                        }
                    }
                    sums
                },
            )
        });
        over_parts(parts, add_wide)
    }

    /// Takes the part that lies in the space from `block`, and returns its coordinates.
    fn remove_from(&self, block: &mut [Wide]) -> Vec<Wide> {
        let along = self.onto(block);
        let size = people_per_part(block.len());
        let rows = self.values.par_chunks(size.saturating_mul(self.most));
        rows.zip(block.par_chunks_mut(size))
            .for_each(|(rows, block)| {
                vectorised(
                    #[inline(always)]
                    || {
                        for (row, wide) in rows.chunks_exact(self.most).zip(block) {
                            for (along, x) in along.iter().zip(row) {
                                add_times(wide, -f64::from(*x), along);
                            }
                        }
                    },
                );
            });
        along
    }

    /// Adds the vectors of `block`.
    fn push(&mut self, block: &[Wide]) {
        let used = self.used;
        let rows = self.values.par_chunks_exact_mut(self.most);
        rows.zip(block).with_min_len(1_024).for_each(|(row, wide)| {
            row.iter_mut()
                .skip(used)
                .zip(wide)
                .for_each(|(to, x)| *to = single(*x));
        });
        self.used = self.used.saturating_add(COLUMNS);
    }

    /// Replaces the vectors by combinations of them.
    fn replace(&mut self, weights: &[Vec<f64>], count: usize) {
        let mut values = std::mem::take(&mut self.values);
        let (used, most) = (self.used, self.most);
        let chunks = values.par_chunks_mut(most.saturating_mul(256).max(1));
        chunks.for_each(|rows| {
            vectorised(
                #[inline(always)]
                || {
                    let mut new = vec![0.0_f64; count];
                    for row in rows.chunks_exact_mut(most) {
                        for (dst, w) in new.iter_mut().zip(weights.iter().take(count)) {
                            let pairs = w.iter().zip(row.iter().take(used));
                            *dst = pairs.map(|(a, b)| a * f64::from(*b)).sum();
                        }
                        for (to, &x) in row.iter_mut().zip(&new) {
                            *to = single(x);
                        }
                    }
                },
            );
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
        vectorised(
            #[inline(always)]
            || {
                let mut sums = vec![[0.0; COLUMNS]; COLUMNS];
                for row in block {
                    for (sum, x) in sums.iter_mut().zip(row) {
                        add_times(sum, *x, row);
                    }
                }
                sums
            },
        )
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
    block.par_chunks_mut(size).for_each(|chunk| {
        vectorised(
            #[inline(always)]
            || {
                for values in chunk {
                    for (nth, row) in factor.iter().enumerate() {
                        let pivot = row.get(nth).copied().unwrap_or(0.0);
                        let Some(x) = values.get_mut(nth) else {
                            break;
                        };
                        *x = if pivot > 0.0 { *x / pivot } else { 0.0 };
                        let x = *x;
                        for (to, r) in values.iter_mut().zip(row).skip(nth + 1) {
                            *to -= x * r;
                        }
                    }
                }
            },
        );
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
    let (people, components, most) = (search.people, search.components, search.dimensions());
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
        let mul = |r: &[Wide; COLUMNS], x: &[f64]| -> Vec<f64> {
            r.iter()
                .map(|row| row.iter().zip(x).map(|(a, b)| a * b).sum())
                .collect()
        };
        let outside = |w: &[f64]| {
            let own: Vec<f64> = w
                .iter()
                .skip(w.len().saturating_sub(COLUMNS))
                .copied()
                .collect();
            let left = mul(&second, &mul(&first, &own));
            left.iter().map(|x| x * x).sum::<f64>().sqrt()
        };
        let found = values.iter().zip(&weights).take(components);
        worst = found
            .map(|(v, w)| outside(w) / v.max(largest * NOISE))
            .fold(0.0, f64::max);
        if values.len() >= components && worst <= search.tolerance {
            let above = values.iter().filter(|v| **v > largest * NOISE).count();
            if above < components {
                return Err(CoreError::Codec(format!(
                    "the genotypes of these {people} people have only {above} components"
                )));
            }
            let used = basis.used;
            let vectors = basis
                .values
                .par_chunks_exact(most)
                .flat_map_iter(|r| {
                    weights.iter().take(components).map(move |w| {
                        w.iter()
                            .zip(r.iter().take(used))
                            .map(|(a, b)| a * f64::from(*b))
                            .sum()
                    })
                })
                .collect();
            return Ok(Leading {
                vectors,
                values: values.into_iter().take(components).collect(),
                products,
                residual: worst,
            });
        }
        if basis.used.saturating_add(COLUMNS) > most {
            let kept = search.kept();
            basis.replace(&weights, kept);
            inner = (0..kept).map(|i| vec![0.0; i + 1]).collect();
            for (row, &val) in inner.iter_mut().zip(&values) {
                if let Some(x) = row.last_mut() {
                    *x = val;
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

#[inline]
fn at_slice(buf: &[f64], idx: usize) -> f64 {
    buf.get(idx).copied().unwrap_or(0.0)
}

#[inline]
fn set_slice(buf: &mut [f64], idx: usize, val: f64) {
    if let Some(slot) = buf.get_mut(idx) {
        *slot = val;
    }
}

/// Householder tridiagonalisation (`tred2`) of a symmetric matrix in the lower triangle of flat
/// row-major `mat` (`width x width`). Returns `(diag, subdiag)` and overwrites `mat` with `Q`.
fn tridiagonalise(mat: &mut [f64], width: usize) -> (Vec<f64>, Vec<f64>) {
    let at2 = |m: &[f64], r: usize, c: usize| at_slice(m, r * width + c);
    let set2 = |m: &mut [f64], r: usize, c: usize, v: f64| set_slice(m, r * width + c, v);
    let (mut diag, mut sub) = (vec![0.0_f64; width], vec![0.0_f64; width]);
    for row in (1..width).rev() {
        let (prev, off) = (row - 1, row * width);
        let slice = mat.get(off..off + row).unwrap_or_default();
        let scale: f64 = if prev > 0 {
            slice.iter().map(|x| x.abs()).sum()
        } else {
            0.0
        };
        if scale == 0.0 {
            set_slice(&mut sub, row, at2(mat, row, prev));
            continue;
        }
        let mut norm_sq = 0.0_f64;
        for val in mat.get_mut(off..off + row).unwrap_or_default() {
            *val /= scale;
            norm_sq += *val * *val;
        }
        let head = at2(mat, row, prev);
        let signed = -norm_sq.sqrt().copysign(head);
        set_slice(&mut sub, row, scale * signed);
        norm_sq -= head * signed;
        set2(mat, row, prev, head - signed);
        let mut dot_sum = 0.0_f64;
        for col in 0..=prev {
            let u = at2(mat, row, col);
            set2(mat, col, row, u / norm_sq);
            let sym = |k: usize| at2(mat, col.max(k), col.min(k)) * at2(mat, row, k);
            let p_val = (0..=prev).map(sym).sum::<f64>() / norm_sq;
            set_slice(&mut sub, col, p_val);
            dot_sum += p_val * u;
        }
        let half = dot_sum / (2.0 * norm_sq);
        for col in 0..=prev {
            let u = at2(mat, row, col);
            let q = at_slice(&sub, col) - half * u;
            set_slice(&mut sub, col, q);
            for k in 0..=col {
                let v = at2(mat, col, k) - u * at_slice(&sub, k) - q * at2(mat, row, k);
                set2(mat, col, k, v);
            }
        }
        set_slice(&mut diag, row, norm_sq);
    }
    for row in 0..width {
        if at_slice(&diag, row) != 0.0 {
            for col in 0..row {
                let proj: f64 = (0..row).map(|k| at2(mat, row, k) * at2(mat, k, col)).sum();
                for k in 0..row {
                    set2(mat, k, col, at2(mat, k, col) - proj * at2(mat, k, row));
                }
            }
        }
        set_slice(&mut diag, row, at2(mat, row, row));
        set2(mat, row, row, 1.0);
        for col in 0..row {
            set2(mat, row, col, 0.0);
            set2(mat, col, row, 0.0);
        }
    }
    (diag, sub)
}

/// Implicit QL iteration with Wilkinson shift (`tql2`) on tridiagonal `(diag, sub)`.
/// `qt` stores `Q'` row-major so each eigenvector is a contiguous row of length `width`.
fn implicit_ql(diag: &mut [f64], sub: &mut [f64], qt: &mut [f64], width: usize) {
    sub.copy_within(1.., 0);
    set_slice(sub, width - 1, 0.0);
    let (mut shift_acc, mut norm_est) = (0.0_f64, 0.0_f64);
    for low in 0..width {
        norm_est = norm_est.max(at_slice(diag, low).abs() + at_slice(sub, low).abs());
        let mut high = low;
        while high + 1 < width && at_slice(sub, high).abs() > f64::EPSILON * norm_est {
            high += 1;
        }
        if high > low {
            for _ in 0..60 {
                let (lead, sub_low) = (at_slice(diag, low), at_slice(sub, low));
                let mut pivot = (at_slice(diag, low + 1) - lead) / (2.0 * sub_low);
                let denom = pivot + pivot.hypot(1.0).copysign(pivot);
                let diag_next = sub_low * denom;
                set_slice(diag, low, sub_low / denom);
                set_slice(diag, low + 1, diag_next);
                let step = lead - at_slice(diag, low);
                diag.iter_mut().skip(low + 2).for_each(|v| *v -= step);
                shift_acc += step;
                let sub_next = at_slice(sub, low + 1);
                pivot = at_slice(diag, high);
                let (mut cos, mut prev_cos, mut older_cos) = (1.0_f64, 1.0_f64, 1.0_f64);
                let (mut sin, mut prev_sin) = (0.0_f64, 0.0_f64);
                for idx in (low..high).rev() {
                    (older_cos, prev_cos, prev_sin) = (prev_cos, cos, sin);
                    let off = at_slice(sub, idx);
                    let (s_off, s_piv, hyp) = (cos * off, cos * pivot, pivot.hypot(off));
                    set_slice(sub, idx + 1, sin * hyp);
                    (sin, cos) = (off / hyp, pivot / hyp);
                    let d_idx = at_slice(diag, idx);
                    pivot = cos * d_idx - sin * s_off;
                    set_slice(diag, idx + 1, s_piv + sin * (cos * s_off + sin * d_idx));
                    let (head, tail) = qt.split_at_mut((idx + 1) * width);
                    let pair = (head.get_mut(idx * width..), tail.get_mut(..width));
                    if let (Some(a), Some(b)) = pair {
                        for (va, vb) in a.iter_mut().zip(b.iter_mut()) {
                            (*va, *vb) = (cos * *va - sin * *vb, sin * *va + cos * *vb);
                        }
                    }
                }
                let num = -sin * prev_sin * older_cos * sub_next * at_slice(sub, low);
                pivot = if diag_next == 0.0 {
                    0.0
                } else {
                    num / diag_next
                };
                set_slice(sub, low, sin * pivot);
                set_slice(diag, low, cos * pivot);
                if at_slice(sub, low).abs() <= f64::EPSILON * norm_est {
                    break;
                }
            }
        }
        set_slice(diag, low, at_slice(diag, low) + shift_acc);
        set_slice(sub, low, 0.0);
    }
}

/// Eigenvalues in descending order, and their unit orthogonal eigenvectors, of a symmetric matrix
/// given by its lower rows, by Householder tridiagonalisation and implicit QL with Wilkinson shift.
fn eigen(lower: Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let width = lower.len();
    if width <= 1 {
        let val = lower.into_iter().next().and_then(|r| r.into_iter().next());
        return val.map_or((Vec::new(), Vec::new()), |v| (vec![v], vec![vec![1.0]]));
    }
    let mut mat = vec![0.0_f64; width.saturating_mul(width)];
    for (row, src) in lower.into_iter().enumerate() {
        let take = src.len().min(row + 1).min(width);
        let dst = mat.get_mut(row * width..row * width + take);
        if let (Some(dst), Some(src)) = (dst, src.get(..take)) {
            dst.copy_from_slice(src);
        }
    }
    let (mut diag, mut sub) = tridiagonalise(&mut mat, width);
    let mut qt = vec![0.0_f64; width.saturating_mul(width)];
    for r in 0..width {
        for c in 0..width {
            set_slice(&mut qt, c * width + r, at_slice(&mat, r * width + c));
        }
    }
    implicit_ql(&mut diag, &mut sub, &mut qt, width);
    let vecs = qt.chunks_exact(width).map(<[f64]>::to_vec);
    let mut found: Vec<_> = diag.into_iter().zip(vecs).collect();
    found.sort_by(|a, b| b.0.total_cmp(&a.0));
    found.into_iter().unzip()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    /// `A = Q D Q'` with `Q = I - 2 v v'`, whose eigenvectors are the columns of `Q`.
    fn known(size: usize, value: impl Fn(usize) -> f64) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
        let v: Vec<f64> = (0..size).map(|i| (usize_to_f64(i) * 1.7).sin()).collect();
        let sq: f64 = v.iter().map(|x| x * x).sum();
        let q: Vec<Vec<f64>> = (0..size)
            .map(|i| {
                let d = |j: usize| f64::from(u8::from(i == j)) - 2.0 * v[i] * v[j] / sq;
                (0..size).map(d).collect()
            })
            .collect();
        let a = (0..size)
            .map(|i| {
                let e = |j: usize| (0..size).map(|l| q[i][l] * value(l) * q[j][l]).sum();
                (0..size).map(e).collect()
            })
            .collect();
        (a, q)
    }

    fn times(a: &[Vec<f64>], block: &[Row]) -> Vec<Wide> {
        let row = |r: &Vec<f64>| {
            let mut out = [0.0; COLUMNS];
            r.iter()
                .zip(block)
                .for_each(|(x, b)| add_times(&mut out, *x, &b.map(f64::from)));
            out
        };
        a.iter().map(row).collect()
    }

    #[test]
    fn known_eigenvectors_are_found_also_after_restarts() {
        let val = |i| {
            if i < 3 {
                40.0 / usize_to_f64(i + 1)
            } else {
                2.0 - usize_to_f64(i) / 400.0
            }
        };
        let (a, q) = known(400, val);
        let search = Search {
            people: 400,
            components: 6,
            tolerance: 1e-5,
            most_products: 100,
        };
        let found = leading(search, |block| Ok(times(&a, block))).unwrap();
        assert!(found.products > search.dimensions() / COLUMNS, "no restart");
        for c in 0..6 {
            assert!((found.values[c] - val(c)).abs() < 1e-6 * val(c));
            let own = found.vectors.iter().skip(c).step_by(6);
            assert!(own.zip(&q).map(|(x, r)| x * r[c]).sum::<f64>().abs() > 1.0 - 1e-6);
        }
    }

    #[test]
    fn a_matrix_of_low_rank_has_no_more_components() {
        let (a, _) = known(90, |i| if i < 5 { 9.0 - usize_to_f64(i) } else { 0.0 });
        let s = |c| Search {
            people: 90,
            components: c,
            tolerance: 1e-4,
            most_products: 30,
        };
        assert!((leading(s(5), |b| Ok(times(&a, b))).unwrap().values[4] - 5.0).abs() < 1e-5);
        let err = leading(s(6), |b| Ok(times(&a, b))).unwrap_err();
        assert!(err.to_string().contains("only 5 components"), "{err}");
        let (a, _) = known(7, |i| usize_to_f64(9 - i));
        let few = Search { people: 7, ..s(3) };
        assert!((leading(few, |b| Ok(times(&a, b))).unwrap().values[2] - 7.0).abs() < 1e-5);
    }

    #[test]
    fn eigen_satisfies_decomposition_and_orthogonality() {
        let check = |full: &[Vec<f64>]| {
            let n = full.len();
            let (vals, vecs) = eigen((0..n).map(|i| full[i][..=i].to_vec()).collect());
            assert_eq!((vals.len(), vecs.len()), (n, n));
            assert!(vals.windows(2).all(|w| w[0] >= w[1]), "{vals:?}");
            let norm_a = full.iter().flatten().map(|x| x * x).sum::<f64>().sqrt();
            for (k, (&lam, vec)) in vals.iter().zip(&vecs).enumerate() {
                let err = |i: usize| {
                    let av: f64 = full[i].iter().zip(vec).map(|(a, v)| a * v).sum();
                    (av - lam * vec[i]).powi(2)
                };
                assert!((0..n).map(err).sum::<f64>().sqrt() <= 1e-11 * (norm_a + 1.0));
                for (j, other) in vecs.iter().enumerate() {
                    let dot: f64 = vec.iter().zip(other).map(|(a, b)| a * b).sum();
                    assert!((dot - f64::from(u8::from(j == k))).abs() <= 1e-11);
                }
            }
        };
        let mut diag = vec![vec![0.0; 5]; 5];
        for (i, &v) in [1.0, 5.0, -2.0, 5.0, 0.0].iter().enumerate() {
            diag[i][i] = v;
        }
        let cases = [
            vec![],
            vec![vec![-3.5]],
            vec![vec![2.0, 1.0], vec![1.0, 2.0]],
            vec![vec![4.0, -2.0], vec![-2.0, 1.0]],
            diag,
            known(8, |i| [5.0, 5.0, 5.0, 2.0, 2.0, 0.0, 0.0, -1.0][i]).0,
            known(64, |i| 32.0 - usize_to_f64(i) * 0.75).0,
        ];
        for m in cases {
            check(&m);
        }
    }
}
