//! The second step of [`crate::analytics_ridge`]: combines the predictions of all blocks.
//!
//! Supports both in-memory execution and constant-RAM out-of-core streaming (`#25`):
//! - Level-0 predictions spool in `SLOTS_AT_ONCE` (`16,384`-slot) Zstd-compressed chunks.
//! - Level-1 Gram matrices (`Sigma_{W,f}`) stream one fold at a time into a compact Zstd temp
//!   spool when `plan.spill_grams` is enabled so peak Level-1 RAM is bounded by 2 matrices
//!   (`Sigma_W` + working factor) independently of `N`.

use std::borrow::Cow;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom, Write};
use std::ops::Range;

use rayon::prelude::*;
use warptile_core::CoreError;

use crate::analytics::usize_to_f64;
use crate::analytics_blocks::vectorised;
use crate::analytics_dense::{Matrix, dot, dot_wide, factorise, single, solve, to_single};
use crate::analytics_folds::Cohort;
use crate::analytics_loco_memory::{Plan, as_u64};
use crate::analytics_ridge::shrinkages;

#[path = "analytics_ridge_spool.rs"]
mod spool;
pub(crate) use spool::{Predictions, SLOTS_AT_ONCE};
use spool::{SPOOL_ZSTD_LEVEL, failed};

/// Slots of all predictors that stay in the cache while products are added.
const SLOTS_IN_CACHE: usize = 1_024;

/// Prediction of a trait.
pub(crate) struct Predicted {
    pub(crate) explained: f64,
    /// By contig and subject.
    pub(crate) parts: Vec<Vec<f32>>,
}

/// Pieces of `range` that are read at once.
fn pieces(range: &Range<usize>) -> impl Iterator<Item = Range<usize>> + use<> {
    let end = range.end;
    let starts = range.clone().step_by(SLOTS_AT_ONCE);
    starts.map(move |start| start..start.saturating_add(SLOTS_AT_ONCE).min(end))
}

/// By shrinkage and fold, the effects of the predictors.
type Effects = Vec<Vec<Vec<f64>>>;

/// Combines the blocks for a trait.
pub(crate) fn second_step(
    cohort: &Cohort,
    predictions: &Predictions,
    nth: usize,
    contigs: usize,
    plan: Plan,
) -> Result<Predicted, CoreError> {
    let folds = &cohort.folds;
    let slots = folds.n_slots();
    let y = cohort.trait_values(nth);
    let known = cohort.known.get(nth).map_or(&[][..], Vec::as_slice);
    let effects = if plan.spill_grams {
        combine_spilled(cohort, predictions, nth, &y)?
    } else {
        combine_in_ram(cohort, predictions, nth, &y, plan.fits)?
    };

    let ranges: Vec<Range<usize>> = folds.ranges().collect();
    let min_len = if predictions.in_file() {
        ranges.len()
    } else {
        1
    };
    let left = unexplained(predictions, nth, &y, known, &effects, &ranges)?;
    let best = left.iter().zip(&effects);
    let best = best.min_by(|a, b| a.0.total_cmp(b.0));
    let (left, effects) = best.map_or((0.0, &[][..]), |(left, e)| (*left, e.as_slice()));

    let of_contig = predictions.predictors();
    let scale = cohort.scales.get(nth).copied().unwrap_or(1.0);
    let fold_parts: Vec<Vec<Vec<f32>>> = effects
        .par_iter()
        .zip(&ranges)
        .with_min_len(min_len)
        .map(|(effects, range)| {
            let mut fold_out = vec![vec![0_f32; range.len()]; contigs];
            for piece in pieces(range) {
                let columns = predictions.read(nth, &piece)?;
                let mut sums = vec![vec![0.0_f64; piece.len()]; contigs];
                for ((contig, column), effect) in of_contig.iter().zip(&columns).zip(effects) {
                    let sums = sums.get_mut(*contig).into_iter().flatten();
                    for (sum, x) in sums.zip(column.iter()) {
                        *sum += effect * f64::from(*x);
                    }
                }
                let local =
                    piece.start.saturating_sub(range.start)..piece.end.saturating_sub(range.start);
                for (part, sums) in fold_out.iter_mut().zip(&sums) {
                    let part = part.get_mut(local.clone()).into_iter().flatten();
                    for (out, sum) in part.zip(sums) {
                        *out = single(*sum * scale);
                    }
                }
            }
            Ok(fold_out)
        })
        .collect::<Result<_, CoreError>>()?;
    let mut parts = vec![vec![0_f32; slots]; contigs];
    for (fold_out, range) in fold_parts.into_iter().zip(&ranges) {
        for (part, from) in parts.iter_mut().zip(fold_out) {
            for (dst, src) in part.get_mut(range.clone()).into_iter().flatten().zip(from) {
                *dst = src;
            }
        }
    }
    let parts = parts.iter().map(|part| {
        let mut out = vec![f32::NAN; folds.slots.len()];
        for (subject, slot) in folds.members() {
            if let (Some(out), Some(x)) = (out.get_mut(subject), part.get(slot)) {
                *out = *x;
            }
        }
        out
    });
    Ok(Predicted {
        explained: 1.0 - left / dot(&y, &y).max(f64::MIN_POSITIVE),
        parts: parts.collect(),
    })
}

/// What each amount of shrinkage leaves unexplained (per piece, summed in order for bit-exactness).
fn unexplained(
    predictions: &Predictions,
    nth: usize,
    y: &[f64],
    known: &[bool],
    effects: &[Vec<Vec<f64>>],
    ranges: &[Range<usize>],
) -> Result<Vec<f64>, CoreError> {
    let min_len = if predictions.in_file() {
        ranges.len()
    } else {
        1
    };
    let by_fold: Vec<Vec<Vec<f64>>> = ranges
        .par_iter()
        .enumerate()
        .with_min_len(min_len)
        .map(|(fold, range)| {
            let mut per_shrinkage = vec![Vec::new(); effects.len()];
            for piece in pieces(range) {
                let columns = predictions.read(nth, &piece)?;
                let values = y.get(piece.clone()).unwrap_or_default();
                let known = known.get(piece.clone()).unwrap_or_default();
                for (out, effects) in per_shrinkage.iter_mut().zip(effects) {
                    let mut whole = vec![0.0_f64; piece.len()];
                    for (column, effect) in
                        columns.iter().zip(effects.get(fold).into_iter().flatten())
                    {
                        for (sum, x) in whole.iter_mut().zip(column.iter()) {
                            *sum += effect * f64::from(*x);
                        }
                    }
                    let values = values.iter().zip(&whole).zip(known);
                    let values = values.filter(|(_, known)| **known);
                    out.push(values.map(|((y, x), _)| (y - x) * (y - x)).sum::<f64>());
                }
            }
            Ok(per_shrinkage)
        })
        .collect::<Result<_, CoreError>>()?;
    let mut left = vec![0.0_f64; effects.len()];
    for fold_pieces in by_fold {
        for (left, pieces) in left.iter_mut().zip(fold_pieces) {
            for part in pieces {
                *left += part;
            }
        }
    }
    Ok(left)
}

/// Computes the `(P+1) x (P+1)` lower-triangular Gram matrix of one fold by streaming `pieces`.
fn fold_gram_matrix(
    predictions: &Predictions,
    nth: usize,
    y_single: &[f32],
    width: usize,
    range: &Range<usize>,
) -> Result<Matrix, CoreError> {
    let mut out = Matrix::new(width, width);
    for piece in pieces(range) {
        let mut columns = predictions.read(nth, &piece)?;
        columns.push(Cow::Borrowed(
            y_single.get(piece.clone()).unwrap_or_default(),
        ));
        for start in (0..piece.len()).step_by(SLOTS_IN_CACHE) {
            let end = start.saturating_add(SLOTS_IN_CACHE).min(piece.len());
            let some = columns
                .iter()
                .map(|x| x.get(start..end).unwrap_or_default());
            add_products(&some.collect::<Vec<_>>(), &mut out);
        }
    }
    Ok(out)
}

/// Solves `(sum - own + shrinkage) x = right` for one fold and shrinkage.
fn solve_level1(
    sum: &Matrix,
    own: &Matrix,
    scales: &[f64],
    predictors: usize,
    shrinkage: f64,
) -> Vec<f64> {
    let mut lower = sum.minus(own);
    let mut right = lower.row(predictors).to_vec();
    right.truncate(predictors);
    lower.truncate(predictors);
    lower.add_to_diagonal(shrinkage);
    vectorised(
        #[inline(always)]
        || {
            factorise(lower.values_mut(), predictors);
            solve(lower.values(), &mut right);
        },
    );
    right
        .iter()
        .zip(scales)
        .map(|(x, scale)| x * scale)
        .collect()
}

/// Effects of the predictors on a trait when all fold Grams fit in RAM.
fn combine_in_ram(
    cohort: &Cohort,
    predictions: &Predictions,
    nth: usize,
    y: &[f64],
    fits: usize,
) -> Result<Effects, CoreError> {
    let y = to_single(y);
    let predictors = predictions.predictors().len();
    let width = predictors.saturating_add(1);
    let ranges: Vec<Range<usize>> = cohort.folds.ranges().collect();
    let products = ranges
        .par_iter()
        .with_min_len(if predictions.in_file() {
            ranges.len()
        } else {
            1
        })
        .map(|range| fold_gram_matrix(predictions, nth, &y, width, range));
    let mut products: Vec<Matrix> = products.collect::<Result<_, CoreError>>()?;
    let n = usize_to_f64(cohort.folds.subjects);
    let scale = |i| {
        let variance = products.iter().map(|p| p.get(i, i)).sum::<f64>() / n;
        if variance > 0.0 {
            variance.sqrt().recip()
        } else {
            0.0
        }
    };
    let scales: Vec<f64> = (0..predictors).map(scale).chain([1.0]).collect();
    let mut sum = Matrix::new(width, width);
    for fold in &mut products {
        for ((row, sums), scale) in fold.rows_mut().zip(sum.rows_mut()).zip(&scales) {
            for ((x, sum), other) in row.iter_mut().zip(sums).zip(&scales) {
                *x *= scale * other;
                *sum += *x;
            }
        }
    }
    let all: Vec<(f64, &Matrix)> = shrinkages(predictors)
        .into_iter()
        .flat_map(|s| products.iter().map(move |p| (s, p)))
        .collect();
    let mut effects = Vec::with_capacity(all.len());
    for some in all.chunks(fits.max(1)) {
        effects.par_extend(
            some.par_iter()
                .map(|&(s, own)| solve_level1(&sum, own, &scales, predictors, s)),
        );
    }
    let effects = effects.chunks(products.len().max(1));
    Ok(effects.map(<[_]>::to_vec).collect())
}

/// Out-of-core Level-1 Gram combiner (`#25`): spills per-fold lower-triangular Gram matrices
/// (`Sigma_{W,f}`) to a Zstd temporary file so at most 2 matrices (`sum` + working buffer) live in
/// RAM at any point, keeping Level-1 memory independent of `N` and `3x` smaller in `RJ`.
fn combine_spilled(
    cohort: &Cohort,
    predictions: &Predictions,
    nth: usize,
    y: &[f64],
) -> Result<Effects, CoreError> {
    let y = to_single(y);
    let predictors = predictions.predictors().len();
    let width = predictors.saturating_add(1);
    let ranges: Vec<Range<usize>> = cohort.folds.ranges().collect();
    let mut spool = tempfile::tempfile().map_err(|e| failed(&e))?;
    let mut fold_slices: Vec<(u64, usize, usize)> = Vec::with_capacity(ranges.len());
    let mut diag_sum = vec![0.0_f64; width];
    let mut offset = 0_u64;
    for range in &ranges {
        let fold = fold_gram_matrix(predictions, nth, &y, width, range)?;
        for (i, d) in diag_sum.iter_mut().enumerate() {
            *d += fold.get(i, i);
        }
        let raw = pack_lower_triangle(&fold, width);
        let compressed = zstd::bulk::compress(&raw, SPOOL_ZSTD_LEVEL).map_err(|e| failed(&e))?;
        spool.write_all(&compressed).map_err(|e| failed(&e))?;
        fold_slices.push((offset, compressed.len(), raw.len()));
        offset = offset.saturating_add(as_u64(compressed.len()));
    }
    let n = usize_to_f64(cohort.folds.subjects);
    let scales: Vec<f64> = (0..predictors)
        .map(|i| {
            let variance = diag_sum.get(i).copied().unwrap_or(0.0) / n;
            if variance > 0.0 {
                variance.sqrt().recip()
            } else {
                0.0
            }
        })
        .chain([1.0])
        .collect();
    // Pass 1: accumulate bit-exact scaled sum Sigma_W = sum_f (S * Sigma_{W,f} * S).
    let mut sum = Matrix::new(width, width);
    for &(off, c_len, r_len) in &fold_slices {
        let mut fold = read_lower_triangle(&mut spool, off, c_len, r_len, width)?;
        for ((row, sums), scale) in fold.rows_mut().zip(sum.rows_mut()).zip(&scales) {
            for ((x, s), other) in row.iter_mut().zip(sums).zip(&scales) {
                *x *= scale * other;
                *s += *x;
            }
        }
    }
    // Pass 2: reload one fold at a time and solve all J shrinkages for that fold.
    let all_shrinkages = shrinkages(predictors);
    let mut by_shrinkage: Effects = vec![vec![Vec::new(); ranges.len()]; all_shrinkages.len()];
    for (fold_idx, &(off, c_len, r_len)) in fold_slices.iter().enumerate() {
        let mut fold = read_lower_triangle(&mut spool, off, c_len, r_len, width)?;
        for (row, scale) in fold.rows_mut().zip(&scales) {
            for (x, other) in row.iter_mut().zip(&scales) {
                *x *= scale * other;
            }
        }
        for (s_idx, &shrinkage) in all_shrinkages.iter().enumerate() {
            let solved = solve_level1(&sum, &fold, &scales, predictors, shrinkage);
            if let Some(slot) = by_shrinkage
                .get_mut(s_idx)
                .and_then(|v| v.get_mut(fold_idx))
            {
                *slot = solved;
            }
        }
    }
    Ok(by_shrinkage)
}

fn pack_lower_triangle(mat: &Matrix, width: usize) -> Vec<u8> {
    let entries = width.saturating_mul(width.saturating_add(1)) / 2;
    let mut raw = Vec::with_capacity(entries.saturating_mul(8));
    for (i, row) in mat.rows().enumerate() {
        for &val in row.iter().take(i.saturating_add(1)) {
            raw.extend_from_slice(&val.to_le_bytes());
        }
    }
    raw
}

fn read_lower_triangle(
    file: &mut File,
    offset: u64,
    comp_len: usize,
    raw_len: usize,
    width: usize,
) -> Result<Matrix, CoreError> {
    file.seek(SeekFrom::Start(offset)).map_err(|e| failed(&e))?;
    let mut comp = vec![0_u8; comp_len];
    file.read_exact(&mut comp).map_err(|e| failed(&e))?;
    let raw = zstd::bulk::decompress(&comp, raw_len).map_err(|e| failed(&e))?;
    let (chunks, _) = raw.as_chunks::<8>();
    let mut iter = chunks.iter().map(|b| f64::from_le_bytes(*b));
    let mut mat = Matrix::new(width, width);
    for (i, row) in mat.rows_mut().enumerate() {
        for dst in row.iter_mut().take(i.saturating_add(1)) {
            *dst = iter.next().unwrap_or(0.0);
        }
    }
    Ok(mat)
}

/// Adds the products of the columns with each other; the lower half.
fn add_products(columns: &[&[f32]], out: &mut Matrix) {
    out.par_rows_mut()
        .zip(columns)
        .enumerate()
        .for_each(|(i, (row, own))| {
            vectorised(
                #[inline(always)]
                || {
                    for (x, other) in row.iter_mut().zip(columns).take(i.saturating_add(1)) {
                        *x += dot_wide(own, other);
                    }
                },
            );
        });
}
