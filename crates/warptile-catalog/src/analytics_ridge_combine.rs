//! The second step of [`crate::analytics_ridge`]: combines the predictions of all blocks.

use std::borrow::Cow;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom, Write};
use std::ops::Range;
use std::sync::Mutex;

use rayon::prelude::*;
use warptile_core::CoreError;

use crate::analytics::usize_to_f64;
use crate::analytics_blocks::vectorised;
use crate::analytics_dense::{Matrix, dot, dot_wide, factorise, single, solve, to_single};
use crate::analytics_folds::Cohort;
use crate::analytics_loco_memory::{Plan, as_u64};
use crate::analytics_ridge::{SHARES, shrinkages};

/// Slots that are read at once.
pub(crate) const SLOTS_AT_ONCE: usize = 16_384;
/// Slots of all predictors that stay in the cache while products are added.
const SLOTS_IN_CACHE: usize = 1_024;

/// Prediction of a trait.
pub(crate) struct Predicted {
    pub(crate) explained: f64,
    /// By contig and subject.
    pub(crate) parts: Vec<Vec<f32>>,
}

/// Predictions of the first step. A block has a column for each trait and shrinkage, with a value for
/// each slot.
pub(crate) struct Predictions {
    slots: usize,
    /// By block, its contig.
    contigs: Vec<usize>,
    values: Values,
}

enum Values {
    Memory(Vec<Vec<f32>>),
    /// One block after the other.
    File(Mutex<File>),
}

fn failed(error: &std::io::Error) -> CoreError {
    CoreError::Codec(format!(
        "predictions of the blocks do not go through a file in {}: {error}",
        std::env::temp_dir().display()
    ))
}

impl Predictions {
    pub(crate) fn new(slots: usize, to_file: bool) -> Result<Self, CoreError> {
        let values = if to_file {
            // It has no name and goes away with the process.
            let file = tempfile::tempfile().map_err(|e| failed(&e))?;
            Values::File(Mutex::new(file))
        } else {
            Values::Memory(Vec::new())
        };
        Ok(Self {
            slots,
            contigs: Vec::new(),
            values,
        })
    }

    /// Adds the columns of a block of sites.
    pub(crate) fn push(&mut self, contig: usize, columns: Vec<f32>) -> Result<(), CoreError> {
        self.contigs.push(contig);
        match &mut self.values {
            Values::Memory(blocks) => blocks.push(columns),
            Values::File(file) => {
                let file = file.get_mut().map_err(|_| poisoned())?;
                let mut bytes = Vec::with_capacity(SLOTS_AT_ONCE.saturating_mul(4));
                for values in columns.chunks(SLOTS_AT_ONCE) {
                    bytes.clear();
                    bytes.extend(values.iter().flat_map(|x| x.to_le_bytes()));
                    file.write_all(&bytes).map_err(|e| failed(&e))?;
                }
            }
        }
        Ok(())
    }

    fn in_file(&self) -> bool {
        matches!(self.values, Values::File(_))
    }

    /// Contigs of the predictors of a trait.
    fn predictors(&self) -> Vec<usize> {
        let contigs = self.contigs.iter();
        contigs.flat_map(|c| SHARES.map(|_| *c)).collect()
    }

    /// Slots `range` of the predictors of a trait. `traits` is the number of all.
    fn read(
        &self,
        (nth, traits): (usize, usize),
        range: &Range<usize>,
    ) -> Result<Vec<Cow<'_, [f32]>>, CoreError> {
        let shares = SHARES.len();
        let starts = (0..shares).map(|share| {
            let column = nth.saturating_mul(shares).saturating_add(share);
            column
                .saturating_mul(self.slots)
                .saturating_add(range.start)
        });
        let mut out = Vec::with_capacity(self.contigs.len().saturating_mul(shares));
        match &self.values {
            Values::Memory(blocks) => {
                for block in blocks {
                    out.extend(starts.clone().map(|start| {
                        let values = block.get(start..start.saturating_add(range.len()));
                        Cow::Borrowed(values.unwrap_or_default())
                    }));
                }
            }
            Values::File(file) => {
                let mut file = file.lock().map_err(|_| poisoned())?;
                let block = traits.saturating_mul(shares).saturating_mul(self.slots);
                let mut bytes = vec![0_u8; range.len().saturating_mul(4)];
                for before in 0..self.contigs.len() {
                    for start in starts.clone() {
                        let at = before.saturating_mul(block).saturating_add(start);
                        let at = SeekFrom::Start(as_u64(at).saturating_mul(4));
                        file.seek(at).map_err(|e| failed(&e))?;
                        file.read_exact(&mut bytes).map_err(|e| failed(&e))?;
                        let (values, _) = bytes.as_chunks::<4>();
                        let values = values.iter().map(|x| f32::from_le_bytes(*x));
                        out.push(Cow::Owned(values.collect()));
                    }
                }
            }
        }
        Ok(out)
    }
}

fn poisoned() -> CoreError {
    CoreError::Codec("another thread stopped while it read predictions".to_owned())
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
    let of = (nth, cohort.scales.len());
    let y = cohort.trait_values(nth);
    let known = cohort.known.get(nth).map_or(&[][..], Vec::as_slice);
    let effects = combine(cohort, predictions, nth, &y, plan.fits)?;

    let ranges: Vec<Range<usize>> = folds.ranges().collect();
    let min_len = if predictions.in_file() {
        ranges.len()
    } else {
        1
    };
    let left = unexplained(predictions, of, &y, known, &effects, &ranges)?;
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
                let columns = predictions.read(of, &piece)?;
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
    of: (usize, usize),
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
                let columns = predictions.read(of, &piece)?;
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

/// Effects of the predictors on a trait, fitted to the other folds.
fn combine(
    cohort: &Cohort,
    predictions: &Predictions,
    nth: usize,
    y: &[f64],
    fits: usize,
) -> Result<Effects, CoreError> {
    let y = to_single(y);
    let of = (nth, cohort.scales.len());
    let predictors = predictions.predictors().len();
    let width = predictors.saturating_add(1);
    let ranges: Vec<Range<usize>> = cohort.folds.ranges().collect();
    // Per fold, the products of the predictors and, in the last row, of the trait.
    let products = ranges
        .par_iter()
        // Only one fold at a time has values from a file in memory.
        .with_min_len(if predictions.in_file() {
            ranges.len()
        } else {
            1
        })
        .map(|range| {
            let mut out = Matrix::new(width, width);
            for piece in pieces(range) {
                let mut columns = predictions.read(of, &piece)?;
                columns.push(Cow::Borrowed(y.get(piece.clone()).unwrap_or_default()));
                for start in (0..piece.len()).step_by(SLOTS_IN_CACHE) {
                    let end = start.saturating_add(SLOTS_IN_CACHE).min(piece.len());
                    let some = columns
                        .iter()
                        .map(|x| x.get(start..end).unwrap_or_default());
                    add_products(&some.collect::<Vec<_>>(), &mut out);
                }
            }
            Ok(out)
        });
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
    let fit = |(shrinkage, own): (f64, &Matrix)| -> Vec<f64> {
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
        let effects = right.iter().zip(&scales);
        effects.map(|(x, scale)| x * scale).collect()
    };
    let all = shrinkages(predictors).into_iter();
    let all: Vec<(f64, &Matrix)> = all
        .flat_map(|s| products.iter().map(move |p| (s, p)))
        .collect();
    let mut effects = Vec::with_capacity(all.len());
    for some in all.chunks(fits.max(1)) {
        effects.par_extend(some.par_iter().map(|one| fit(*one)));
    }
    let effects = effects.chunks(products.len().max(1));
    Ok(effects.map(<[_]>::to_vec).collect())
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
