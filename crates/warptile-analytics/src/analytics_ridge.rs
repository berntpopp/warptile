//! Ridge regressions in two steps for [`crate::analytics_loco`].
//!
//! 1. The sites of a chromosome are cut into blocks. Each block predicts every trait with several
//!    amounts of shrinkage. The products of two sites are counts of bits.
//! 2. These predictions are the predictors of a second regression, for each trait on its own.
//!
//! People are split into folds. What is predicted for a fold comes from fits to the others, so that a
//! trait never explains itself.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use std::borrow::Cow;
use std::ops::Range;

use rayon::prelude::*;
use warptile_core::CoreError;

use crate::analytics::usize_to_f64;
use crate::analytics_blocks::vectorised;
use crate::analytics_dense::{
    Matrix, dot, factorise, factorise_single, single, solve, solve_single, to_single,
};
use crate::analytics_folds::{Cohort, MIN_LEFT, Variant};
use crate::analytics_loco_memory::Plan;
use crate::analytics_ridge_combine::{Predicted, Predictions, second_step};

/// Sites of a block. The time of a fit grows with its square per site. With 512, strong effects were
/// tested with 3 % less power, because more predictions of the second step fit to noise. With 1,024,
/// all rows of a matrix share a few lines of the cache, and a fit takes twice as long.
pub(crate) const SITES_PER_BLOCK: usize = 1_000;
/// Shares of the variance that sites explain, one for each amount of shrinkage, as in REGENIE.
pub(crate) const SHARES: [f64; 5] = [0.01, 0.255, 0.5, 0.745, 0.99];
/// Largest condition number of a system that is solved with 7 digits.
const SINGLE_UP_TO: f64 = 262_144.0;
/// Words of people that are visited together, so that their sums stay in the cache.
const WORDS_AT_ONCE: usize = 4;

/// Shrinkage for predictors of variance 1 that explain each share of the variance together.
pub(crate) fn shrinkages(predictors: usize) -> [f64; SHARES.len()] {
    SHARES.map(|share| usize_to_f64(predictors) * (1.0 - share) / share)
}

/// Predicts every trait. `sites` has the number of sites of each contig, and `read` returns the
/// genotypes of some of them.
///
/// # Errors
/// Returns errors of `read` and of the temporary file.
pub(crate) fn predict<'a>(
    cohort: &Cohort,
    sites: &[usize],
    read: impl Fn(usize, &Range<usize>) -> Result<Cow<'a, [Variant]>, CoreError> + Sync,
    plan: Plan,
) -> Result<Vec<Predicted>, CoreError> {
    let shrinkages = shrinkages(sites.iter().sum());
    let mut blocks: Vec<(usize, Range<usize>)> = Vec::new();
    for (contig, &sites) in sites.iter().enumerate() {
        // Blocks of about the same size.
        let size = sites.div_ceil(sites.div_ceil(SITES_PER_BLOCK).max(1));
        let starts = (0..sites).step_by(size.max(1));
        blocks.extend(starts.map(|s| (contig, s..s.saturating_add(size).min(sites))));
    }
    let mut predictions = Predictions::new(cohort.folds.n_slots(), plan.to_file)?;
    let block_budget = plan.blocks.max(1);
    for some in blocks.chunks(block_budget) {
        // Each budgeted block covers 13 site matrices (12 excluding `lower`); share any unused
        // wave headroom across active blocks so concurrent solves stay within `plan.blocks`.
        let solve_chunk = block_budget
            .saturating_mul(13)
            .saturating_sub(some.len().saturating_mul(12))
            / some.len().max(1);
        let columns = some.par_iter().map(|(contig, wanted)| {
            let variants = read(*contig, wanted)?;
            Ok(vectorised(
                #[inline(always)]
                || first_step(cohort, &variants, &shrinkages, solve_chunk.max(1)),
            ))
        });
        let columns: Vec<Vec<f32>> = columns.collect::<Result<_, CoreError>>()?;
        for ((contig, _), columns) in some.iter().zip(columns) {
            predictions.push(*contig, columns)?;
        }
    }
    let traits: Vec<usize> = (0..cohort.scales.len()).collect();
    let mut out = Vec::with_capacity(traits.len());
    for some in traits.chunks(plan.traits.max(1)) {
        let some = some.par_iter();
        let some = some.map(|nth| second_step(cohort, &predictions, *nth, sites.len(), plan));
        out.extend(some.collect::<Result<Vec<_>, _>>()?);
    }
    Ok(out)
}

/// Products of the sites of a block in one fold.
struct Products {
    /// Of the sites with each other; the lower half.
    sites: Matrix,
    /// Per site, with the covariates and traits.
    rows: Matrix,
}

/// Predictions of all traits from a block of sites, see [`Predictions`].
#[inline(always)]
fn first_step(
    cohort: &Cohort,
    variants: &[Variant],
    shrinkages: &[f64],
    solve_chunk: usize,
) -> Vec<f32> {
    let folds = &cohort.folds;
    let (mut products, along) = products(cohort, variants);
    // Sites get a variance of 1. Those that the covariates explain are left out.
    let n = usize_to_f64(folds.subjects);
    let scales: Vec<f64> = (0..variants.len())
        .map(|i| {
            let value = |p: &Products| p.sites.get(i, i);
            let variance = products.iter().map(value).sum::<f64>() / n;
            if variance > MIN_LEFT {
                variance.sqrt().recip()
            } else {
                0.0
            }
        })
        .collect();
    let traits = cohort.scales.len();
    let width = traits.saturating_mul(shrinkages.len());
    let mut all = Products {
        sites: Matrix::new(variants.len(), variants.len()),
        rows: Matrix::new(variants.len(), traits),
    };
    for fold in &mut products {
        let rows = fold.sites.rows_mut().zip(fold.rows.rows_mut());
        let rows = rows.zip(all.sites.rows_mut().zip(all.rows.rows_mut()));
        for ((i, ((sites, rows), (all_sites, all_rows))), scale) in
            (1_usize..).zip(rows).zip(&scales)
        {
            for ((x, all), other) in sites.iter_mut().zip(all_sites).zip(&scales).take(i) {
                *x *= scale * other;
                *all += *x;
            }
            let rows = rows.iter_mut().skip(cohort.covariates);
            for (x, all) in rows.zip(all_rows) {
                *x *= scale;
                *all += *x;
            }
        }
    }
    let tasks: Vec<(&Products, f64)> = products
        .iter()
        .flat_map(|fold| shrinkages.iter().map(move |&s| (fold, s)))
        .collect();
    let solve_task = |&(fold, shrinkage): &(&Products, f64)| {
        let rights: Vec<Vec<f64>> = (0..traits)
            .map(|of| {
                let column = cohort.covariates.saturating_add(of);
                (0..variants.len())
                    .map(|i| all.rows.get(i, of) - fold.rows.get(i, column))
                    .collect()
            })
            .collect();
        vectorised(
            #[inline(always)]
            || effects_of_sites(&all.sites, &fold.sites, shrinkage, rights),
        )
    };
    let mut solved_all: Vec<Vec<Vec<f64>>> = Vec::with_capacity(tasks.len());
    for batch in tasks.chunks(solve_chunk.max(1)) {
        if batch.len() == 1 {
            solved_all.extend(batch.iter().map(solve_task));
        } else {
            solved_all.par_extend(batch.par_iter().map(solve_task));
        }
    }
    let mut out = vec![0_f32; width.saturating_mul(folds.n_slots())];
    for (fold_solved, words) in solved_all
        .chunks_exact(shrinkages.len().max(1))
        .zip(&folds.words)
    {
        // Per site and prediction, the effect of a copy.
        let mut effects = Matrix::new(variants.len(), width);
        for (nth, solved) in fold_solved.iter().enumerate() {
            for (of, solved) in solved.iter().enumerate() {
                let to = of.saturating_mul(shrinkages.len()).saturating_add(nth);
                for ((row, x), scale) in effects.rows_mut().zip(solved).zip(&scales) {
                    if let Some(out) = row.get_mut(to) {
                        *out = x * scale;
                    }
                }
            }
        }
        apply(cohort, variants, &effects, &along, words, &mut out);
    }
    out
}

/// Solves `(all - fold + shrinkage) x = right` for every one of `rights`.
#[inline(always)]
fn effects_of_sites(
    all: &Matrix,
    fold: &Matrix,
    shrinkage: f64,
    mut rights: Vec<Vec<f64>>,
) -> Vec<Vec<f64>> {
    let width = all.width();
    // The largest eigenvalue is at most the sum of all.
    let trace: f64 = (0..width).map(|i| all.get(i, i)).sum();
    if trace > SINGLE_UP_TO * shrinkage {
        let mut lower = all.minus(fold);
        lower.add_to_diagonal(shrinkage);
        factorise(lower.values_mut(), width);
        for right in &mut rights {
            solve(lower.values(), right);
        }
        return rights;
    }
    let values = all.values().iter().zip(fold.values());
    let mut lower: Vec<f32> = values.map(|(a, b)| single(a - b)).collect();
    let diagonal = lower.iter_mut().step_by(width.saturating_add(1));
    diagonal.for_each(|x| *x += single(shrinkage));
    factorise_single(&mut lower, width);
    let solved = rights.iter().map(|right| {
        let mut right = to_single(right);
        solve_single(&lower, &mut right);
        right.into_iter().map(f64::from).collect()
    });
    solved.collect()
}

/// Writes the predictions for the people in `words`. `along` are the products of the sites with the
/// covariates.
#[inline(always)]
fn apply(
    cohort: &Cohort,
    variants: &[Variant],
    effects: &Matrix,
    along: &Matrix,
    words: &Range<usize>,
    out: &mut [f32],
) {
    let width = effects.width();
    // What an average person has, and what the covariates explain of the genotypes.
    let mut constant = vec![0.0; width];
    let mut explained = Matrix::new(cohort.covariates, width);
    for ((variant, effects), along) in variants.iter().zip(effects.rows()).zip(along.rows()) {
        for (sum, effect) in constant.iter_mut().zip(effects) {
            *sum += variant.mean * effect;
        }
        for (row, along) in explained.rows_mut().zip(along) {
            for (sum, effect) in row.iter_mut().zip(effects) {
                *sum += along * effect;
            }
        }
    }
    let effects = to_single(effects.values());
    let slots = cohort.folds.n_slots();
    let mut sums = vec![0_f32; width.saturating_mul(WORDS_AT_ONCE.saturating_mul(64))];
    for start in words.clone().step_by(WORDS_AT_ONCE) {
        let part = start..start.saturating_add(WORDS_AT_ONCE).min(words.end);
        sums.fill(0.0);
        for (variant, effects) in variants.iter().zip(effects.chunks_exact(width.max(1))) {
            variant.visit(&part, |slot, dosage| {
                let dosage = single(dosage);
                let from = slot.saturating_mul(width);
                let row = sums.get_mut(from..from.saturating_add(width));
                for (sum, effect) in row.into_iter().flatten().zip(effects) {
                    *sum += dosage * effect;
                }
            });
        }
        let first = start.saturating_mul(64);
        let rows = cohort.rows.rows().skip(first);
        let people = part.len().saturating_mul(64);
        for ((slot, row), sums) in (first..)
            .zip(rows)
            .zip(sums.chunks(width.max(1)))
            .take(people)
        {
            let covariates = row.get(..cohort.covariates).unwrap_or_default();
            // The intercept is 0 in slots without a person.
            if covariates.first().is_none_or(|x| *x == 0.0) {
                continue;
            }
            for (nth, (sum, constant)) in sums.iter().zip(&constant).enumerate() {
                let rows = explained.rows().zip(covariates);
                let explained: f64 = rows
                    .map(|(row, x)| x * row.get(nth).copied().unwrap_or(0.0))
                    .sum();
                let to = nth.saturating_mul(slots).saturating_add(slot);
                if let Some(out) = out.get_mut(to) {
                    *out = single(f64::from(*sum) - constant - explained);
                }
            }
        }
    }
}

/// Products in every fold after the covariates are removed, and those of the sites with the
/// covariates over all folds.
#[inline(always)]
fn products(cohort: &Cohort, variants: &[Variant]) -> (Vec<Products>, Matrix) {
    let covariates = cohort.covariates;
    let width = cohort.rows.width();
    let mut out: Vec<Products> = cohort
        .folds
        .words
        .par_iter()
        .map(|words| {
            vectorised(
                #[inline(always)]
                || {
                    let mut rows = Matrix::new(variants.len(), width);
                    let first = words.start.saturating_mul(64);
                    let mut all = vec![0.0; width];
                    let people = words.len().saturating_mul(64);
                    for row in cohort.rows.rows().skip(first).take(people) {
                        for (sum, x) in all.iter_mut().zip(row) {
                            *sum += x;
                        }
                    }
                    for start in words.clone().step_by(WORDS_AT_ONCE) {
                        let part = start..start.saturating_add(WORDS_AT_ONCE).min(words.end);
                        let first = start.saturating_mul(64);
                        for (variant, sums) in variants.iter().zip(rows.rows_mut()) {
                            variant.visit(&part, |slot, dosage| {
                                let row = cohort.rows.row(first.saturating_add(slot));
                                for (sum, x) in sums.iter_mut().zip(row) {
                                    *sum += dosage * x;
                                }
                            });
                        }
                    }
                    for (variant, sums) in variants.iter().zip(rows.rows_mut()) {
                        for (sum, all) in sums.iter_mut().zip(&all) {
                            *sum -= variant.mean * all;
                        }
                    }
                    Products {
                        sites: shared(cohort, variants, words),
                        rows,
                    }
                },
            )
        })
        .collect();
    let mut along = Matrix::new(variants.len(), covariates);
    for fold in &out {
        for (all, sums) in along.rows_mut().zip(fold.rows.rows()) {
            for (all, sum) in all.iter_mut().zip(sums) {
                *all += sum;
            }
        }
    }
    for (fold, slots) in out.iter_mut().zip(cohort.folds.ranges()) {
        // Products of the covariates with each other and with the traits.
        let mut own = Matrix::new(covariates, width);
        for row in cohort.rows.rows().skip(slots.start).take(slots.len()) {
            for (sums, x) in own.rows_mut().zip(row) {
                for (sum, other) in sums.iter_mut().zip(row) {
                    *sum += x * other;
                }
            }
        }
        // Sites less what the covariates explain: G - Q U'. Half of the last of the four products of
        // two such differences goes to each of the two before it.
        let mut half = Matrix::new(variants.len(), covariates);
        let rows = fold.rows.rows_mut().zip(along.rows()).zip(half.rows_mut());
        for ((row, along), half) in rows {
            for (nth, x) in row.iter_mut().enumerate() {
                let explained = along.iter().zip(own.rows());
                let explained: f64 = explained
                    .map(|(u, own)| u * own.get(nth).copied().unwrap_or(0.0))
                    .sum();
                if let Some(half) = half.get_mut(nth) {
                    *half = *x - 0.5 * explained;
                }
                *x -= explained;
            }
        }
        for (i, row) in fold.sites.rows_mut().enumerate() {
            let (own, own_half) = (along.row(i), half.row(i));
            let others = along.rows().zip(half.rows());
            for (x, (other, other_half)) in row.iter_mut().zip(others).take(i.saturating_add(1)) {
                *x -= dot(own_half, other) + dot(own, other_half);
            }
        }
    }
    (out, along)
}

/// Products of the centred sites with each other for the people in `words`, from counts of bits. A
/// person without a genotype adds nothing.
#[inline(always)]
fn shared(cohort: &Cohort, variants: &[Variant], words: &Range<usize>) -> Matrix {
    #[inline(always)]
    fn count(a: &[u64], b: &[u64]) -> u64 {
        let words = a.iter().zip(b);
        words.map(|(a, b)| u64::from((a & b).count_ones())).sum()
    }
    #[inline(always)]
    fn copies(a: [&[u64]; 2], b: [&[u64]; 2]) -> u64 {
        let [any, two] = a;
        let [other_any, other_two] = b;
        let words = any.iter().zip(two).zip(other_any.iter().zip(other_two));
        let words = words.map(|((any, two), (other_any, other_two))| {
            u64::from((any & other_any).count_ones())
                + u64::from((any & other_two).count_ones())
                + u64::from((two & other_any).count_ones())
                + u64::from((two & other_two).count_ones())
        });
        words.sum()
    }
    let number = |count: u64| f64::from(u32::try_from(count).unwrap_or(u32::MAX));
    let intercept = |row: &[f64]| row.first().is_some_and(|x| *x != 0.0);
    let slots = words.start.saturating_mul(64);
    let people = cohort.rows.rows().skip(slots);
    let people = people.take(words.len().saturating_mul(64));
    let people = usize_to_f64(people.filter(|row| intercept(row)).count());
    let planes = |v: &Variant| [0, 1].map(|nth| v.plane(nth, words).to_vec());
    let planes: Vec<[Vec<u64>; 2]> = variants.iter().map(planes).collect();
    // Copies and missing genotypes of each site.
    let totals: Vec<(f64, f64)> = variants
        .iter()
        .map(|v| {
            let own = |nth| number(count(v.plane(nth, words), v.plane(nth, words)));
            (own(0) + own(1), own(2))
        })
        .collect();
    let mut out = Matrix::new(variants.len(), variants.len());
    let sites = || variants.iter().zip(&planes).zip(&totals);
    out.par_rows_mut()
        .enumerate()
        .zip(variants.par_iter().zip(&planes).zip(&totals))
        .for_each(|((idx, row), ((v, [any, two]), &(sum, gone)))| {
            let i = idx.saturating_add(1);
            vectorised(
                #[inline(always)]
                || {
                    for (x, ((o, [other_any, other_two]), &(other_sum, other_gone))) in
                        row.iter_mut().zip(sites()).take(i)
                    {
                        let both = number(copies([any, two], [other_any, other_two]));
                        let (mut own, mut other, mut called) =
                            (sum, other_sum, people - gone - other_gone);
                        if other_gone > 0.0 {
                            let missing = o.plane(2, words);
                            own -= number(count(any, missing) + count(two, missing));
                            called += number(count(v.plane(2, words), missing));
                        }
                        if gone > 0.0 {
                            let missing = v.plane(2, words);
                            other -= number(count(other_any, missing) + count(other_two, missing));
                        }
                        *x = both - v.mean * other - o.mean * own + v.mean * o.mean * called;
                    }
                },
            );
        });
    out
}

#[cfg(test)]
#[path = "analytics_ridge_tests.rs"]
mod tests;
