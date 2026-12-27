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

use std::ops::Range;

use rayon::prelude::*;
use warptile_core::ContigId;

use crate::analytics::usize_to_f64;
use crate::analytics_blocks::vectorised;
use crate::analytics_dense::{Matrix, dot, dot_single, factorise, single, solve, to_single};
use crate::analytics_folds::{Cohort, MIN_LEFT, Variant};

/// Sites of a block. The time of a fit grows with its square per site.
const SITES_PER_BLOCK: usize = 512;
/// Shares of the variance that sites explain, one for each amount of shrinkage, as in REGENIE.
const SHARES: [f64; 5] = [0.01, 0.255, 0.5, 0.745, 0.99];
/// Words of people that are visited together, so that their sums stay in the cache.
const WORDS_AT_ONCE: usize = 4;

/// Shrinkage for predictors of variance 1 that explain each share of the variance together.
fn shrinkages(predictors: usize) -> [f64; SHARES.len()] {
    SHARES.map(|share| usize_to_f64(predictors) * (1.0 - share) / share)
}

/// Prediction of a trait.
pub(crate) struct Predicted {
    pub(crate) explained: f64,
    /// By contig and subject.
    pub(crate) parts: Vec<Vec<f32>>,
}

/// Predictions of a block of sites.
struct FromBlock {
    /// Number of the contig.
    contig: usize,
    /// Per trait and shrinkage, the values by slot.
    columns: Vec<f32>,
}

/// Predicts every trait from the sites of each contig.
pub(crate) fn predict(cohort: &Cohort, sites: &[(ContigId, Vec<Variant>)]) -> Vec<Predicted> {
    let all: usize = sites.iter().map(|(_, variants)| variants.len()).sum();
    let blocks: Vec<(usize, &[Variant])> = sites
        .iter()
        .enumerate()
        .flat_map(|(contig, (_, variants))| {
            // Blocks of about the same size.
            let blocks = variants.len().div_ceil(SITES_PER_BLOCK).max(1);
            let size = variants.len().div_ceil(blocks).max(1);
            variants.chunks(size).map(move |block| (contig, block))
        })
        .collect();
    let blocks: Vec<FromBlock> = blocks
        .par_iter()
        .map(|&(contig, variants)| FromBlock {
            contig,
            columns: vectorised(
                #[inline(always)]
                || first_step(cohort, variants, &shrinkages(all)),
            ),
        })
        .collect();
    (0..cohort.scales.len())
        .into_par_iter()
        .map(|nth| second_step(cohort, &blocks, nth, sites.len()))
        .collect()
}

/// Products of the sites of a block in one fold.
struct Products {
    /// Of the sites with each other; the lower half.
    sites: Matrix,
    /// Per site, with the covariates and traits.
    rows: Matrix,
}

/// Predictions of all traits from a block of sites, see [`FromBlock::columns`].
#[inline(always)]
fn first_step(cohort: &Cohort, variants: &[Variant], shrinkages: &[f64]) -> Vec<f32> {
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
    let mut out = vec![0_f32; width.saturating_mul(folds.n_slots())];
    for (fold, words) in products.iter().zip(&folds.words) {
        // Per site and prediction, the effect of a copy.
        let mut effects = Matrix::new(variants.len(), width);
        for (nth, shrinkage) in shrinkages.iter().enumerate() {
            let mut lower = all.sites.minus(&fold.sites);
            lower.add_to_diagonal(*shrinkage);
            factorise(&mut lower);
            for of in 0..traits {
                let column = cohort.covariates.saturating_add(of);
                let rows = 0..variants.len();
                let mut right: Vec<f64> = rows
                    .map(|i| all.rows.get(i, of) - fold.rows.get(i, column))
                    .collect();
                solve(&lower, &mut right);
                let to = of.saturating_mul(shrinkages.len()).saturating_add(nth);
                for ((row, x), scale) in effects.rows_mut().zip(right).zip(&scales) {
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
    let mut out: Vec<Products> = Vec::with_capacity(cohort.folds.words.len());
    let mut along = Matrix::new(variants.len(), covariates);
    for words in &cohort.folds.words {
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
        for (all, sums) in along.rows_mut().zip(rows.rows()) {
            for (all, sum) in all.iter_mut().zip(sums) {
                *all += sum;
            }
        }
        out.push(Products {
            sites: shared(cohort, variants, words),
            rows,
        });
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
    for ((i, row), ((v, [any, two]), &(sum, gone))) in (1_usize..).zip(out.rows_mut()).zip(sites())
    {
        for (x, ((o, [other_any, other_two]), &(other_sum, other_gone))) in
            row.iter_mut().zip(sites()).take(i)
        {
            let both = number(copies([any, two], [other_any, other_two]));
            let (mut own, mut other, mut called) = (sum, other_sum, people - gone - other_gone);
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
    }
    out
}

/// Predictors of the second step, by slot, and the contigs they come from.
type Predictors<'a> = Vec<(usize, &'a [f32])>;

/// Combines the blocks for one trait.
fn second_step(cohort: &Cohort, blocks: &[FromBlock], nth: usize, contigs: usize) -> Predicted {
    let folds = &cohort.folds;
    let slots = folds.n_slots();
    let first = nth.saturating_mul(SHARES.len());
    let mut predictors: Predictors<'_> = Vec::new();
    for block in blocks {
        let own = block.columns.chunks_exact(slots);
        let own = own.skip(first).take(SHARES.len());
        predictors.extend(own.map(|column| (block.contig, column)));
    }
    let y = cohort.trait_values(nth);
    let known = cohort.known.get(nth).map_or(&[][..], Vec::as_slice);
    let effects = combine(cohort, &predictors, &y);
    let predictions = effects.iter().map(|effects| {
        let mut parts = vec![vec![0.0_f64; slots]; contigs];
        for (effects, range) in effects.iter().zip(folds.ranges()) {
            for ((contig, column), effect) in predictors.iter().zip(effects) {
                let sums = parts
                    .get_mut(*contig)
                    .and_then(|p| p.get_mut(range.clone()));
                let column = column.get(range.clone()).unwrap_or_default();
                for (sum, x) in sums.into_iter().flatten().zip(column) {
                    *sum += effect * f64::from(*x);
                }
            }
        }
        let mut whole = vec![0.0; slots];
        for part in &parts {
            for (sum, x) in whole.iter_mut().zip(part) {
                *sum += x;
            }
        }
        let values = y.iter().zip(&whole).zip(known);
        let values = values.filter(|(_, known)| **known);
        let left: f64 = values.map(|((y, x), _)| (y - x) * (y - x)).sum();
        (left, parts)
    });
    let best = predictions.min_by(|a, b| a.0.total_cmp(&b.0));
    let (left, parts) = best.unwrap_or_default();
    let parts = parts.iter().map(|part| {
        let part = to_single(part);
        let mut out = vec![f32::NAN; folds.slots.len()];
        for (subject, slot) in folds.members() {
            if let (Some(out), Some(x)) = (out.get_mut(subject), part.get(slot)) {
                *out = *x;
            }
        }
        out
    });
    Predicted {
        explained: 1.0 - left / dot(&y, &y).max(f64::MIN_POSITIVE),
        parts: parts.collect(),
    }
}

/// Effects of the predictors on a trait by shrinkage and fold, fitted to the other folds.
fn combine(cohort: &Cohort, predictors: &Predictors<'_>, y: &[f64]) -> Vec<Vec<Vec<f64>>> {
    let y = to_single(y);
    let columns = predictors.iter().map(|(_, column)| *column);
    let columns: Vec<&[f32]> = columns.chain([y.as_slice()]).collect();
    let ranges: Vec<Range<usize>> = cohort.folds.ranges().collect();
    // Per fold, the products of the predictors and, in the last row, of the trait.
    let mut products: Vec<Matrix> = ranges
        .par_iter()
        .map(|range| products_of_columns(&columns, range))
        .collect();
    let n = usize_to_f64(cohort.folds.subjects);
    let scale = |i| {
        let variance = products.iter().map(|p| p.get(i, i)).sum::<f64>() / n;
        if variance > 0.0 {
            variance.sqrt().recip()
        } else {
            0.0
        }
    };
    let scales: Vec<f64> = (0..predictors.len()).map(scale).chain([1.0]).collect();
    let mut sum = Matrix::new(columns.len(), columns.len());
    for fold in &mut products {
        for ((row, sums), scale) in fold.rows_mut().zip(sum.rows_mut()).zip(&scales) {
            for ((x, sum), other) in row.iter_mut().zip(sums).zip(&scales) {
                *x *= scale * other;
                *sum += *x;
            }
        }
    }
    let fit = |shrinkage: f64, own: &Matrix| -> Vec<f64> {
        let mut lower = sum.minus(own);
        let mut right = lower.row(predictors.len()).to_vec();
        right.truncate(predictors.len());
        lower.truncate(predictors.len());
        lower.add_to_diagonal(shrinkage);
        vectorised(
            #[inline(always)]
            || {
                factorise(&mut lower);
                solve(&lower, &mut right);
            },
        );
        let effects = right.iter().zip(&scales);
        effects.map(|(x, scale)| x * scale).collect()
    };
    shrinkages(predictors.len())
        .par_iter()
        .map(|shrinkage| {
            products
                .par_iter()
                .map(|own| fit(*shrinkage, own))
                .collect()
        })
        .collect()
}

/// Products of the columns with each other for the slots of `range`; the lower half.
fn products_of_columns(columns: &[&[f32]], range: &Range<usize>) -> Matrix {
    let parts = columns.iter().map(|column| column.get(range.clone()));
    let parts: Vec<&[f32]> = parts.map(Option::unwrap_or_default).collect();
    let mut out = Matrix::new(columns.len(), columns.len());
    out.par_rows_mut()
        .zip(&parts)
        .enumerate()
        .for_each(|(i, (row, own))| {
            vectorised(
                #[inline(always)]
                || {
                    for (x, other) in row.iter_mut().zip(&parts).take(i.saturating_add(1)) {
                        *x = f64::from(dot_single(own, other));
                    }
                },
            );
        });
    out
}

#[cfg(test)]
#[path = "analytics_ridge_tests.rs"]
mod tests;
