//! People in folds, their genotypes, traits and covariates, for [`crate::analytics_ridge`].
//!
//! Values lie in slots: every fold starts a word of 64 bits, and slots without a person are 0.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use std::ops::Range;

use warptile_core::bits::numbers;

use crate::analytics::usize_to_f64;
use crate::analytics_dense::{Matrix, dot};
use crate::analytics_loco_memory::as_u64;
use crate::analytics_sites::SiteGenotypes;

const FOLDS: usize = 5;
/// Fewer people cannot be predicted from each other.
const MIN_SUBJECTS: usize = 50;
/// A covariate or site with less of its variation left after the covariates is not used.
pub(crate) const MIN_LEFT: f64 = 1e-6;

/// Which slot belongs to whom.
pub(crate) struct Folds {
    /// By subject; `None` for those who take no part.
    pub(crate) slots: Vec<Option<u32>>,
    /// Words of each fold.
    pub(crate) words: Vec<Range<usize>>,
    pub(crate) subjects: usize,
}

impl Folds {
    /// `None` with too few people.
    pub(crate) fn new(taking_part: &[bool]) -> Option<Self> {
        let subjects = taking_part.iter().filter(|part| **part).count();
        if subjects < MIN_SUBJECTS {
            return None;
        }
        let words_per_fold = subjects.div_ceil(FOLDS).div_ceil(64);
        // Neighbours, who are often relatives or have the same ancestry, are in different folds.
        let mut nth = 0_usize;
        let slots = taking_part.iter().map(|part| {
            let slot = (nth % FOLDS)
                .saturating_mul(words_per_fold)
                .saturating_mul(64)
                .saturating_add(nth / FOLDS);
            nth = nth.saturating_add(usize::from(*part));
            u32::try_from(slot).ok().filter(|_| *part)
        });
        let slots = slots.collect();
        let start = |fold: usize| fold.saturating_mul(words_per_fold);
        Some(Self {
            slots,
            words: (0..FOLDS)
                .map(|fold| start(fold)..start(fold.saturating_add(1)))
                .collect(),
            subjects,
        })
    }

    pub(crate) const fn subjects(&self) -> usize {
        self.subjects
    }

    pub(crate) fn n_words(&self) -> usize {
        self.words.last().map_or(0, |fold| fold.end)
    }

    pub(crate) fn n_slots(&self) -> usize {
        self.n_words().saturating_mul(64)
    }

    /// Slot of the `nth` participating subject (`0..self.subjects`).
    pub(crate) fn compact_slot(&self, nth: u32) -> Option<u32> {
        let nth = usize::try_from(nth).ok()?;
        if nth >= self.subjects {
            return None;
        }
        let words_per_fold = self.words.first().map_or(0, Range::len);
        let slot = (nth % FOLDS)
            .saturating_mul(words_per_fold)
            .saturating_mul(64)
            .saturating_add(nth / FOLDS);
        u32::try_from(slot).ok()
    }

    /// Slots of each fold.
    pub(crate) fn ranges(&self) -> impl Iterator<Item = Range<usize>> {
        let words = self.words.iter();
        words.map(|w| w.start.saturating_mul(64)..w.end.saturating_mul(64))
    }

    /// The subjects who take part, and their slots.
    pub(crate) fn members(&self) -> impl Iterator<Item = (usize, usize)> {
        let slots = self.slots.iter().enumerate();
        slots.filter_map(|(s, slot)| Some((s, usize::try_from((*slot)?).ok()?)))
    }

    /// Values by slot.
    fn arrange(&self, column: &[Option<f64>]) -> Vec<f64> {
        let mut out = vec![0.0; self.n_slots()];
        for (subject, slot) in self.members() {
            if let (Some(out), Some(Some(value))) = (out.get_mut(slot), column.get(subject)) {
                *out = *value;
            }
        }
        out
    }
}

/// Genotypes of a site for everybody who takes part, counted for the rarer allele.
#[derive(Clone)]
pub(crate) struct Variant {
    /// By word, people with one or two copies, with two copies, and, if there are any, without a
    /// genotype.
    planes: Vec<Vec<u64>>,
    missing: usize,
    /// Of those with a genotype.
    pub(crate) mean: f64,
}

impl Variant {
    /// `None` if nobody has a genotype.
    #[cfg(test)]
    pub(crate) fn new(
        folds: &Folds,
        carriers: &[(u32, u8)],
        without: impl Iterator<Item = u32>,
    ) -> Option<Self> {
        let mut planes = vec![vec![0_u64; folds.n_words()]; 3];
        let [any, two, missing] = planes.as_mut_slice() else {
            return None;
        };
        let slot = |subject: u32| {
            let slot = folds.slots.get(usize::try_from(subject).ok()?);
            slot.copied().flatten()
        };
        for &(subject, copies) in carriers {
            if let Some(slot) = slot(subject) {
                mark_slot(any, slot);
                if copies == 2 {
                    mark_slot(two, slot);
                }
            }
        }
        for slot in without.filter_map(slot) {
            mark_slot(missing, slot);
        }
        Self::finish(folds, planes)
    }

    /// Builds a [`Variant`] from a [`SiteGenotypes`] whose subject indices are the compact
    /// `0..folds.subjects()` participating subjects (supporting both carrier lists and bit planes).
    pub(crate) fn from_compact_site(folds: &Folds, site: &SiteGenotypes) -> Option<Self> {
        let mut planes = vec![vec![0_u64; folds.n_words()]; 3];
        let [any, two, missing] = planes.as_mut_slice() else {
            return None;
        };
        for &(subject, copies) in &site.carriers {
            if let Some(slot) = folds.compact_slot(subject) {
                mark_slot(any, slot);
                if copies == 2 {
                    mark_slot(two, slot);
                }
            }
        }
        let [one_plane, two_plane] = &site.planes;
        for subject in numbers(one_plane) {
            if let Some(slot) = folds.compact_slot(subject) {
                mark_slot(any, slot);
            }
        }
        for subject in numbers(two_plane) {
            if let Some(slot) = folds.compact_slot(subject) {
                mark_slot(any, slot);
                mark_slot(two, slot);
            }
        }
        let without = [&site.missing, &site.absent, &site.haploid, &site.star];
        for subject in without.into_iter().flatten().copied() {
            if let Some(slot) = folds.compact_slot(subject) {
                mark_slot(missing, slot);
            }
        }
        Self::finish(folds, planes)
    }

    fn finish(folds: &Folds, mut planes: Vec<Vec<u64>>) -> Option<Self> {
        let [any, two, missing] = planes.as_mut_slice() else {
            return None;
        };
        let mut counts = [0_u32; 3];
        for ((any, two), missing) in any.iter_mut().zip(two.iter_mut()).zip(missing.iter()) {
            (*any, *two) = (*any & !missing, *two & !missing);
            for (count, word) in counts.iter_mut().zip([*any, *two, *missing]) {
                *count = count.saturating_add(word.count_ones());
            }
        }
        let [n_any, n_two, n_missing] = counts.map(f64::from);
        let called = usize_to_f64(folds.subjects) - n_missing;
        if called <= 0.0 {
            return None;
        }
        let mut mean = (n_any + n_two) / called;
        if mean > 1.0 {
            // People without a copy have two of the other allele, and those with two have none.
            let mut everybody = vec![0_u64; folds.n_words()];
            for (_, slot) in folds.members() {
                mark_slot(&mut everybody, u32::try_from(slot).ok()?);
            }
            let words = any.iter_mut().zip(two.iter_mut());
            for (((any, two), missing), all) in words.zip(missing.iter()).zip(everybody) {
                let called = all & !missing;
                (*any, *two) = (called & !*two, called & !*any);
            }
            mean = 2.0 - mean;
        }
        if n_missing == 0.0 {
            planes.pop();
        }
        Some(Self {
            planes,
            missing: usize::try_from(counts.last().copied()?).ok()?,
            mean,
        })
    }

    /// Size of the genotypes.
    pub(crate) fn bytes(&self) -> u64 {
        let words: usize = self.planes.iter().map(Vec::len).sum();
        as_u64(words).saturating_mul(8)
    }

    pub(crate) const fn missing(&self) -> usize {
        self.missing
    }

    /// Copies of the rarer allele per person.
    pub(crate) const fn mean(&self) -> f64 {
        self.mean
    }

    pub(crate) fn plane(&self, nth: usize, words: &Range<usize>) -> &[u64] {
        let plane = self.planes.get(nth);
        plane.and_then(|p| p.get(words.clone())).unwrap_or_default()
    }

    /// Calls `add` with the slot and dosage of the people in `words` with an allele, and without a
    /// genotype. Slots count from the first of `words`.
    #[inline(always)]
    pub(crate) fn visit(&self, words: &Range<usize>, mut add: impl FnMut(usize, f64)) {
        #[inline(always)]
        fn bits(plane: &[u64], mut each: impl FnMut(usize)) {
            for (word, start) in plane.iter().zip((0_usize..).step_by(64)) {
                let mut left = *word;
                while left != 0 {
                    let bit = usize::try_from(left.trailing_zeros()).unwrap_or(0);
                    left &= left - 1;
                    each(start.saturating_add(bit));
                }
            }
        }
        bits(self.plane(0, words), |slot| add(slot, 1.0));
        bits(self.plane(1, words), |slot| add(slot, 1.0));
        bits(self.plane(2, words), |slot| add(slot, self.mean));
    }
}

/// People, their traits and covariates.
pub(crate) struct Cohort {
    pub(crate) folds: Folds,
    /// Per slot, the covariates, made orthonormal, and then the traits after the covariates, with a
    /// variance of 1 and 0 for those without a value.
    pub(crate) rows: Matrix,
    pub(crate) covariates: usize,
    /// Per trait, whom it is known for, by slot.
    pub(crate) known: Vec<Vec<bool>>,
    pub(crate) scales: Vec<f64>,
}

impl Cohort {
    pub(crate) fn new(
        folds: Folds,
        phenotypes: &[Vec<Option<f64>>],
        covariates: &[Vec<Option<f64>>],
    ) -> Self {
        let mut basis: Vec<Vec<f64>> = Vec::with_capacity(covariates.len().saturating_add(1));
        let ones = vec![Some(1.0); folds.slots.len()];
        for column in std::iter::once(&ones).chain(covariates) {
            let mut column = folds.arrange(column);
            let before = dot(&column, &column);
            // Twice, because the first round leaves rounding errors.
            for _ in 0..2 {
                remove(&mut column, &basis);
            }
            let left = dot(&column, &column);
            if left > MIN_LEFT * before {
                for x in &mut column {
                    *x /= left.sqrt();
                }
                basis.push(column);
            }
        }
        let covariates = basis.len();
        let mut columns = basis;
        let (mut known, mut scales) = (Vec::new(), Vec::new());
        for phenotype in phenotypes {
            let mut has = vec![false; folds.n_slots()];
            for (subject, slot) in folds.members() {
                if let Some(has) = has.get_mut(slot) {
                    *has = matches!(phenotype.get(subject), Some(Some(_)));
                }
            }
            let mut y = folds.arrange(phenotype);
            let n = usize_to_f64(has.iter().filter(|has| **has).count());
            let mean = y.iter().sum::<f64>() / n.max(1.0);
            for (y, _) in y.iter_mut().zip(&has).filter(|(_, has)| **has) {
                *y -= mean;
            }
            remove(&mut y, columns.get(..covariates).unwrap_or_default());
            for (y, _) in y.iter_mut().zip(&has).filter(|(_, has)| !**has) {
                *y = 0.0;
            }
            let deviation = (dot(&y, &y) / n.max(1.0)).sqrt();
            let scale = if deviation > 0.0 { deviation } else { 1.0 };
            for y in &mut y {
                *y /= scale;
            }
            columns.push(y);
            known.push(has);
            scales.push(scale);
        }
        let mut rows = Matrix::new(folds.n_slots(), columns.len());
        for (nth, row) in rows.rows_mut().enumerate() {
            for (value, column) in row.iter_mut().zip(&columns) {
                *value = column.get(nth).copied().unwrap_or(0.0);
            }
        }
        Self {
            folds,
            rows,
            covariates,
            known,
            scales,
        }
    }

    pub(crate) fn trait_values(&self, nth: usize) -> Vec<f64> {
        let column = self.covariates.saturating_add(nth);
        let rows = self.rows.rows();
        rows.map(|row| row.get(column).copied().unwrap_or(0.0))
            .collect()
    }
}

/// Removes what orthonormal columns explain.
fn remove(column: &mut [f64], basis: &[Vec<f64>]) {
    for other in basis {
        let along = dot(column, other);
        for (x, other) in column.iter_mut().zip(other) {
            *x -= along * other;
        }
    }
}

fn mark_slot(plane: &mut [u64], slot: u32) {
    let word = usize::try_from(slot / 64).ok();
    if let Some(word) = word.and_then(|word| plane.get_mut(word)) {
        *word |= 1 << (slot % 64);
    }
}
