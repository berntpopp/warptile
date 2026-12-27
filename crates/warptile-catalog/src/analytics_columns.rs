//! Sums of the columns of a table over the subjects with an allele.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use fearless_simd::{Simd, SimdBase as _, SimdFrom as _, f64x8};

use crate::analytics_blocks::with_vectors;
use crate::analytics_planes::{Plane, Planes};

/// Values of a subject that are added to their sums at once.
type Columns = [f64; 8];

/// Groups of eight columns that are summed at once. Their sums have to fit into the registers.
const MOST_GROUPS: usize = 6;

/// A table with the values of a subject side by side, filled up with zeros to whole [`Columns`].
pub(crate) struct Rows {
    values: Vec<Columns>,
    /// Groups of columns.
    per_subject: usize,
}

impl Rows {
    pub(crate) fn new(subjects: usize, width: usize) -> Self {
        let per_subject = width.div_ceil(Columns::default().len());
        Self {
            values: vec![Columns::default(); subjects.saturating_mul(per_subject)],
            per_subject,
        }
    }

    pub(crate) fn set(&mut self, subject: usize, column: usize, value: f64) {
        let width = self.per_subject.saturating_mul(Columns::default().len());
        let at = subject.saturating_mul(width).saturating_add(column);
        if let Some(slot) = self.values.as_flattened_mut().get_mut(at) {
            *slot = value;
        }
    }

    pub(crate) fn of(&self, subject: usize) -> Option<&[f64]> {
        let first = subject.checked_mul(self.per_subject)?;
        let row = self.values.get(first..)?.get(..self.per_subject)?;
        Some(row.as_flattened())
    }

    /// Per column, the sum over the subjects of `mask` with another dosage than `common`, each times the
    /// difference.
    pub(crate) fn weighted_sums(&self, planes: &Planes, mask: &Plane, common: f64) -> Vec<Columns> {
        let mut out = vec![Columns::default(); self.per_subject];
        for (first, out) in (0..).step_by(MOST_GROUPS).zip(out.chunks_mut(MOST_GROUPS)) {
            let words = planes.words(mask, common);
            with_vectors!(simd => self.add_groups(simd, first, words, common, out));
        }
        out
    }

    /// Adds to `out` the groups of columns from `first` on.
    #[inline(always)]
    fn add_groups<S: Simd>(
        &self,
        simd: S,
        first: usize,
        words: impl Iterator<Item = (u64, u64, u64)>,
        common: f64,
        out: &mut [Columns],
    ) {
        match out.len() {
            1 => self.add_columns::<S, 1>(simd, first, words, common, out),
            2 => self.add_columns::<S, 2>(simd, first, words, common, out),
            3 => self.add_columns::<S, 3>(simd, first, words, common, out),
            4 => self.add_columns::<S, 4>(simd, first, words, common, out),
            5 => self.add_columns::<S, 5>(simd, first, words, common, out),
            _ => self.add_columns::<S, MOST_GROUPS>(simd, first, words, common, out),
        }
    }

    #[inline(always)]
    fn add_columns<S: Simd, const GROUPS: usize>(
        &self,
        simd: S,
        first: usize,
        words: impl Iterator<Item = (u64, u64, u64)>,
        common: f64,
        out: &mut [Columns],
    ) {
        let differences = [0.0, 1.0, 2.0, 0.0].map(|copies| copies - common);
        let mut sums = [f64x8::splat(simd, 0.0); GROUPS];
        for (start, (mut left, two, one)) in (0_usize..).step_by(64).zip(words) {
            while left != 0 {
                let bit = left.trailing_zeros();
                left &= left - 1;
                let copies = (one >> bit & 1) + 2 * (two >> bit & 1);
                let copies = usize::try_from(copies).unwrap_or(0);
                let x = differences.get(copies).copied().unwrap_or(0.0);
                let subject = start.saturating_add(usize::try_from(bit).unwrap_or(0));
                let at = subject.saturating_mul(self.per_subject);
                let row = self.values.get(at.saturating_add(first)..);
                if let Some(row) = row.and_then(<[Columns]>::first_chunk::<GROUPS>) {
                    for (sum, columns) in sums.iter_mut().zip(row) {
                        *sum += f64x8::simd_from(simd, *columns) * x;
                    }
                }
            }
        }
        for (out, sum) in out.iter_mut().zip(sums) {
            *out = sum.into();
        }
    }
}
