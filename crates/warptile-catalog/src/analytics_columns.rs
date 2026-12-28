//! Sums of the columns of a table over the subjects with an allele.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use fearless_simd::{Simd, SimdFrom as _, f64x8};

use crate::analytics_blocks::with_vectors;
use crate::analytics_planes::{Plane, Planes};

/// Values of a subject that are added to their sums at once.
type Columns = [f64; 8];

/// Groups of eight columns that are summed at once. Their sums have to fit into the registers.
const MOST_GROUPS: usize = 6;

/// Groups of 64 [`Columns`] that all sites visit before the next ones. They fit into the first cache.
const MOST_NEAR: usize = 8;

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

    /// Per site and column, the sum over the subjects of `mask` with another dosage than the common one, each
    /// times the difference. Every site has its own common dosage.
    ///
    /// All sites visit a few subjects before the next ones follow, so that the table is read from memory
    /// only once. Each sum still adds its subjects in ascending order.
    pub(crate) fn weighted_sums(
        &self,
        sites: &[(&Planes<'_>, f64)],
        mask: &Plane,
    ) -> Vec<Vec<Columns>> {
        let mut out = vec![vec![Columns::default(); self.per_subject]; sites.len()];
        for first in (0..self.per_subject).step_by(MOST_GROUPS) {
            let left = self.per_subject.saturating_sub(first);
            with_vectors!(simd => match left {
                1 => self.add_columns::<_, 1>(simd, first, sites, mask, &mut out),
                2 => self.add_columns::<_, 2>(simd, first, sites, mask, &mut out),
                3 => self.add_columns::<_, 3>(simd, first, sites, mask, &mut out),
                4 => self.add_columns::<_, 4>(simd, first, sites, mask, &mut out),
                5 => self.add_columns::<_, 5>(simd, first, sites, mask, &mut out),
                _ => self.add_columns::<_, MOST_GROUPS>(simd, first, sites, mask, &mut out),
            });
        }
        out
    }

    /// Adds to `out` the groups of columns from `first` on.
    #[inline(always)]
    fn add_columns<S: Simd, const GROUPS: usize>(
        &self,
        simd: S,
        first: usize,
        sites: &[(&Planes<'_>, f64)],
        mask: &Plane,
        out: &mut [Vec<Columns>],
    ) {
        let step = (MOST_NEAR / self.per_subject.max(1)).max(1);
        let mut words = Vec::with_capacity(sites.len());
        for (planes, common) in sites {
            words.push(planes.words(mask, *common));
        }
        let starts = (0_usize..).step_by(64);
        for (start, _) in starts.zip(mask).step_by(step) {
            for ((words, (_, common)), out) in words.iter_mut().zip(sites).zip(&mut *out) {
                let Some(out) = out.get_mut(first..).and_then(<[Columns]>::first_chunk_mut) else {
                    continue;
                };
                self.add_subjects::<S, GROUPS>(simd, first, start, words.take(step), *common, out);
            }
        }
    }

    /// Adds the subjects of `words`, the first of which is `start`.
    #[inline(always)]
    fn add_subjects<S: Simd, const GROUPS: usize>(
        &self,
        simd: S,
        first: usize,
        start: usize,
        words: impl Iterator<Item = (u64, u64, u64)>,
        common: f64,
        out: &mut [Columns; GROUPS],
    ) {
        let differences = [0.0, 1.0, 2.0, 0.0].map(|copies| copies - common);
        let mut sums = out.map(|sum| f64x8::simd_from(simd, sum));
        for (start, (mut left, two, one)) in (start..).step_by(64).zip(words) {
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
        *out = sums.map(Into::into);
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use crate::analytics_planes::plane_of;
    use crate::analytics_sites::SiteGenotypes;

    #[test]
    fn sites_have_the_same_sums_together_as_alone() {
        // More people than one part, and tables that need one and two rounds of groups.
        let subjects = 1_500_u32;
        for width in [3_usize, 20, 60] {
            let mut rows = Rows::new(1_500, width);
            let value = |s: usize, c: usize| f64::from(u8::try_from((s * 7 + c * 5) % 13).unwrap());
            for (s, c) in (0..1_500).flat_map(|s| (0..width).map(move |c| (s, c))) {
                rows.set(s, c, value(s, c) / 7.0);
            }
            let sites: Vec<SiteGenotypes> = (0..5)
                .map(|nth| {
                    let mut site = SiteGenotypes::default();
                    for s in 0..subjects {
                        match (s * s + nth * 3) % 11 {
                            0 => site.missing.push(s),
                            1..=5 => site.carriers.push((s, 1)),
                            6 if nth > 0 => site.carriers.push((s, 2)),
                            _ => {}
                        }
                    }
                    site
                })
                .collect();
            let planes = sites.iter().map(|site| Planes::of(site, 1_500).unwrap());
            let planes: Vec<Planes<'_>> = planes.collect();
            let sites: Vec<_> = planes.iter().zip([0.0, 1.0, 2.0, 0.0, 1.0]).collect();
            let mask = plane_of((0..subjects).map(|s| s % 9 != 4));
            let together = rows.weighted_sums(&sites, &mask);
            assert_eq!(together.len(), sites.len());
            for ((planes, common), sums) in sites.into_iter().zip(together) {
                // Subject after subject, as the sums are defined.
                let mut expected = vec![0.0; width];
                for (s, x) in planes.others(&mask, common) {
                    for (sum, value) in expected.iter_mut().zip(rows.of(s).unwrap()) {
                        *sum += value * x;
                    }
                }
                let bits = |values: &[f64]| values.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
                assert_eq!(bits(&sums.as_flattened()[..width]), bits(&expected));
            }
        }
    }
}
