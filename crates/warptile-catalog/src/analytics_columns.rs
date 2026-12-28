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

/// Groups of eight columns that are summed at once without subset tables.
const MOST_GROUPS: usize = 6;
/// Groups of eight columns per pass when using 4-bit subset-sum tables (fits in L1d cache).
const TABLE_GROUPS: usize = 2;
/// Minimum number of sites in a batch to amortize building 4-bit subset-sum tables.
const TABLE_SITES: usize = 8;
/// Minimum set bits in a 64-subject word mask to prefer a 4-bit table lookup over bit iteration.
const DENSE_BITS: u32 = 10;

/// Groups of 64 [`Columns`] that all sites visit before the next ones. They fit into the first cache.
const MOST_NEAR: usize = 8;

/// Weights `(wa, wb)` for the two disjoint non-common dosage masks of a site.
#[inline(always)]
const fn weights_for(common: f64) -> (f64, f64) {
    if common > 1.5 {
        (-1.0, -2.0)
    } else if common > 0.5 {
        (1.0, -1.0)
    } else {
        (1.0, 2.0)
    }
}

/// Splits a word `(left, two, one)` into two disjoint masks corresponding to [`weights_for`].
#[inline(always)]
const fn split_masks(common: f64, left: u64, two: u64, one: u64) -> (u64, u64) {
    if common > 1.5 {
        (left & one, left & !one)
    } else if common > 0.5 {
        (left & two, left & !two)
    } else {
        (left & one, left & two)
    }
}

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
    /// only once.
    pub(crate) fn weighted_sums(
        &self,
        sites: &[(&Planes<'_>, f64)],
        mask: &Plane,
    ) -> Vec<Vec<Columns>> {
        let mut out = vec![vec![Columns::default(); self.per_subject]; sites.len()];
        if sites.len() >= TABLE_SITES {
            for first in (0..self.per_subject).step_by(TABLE_GROUPS) {
                let left = self.per_subject.saturating_sub(first);
                with_vectors!(simd => match left {
                    1 => self.add_columns_table::<_, 1>(simd, first, sites, mask, &mut out),
                    _ => self.add_columns_table::<_, TABLE_GROUPS>(simd, first, sites, mask, &mut out),
                });
            }
            return out;
        }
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

    /// Adds to `out` the groups of columns from `first` on, accumulating the two non-common dosage
    /// planes separately without per-subject multiplication.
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
        let mut acc =
            vec![([Columns::default(); GROUPS], [Columns::default(); GROUPS]); sites.len()];
        let starts = (0_usize..).step_by(64);
        for (start, _) in starts.zip(mask).step_by(step) {
            for ((words, (_, common)), (sum_a, sum_b)) in words.iter_mut().zip(sites).zip(&mut acc)
            {
                self.add_subjects::<S, GROUPS>(
                    simd,
                    first,
                    start,
                    words.take(step),
                    *common,
                    sum_a,
                    sum_b,
                );
            }
        }
        combine_acc(simd, first, sites, &acc, out);
    }

    /// Like [`Self::add_columns`], using a lazily built per-word 4-bit subset-sum table for dense
    /// words when summing many sites at once.
    #[inline(always)]
    fn add_columns_table<S: Simd, const GROUPS: usize>(
        &self,
        simd: S,
        first: usize,
        sites: &[(&Planes<'_>, f64)],
        mask: &Plane,
        out: &mut [Vec<Columns>],
    ) {
        let mut words = Vec::with_capacity(sites.len());
        for (planes, common) in sites {
            words.push(planes.words(mask, *common));
        }
        let mut acc =
            vec![([Columns::default(); GROUPS], [Columns::default(); GROUPS]); sites.len()];
        let mut table = vec![[[Columns::default(); GROUPS]; 16]; 16];
        for (start, _) in (0_usize..).step_by(64).zip(mask) {
            let mut built = false;
            for ((words, (_, common)), (sum_a, sum_b)) in words.iter_mut().zip(sites).zip(&mut acc)
            {
                let Some((left, two, one)) = words.next() else {
                    continue;
                };
                if left == 0 {
                    continue;
                }
                let (mask_a, mask_b) = split_masks(*common, left, two, one);
                for (bits, dst) in [(mask_a, sum_a), (mask_b, sum_b)] {
                    if bits == 0 {
                        continue;
                    }
                    if bits.count_ones() >= DENSE_BITS {
                        if !built {
                            self.build_table::<S, GROUPS>(simd, first, start, &mut table);
                            built = true;
                        }
                        add_word_table::<S, GROUPS>(simd, &table, bits, dst);
                    } else {
                        self.add_word_sparse::<S, GROUPS>(simd, first, start, bits, dst);
                    }
                }
            }
        }
        combine_acc(simd, first, sites, &acc, out);
    }

    /// Builds 4-bit subset sums for the 64 subjects starting at `start`.
    #[inline(always)]
    fn build_table<S: Simd, const GROUPS: usize>(
        &self,
        simd: S,
        first: usize,
        start: usize,
        table: &mut [[[Columns; GROUPS]; 16]],
    ) {
        for (nibble, sums) in table.iter_mut().enumerate() {
            if let Some(zero) = sums.first_mut() {
                *zero = [Columns::default(); GROUPS];
            }
            let base = start.saturating_add(nibble.saturating_mul(4));
            for bit in 0..4_usize {
                let at = base.saturating_add(bit).saturating_mul(self.per_subject);
                let row = self
                    .values
                    .get(at.saturating_add(first)..)
                    .and_then(<[Columns]>::first_chunk::<GROUPS>);
                let half = 1_usize << bit;
                let (without, with) = sums.split_at_mut(half);
                if let Some(row) = row {
                    let row_v = row.map(|c| f64x8::simd_from(simd, c));
                    for (src, dst) in without.iter().zip(with.iter_mut().take(half)) {
                        for ((d, s), r) in dst.iter_mut().zip(src).zip(row_v) {
                            *d = (f64x8::simd_from(simd, *s) + r).into();
                        }
                    }
                } else {
                    for (src, dst) in without.iter().zip(with.iter_mut().take(half)) {
                        *dst = *src;
                    }
                }
            }
        }
    }

    /// Adds the rows selected by `bits` in a 64-subject word starting at `start`.
    #[inline(always)]
    fn add_word_sparse<S: Simd, const GROUPS: usize>(
        &self,
        simd: S,
        first: usize,
        start: usize,
        mut bits: u64,
        sum: &mut [Columns; GROUPS],
    ) {
        let mut acc = sum.map(|c| f64x8::simd_from(simd, c));
        while bits != 0 {
            let bit = usize::try_from(bits.trailing_zeros()).unwrap_or(0);
            bits &= bits - 1;
            let at = start.saturating_add(bit).saturating_mul(self.per_subject);
            let row = self.values.get(at.saturating_add(first)..);
            if let Some(row) = row.and_then(<[Columns]>::first_chunk::<GROUPS>) {
                for (a, columns) in acc.iter_mut().zip(row) {
                    *a += f64x8::simd_from(simd, *columns);
                }
            }
        }
        *sum = acc.map(Into::into);
    }

    /// Adds the subjects of `words`, the first of which is `start`.
    #[inline(always)]
    #[allow(clippy::too_many_arguments, reason = "internal SIMD hot loop")]
    fn add_subjects<S: Simd, const GROUPS: usize>(
        &self,
        simd: S,
        first: usize,
        start: usize,
        words: impl Iterator<Item = (u64, u64, u64)>,
        common: f64,
        sum_a: &mut [Columns; GROUPS],
        sum_b: &mut [Columns; GROUPS],
    ) {
        let mut sa = sum_a.map(|s| f64x8::simd_from(simd, s));
        let mut sb = sum_b.map(|s| f64x8::simd_from(simd, s));
        for (start, (left, two, one)) in (start..).step_by(64).zip(words) {
            if left == 0 {
                continue;
            }
            let (mut mask_a, mut mask_b) = split_masks(common, left, two, one);
            while mask_a != 0 {
                let bit = usize::try_from(mask_a.trailing_zeros()).unwrap_or(0);
                mask_a &= mask_a - 1;
                let at = start.saturating_add(bit).saturating_mul(self.per_subject);
                let row = self.values.get(at.saturating_add(first)..);
                if let Some(row) = row.and_then(<[Columns]>::first_chunk::<GROUPS>) {
                    for (sum, columns) in sa.iter_mut().zip(row) {
                        *sum += f64x8::simd_from(simd, *columns);
                    }
                }
            }
            while mask_b != 0 {
                let bit = usize::try_from(mask_b.trailing_zeros()).unwrap_or(0);
                mask_b &= mask_b - 1;
                let at = start.saturating_add(bit).saturating_mul(self.per_subject);
                let row = self.values.get(at.saturating_add(first)..);
                if let Some(row) = row.and_then(<[Columns]>::first_chunk::<GROUPS>) {
                    for (sum, columns) in sb.iter_mut().zip(row) {
                        *sum += f64x8::simd_from(simd, *columns);
                    }
                }
            }
        }
        *sum_a = sa.map(Into::into);
        *sum_b = sb.map(Into::into);
    }
}

#[inline(always)]
fn add_word_table<S: Simd, const GROUPS: usize>(
    simd: S,
    table: &[[[Columns; GROUPS]; 16]],
    word: u64,
    sum: &mut [Columns; GROUPS],
) {
    let mut acc = sum.map(|c| f64x8::simd_from(simd, c));
    for (pair, byte) in table.as_chunks::<2>().0.iter().zip(word.to_le_bytes()) {
        let [lo, hi] = pair;
        if let Some(entry) = lo.get(usize::from(byte & 15)) {
            for (a, e) in acc.iter_mut().zip(entry) {
                *a += f64x8::simd_from(simd, *e);
            }
        }
        if let Some(entry) = hi.get(usize::from(byte >> 4)) {
            for (a, e) in acc.iter_mut().zip(entry) {
                *a += f64x8::simd_from(simd, *e);
            }
        }
    }
    *sum = acc.map(Into::into);
}

#[inline(always)]
fn combine_acc<S: Simd, const GROUPS: usize>(
    simd: S,
    first: usize,
    sites: &[(&Planes<'_>, f64)],
    acc: &[([Columns; GROUPS], [Columns; GROUPS])],
    out: &mut [Vec<Columns>],
) {
    for (((_, common), (sum_a, sum_b)), out) in sites.iter().zip(acc).zip(out) {
        let (wa, wb) = weights_for(*common);
        let Some(dst) = out
            .get_mut(first..)
            .and_then(<[Columns]>::first_chunk_mut::<GROUPS>)
        else {
            continue;
        };
        for ((dst, a), b) in dst.iter_mut().zip(sum_a).zip(sum_b) {
            let va = f64x8::simd_from(simd, *a) * wa;
            let vb = f64x8::simd_from(simd, *b) * wb;
            *dst = (va + vb).into();
        }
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
        // Exercise both direct (< TABLE_SITES) and 4-bit subset-sum table (>= TABLE_SITES) paths,
        // across one and multiple column groups.
        let subjects = 1_500_u32;
        for count in [5_usize, 12] {
            for width in [3_usize, 20, 60] {
                let mut rows = Rows::new(1_500, width);
                let value =
                    |s: usize, c: usize| f64::from(u8::try_from((s * 7 + c * 5) % 13).unwrap());
                for (s, c) in (0..1_500).flat_map(|s| (0..width).map(move |c| (s, c))) {
                    rows.set(s, c, value(s, c) / 7.0);
                }
                let sites: Vec<SiteGenotypes> = (0..count)
                    .map(|nth| {
                        let mut site = SiteGenotypes::default();
                        for s in 0..subjects {
                            match (s * s + u32::try_from(nth).unwrap() * 3) % 11 {
                                0 => site.missing.push(s),
                                1..=5 => site.carriers.push((s, 1)),
                                6 if nth > 0 => site.carriers.push((s, 2)),
                                _ => {}
                            }
                        }
                        site
                    })
                    .collect();
                let planes: Vec<Planes<'_>> = sites
                    .iter()
                    .map(|site| Planes::of(site, 1_500).unwrap())
                    .collect();
                let commons: Vec<f64> = (0..count)
                    .map(|i| f64::from(u8::try_from(i % 3).unwrap()))
                    .collect();
                let sites: Vec<_> = planes.iter().zip(commons).collect();
                let mask = plane_of((0..subjects).map(|s| s % 9 != 4));
                let together = rows.weighted_sums(&sites, &mask);
                assert_eq!(together.len(), sites.len());
                for ((planes, common), sums) in sites.into_iter().zip(together) {
                    let mut expected = vec![0.0; width];
                    for (s, x) in planes.others(&mask, common) {
                        for (sum, value) in expected.iter_mut().zip(rows.of(s).unwrap()) {
                            *sum += value * x;
                        }
                    }
                    for (got, exp) in sums.as_flattened()[..width].iter().zip(&expected) {
                        assert!(
                            (got - exp).abs() <= 1e-11 * exp.abs().max(1.0),
                            "count={count} width={width} common={common}: got={got} exp={exp}"
                        );
                    }
                }
            }
        }
    }
}
