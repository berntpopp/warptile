//! Operations on decoded [`WsylBlock`]s: $O(1)$ point & `--samples` subset dosage lookup,
//! $O(1)$ GDPR subject scrub with dictionary compaction, and L1D dictionary-factored Mailman
//! matmul (`X^T Y`).

use std::collections::BTreeMap;

use crate::wsyl::WsylBlock;

impl WsylBlock {
    /// `O(1)` diploid genotype `(hap0, hap1)` for `subject` at `site_bit` (`0..site_keys.len()`).
    #[must_use]
    #[inline]
    pub fn haplotypes(&self, site_bit: u8, subject: u16) -> (bool, bool) {
        let s = usize::from(subject);
        let p0 = self
            .h0_syl
            .get(s)
            .and_then(|&id| self.dict.get(usize::from(id)))
            .copied()
            .unwrap_or(0);
        let p1 = self
            .h1_syl
            .get(s)
            .and_then(|&id| self.dict.get(usize::from(id)))
            .copied()
            .unwrap_or(0);
        ((p0 >> site_bit) & 1 != 0, (p1 >> site_bit) & 1 != 0)
    }

    /// `O(1)` dosage (`0`, `1`, or `2`) for `subject` at `site_bit` with zero PBWT scan.
    #[must_use]
    #[inline]
    pub fn dosage(&self, site_bit: u8, subject: u16) -> u8 {
        let (a, b) = self.haplotypes(site_bit, subject);
        u8::from(a) + u8::from(b)
    }

    /// Returns `true` if `subject` at `site_bit` is phased (not in the unphased exception list).
    #[must_use]
    pub fn is_phased(&self, site_bit: u8, subject: u16) -> bool {
        self.unphased.binary_search(&(site_bit, subject)).is_err()
    }

    /// `O(|subjects|)` subset dosage extraction (10% `--samples` touches only 10% of subjects).
    pub fn subset_dosages(&self, site_bit: u8, subjects: &[u16], out: &mut Vec<u8>) {
        out.clear();
        out.reserve(subjects.len());
        for &s in subjects {
            out.push(self.dosage(site_bit, s));
        }
    }

    /// `O(|shredded| + U)` GDPR subject scrub: zeroes `h0`/`h1` for shredded subjects and
    /// compacts any zero-refcount dictionary entries.
    pub fn scrub_subjects(&mut self, shredded: &[u16]) {
        if shredded.is_empty() {
            return;
        }
        for &s in shredded {
            let idx = usize::from(s);
            if let Some(slot) = self.h0_syl.get_mut(idx) {
                *slot = 0;
            }
            if let Some(slot) = self.h1_syl.get_mut(idx) {
                *slot = 0;
            }
        }
        self.unphased
            .retain(|&(_, s)| shredded.binary_search(&s).is_err());

        let mut used = vec![false; self.dict.len()];
        if let Some(z) = used.first_mut() {
            *z = true;
        }
        for &id in self.h0_syl.iter().chain(&self.h1_syl) {
            if let Some(flag) = used.get_mut(usize::from(id)) {
                *flag = true;
            }
        }
        if used.iter().all(|&u| u) {
            return;
        }
        let mut remap = vec![0_u16; self.dict.len()];
        let mut new_dict = Vec::with_capacity(self.dict.len());
        for (old_idx, (&pat, &keep)) in self.dict.iter().zip(&used).enumerate() {
            if keep {
                let new_id = u16::try_from(new_dict.len()).unwrap_or(0);
                if let Some(slot) = remap.get_mut(old_idx) {
                    *slot = new_id;
                }
                new_dict.push(pat);
            }
        }
        for id in self.h0_syl.iter_mut().chain(&mut self.h1_syl) {
            if let Some(&mapped) = remap.get(usize::from(*id)) {
                *id = mapped;
            }
        }
        self.dict = new_dict;
    }

    /// L1D dictionary-factored Mailman matmul `X^T Y` across all sites in this block.
    ///
    /// Aggregates `S[u] += Y[s]` sequentially into a compact `U x T` L1D buffer once for all
    /// up-to-64 sites (`2 / B` adds per genotype), then projects `D * S` in `O((2W + popcnt(D)) * T)`.
    #[must_use]
    pub fn mailman_xty<const T: usize>(&self, y: &[[f64; T]]) -> Vec<[f64; T]> {
        let mut s_acc = vec![[0.0_f64; T]; self.dict.len()];
        for ((&u0, &u1), row) in self.h0_syl.iter().zip(&self.h1_syl).zip(y) {
            if let Some(acc) = s_acc.get_mut(usize::from(u0)) {
                for (a, &v) in acc.iter_mut().zip(row) {
                    *a += v;
                }
            }
            if let Some(acc) = s_acc.get_mut(usize::from(u1)) {
                for (a, &v) in acc.iter_mut().zip(row) {
                    *a += v;
                }
            }
        }
        self.project_dict_sums(&s_acc)
    }

    /// Subset Mailman `X^T Y` over selected `subjects` (indices into `0..universe`), where
    /// `y_subset[i]` corresponds to `subjects[i]`.
    #[must_use]
    pub fn mailman_xty_subset<const T: usize>(
        &self,
        subjects: &[u16],
        y_subset: &[[f64; T]],
    ) -> Vec<[f64; T]> {
        let mut s_acc = vec![[0.0_f64; T]; self.dict.len()];
        for (&subj, row) in subjects.iter().zip(y_subset) {
            let idx = usize::from(subj);
            if let Some(&u0) = self.h0_syl.get(idx)
                && let Some(acc) = s_acc.get_mut(usize::from(u0))
            {
                for (a, &v) in acc.iter_mut().zip(row) {
                    *a += v;
                }
            }
            if let Some(&u1) = self.h1_syl.get(idx)
                && let Some(acc) = s_acc.get_mut(usize::from(u1))
            {
                for (a, &v) in acc.iter_mut().zip(row) {
                    *a += v;
                }
            }
        }
        self.project_dict_sums(&s_acc)
    }

    fn project_dict_sums<const T: usize>(&self, s_acc: &[[f64; T]]) -> Vec<[f64; T]> {
        let mut out = vec![[0.0_f64; T]; self.site_keys.len()];
        for (&pat, sum) in self.dict.iter().zip(s_acc) {
            let mut bits = pat;
            while bits != 0 {
                let b = usize::try_from(bits.trailing_zeros()).unwrap_or(0);
                bits &= bits.wrapping_sub(1);
                if let Some(dst) = out.get_mut(b) {
                    for (d, &v) in dst.iter_mut().zip(sum) {
                        *d += v;
                    }
                }
            }
        }
        out
    }

    /// Expands this block back into per-site `(hap0, hap1)` word vectors for parity verification.
    #[must_use]
    pub fn decode_site_haplotypes(&self) -> BTreeMap<u32, (Vec<u64>, Vec<u64>)> {
        let words = usize::try_from(self.universe).unwrap_or(0).div_ceil(64);
        let mut out = BTreeMap::new();
        for (bit_idx, &key) in self.site_keys.iter().enumerate() {
            let mut h0 = vec![0_u64; words];
            let mut h1 = vec![0_u64; words];
            let bit_u8 = u8::try_from(bit_idx).unwrap_or(0);
            for s in 0..usize::try_from(self.universe).unwrap_or(0) {
                if let Ok(s16) = u16::try_from(s) {
                    let (a, b) = self.haplotypes(bit_u8, s16);
                    let w = s >> 6;
                    let mask = 1_u64 << (s & 63);
                    if a && let Some(slot) = h0.get_mut(w) {
                        *slot |= mask;
                    }
                    if b && let Some(slot) = h1.get_mut(w) {
                        *slot |= mask;
                    }
                }
            }
            out.insert(key, (h0, h1));
        }
        out
    }
}
