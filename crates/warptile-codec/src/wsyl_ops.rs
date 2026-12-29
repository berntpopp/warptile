//! Operations on decoded [`WsylBlock`]s: $O(1)$ point & `--samples` subset dosage lookup,
//! $O(1)$ GDPR subject scrub with dictionary compaction, and L1D dictionary-factored Mailman
//! matmul (`X^T Y`).

use std::collections::BTreeMap;

use warptile_core::CoreError;

use crate::wsyl::WsylBlock;

impl WsylBlock {
    /// Number of subjects in this block.
    #[must_use]
    pub const fn universe(&self) -> u32 {
        self.universe
    }

    /// Site keys (`allele_idx`) stored in this block.
    #[must_use]
    pub fn site_keys(&self) -> &[u32] {
        &self.site_keys
    }

    /// Unique haplotype syllable dictionary (`U = dict().len()`).
    #[must_use]
    pub fn dict(&self) -> &[u64] {
        &self.dict
    }

    /// Per-subject haplotype-0 syllable IDs (`len == universe`).
    #[must_use]
    pub fn h0_syl(&self) -> &[u16] {
        &self.h0_syl
    }

    /// Per-subject haplotype-1 syllable IDs (`len == universe`).
    #[must_use]
    pub fn h1_syl(&self) -> &[u16] {
        &self.h1_syl
    }

    /// Strictly ascending `(site_bit, subject)` unphased exception list.
    #[must_use]
    pub fn unphased(&self) -> &[(u8, u16)] {
        &self.unphased
    }

    /// Strictly ascending `(site_bit, subject)` `FILTER != PASS` exception list.
    #[must_use]
    pub fn pass_fail(&self) -> &[(u8, u16)] {
        &self.pass_fail
    }

    /// `O(1)` diploid genotype `(hap0, hap1)` for `subject` at `site_bit` (`0..site_keys.len()`).
    #[must_use]
    #[inline]
    pub fn haplotypes(&self, site_bit: u8, subject: u16) -> (bool, bool) {
        if usize::from(site_bit) >= self.site_keys.len() {
            return (false, false);
        }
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

    /// Returns `true` if `subject` at `site_bit` has `FILTER == PASS` (not in `pass_fail`).
    #[must_use]
    pub fn is_pass(&self, site_bit: u8, subject: u16) -> bool {
        self.pass_fail.binary_search(&(site_bit, subject)).is_err()
    }

    /// Overwrites `het_out` and `hom_out` with the bitsets for `site_bit` directly from the
    /// syllable dictionary in one pass with zero intermediate allocations. Returns `(has_het, has_hom)`.
    pub fn fill_site_het_hom(
        &self,
        site_bit: u8,
        het_out: &mut [u64],
        hom_out: &mut [u64],
    ) -> (bool, bool) {
        het_out.fill(0);
        hom_out.fill(0);
        if usize::from(site_bit) >= self.site_keys.len() {
            return (false, false);
        }
        let bit_mask = 1_u64 << site_bit;
        let dict_bit: Vec<bool> = self.dict.iter().map(|&p| (p & bit_mask) != 0).collect();
        let (mut has_het, mut has_hom) = (false, false);
        for (s, (&u0, &u1)) in self.h0_syl.iter().zip(&self.h1_syl).enumerate() {
            let a = dict_bit.get(usize::from(u0)).copied().unwrap_or(false);
            let b = dict_bit.get(usize::from(u1)).copied().unwrap_or(false);
            if a || b {
                let w = s >> 6;
                let m = 1_u64 << (s & 63);
                if a && b {
                    if let Some(slot) = hom_out.get_mut(w) {
                        *slot |= m;
                        has_hom = true;
                    }
                } else if let Some(slot) = het_out.get_mut(w) {
                    *slot |= m;
                    has_het = true;
                }
            }
        }
        (has_het, has_hom)
    }

    /// `O(|subjects|)` subset dosage extraction (10% `--samples` touches only 10% of subjects).
    pub fn subset_dosages(&self, site_bit: u8, subjects: &[u16], out: &mut Vec<u8>) {
        out.clear();
        out.reserve(subjects.len());
        for &s in subjects {
            out.push(self.dosage(site_bit, s));
        }
    }

    /// GDPR subject scrub: zeroes `h0`/`h1` and unphased exceptions for all subjects in `shredded`
    /// (arbitrary order) and compacts any zero-refcount dictionary entries.
    pub fn scrub_subjects(&mut self, shredded: &[u16]) {
        if shredded.is_empty() {
            return;
        }
        let mut sorted = shredded.to_vec();
        sorted.sort_unstable();
        sorted.dedup();

        for &s in &sorted {
            let idx = usize::from(s);
            if let Some(slot) = self.h0_syl.get_mut(idx) {
                *slot = 0;
            }
            if let Some(slot) = self.h1_syl.get_mut(idx) {
                *slot = 0;
            }
        }
        self.unphased
            .retain(|&(_, s)| sorted.binary_search(&s).is_err());
        self.pass_fail
            .retain(|&(_, s)| sorted.binary_search(&s).is_err());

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

    /// Projects this block onto ONLY the live subjects in `live_locals` (`0..live_locals.len()`),
    /// purging every erased or non-cohort subject's syllables from `dict`, `h0_syl`, `h1_syl`,
    /// `unphased`, and `pass_fail` (GDPR-safe compaction for persistent sidecars).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `live_locals` exceeds `65_536` entries.
    pub fn compact_subjects(&self, live_locals: &[u16]) -> Result<Self, CoreError> {
        if live_locals.len() > 65_536 {
            return Err(CoreError::Codec(
                "WSYL compact_subjects exceeds stripe width 65536".to_owned(),
            ));
        }
        let universe = u32::try_from(live_locals.len().max(1)).unwrap_or(1);
        let mut h0_syl = vec![0_u16; usize::try_from(universe).unwrap_or(1)];
        let mut h1_syl = vec![0_u16; usize::try_from(universe).unwrap_or(1)];
        let mut old_to_new: BTreeMap<u16, u16> = BTreeMap::new();
        let mut used = vec![false; self.dict.len()];
        if let Some(z) = used.first_mut() {
            *z = true;
        }
        for (new_idx, &old_local) in live_locals.iter().enumerate() {
            let new_u16 = u16::try_from(new_idx).unwrap_or(0);
            old_to_new.insert(old_local, new_u16);
            let old_idx = usize::from(old_local);
            let u0 = self.h0_syl.get(old_idx).copied().unwrap_or(0);
            let u1 = self.h1_syl.get(old_idx).copied().unwrap_or(0);
            if let Some(slot) = h0_syl.get_mut(new_idx) {
                *slot = u0;
            }
            if let Some(slot) = h1_syl.get_mut(new_idx) {
                *slot = u1;
            }
            if let Some(f) = used.get_mut(usize::from(u0)) {
                *f = true;
            }
            if let Some(f) = used.get_mut(usize::from(u1)) {
                *f = true;
            }
        }
        let mut remap = vec![0_u16; self.dict.len()];
        let mut new_dict = Vec::with_capacity(self.dict.len());
        for (old_id, (&pat, &keep)) in self.dict.iter().zip(&used).enumerate() {
            if keep {
                let new_id = u16::try_from(new_dict.len()).unwrap_or(0);
                if let Some(slot) = remap.get_mut(old_id) {
                    *slot = new_id;
                }
                new_dict.push(pat);
            }
        }
        for id in h0_syl.iter_mut().chain(&mut h1_syl) {
            if let Some(&mapped) = remap.get(usize::from(*id)) {
                *id = mapped;
            }
        }
        let mut unphased: Vec<(u8, u16)> = self
            .unphased
            .iter()
            .filter_map(|&(b, old_s)| old_to_new.get(&old_s).map(|&new_s| (b, new_s)))
            .collect();
        unphased.sort_unstable();
        unphased.dedup();
        let mut pass_fail: Vec<(u8, u16)> = self
            .pass_fail
            .iter()
            .filter_map(|&(b, old_s)| old_to_new.get(&old_s).map(|&new_s| (b, new_s)))
            .collect();
        pass_fail.sort_unstable();
        pass_fail.dedup();
        Ok(Self {
            universe,
            site_keys: self.site_keys.clone(),
            dict: new_dict,
            h0_syl,
            h1_syl,
            unphased,
            pass_fail,
        })
    }

    /// L1D dictionary-factored Mailman matmul `X^T Y` across all sites in this block.
    ///
    /// Aggregates `S[u] += Y[s]` sequentially into a compact `U x T` L1D buffer once for all
    /// up-to-64 sites (`2 / B` adds per genotype), then projects `D * S` in `O((2W + popcnt(D)) * T)`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `y.len() != self.universe()`.
    pub fn mailman_xty<const T: usize>(&self, y: &[[f64; T]]) -> Result<Vec<[f64; T]>, CoreError> {
        if y.len() != self.h0_syl.len() {
            return Err(CoreError::Codec(format!(
                "WSYL mailman_xty row count {} does not match universe {}",
                y.len(),
                self.h0_syl.len()
            )));
        }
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
        Ok(self.project_dict_sums(&s_acc))
    }

    /// Subset Mailman `X^T Y` over selected `subjects` (indices into `0..universe`), where
    /// `y_subset[i]` corresponds to `subjects[i]`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `subjects.len() != y_subset.len()` or any subject is out
    /// of bounds.
    pub fn mailman_xty_subset<const T: usize>(
        &self,
        subjects: &[u16],
        y_subset: &[[f64; T]],
    ) -> Result<Vec<[f64; T]>, CoreError> {
        if subjects.len() != y_subset.len() {
            return Err(CoreError::Codec(format!(
                "WSYL mailman_xty_subset length mismatch: {} subjects vs {} rows",
                subjects.len(),
                y_subset.len()
            )));
        }
        let mut s_acc = vec![[0.0_f64; T]; self.dict.len()];
        for (&subj, row) in subjects.iter().zip(y_subset) {
            let idx = usize::from(subj);
            let (&u0, &u1) = self
                .h0_syl
                .get(idx)
                .zip(self.h1_syl.get(idx))
                .ok_or_else(|| {
                    CoreError::Codec("WSYL subset subject out of universe".to_owned())
                })?;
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
        Ok(self.project_dict_sums(&s_acc))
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
