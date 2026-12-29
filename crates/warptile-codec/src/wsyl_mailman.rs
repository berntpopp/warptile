//! Dynamic-trait Mailman linear algebra (`X^T Y`, `X W`, GWAS summary stats, LD `r^2`) and fast
//! word-plane expansion on [`WsylBlock`].

use warptile_core::CoreError;

use crate::wsyl::WsylBlock;

/// Decoded per-site `u64` word planes extracted from a [`WsylBlock`] in a single sparse pass.
#[derive(Debug, Clone)]
pub struct WsylDecodedSite {
    /// Super-Tile allele index (`site_key`).
    pub site_key: u32,
    /// `u64` bitset of all `ALT` carriers (`hap0 | hap1`).
    pub carriers: Box<[u64]>,
    /// `u64` bitset of homozygous `ALT` carriers (`hap0 & hap1`).
    pub hom_alt: Box<[u64]>,
    /// `u64` bitset of single-copy carriers on haplotype 0 (`hap0 & !hap1`).
    pub first: Box<[u64]>,
    /// Sorted local subject IDs of unphased carriers at this site.
    pub unphased: Vec<u16>,
    /// Sorted local subject IDs of `FILTER != PASS` carriers at this site.
    pub pass_fail: Vec<u16>,
}

/// Per-site GWAS counts and multi-column `X^T Y` dot products computed in one Mailman pass over
/// a [`WsylBlock`].
#[derive(Debug, Clone)]
pub struct WsylGwasBlockStats {
    /// Allele counts `sum_s x_{s,b}` for each site in `block.site_keys()`.
    pub ac: Vec<u64>,
    /// Homozygous `ALT` counts `sum_s (h0_b & h1_b)` for each site.
    pub hom_alt: Vec<u64>,
    /// Sum of squared dosages `sum_s x_{s,b}^2 = ac + 2 * hom_alt` for each site.
    pub xx: Vec<u64>,
    /// Flat row-major `[site_idx * n_cols + col]` dot products `X^T Y`.
    pub xty: Vec<f64>,
}

impl WsylBlock {
    /// Expands all sites in this block into `u64` word planes in a single sparse subject pass
    /// (skipping all-ref `0|0` subjects in `O(1)`).
    #[must_use]
    pub fn decode_site_word_planes(&self) -> Vec<WsylDecodedSite> {
        let n_sites = self.site_keys.len();
        let n_words = usize::try_from(self.universe).unwrap_or(0).div_ceil(64);
        let mut carriers: Vec<Vec<u64>> = (0..n_sites).map(|_| vec![0_u64; n_words]).collect();
        let mut hom_alt: Vec<Vec<u64>> = (0..n_sites).map(|_| vec![0_u64; n_words]).collect();
        let mut first: Vec<Vec<u64>> = (0..n_sites).map(|_| vec![0_u64; n_words]).collect();
        let mut unphased: Vec<Vec<u16>> = (0..n_sites).map(|_| Vec::new()).collect();
        let mut pass_fail: Vec<Vec<u16>> = (0..n_sites).map(|_| Vec::new()).collect();

        for (s, (&u0, &u1)) in self.h0_syl.iter().zip(&self.h1_syl).enumerate() {
            if u0 == 0 && u1 == 0 {
                continue;
            }
            let p0 = self.dict.get(usize::from(u0)).copied().unwrap_or(0);
            let p1 = self.dict.get(usize::from(u1)).copied().unwrap_or(0);
            let mut any = p0 | p1;
            if any == 0 {
                continue;
            }
            let both = p0 & p1;
            let hap0_only = p0 & !p1;
            let w = s >> 6;
            let bit_mask = 1_u64 << (s & 63);
            while any != 0 {
                let b = usize::try_from(any.trailing_zeros()).unwrap_or(0);
                any &= any.wrapping_sub(1);
                if let Some(slot) = carriers.get_mut(b).and_then(|v| v.get_mut(w)) {
                    *slot |= bit_mask;
                }
                if (both >> b) & 1 != 0 {
                    if let Some(slot) = hom_alt.get_mut(b).and_then(|v| v.get_mut(w)) {
                        *slot |= bit_mask;
                    }
                } else if (hap0_only >> b) & 1 != 0
                    && let Some(slot) = first.get_mut(b).and_then(|v| v.get_mut(w))
                {
                    *slot |= bit_mask;
                }
            }
        }
        for &(b, s) in &self.unphased {
            if let Some(dst) = unphased.get_mut(usize::from(b)) {
                dst.push(s);
            }
        }
        for &(b, s) in &self.pass_fail {
            if let Some(dst) = pass_fail.get_mut(usize::from(b)) {
                dst.push(s);
            }
        }
        self.site_keys
            .iter()
            .copied()
            .zip(carriers)
            .zip(hom_alt)
            .zip(first)
            .zip(unphased)
            .zip(pass_fail)
            .map(|(((((site_key, c), h), f), u), pf)| WsylDecodedSite {
                site_key,
                carriers: c.into_boxed_slice(),
                hom_alt: h.into_boxed_slice(),
                first: f.into_boxed_slice(),
                unphased: u,
                pass_fail: pf,
            })
            .collect()
    }

    /// Dynamic-trait Mailman `X^T Y` across `0..eff_subjects` (`phenotypes` has flat layout
    /// `subject * n_traits + trait_idx`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `phenotypes.len() != subject_count * n_traits`.
    pub fn mailman_xty_dynamic(
        &self,
        phenotypes: &[f64],
        n_traits: usize,
        subject_count: usize,
    ) -> Result<Vec<(u32, Vec<f64>)>, CoreError> {
        let expected = subject_count
            .checked_mul(n_traits)
            .ok_or(CoreError::IntegerOverflow {
                context: "WSYL mailman_xty_dynamic matrix len",
            })?;
        if phenotypes.len() != expected {
            return Err(CoreError::Codec(format!(
                "WSYL mailman_xty_dynamic length {} != {} * {}",
                phenotypes.len(),
                subject_count,
                n_traits
            )));
        }
        if n_traits == 0 {
            return Ok(self.site_keys.iter().map(|&k| (k, Vec::new())).collect());
        }
        let eff = subject_count.min(self.h0_syl.len());
        let mut s_acc = vec![0.0_f64; self.dict.len().saturating_mul(n_traits)];
        for (s, (&u0, &u1)) in self.h0_syl.iter().zip(&self.h1_syl).take(eff).enumerate() {
            let row = phenotypes
                .get(s.saturating_mul(n_traits)..s.saturating_add(1).saturating_mul(n_traits))
                .unwrap_or_default();
            if u0 != 0 {
                let off = usize::from(u0).saturating_mul(n_traits);
                if let Some(dst) = s_acc.get_mut(off..off.saturating_add(n_traits)) {
                    for (a, &v) in dst.iter_mut().zip(row) {
                        *a += v;
                    }
                }
            }
            if u1 != 0 {
                let off = usize::from(u1).saturating_mul(n_traits);
                if let Some(dst) = s_acc.get_mut(off..off.saturating_add(n_traits)) {
                    for (a, &v) in dst.iter_mut().zip(row) {
                        *a += v;
                    }
                }
            }
        }
        let flat = self.project_dict_dynamic(&s_acc, n_traits);
        Ok(self
            .site_keys
            .iter()
            .enumerate()
            .map(|(i, &k)| {
                let start = i.saturating_mul(n_traits);
                let row = flat
                    .get(start..start.saturating_add(n_traits))
                    .unwrap_or_default()
                    .to_vec();
                (k, row)
            })
            .collect())
    }

    /// Dynamic-trait Mailman `X · W` polygenic scoring over `0..eff_subjects` (`out_scores` has
    /// flat layout `subject * n_traits + trait_idx`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on dimension mismatches.
    pub fn mailman_xw_dynamic(
        &self,
        site_weights: &[(u8, &[f64])],
        n_traits: usize,
        subject_count: usize,
        out_scores: &mut [f64],
    ) -> Result<(), CoreError> {
        let expected = subject_count
            .checked_mul(n_traits)
            .ok_or(CoreError::IntegerOverflow {
                context: "WSYL mailman_xw_dynamic matrix len",
            })?;
        if out_scores.len() != expected {
            return Err(CoreError::Codec(format!(
                "WSYL mailman_xw_dynamic length {} != {} * {}",
                out_scores.len(),
                subject_count,
                n_traits
            )));
        }
        if n_traits == 0 || subject_count == 0 || site_weights.is_empty() {
            return Ok(());
        }
        let dict_scores = self.build_dict_scores(site_weights, n_traits)?;
        let eff = subject_count.min(self.h0_syl.len());
        for (s, (&u0, &u1)) in self.h0_syl.iter().zip(&self.h1_syl).take(eff).enumerate() {
            if u0 == 0 && u1 == 0 {
                continue;
            }
            let dst_off = s.saturating_mul(n_traits);
            if let Some(dst) = out_scores.get_mut(dst_off..dst_off.saturating_add(n_traits)) {
                if u0 != 0 {
                    let o0 = usize::from(u0).saturating_mul(n_traits);
                    if let Some(src) = dict_scores.get(o0..o0.saturating_add(n_traits)) {
                        for (d, &v) in dst.iter_mut().zip(src) {
                            *d += v;
                        }
                    }
                }
                if u1 != 0 {
                    let o1 = usize::from(u1).saturating_mul(n_traits);
                    if let Some(src) = dict_scores.get(o1..o1.saturating_add(n_traits)) {
                        for (d, &v) in dst.iter_mut().zip(src) {
                            *d += v;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Subset Mailman `X · W` polygenic scoring over selected `subjects` (indices into
    /// `0..universe`), adding into `out_scores[i * n_traits .. (i + 1) * n_traits]`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on dimension mismatches.
    pub fn mailman_xw_subset_dynamic(
        &self,
        subjects: &[u16],
        site_weights: &[(u8, &[f64])],
        n_traits: usize,
        out_scores: &mut [f64],
    ) -> Result<(), CoreError> {
        let expected = subjects
            .len()
            .checked_mul(n_traits)
            .ok_or(CoreError::IntegerOverflow {
                context: "WSYL mailman_xw_subset_dynamic matrix len",
            })?;
        if out_scores.len() != expected {
            return Err(CoreError::Codec(format!(
                "WSYL mailman_xw_subset_dynamic length {} != {} * {}",
                out_scores.len(),
                subjects.len(),
                n_traits
            )));
        }
        if n_traits == 0 || subjects.is_empty() || site_weights.is_empty() {
            return Ok(());
        }
        let dict_scores = self.build_dict_scores(site_weights, n_traits)?;
        for (row_idx, &subj) in subjects.iter().enumerate() {
            let s = usize::from(subj);
            let u0 = self.h0_syl.get(s).copied().unwrap_or(0);
            let u1 = self.h1_syl.get(s).copied().unwrap_or(0);
            if u0 == 0 && u1 == 0 {
                continue;
            }
            let dst_off = row_idx.saturating_mul(n_traits);
            if let Some(dst) = out_scores.get_mut(dst_off..dst_off.saturating_add(n_traits)) {
                if u0 != 0 {
                    let o0 = usize::from(u0).saturating_mul(n_traits);
                    if let Some(src) = dict_scores.get(o0..o0.saturating_add(n_traits)) {
                        for (d, &v) in dst.iter_mut().zip(src) {
                            *d += v;
                        }
                    }
                }
                if u1 != 0 {
                    let o1 = usize::from(u1).saturating_mul(n_traits);
                    if let Some(src) = dict_scores.get(o1..o1.saturating_add(n_traits)) {
                        for (d, &v) in dst.iter_mut().zip(src) {
                            *d += v;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn accum_gwas_hap(
        u: u16,
        row: &[f64],
        n_cols: usize,
        dict_count: &mut [u64],
        s_acc: &mut [f64],
    ) {
        if u == 0 {
            return;
        }
        let idx = usize::from(u);
        if let Some(c) = dict_count.get_mut(idx) {
            *c += 1;
        }
        if n_cols > 0 {
            let off = idx.saturating_mul(n_cols);
            if let Some(dst) = s_acc.get_mut(off..off.saturating_add(n_cols)) {
                for (a, &v) in dst.iter_mut().zip(row) {
                    *a += v;
                }
            }
        }
    }

    /// Subset Mailman GWAS stats (`ac`, `hom_alt`, `xx`, and `X^T Y` across `n_cols` columns)
    /// touching only `subjects` (`y_subset` has flat layout `row * n_cols + col`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on dimension mismatches.
    pub fn mailman_gwas_subset(
        &self,
        subjects: &[u16],
        y_subset: &[f64],
        n_cols: usize,
    ) -> Result<WsylGwasBlockStats, CoreError> {
        let expected = subjects
            .len()
            .checked_mul(n_cols)
            .ok_or(CoreError::IntegerOverflow {
                context: "WSYL mailman_gwas_subset matrix len",
            })?;
        if y_subset.len() != expected {
            return Err(CoreError::Codec(format!(
                "WSYL mailman_gwas_subset length {} != {} * {}",
                y_subset.len(),
                subjects.len(),
                n_cols
            )));
        }
        let n_sites = self.site_keys.len();
        let mut dict_count = vec![0_u64; self.dict.len()];
        let mut s_acc = vec![0.0_f64; self.dict.len().saturating_mul(n_cols)];
        let mut hom_alt = vec![0_u64; n_sites];

        for (row_idx, &subj) in subjects.iter().enumerate() {
            let s = usize::from(subj);
            let u0 = self.h0_syl.get(s).copied().unwrap_or(0);
            let u1 = self.h1_syl.get(s).copied().unwrap_or(0);
            if u0 == 0 && u1 == 0 {
                continue;
            }
            let row = y_subset
                .get(
                    row_idx.saturating_mul(n_cols)
                        ..row_idx.saturating_add(1).saturating_mul(n_cols),
                )
                .unwrap_or_default();
            Self::accum_gwas_hap(u0, row, n_cols, &mut dict_count, &mut s_acc);
            Self::accum_gwas_hap(u1, row, n_cols, &mut dict_count, &mut s_acc);
            if u0 != 0 && u1 != 0 {
                let p0 = self.dict.get(usize::from(u0)).copied().unwrap_or(0);
                let p1 = self.dict.get(usize::from(u1)).copied().unwrap_or(0);
                let mut both = p0 & p1;
                while both != 0 {
                    let b = usize::try_from(both.trailing_zeros()).unwrap_or(0);
                    both &= both.wrapping_sub(1);
                    if let Some(h) = hom_alt.get_mut(b) {
                        *h += 1;
                    }
                }
            }
        }

        let mut ac = vec![0_u64; n_sites];
        for (&pat, &cnt) in self.dict.iter().zip(&dict_count).skip(1) {
            if cnt == 0 {
                continue;
            }
            let mut bits = pat;
            while bits != 0 {
                let b = usize::try_from(bits.trailing_zeros()).unwrap_or(0);
                bits &= bits.wrapping_sub(1);
                if let Some(slot) = ac.get_mut(b) {
                    *slot = slot.saturating_add(cnt);
                }
            }
        }
        let xx: Vec<u64> = ac
            .iter()
            .zip(&hom_alt)
            .map(|(&a, &h)| a.saturating_add(h.saturating_mul(2)))
            .collect();
        let xty = if n_cols > 0 {
            self.project_dict_dynamic(&s_acc, n_cols)
        } else {
            Vec::new()
        };
        Ok(WsylGwasBlockStats {
            ac,
            hom_alt,
            xx,
            xty,
        })
    }

    fn build_dict_scores(
        &self,
        site_weights: &[(u8, &[f64])],
        n_traits: usize,
    ) -> Result<Vec<f64>, CoreError> {
        for &(bit, w) in site_weights {
            if usize::from(bit) >= self.site_keys.len() {
                return Err(CoreError::Codec(
                    "WSYL site_bit out of block range".to_owned(),
                ));
            }
            if w.len() != n_traits {
                return Err(CoreError::Codec(
                    "WSYL site weight length mismatch".to_owned(),
                ));
            }
        }
        let mut dict_scores = vec![0.0_f64; self.dict.len().saturating_mul(n_traits)];
        for (u, &pat) in self.dict.iter().enumerate().skip(1) {
            let off = u.saturating_mul(n_traits);
            if let Some(dst) = dict_scores.get_mut(off..off.saturating_add(n_traits)) {
                for &(bit, weights) in site_weights {
                    if (pat >> bit) & 1 != 0 {
                        for (d, &w) in dst.iter_mut().zip(weights) {
                            *d += w;
                        }
                    }
                }
            }
        }
        Ok(dict_scores)
    }

    fn project_dict_dynamic(&self, s_acc: &[f64], n_cols: usize) -> Vec<f64> {
        let mut out = vec![0.0_f64; self.site_keys.len().saturating_mul(n_cols)];
        for (u, &pat) in self.dict.iter().enumerate().skip(1) {
            let src_off = u.saturating_mul(n_cols);
            let Some(sum) = s_acc.get(src_off..src_off.saturating_add(n_cols)) else {
                continue;
            };
            let mut bits = pat;
            while bits != 0 {
                let b = usize::try_from(bits.trailing_zeros()).unwrap_or(0);
                bits &= bits.wrapping_sub(1);
                let dst_off = b.saturating_mul(n_cols);
                if let Some(dst) = out.get_mut(dst_off..dst_off.saturating_add(n_cols)) {
                    for (d, &v) in dst.iter_mut().zip(sum) {
                        *d += v;
                    }
                }
            }
        }
        out
    }
}
