//! Persistent, WSYL-backed kodama-style phased haplotype compression graph (`WHPG` v1) for
//! sublinear `O(U)` multi-trait `G^T Y`, polygenic scoring `X W`, and exact diploid LD `r^2` (#6).
//!
//! Disposable accelerator derived from phased hard-call `.wtl` tiles: carries a 32-byte cohort /
//! generation digest so any added, removed, or GDPR-scrubbed subject invalidates stale caches.

use std::collections::BTreeMap;

use warptile_codec::WsylBlock;
use warptile_core::{AlleleUid, CoreError, WindowId};

use crate::analytics::usize_to_f64;

#[path = "analytics_svqtl_graph_wire.rs"]
mod wire;

/// Wire magic for persistent [`PhasedHaplotypeGraph`] sidecar files (`.whpg`).
pub const MAGIC_WHPG_V1: [u8; 4] = *b"WHPG";
/// Current wire format version for [`PhasedHaplotypeGraph`].
pub const WHPG_VERSION: u8 = 1;

pub(super) const BACKING_CLADES: u8 = 0;
pub(super) const BACKING_WSYL: u8 = 1;

#[derive(Debug, Clone, PartialEq)]
pub(super) enum GraphBacking {
    /// Clade-deduplicated carrier postings built from arbitrary sparse diploid genotypes.
    Clades {
        clades: Vec<Vec<u32>>,
        variant_postings: Vec<Vec<(usize, f64)>>,
    },
    /// Native `WSYL` 64-site biological haplotype syllable blocks (`O(U)` Mailman execution).
    Wsyl {
        blocks: Vec<WsylBlock>,
        variant_count: usize,
    },
}

/// Optional kodama-style phased haplotype graph (disposable accelerator derived from phased
/// hard-call tiles, #6) for fast multi-trait `G^T Y`, `X W` PRS, and LD `r^2` on large phased
/// cohorts.
#[derive(Debug, Clone, PartialEq)]
pub struct PhasedHaplotypeGraph {
    pub(super) n_samples: usize,
    pub(super) cohort_digest: [u8; 32],
    pub(super) window: Option<WindowId>,
    pub(super) allele_uids: Vec<AlleleUid>,
    pub(super) backing: GraphBacking,
}

impl PhasedHaplotypeGraph {
    /// Builds a compressed phased-haplotype graph from `variant_genotypes` (each variant is a
    /// slice of `(sample_idx, dosage)` with `sample_idx < n_samples` and finite dosage in
    /// `{0.0, 1.0, 2.0}`). Duplicate entries for the same sample are summed rather than dropped.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if any sample index is out of bounds (`>= n_samples`), if any
    /// dosage is non-finite or not in `{0.0, 1.0, 2.0}`, or if a sample's summed dosage exceeds
    /// `2.0`.
    pub fn build(
        n_samples: usize,
        variant_genotypes: &[Vec<(u32, f64)>],
    ) -> Result<Self, CoreError> {
        let mut clade_index: BTreeMap<Vec<u32>, usize> = BTreeMap::new();
        let mut clades: Vec<Vec<u32>> = Vec::new();
        let mut variant_postings = Vec::with_capacity(variant_genotypes.len());

        for (v_idx, entries) in variant_genotypes.iter().enumerate() {
            let mut per_sample: BTreeMap<u32, u8> = BTreeMap::new();
            for &(sample, dos) in entries {
                let s_usize = usize::try_from(sample).map_err(|_| {
                    CoreError::Codec(format!("sample index {sample} overflows usize"))
                })?;
                if s_usize >= n_samples {
                    return Err(CoreError::Codec(format!(
                        "variant {v_idx}: sample index {sample} out of bounds (n_samples={n_samples})"
                    )));
                }
                if !dos.is_finite() {
                    return Err(CoreError::Codec(format!(
                        "variant {v_idx}: non-finite dosage for sample {sample}"
                    )));
                }
                let add_w = if dos.abs() < 1e-9 {
                    0_u8
                } else if (dos - 1.0).abs() < 1e-9 {
                    1_u8
                } else if (dos - 2.0).abs() < 1e-9 {
                    2_u8
                } else {
                    return Err(CoreError::Codec(format!(
                        "variant {v_idx}: unsupported non-integer dosage {dos} for sample {sample} (expected 0, 1, or 2)"
                    )));
                };
                if add_w > 0 {
                    let slot = per_sample.entry(sample).or_insert(0);
                    *slot = slot.saturating_add(add_w);
                    if *slot > 2 {
                        return Err(CoreError::Codec(format!(
                            "variant {v_idx}: summed dosage {} for sample {sample} exceeds diploid max 2",
                            *slot
                        )));
                    }
                }
            }

            let mut by_weight: BTreeMap<u8, Vec<u32>> = BTreeMap::new();
            for (sample, w) in per_sample {
                if w > 0 {
                    by_weight.entry(w).or_default().push(sample);
                }
            }
            let mut refs = Vec::new();
            for (w, members) in by_weight {
                if members.is_empty() {
                    continue;
                }
                let cid = if let Some(&existing) = clade_index.get(&members) {
                    existing
                } else {
                    let id = clades.len();
                    clade_index.insert(members.clone(), id);
                    clades.push(members);
                    id
                };
                refs.push((cid, f64::from(w)));
            }
            variant_postings.push(refs);
        }
        Ok(Self {
            n_samples,
            cohort_digest: [0_u8; 32],
            window: None,
            allele_uids: Vec::new(),
            backing: GraphBacking::Clades {
                clades,
                variant_postings,
            },
        })
    }

    /// Seeds a [`PhasedHaplotypeGraph`] directly from `WSYL` 64-site biological haplotype
    /// syllable blocks in `O(U)` without expanding raw haplotypes.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if any block's universe is smaller than `n_samples` (when
    /// `n_samples > 0`).
    pub fn build_from_wsyl_blocks(
        n_samples: usize,
        blocks: Vec<WsylBlock>,
    ) -> Result<Self, CoreError> {
        let mut variant_count = 0_usize;
        for b in &blocks {
            let u = usize::try_from(b.universe()).unwrap_or(0);
            if n_samples > u {
                return Err(CoreError::Codec(format!(
                    "WSYL block universe {u} smaller than graph n_samples {n_samples}"
                )));
            }
            variant_count = variant_count.saturating_add(b.site_keys().len());
        }
        Ok(Self {
            n_samples,
            cohort_digest: [0_u8; 32],
            window: None,
            allele_uids: Vec::new(),
            backing: GraphBacking::Wsyl {
                blocks,
                variant_count,
            },
        })
    }

    /// Attaches exact [`AlleleUid`] identities for each variant index in `0..variant_count()`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `allele_uids.len() != self.variant_count()`.
    pub fn with_allele_uids(mut self, allele_uids: Vec<AlleleUid>) -> Result<Self, CoreError> {
        if allele_uids.len() != self.variant_count() {
            return Err(CoreError::Codec(format!(
                "WHPG allele_uids len {} != variant_count {}",
                allele_uids.len(),
                self.variant_count()
            )));
        }
        self.allele_uids = allele_uids;
        Ok(self)
    }

    /// Variant [`AlleleUid`] identities (empty if built without UIDs).
    #[must_use]
    pub fn allele_uids(&self) -> &[AlleleUid] {
        &self.allele_uids
    }

    /// Attaches a cohort/generation digest (and optional host [`WindowId`]) used to detect stale
    /// sidecar caches after subject additions, replacements, or GDPR erasures.
    #[must_use]
    pub const fn with_metadata(
        mut self,
        cohort_digest: [u8; 32],
        window: Option<WindowId>,
    ) -> Self {
        self.cohort_digest = cohort_digest;
        self.window = window;
        self
    }

    /// Returns `true` if this graph's recorded cohort digest matches `expected`.
    #[must_use]
    pub fn is_valid_for_digest(&self, expected: [u8; 32]) -> bool {
        self.cohort_digest == expected
    }

    /// Cohort digest recorded in this graph.
    #[must_use]
    pub const fn cohort_digest(&self) -> [u8; 32] {
        self.cohort_digest
    }

    /// Optional host window recorded in this graph.
    #[must_use]
    pub const fn window(&self) -> Option<WindowId> {
        self.window
    }

    /// Number of samples represented in this graph.
    #[must_use]
    pub const fn sample_count(&self) -> usize {
        self.n_samples
    }

    /// Total number of variants represented in this graph.
    #[must_use]
    pub fn variant_count(&self) -> usize {
        match &self.backing {
            GraphBacking::Clades {
                variant_postings, ..
            } => variant_postings.len(),
            GraphBacking::Wsyl { variant_count, .. } => *variant_count,
        }
    }

    /// Number of unique deduplicated haplotype clades (or unique `WSYL` dictionary syllables).
    #[must_use]
    pub fn clade_count(&self) -> usize {
        match &self.backing {
            GraphBacking::Clades { clades, .. } => clades.len(),
            GraphBacking::Wsyl { blocks, .. } => blocks.iter().map(|b| b.dict().len()).sum(),
        }
    }

    /// Underlying `WSYL` blocks when WSYL-backed.
    #[must_use]
    pub fn wsyl_blocks(&self) -> Option<&[WsylBlock]> {
        match &self.backing {
            GraphBacking::Wsyl { blocks, .. } => Some(blocks),
            GraphBacking::Clades { .. } => None,
        }
    }

    /// Multiplies `G^T * Y` for `traits` (each trait has length `n_samples`), returning a
    /// `[variant][trait]` matrix identical to dense genotype-trait multiplication (`< 1e-12`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if any trait vector length differs from `n_samples`.
    pub fn multiply_traits(&self, traits: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, CoreError> {
        for t in traits {
            if t.len() != self.n_samples {
                return Err(CoreError::Codec(format!(
                    "trait length {} does not match graph sample count {}",
                    t.len(),
                    self.n_samples
                )));
            }
        }
        let n_traits = traits.len();
        match &self.backing {
            GraphBacking::Wsyl {
                blocks,
                variant_count,
            } => {
                let mut flat_y = vec![0.0_f64; self.n_samples.saturating_mul(n_traits)];
                for (t_idx, col) in traits.iter().enumerate() {
                    for (s_idx, &val) in col.iter().enumerate() {
                        if let Some(slot) = flat_y.get_mut(s_idx.saturating_mul(n_traits) + t_idx) {
                            *slot = val;
                        }
                    }
                }
                let mut out = Vec::with_capacity(*variant_count);
                for block in blocks {
                    let rows = block.mailman_xty_dynamic(&flat_y, n_traits, self.n_samples)?;
                    out.extend(rows.into_iter().map(|(_, row)| row));
                }
                Ok(out)
            }
            GraphBacking::Clades {
                clades,
                variant_postings,
            } => {
                let mut clade_sums: Vec<Vec<f64>> = Vec::with_capacity(clades.len());
                for members in clades {
                    let mut sums = vec![0.0_f64; n_traits];
                    for &sample in members {
                        let idx = usize::try_from(sample).unwrap_or(usize::MAX);
                        for (t_idx, trait_vec) in traits.iter().enumerate() {
                            if let (Some(&val), Some(acc)) =
                                (trait_vec.get(idx), sums.get_mut(t_idx))
                            {
                                *acc += val;
                            }
                        }
                    }
                    clade_sums.push(sums);
                }
                let mut out = Vec::with_capacity(variant_postings.len());
                for postings in variant_postings {
                    let mut row = vec![0.0_f64; n_traits];
                    for &(cid, weight) in postings {
                        if let Some(cs) = clade_sums.get(cid) {
                            for (acc, &val) in row.iter_mut().zip(cs.iter()) {
                                *acc += weight * val;
                            }
                        }
                    }
                    out.push(row);
                }
                Ok(out)
            }
        }
    }

    /// Subset `G^T * Y` over selected `subjects`, where each trait vector in `traits_subset` has
    /// length `subjects.len()`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on dimension mismatches or out-of-range subjects.
    pub fn multiply_traits_subset(
        &self,
        subjects: &[u16],
        traits_subset: &[Vec<f64>],
    ) -> Result<Vec<Vec<f64>>, CoreError> {
        for t in traits_subset {
            if t.len() != subjects.len() {
                return Err(CoreError::Codec(format!(
                    "subset trait length {} does not match subject count {}",
                    t.len(),
                    subjects.len()
                )));
            }
        }
        for &subj in subjects {
            if usize::from(subj) >= self.n_samples {
                return Err(CoreError::Codec(format!(
                    "subset subject {subj} out of bounds (n_samples={})",
                    self.n_samples
                )));
            }
        }
        let n_traits = traits_subset.len();
        match &self.backing {
            GraphBacking::Wsyl {
                blocks,
                variant_count,
            } => {
                let mut flat_y = vec![0.0_f64; subjects.len().saturating_mul(n_traits)];
                for (t_idx, col) in traits_subset.iter().enumerate() {
                    for (r_idx, &val) in col.iter().enumerate() {
                        if let Some(slot) = flat_y.get_mut(r_idx.saturating_mul(n_traits) + t_idx) {
                            *slot = val;
                        }
                    }
                }
                let mut out = Vec::with_capacity(*variant_count);
                for block in blocks {
                    let stats = block.mailman_gwas_subset(subjects, &flat_y, n_traits)?;
                    for site_i in 0..block.site_keys().len() {
                        let start = site_i.saturating_mul(n_traits);
                        out.push(
                            stats
                                .xty
                                .get(start..start.saturating_add(n_traits))
                                .unwrap_or_default()
                                .to_vec(),
                        );
                    }
                }
                Ok(out)
            }
            GraphBacking::Clades { .. } => {
                let mut full_traits: Vec<Vec<f64>> = vec![vec![0.0; self.n_samples]; n_traits];
                for (t_idx, sub_col) in traits_subset.iter().enumerate() {
                    if let Some(full_col) = full_traits.get_mut(t_idx) {
                        for (&subj, &val) in subjects.iter().zip(sub_col) {
                            let s = usize::from(subj);
                            let slot = full_col.get_mut(s).ok_or_else(|| {
                                CoreError::Codec("subset subject out of bounds".to_owned())
                            })?;
                            *slot += val;
                        }
                    }
                }
                self.multiply_traits(&full_traits)
            }
        }
    }

    /// Computes multi-trait polygenic scores `X · W` (`[sample][trait]`) directly in compressed
    /// space (`O((U * k + 2W) * T)` when WSYL-backed).
    ///
    /// Each element of `variant_weights` is `(variant_idx, &[f64; n_traits])`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on out-of-range variant indices or weight length mismatches.
    pub fn score_prs(
        &self,
        variant_weights: &[(usize, &[f64])],
        n_traits: usize,
    ) -> Result<Vec<Vec<f64>>, CoreError> {
        let mut flat = vec![0.0_f64; self.n_samples.saturating_mul(n_traits)];
        match &self.backing {
            GraphBacking::Wsyl {
                blocks,
                variant_count,
            } => {
                let mut by_block: BTreeMap<usize, Vec<(u8, &[f64])>> = BTreeMap::new();
                let mut offsets = Vec::with_capacity(blocks.len() + 1);
                let mut acc = 0_usize;
                for b in blocks {
                    offsets.push(acc);
                    acc = acc.saturating_add(b.site_keys().len());
                }
                offsets.push(acc);
                for &(v_idx, w) in variant_weights {
                    if v_idx >= *variant_count {
                        return Err(CoreError::Codec(
                            "PRS variant index out of bounds".to_owned(),
                        ));
                    }
                    if w.len() != n_traits {
                        return Err(CoreError::Codec("PRS weight length mismatch".to_owned()));
                    }
                    let b_idx = offsets
                        .partition_point(|&off| off <= v_idx)
                        .saturating_sub(1);
                    let bit = u8::try_from(v_idx - offsets.get(b_idx).copied().unwrap_or(0))
                        .map_err(|_| CoreError::Codec("WSYL bit overflow".to_owned()))?;
                    by_block.entry(b_idx).or_default().push((bit, w));
                }
                for (b_idx, sw) in by_block {
                    if let Some(block) = blocks.get(b_idx) {
                        block.mailman_xw_dynamic(&sw, n_traits, self.n_samples, &mut flat)?;
                    }
                }
            }
            GraphBacking::Clades {
                clades,
                variant_postings,
            } => {
                let mut clade_w = vec![0.0_f64; clades.len().saturating_mul(n_traits)];
                for &(v_idx, w) in variant_weights {
                    let postings = variant_postings.get(v_idx).ok_or_else(|| {
                        CoreError::Codec("PRS variant index out of bounds".to_owned())
                    })?;
                    if w.len() != n_traits {
                        return Err(CoreError::Codec("PRS weight length mismatch".to_owned()));
                    }
                    for &(cid, mult) in postings {
                        let off = cid.saturating_mul(n_traits);
                        if let Some(dst) = clade_w.get_mut(off..off.saturating_add(n_traits)) {
                            for (d, &v) in dst.iter_mut().zip(w) {
                                *d += mult * v;
                            }
                        }
                    }
                }
                for (cid, members) in clades.iter().enumerate() {
                    let off = cid.saturating_mul(n_traits);
                    let src = clade_w
                        .get(off..off.saturating_add(n_traits))
                        .unwrap_or_default();
                    if src.iter().all(|&v| v == 0.0) {
                        continue;
                    }
                    for &sample in members {
                        let s = usize::try_from(sample).unwrap_or(usize::MAX);
                        let dst_off = s.saturating_mul(n_traits);
                        if let Some(dst) = flat.get_mut(dst_off..dst_off.saturating_add(n_traits)) {
                            for (d, &v) in dst.iter_mut().zip(src) {
                                *d += v;
                            }
                        }
                    }
                }
            }
        }
        if n_traits == 0 {
            return Ok(vec![Vec::new(); self.n_samples]);
        }
        Ok(flat.chunks(n_traits).map(<[f64]>::to_vec).collect())
    }

    /// Exact diploid Pearson squared correlation `r^2` between variants `site_a` and `site_b`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if either site index is out of bounds.
    pub fn pairwise_r2(&self, site_a: usize, site_b: usize) -> Result<f64, CoreError> {
        let mut da = vec![0.0_f64; self.n_samples];
        let mut db = vec![0.0_f64; self.n_samples];
        self.fill_variant_dosages(site_a, &mut da)?;
        self.fill_variant_dosages(site_b, &mut db)?;
        let n = usize_to_f64(self.n_samples);
        if n <= 1.0 {
            return Ok(0.0);
        }
        let (mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for (&x, &y) in da.iter().zip(&db) {
            sx += x;
            sy += y;
            sxx += x * x;
            syy += y * y;
            sxy += x * y;
        }
        let vx = n * sxx - sx * sx;
        let vy = n * syy - sy * sy;
        if vx <= 0.0 || vy <= 0.0 {
            return Ok(0.0);
        }
        let cov = n * sxy - sx * sy;
        Ok((cov * cov) / (vx * vy))
    }

    fn fill_variant_dosages(&self, v_idx: usize, out: &mut [f64]) -> Result<(), CoreError> {
        out.fill(0.0);
        match &self.backing {
            GraphBacking::Wsyl { blocks, .. } => {
                let mut acc = 0_usize;
                for block in blocks {
                    let len = block.site_keys().len();
                    if v_idx < acc + len {
                        let bit = u8::try_from(v_idx - acc)
                            .map_err(|_| CoreError::Codec("WSYL bit overflow".to_owned()))?;
                        for (s, slot) in out.iter_mut().enumerate() {
                            if let Ok(s16) = u16::try_from(s) {
                                *slot = f64::from(block.dosage(bit, s16));
                            }
                        }
                        return Ok(());
                    }
                    acc += len;
                }
                Err(CoreError::Codec("variant index out of bounds".to_owned()))
            }
            GraphBacking::Clades {
                clades,
                variant_postings,
            } => {
                let postings = variant_postings
                    .get(v_idx)
                    .ok_or_else(|| CoreError::Codec("variant index out of bounds".to_owned()))?;
                for &(cid, w) in postings {
                    if let Some(members) = clades.get(cid) {
                        for &s in members {
                            if let Some(slot) =
                                out.get_mut(usize::try_from(s).unwrap_or(usize::MAX))
                            {
                                *slot += w;
                            }
                        }
                    }
                }
                Ok(())
            }
        }
    }
}
