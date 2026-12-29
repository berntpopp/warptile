//! Federated rare-variant meta-analysis (Burden, SKAT, SKAT-O, ACAT-V, and optional STAAR-O)
//! from sparse cohort score vectors and regional LD covariance matrices.
//!
//! Compatible with `MetaSTAARlite` (Li et al. 2023) and `BRaVa` summary-statistic formats:
//! each cohort exports dispersion-standardized scores `U_k = S_k / sigma_k^2`, score covariance
//! `Phi_k = G_k' P_k G_k / sigma_k^2`, cohort `AN` (so monomorphic cohorts contribute to meta-AF),
//! and per-variant flip-invariant 4th-cumulant `excess_4` (diagonal kurtosis approximation for
//! unbalanced binary traits; off-diagonal 4th cross-cumulants are not exported in regional LD
//! summaries). Across cohorts, `U_meta = sum_k U_k` and `Phi_meta = sum_k Phi_k` yield exact
//! fixed-effect parity with stratified pooled analysis.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::CoreError;

use crate::analytics::u64_to_f64;
use crate::analytics_case_control::TraitKind;
use crate::analytics_staar::{AnnotationScale, StaarResult};

#[path = "analytics_meta_score.rs"]
mod score;
use self::score::score_meta_gene;

/// Maximum variants allowed in one `(gene, mask, trait)` meta-analysis block (`#35 Part B M8`).
pub const MAX_META_VARIANTS: usize = 5_000;

/// Canonical normalized variant key `(plain_chrom, pos_1based, ref_upper, alt_upper)`.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct VariantKey {
    chrom: String,
    pos_1based: u32,
    ref_allele: String,
    alt_allele: String,
}

impl VariantKey {
    pub(crate) fn new(chrom: &str, pos_1based: u32, ref_a: &str, alt_a: &str) -> Self {
        let plain = chrom
            .strip_prefix("chr")
            .or_else(|| chrom.strip_prefix("CHR"))
            .unwrap_or(chrom);
        Self {
            chrom: plain.to_owned(),
            pos_1based,
            ref_allele: ref_a.to_ascii_uppercase(),
            alt_allele: alt_a.to_ascii_uppercase(),
        }
    }

    fn is_snv(&self) -> bool {
        self.ref_allele.len() == 1
            && self.alt_allele.len() == 1
            && self.ref_allele != self.alt_allele
    }

    /// Returns `(canonical_key, sign)` where SNVs (`len == 1`) are canonicalized
    /// order-independently to lexicographic `ref <= alt` (`#51 B-B1 & B-H2`), while indels and
    /// collapsed super-markers are never swapped (preventing `A:AT` vs `AT:A` collisions).
    fn canonicalize(self) -> (Self, f64) {
        if self.is_snv() && self.ref_allele > self.alt_allele {
            (self.swapped(), -1.0_f64)
        } else {
            (self, 1.0_f64)
        }
    }

    fn swapped(&self) -> Self {
        Self {
            chrom: self.chrom.clone(),
            pos_1based: self.pos_1based,
            ref_allele: self.alt_allele.clone(),
            alt_allele: self.ref_allele.clone(),
        }
    }
}

/// Per-variant summary statistics exported by one cohort for one `(gene, mask, trait)`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VariantSummary {
    /// Display variant identifier (`CHROM:POS:REF:ALT`, 1-based position).
    pub variant_id: String,
    /// Contig name.
    pub chrom: String,
    /// 1-based genomic coordinate.
    pub pos_1based: u32,
    /// Reference (non-effect) allele.
    pub ref_allele: String,
    /// Alternate (effect) allele.
    pub alt_allele: String,
    /// Called subjects in this cohort at this variant.
    pub n: u64,
    /// Cases in this cohort (equals `n` for quantitative traits).
    pub n_cases: u64,
    /// Controls in this cohort (`0` for quantitative traits).
    pub n_controls: u64,
    /// Alternate allele count in this cohort.
    pub ac: u64,
    /// Total allele number in this cohort at this variant.
    pub an: u64,
    /// Dispersion-standardized score `S / dispersion` (`S` for binary traits).
    pub score: f64,
    /// Dispersion-standardized score variance `Var(S) / dispersion` (with SPA calibration if used).
    pub variance: f64,
    /// Dispersion-standardized 4th-cumulant excess term `sum_i kappa_{4,i} g_{ij}^4 / disp^2`.
    #[serde(default)]
    pub excess_4: f64,
    /// Optional functional annotation scores aligned to `GeneSummary::annotation_names`.
    #[serde(default)]
    pub annotations: Vec<Option<f64>>,
}

/// Sparse upper-triangular score covariance entry between two variants within one `(gene, mask, trait)`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CovEntry {
    /// First variant ID matching a `VariantSummary::variant_id` in the same cohort.
    pub var1: String,
    /// Second variant ID matching a `VariantSummary::variant_id` in the same cohort.
    pub var2: String,
    /// Dispersion-standardized score covariance `Phi[var1, var2]`.
    pub cov: f64,
}

/// Exported regional summary block for one `(gene, mask, trait)` in one cohort.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GeneSummary {
    /// Gene symbol or region name.
    pub gene: String,
    /// Gene identifier (`.` for regions or set-list inputs).
    pub gene_id: String,
    /// Mask name.
    pub mask: String,
    /// Trait name.
    pub trait_name: String,
    /// Whether this cohort block is quantitative or case-control (`#35 Part B M7`).
    #[serde(default = "default_trait_kind")]
    pub trait_kind: TraitKind,
    /// Total subjects analysed in this cohort for this `(gene, mask, trait)`.
    #[serde(default)]
    pub cohort_n: u64,
    /// Cases in this cohort (equals `cohort_n` for quantitative traits).
    #[serde(default)]
    pub cohort_cases: u64,
    /// Controls in this cohort (`0` for quantitative traits).
    #[serde(default)]
    pub cohort_controls: u64,
    /// Cohort allele number for monomorphic variants absent from this block (`#35 BLOCKER 7`).
    #[serde(default)]
    pub cohort_an: u64,
    /// Residual dispersion `sigma^2` of this cohort (`1.0` for case-control).
    pub dispersion: f64,
    /// Names of annotation tracks corresponding to `VariantSummary::annotations` (`#35 B-H6`).
    #[serde(default)]
    pub annotation_names: Vec<String>,
    /// Optional explicit annotation scales aligned to `annotation_names` (`#51 Part B M`).
    #[serde(default)]
    pub annotation_scales: Vec<Option<AnnotationScale>>,
    /// Variants in this cohort's mask that failed call-rate QC (so they are NOT treated as
    /// monomorphic with full `cohort_an`, `#51 B-H3`).
    #[serde(default)]
    pub qc_dropped_variants: Vec<String>,
    /// Variant-level score summaries.
    pub variants: Vec<VariantSummary>,
    /// Sparse regional score covariance entries (off-diagonal pairs; diagonal is `variant.variance`).
    pub covariance: Vec<CovEntry>,
}

const fn default_trait_kind() -> TraitKind {
    TraitKind::Quantitative
}

/// Options controlling `warptile meta-gene`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MetaGeneOptions {
    /// Variants with total meta `AC <= collapse_copies` are collapsed into one super-marker for
    /// SKAT, SKAT-O, and ACAT-V (`0` disables collapsing).
    pub collapse_copies: u64,
    /// Maximum meta alternate allele frequency (`AF <= max_af`).
    pub max_af: f64,
    /// Beta density parameters `[a, b]` for MAF weighting.
    pub weights: [f64; 2],
    /// Whether to compute `SKAT-O`.
    pub skat_o: bool,
    /// Whether to compute multi-annotation `STAAR-O` when annotation tracks are present.
    pub staar_o: bool,
}

impl Default for MetaGeneOptions {
    fn default() -> Self {
        Self {
            collapse_copies: 10,
            max_af: 0.01,
            weights: [1.0, 25.0],
            skat_o: true,
            staar_o: false,
        }
    }
}

/// Meta-analysis result for one `(gene, mask, trait)` across cohorts.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct MetaGeneResult {
    /// Gene or region name.
    pub gene: String,
    /// Gene identifier.
    pub gene_id: String,
    /// Mask name.
    pub mask: String,
    /// Trait name.
    pub trait_name: String,
    /// Contig of the first variant.
    pub chrom: String,
    /// 1-based start position of the first variant.
    pub start_1based: u32,
    /// 1-based position of the last variant.
    pub end_1based: u32,
    /// Number of contributing cohorts.
    pub cohorts: u64,
    /// Total sample size summed across cohorts.
    pub n_total: u64,
    /// Total cases summed across cohorts.
    pub n_cases: u64,
    /// Total controls summed across cohorts.
    pub n_controls: u64,
    /// Number of unique variants passing `max_af`.
    pub alleles: u64,
    /// Number of ultra-rare variants collapsed into the super-marker.
    pub collapsed: u64,
    /// Meta-burden effect size (`w' U_meta / (w' Phi_meta w)`).
    pub beta: Option<f64>,
    /// Meta-burden standard error (`(w' Phi_meta w)^-0.5`).
    pub se: Option<f64>,
    /// Meta-Burden p-value (weighted linear burden).
    pub p_burden: Option<f64>,
    /// Meta-SKAT p-value.
    pub p_skat: Option<f64>,
    /// Meta-ACAT-V p-value.
    pub p_acatv: Option<f64>,
    /// Meta-SKAT-O p-value.
    pub p_skato: Option<f64>,
    /// Cauchy combination of Burden, SKAT, and ACAT-V.
    pub p: Option<f64>,
    /// Optional multi-annotation `STAAR-O` result.
    pub staar: Option<StaarResult>,
}

/// Aggregated meta-level data for one unique normalized variant across cohorts.
pub(super) struct MetaVariant {
    pub(super) chrom_display: String,
    pub(super) pos_1based: u32,
    pub(super) ac: u64,
    pub(super) an: u64,
    /// Cohort indices that explicitly reported this variant (used to add monomorphic cohorts' AN).
    pub(super) seen_cohorts: Vec<bool>,
    pub(super) score: f64,
    pub(super) variance: f64,
    pub(super) excess_4: f64,
    pub(super) annotations: Vec<Option<f64>>,
}

/// Per-cohort mapping from raw `variant_id` -> `(canonical VariantKey, sign +1 or -1 for REF/ALT swap)`.
type CohortVariantMap = BTreeMap<String, (VariantKey, f64)>;

/// Runs validated federated rare-variant meta-analysis across one or more cohort [`GeneSummary`]
/// blocks belonging to the same `(gene, mask, trait)`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on mixed quantitative/case-control cohorts, duplicate variants
/// within one cohort, invalid covariance entries, or exceeding [`MAX_META_VARIANTS`].
pub fn meta_analyze_gene_checked(
    summaries: &[&GeneSummary],
    options: &MetaGeneOptions,
) -> Result<Option<MetaGeneResult>, CoreError> {
    let Some(first) = summaries.first() else {
        return Ok(None);
    };
    let expected_kind = first.trait_kind;
    for s in summaries.iter().skip(1) {
        if s.trait_kind != expected_kind {
            return Err(CoreError::Codec(format!(
                "gene {} mask {} trait {}: cannot mix quantitative and case-control cohorts",
                first.gene, first.mask, first.trait_name
            )));
        }
    }

    let mut out = MetaGeneResult {
        gene: first.gene.clone(),
        gene_id: first.gene_id.clone(),
        mask: first.mask.clone(),
        trait_name: first.trait_name.clone(),
        cohorts: u64::try_from(summaries.len()).unwrap_or(u64::MAX),
        ..MetaGeneResult::default()
    };

    let cohort_ans = accumulate_cohort_sizes(summaries, &mut out);
    let (track_union, track_scales) = build_track_union(summaries);
    let (kept, cohort_maps) =
        pool_and_validate_variants(summaries, &cohort_ans, &track_union, options.max_af)?;
    if kept.len() > MAX_META_VARIANTS {
        return Err(CoreError::Codec(format!(
            "gene {} has {} variants (max {MAX_META_VARIANTS})",
            first.gene,
            kept.len()
        )));
    }
    out.alleles = u64::try_from(kept.len()).unwrap_or(u64::MAX);
    if kept.is_empty() {
        return Ok(Some(out));
    }
    if let (Some((_, first_v, _)), Some((_, last_v, _))) = (kept.first(), kept.last()) {
        out.chrom.clone_from(&first_v.chrom_display);
        out.start_1based = first_v.pos_1based;
        out.end_1based = last_v.pos_1based;
    }

    let cov = assemble_meta_covariance(summaries, &kept, &cohort_maps)?;
    score_meta_gene(&kept, &cov, &track_scales, options, &mut out);
    Ok(Some(out))
}

/// Convenience wrapper matching the original `Option` signature (returns `None` on validation error).
#[must_use]
pub fn meta_analyze_gene(
    summaries: &[&GeneSummary],
    options: &MetaGeneOptions,
) -> Option<MetaGeneResult> {
    meta_analyze_gene_checked(summaries, options).ok().flatten()
}

fn accumulate_cohort_sizes(summaries: &[&GeneSummary], out: &mut MetaGeneResult) -> Vec<u64> {
    let mut cohort_ans = Vec::with_capacity(summaries.len());
    for s in summaries {
        let pick = |val: u64, f: fn(&VariantSummary) -> u64, fallback: u64| {
            if val > 0 {
                val
            } else {
                s.variants.iter().map(f).max().unwrap_or(fallback)
            }
        };
        let cohort_n = pick(s.cohort_n, |v| v.n, 0);
        let cohort_cases = pick(s.cohort_cases, |v| v.n_cases, cohort_n);
        let cohort_ctrls = pick(s.cohort_controls, |v| v.n_controls, 0);
        let total_an = pick(s.cohort_an, |v| v.an, cohort_n.saturating_mul(2));
        out.n_total = out.n_total.saturating_add(cohort_n);
        out.n_cases = out.n_cases.saturating_add(cohort_cases);
        out.n_controls = out.n_controls.saturating_add(cohort_ctrls);
        cohort_ans.push(total_an);
    }
    cohort_ans
}

fn build_track_union(summaries: &[&GeneSummary]) -> (Vec<String>, Vec<Option<AnnotationScale>>) {
    let mut map: BTreeMap<String, Option<AnnotationScale>> = BTreeMap::new();
    let mut insert = |name: String, scale: Option<AnnotationScale>| {
        let entry = map.entry(name).or_insert(scale);
        if entry.is_none() {
            *entry = scale;
        }
    };
    for s in summaries {
        if s.annotation_names.is_empty() {
            let max_len = s
                .variants
                .iter()
                .map(|v| v.annotations.len())
                .max()
                .unwrap_or(0);
            for idx in 0..max_len {
                insert(
                    format!("TRACK_{idx}"),
                    s.annotation_scales.get(idx).copied().flatten(),
                );
            }
        } else {
            for (idx, name) in s.annotation_names.iter().enumerate() {
                insert(
                    name.clone(),
                    s.annotation_scales.get(idx).copied().flatten(),
                );
            }
        }
    }
    (map.keys().cloned().collect(), map.into_values().collect())
}

type PooledResult = (Vec<(VariantKey, MetaVariant, f64)>, Vec<CohortVariantMap>);

/// Pools variants by normalized `(chrom, pos, ref, alt)` with REF/ALT swap harmonization,
/// per-cohort duplicate rejection, header-name annotation alignment, and monomorphic cohort `AN`
/// inclusion (`#35 BLOCKER 7, B-H3, B-H6, M8`).
#[allow(clippy::too_many_lines)]
fn pool_and_validate_variants(
    summaries: &[&GeneSummary],
    cohort_ans: &[u64],
    track_union: &[String],
    max_af: f64,
) -> Result<PooledResult, CoreError> {
    let n_cohorts = summaries.len();
    let track_idx: BTreeMap<&str, usize> = track_union
        .iter()
        .enumerate()
        .map(|(i, n)| (n.as_str(), i))
        .collect();
    let mut pooled: BTreeMap<VariantKey, MetaVariant> = BTreeMap::new();
    let mut cohort_maps: Vec<CohortVariantMap> = Vec::with_capacity(n_cohorts);

    for (c_idx, summary) in summaries.iter().enumerate() {
        let mut seen_in_cohort: BTreeSet<VariantKey> = BTreeSet::new();
        let mut vmap: CohortVariantMap = BTreeMap::new();
        for v in &summary.variants {
            if !v.score.is_finite()
                || !v.variance.is_finite()
                || v.variance <= 0.0
                || !v.excess_4.is_finite()
                || v.ac > v.an
            {
                return Err(CoreError::Codec(format!(
                    "invalid variant summary {} in cohort {} (ac={}, an={}, var={})",
                    v.variant_id, c_idx, v.ac, v.an, v.variance
                )));
            }
            let raw_key = VariantKey::new(&v.chrom, v.pos_1based, &v.ref_allele, &v.alt_allele);
            let (canon_key, sign) = raw_key.canonicalize();
            if !seen_in_cohort.insert(canon_key.clone()) {
                return Err(CoreError::Codec(format!(
                    "duplicate variant {} in cohort {} for gene {}",
                    v.variant_id, c_idx, summary.gene
                )));
            }
            if vmap
                .insert(v.variant_id.clone(), (canon_key.clone(), sign))
                .is_some()
            {
                return Err(CoreError::Codec(format!(
                    "duplicate variant_id {} in cohort {} for gene {}",
                    v.variant_id, c_idx, summary.gene
                )));
            }
            let entry = pooled.entry(canon_key).or_insert_with(|| MetaVariant {
                chrom_display: v.chrom.clone(),
                pos_1based: v.pos_1based,
                ac: 0,
                an: 0,
                seen_cohorts: vec![false; n_cohorts],
                score: 0.0,
                variance: 0.0,
                excess_4: 0.0,
                annotations: vec![None; track_union.len()],
            });
            let aligned_ac = if sign < 0.0 {
                v.an.saturating_sub(v.ac)
            } else {
                v.ac
            };
            entry.ac = entry.ac.saturating_add(aligned_ac);
            entry.an = entry.an.saturating_add(v.an);
            if let Some(slot) = entry.seen_cohorts.get_mut(c_idx) {
                *slot = true;
            }
            entry.score += sign * v.score;
            entry.variance += v.variance;
            entry.excess_4 += v.excess_4;
            for (a_idx, &val) in v.annotations.iter().enumerate() {
                let Some(score_val) = val else {
                    continue;
                };
                let t_name = summary
                    .annotation_names
                    .get(a_idx)
                    .map_or("", String::as_str);
                let fallback = format!("TRACK_{a_idx}");
                let lookup = if t_name.is_empty() {
                    fallback.as_str()
                } else {
                    t_name
                };
                if let Some(&u_idx) = track_idx.get(lookup)
                    && let Some(dst) = entry.annotations.get_mut(u_idx)
                    && dst.is_none()
                {
                    *dst = Some(score_val);
                }
            }
        }
        cohort_maps.push(vmap);
    }

    // Parse per-cohort QC-dropped variant keys so they are NOT treated as monomorphic (`#51 B-H3`).
    let dropped_by_cohort: Vec<BTreeSet<VariantKey>> = summaries
        .iter()
        .map(|s| {
            s.qc_dropped_variants
                .iter()
                .filter_map(|vid| {
                    let mut parts = vid.split(':');
                    let (ch, pos_s, r, a) =
                        (parts.next()?, parts.next()?, parts.next()?, parts.next()?);
                    let pos: u32 = pos_s.parse().ok()?;
                    Some(VariantKey::new(ch, pos, r, a).canonicalize().0)
                })
                .collect()
        })
        .collect();

    // Orient SNVs to observed pooled minor allele BEFORE adding monomorphic cohort ANs so pooling
    // is order-independent (`#51 B-H2`), keeps minor-allele Burden signs, and counts absent cohorts
    // as zero minor copies.
    let mut flipped: BTreeSet<VariantKey> = BTreeSet::new();
    for (key, mv) in &mut pooled {
        if key.is_snv() && mv.ac.saturating_mul(2) > mv.an {
            mv.ac = mv.an.saturating_sub(mv.ac);
            mv.score = -mv.score;
            flipped.insert(key.clone());
        }
    }
    if !flipped.is_empty() {
        for (ck, s) in cohort_maps.iter_mut().flat_map(BTreeMap::values_mut) {
            if flipped.contains(ck) {
                *s = -*s;
            }
        }
    }

    // Add monomorphic cohorts' AN, skipping QC-dropped variants and collapsed super-markers.
    for (key, mv) in &mut pooled {
        if key.ref_allele == "COLLAPSED" {
            continue;
        }
        for (c_idx, &seen) in mv.seen_cohorts.iter().enumerate() {
            let dropped = dropped_by_cohort
                .get(c_idx)
                .is_some_and(|s| s.contains(key));
            if !seen
                && !dropped
                && let Some(&c_an) = cohort_ans.get(c_idx)
            {
                mv.an = mv.an.saturating_add(c_an);
            }
        }
    }

    let mut kept: Vec<(VariantKey, MetaVariant, f64)> = pooled
        .into_iter()
        .filter_map(|(key, mv)| {
            if mv.ac == 0 || mv.an == 0 || !mv.variance.is_finite() || mv.variance <= 0.0 {
                return None;
            }
            let is_collapsed = key.ref_allele == "COLLAPSED";
            let af = u64_to_f64(mv.ac) / u64_to_f64(mv.an);
            let maf = af.min(1.0 - af);
            if is_collapsed {
                Some((key, mv, maf.clamp(1e-8, 0.5)))
            } else {
                (maf > 0.0 && maf <= max_af).then_some((key, mv, maf))
            }
        })
        .collect();
    kept.sort_unstable_by(|a, b| {
        a.1.pos_1based
            .cmp(&b.1.pos_1based)
            .then_with(|| a.0.cmp(&b.0))
    });
    Ok((kept, cohort_maps))
}

/// Assembles lower-triangular `Phi_meta = sum_k Phi_k`, rejecting unmatched IDs, duplicate pairs
/// (including symmetric `(a,b)` + `(b,a)` double-counting), and out-of-bound correlations
/// (`#35 B-H4 & Part B M8`).
fn assemble_meta_covariance(
    summaries: &[&GeneSummary],
    kept: &[(VariantKey, MetaVariant, f64)],
    cohort_maps: &[CohortVariantMap],
) -> Result<Vec<Vec<f64>>, CoreError> {
    let m = kept.len();
    let idx_of: BTreeMap<&VariantKey, usize> = kept
        .iter()
        .enumerate()
        .map(|(i, (key, _, _))| (key, i))
        .collect();
    let mut cov: Vec<Vec<f64>> = (0..m)
        .map(|i| {
            let mut row = vec![0.0_f64; i.saturating_add(1)];
            if let (Some(diag), Some((_, mv, _))) = (row.last_mut(), kept.get(i)) {
                *diag = mv.variance;
            }
            row
        })
        .collect();

    for (c_idx, (summary, vmap)) in summaries.iter().zip(cohort_maps).enumerate() {
        let mut seen_pairs: BTreeSet<(VariantKey, VariantKey)> = BTreeSet::new();
        let var_by_id: BTreeMap<&str, f64> = summary
            .variants
            .iter()
            .map(|v| (v.variant_id.as_str(), v.variance))
            .collect();
        for entry in &summary.covariance {
            if !entry.cov.is_finite() {
                return Err(CoreError::Codec(format!(
                    "non-finite covariance for ({}, {}) in cohort {c_idx}",
                    entry.var1, entry.var2
                )));
            }
            let (Some((k1, s1)), Some((k2, s2))) =
                (vmap.get(entry.var1.as_str()), vmap.get(entry.var2.as_str()))
            else {
                return Err(CoreError::Codec(format!(
                    "covariance entry ({}, {}) references unknown variant in cohort {c_idx}",
                    entry.var1, entry.var2
                )));
            };
            if k1 == k2 {
                continue;
            }
            let ordered = if k1 < k2 {
                (k1.clone(), k2.clone())
            } else {
                (k2.clone(), k1.clone())
            };
            if !seen_pairs.insert(ordered) {
                return Err(CoreError::Codec(format!(
                    "duplicate/symmetric covariance entry ({}, {}) in cohort {c_idx}",
                    entry.var1, entry.var2
                )));
            }
            if let (Some(&v1), Some(&v2)) = (
                var_by_id.get(entry.var1.as_str()),
                var_by_id.get(entry.var2.as_str()),
            ) {
                let bound = (1.0 + 1e-5) * (v1 * v2).sqrt();
                if entry.cov.abs() > bound {
                    return Err(CoreError::Codec(format!(
                        "covariance {} exceeds Cauchy-Schwarz bound {bound:.4} for ({}, {})",
                        entry.cov, entry.var1, entry.var2
                    )));
                }
            }
            if let (Some(&i), Some(&j)) = (idx_of.get(k1), idx_of.get(k2)) {
                let (r, c) = (i.max(j), i.min(j));
                if let Some(slot) = cov.get_mut(r).and_then(|row| row.get_mut(c)) {
                    *slot += s1 * s2 * entry.cov;
                }
            }
        }
    }
    Ok(cov)
}
