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

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_core::CoreError;

use crate::analytics_case_control::TraitKind;
use crate::analytics_staar::{AnnotationScale, StaarResult};

#[path = "analytics_meta_burden.rs"]
mod burden;
#[path = "analytics_meta_pool.rs"]
mod pool;
#[path = "analytics_meta_score.rs"]
mod score;
use self::burden::score_meta_gene_burden;
use self::pool::{
    accumulate_cohort_sizes, assemble_meta_covariance, build_track_union,
    pool_and_validate_variants,
};
use self::score::score_meta_gene;

/// Maximum variants allowed in one `(gene, mask, trait)` meta-analysis block (`#35 Part B M8`).
pub const MAX_META_VARIANTS: usize = 5_000;

/// Optional symbolic SV span discriminator extracted from `VARIANT_ID` (`pos-end` or `pos+svlen`)
/// so co-located nested SVs at the same `POS` remain distinct (`#86.1`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum SvSpanKey {
    #[default]
    None,
    /// 1-based inclusive end coordinate (`chrom:pos-end:ref:alt`).
    End(u32),
    /// Positive insertion length (`chrom:pos+svlen:ref:<INS>`).
    InsLen(u32),
}

/// Canonical normalized variant key `(plain_chrom, pos_1based, span, ref_upper, alt_upper, disambig)`.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct VariantKey {
    pub(super) chrom: String,
    pub(super) pos_1based: u32,
    pub(super) span: SvSpanKey,
    pub(super) ref_allele: String,
    pub(super) alt_allele: String,
    /// Optional `#<hex>` disambiguator for distinct `AlleleUid`s sharing identical coordinates
    /// (e.g. `SVCLAIM=D` vs `J` at the exact same `(chrom, pos, end, ref, alt)`, `#86` M5).
    pub(super) disambig: Option<String>,
}

impl VariantKey {
    pub(crate) fn with_span(
        chrom: &str,
        pos_1based: u32,
        span: SvSpanKey,
        ref_a: &str,
        alt_a: &str,
        disambig: Option<String>,
    ) -> Self {
        let plain = chrom
            .strip_prefix("chr")
            .or_else(|| chrom.strip_prefix("CHR"))
            .unwrap_or(chrom);
        Self {
            chrom: plain.to_owned(),
            pos_1based,
            span,
            ref_allele: ref_a.to_ascii_uppercase(),
            alt_allele: alt_a.to_ascii_uppercase(),
            disambig,
        }
    }

    /// Base locus key `(plain_chrom, pos_1based, ref_upper, alt_upper)` without span or disambiguator.
    pub(super) fn base_key(&self) -> (&str, u32, &str, &str) {
        (
            self.chrom.as_str(),
            self.pos_1based,
            self.ref_allele.as_str(),
            self.alt_allele.as_str(),
        )
    }

    /// Builds a [`VariantKey`] from a [`VariantSummary`], extracting any `pos-end`, `pos+svlen`,
    /// or `#<hex>` disambiguator embedded in `variant_id` while staying compatible with legacy
    /// `chrom:pos:ref:alt` files (`#86.1`, M5).
    pub(crate) fn from_summary(v: &VariantSummary) -> Self {
        let (core_id, disambig) = split_disambig(&v.variant_id);
        let span = parse_pos_token_span(core_id.split(':').nth(1).unwrap_or(""));
        Self::with_span(
            &v.chrom,
            v.pos_1based,
            span,
            &v.ref_allele,
            &v.alt_allele,
            disambig,
        )
    }

    /// Parses a `VARIANT_ID` (`chrom:pos:ref:alt`, `chrom:pos-end:ref:alt`, or
    /// `chrom:pos+svlen:ref:<INS>`, with optional `#<hex>` suffix) into a [`VariantKey`],
    /// supporting colons inside symbolic ALTs such as `<DUP:TANDEM>`.
    pub(crate) fn parse_variant_id(vid: &str) -> Option<Self> {
        let (core_id, disambig) = split_disambig(vid);
        let mut parts = core_id.splitn(4, ':');
        let (ch, pos_s, r, a) = (parts.next()?, parts.next()?, parts.next()?, parts.next()?);
        let (pos, span) = parse_pos_and_span(pos_s)?;
        Some(Self::with_span(ch, pos, span, r, a, disambig))
    }

    fn is_snv(&self) -> bool {
        self.span == SvSpanKey::None
            && self.disambig.is_none()
            && self.ref_allele.len() == 1
            && self.alt_allele.len() == 1
            && self.ref_allele != self.alt_allele
    }

    /// Returns `(canonical_key, sign)` where SNVs (`len == 1`) are canonicalized
    /// order-independently to lexicographic `ref <= alt` (`#51 B-B1 & B-H2`), while indels,
    /// symbolic SVs, and collapsed super-markers are never swapped.
    pub(super) fn canonicalize(self) -> (Self, f64) {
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
            span: self.span,
            ref_allele: self.alt_allele.clone(),
            alt_allele: self.ref_allele.clone(),
            disambig: self.disambig.clone(),
        }
    }
}

fn split_disambig(vid: &str) -> (&str, Option<String>) {
    match vid.rsplit_once('#') {
        Some((head, tail)) if !tail.is_empty() => (head, Some(tail.to_owned())),
        _ => (vid, None),
    }
}

fn parse_pos_token_span(pos_token: &str) -> SvSpanKey {
    if let Some((_, end_s)) = pos_token.split_once('-')
        && let Ok(end) = end_s.parse::<u32>()
    {
        return SvSpanKey::End(end);
    }
    if let Some((_, len_s)) = pos_token.split_once('+')
        && let Ok(len) = len_s.parse::<u32>()
    {
        return SvSpanKey::InsLen(len);
    }
    SvSpanKey::None
}

fn parse_pos_and_span(pos_token: &str) -> Option<(u32, SvSpanKey)> {
    if let Some((pos_s, end_s)) = pos_token.split_once('-') {
        return Some((pos_s.parse().ok()?, SvSpanKey::End(end_s.parse().ok()?)));
    }
    if let Some((pos_s, len_s)) = pos_token.split_once('+') {
        return Some((pos_s.parse().ok()?, SvSpanKey::InsLen(len_s.parse().ok()?)));
    }
    Some((pos_token.parse().ok()?, SvSpanKey::None))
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
    /// Whether this mask is a negative-control / calibration mask excluded from `MASK = ALL` (`#84.2`).
    #[serde(default)]
    pub is_control: bool,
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

/// Pooling mode for `warptile meta-gene` (`#86.1`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum MetaGeneMode {
    /// Exact variant-level score & LD covariance pooling (Burden, SKAT, SKAT-O, ACAT-V, STAAR-O).
    #[default]
    Variant,
    /// Cross-kit gene-level IVW burden meta-analysis (no cross-cohort breakpoint matching needed).
    GeneBurden,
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
    /// Pooling mode (`Variant` default vs cross-kit `GeneBurden`).
    #[serde(default)]
    pub mode: MetaGeneMode,
}

impl Default for MetaGeneOptions {
    fn default() -> Self {
        Self {
            collapse_copies: 1,
            max_af: 0.01,
            weights: [1.0, 25.0],
            skat_o: true,
            staar_o: false,
            mode: MetaGeneMode::Variant,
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
    /// Whether this mask is a negative-control / calibration mask excluded from `MASK = ALL` (`#84.2`).
    #[serde(default)]
    pub is_control: bool,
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
pub(super) type CohortVariantMap = BTreeMap<String, (VariantKey, f64)>;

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

    let is_control = summaries.iter().any(|s| s.is_control);
    let mut out = MetaGeneResult {
        gene: first.gene.clone(),
        gene_id: first.gene_id.clone(),
        mask: first.mask.clone(),
        is_control,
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
    if options.mode == MetaGeneMode::GeneBurden {
        score_meta_gene_burden(summaries, &kept, &cohort_maps, &mut out)?;
        return Ok(Some(out));
    }
    out.alleles = u64::try_from(kept.len()).unwrap_or(u64::MAX);
    if kept.is_empty() {
        return Ok(Some(out));
    }
    if let Some((_, first_v, _)) = kept.first() {
        out.chrom.clone_from(&first_v.chrom_display);
    }
    let mut real_pos = kept.iter().map(|(_, v, _)| v.pos_1based).filter(|&p| p > 0);
    if let Some(first_p) = real_pos.next() {
        out.start_1based = first_p;
        out.end_1based = real_pos.next_back().unwrap_or(first_p);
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
