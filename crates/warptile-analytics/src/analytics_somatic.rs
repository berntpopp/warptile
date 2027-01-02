//! Matched tumor-normal & ultra-deep ctDNA somatic filtering engine + Axis-3 callable-territory
//! Tumor Mutational Burden (`TMB`, mutations/Mb).
//!
//! Filters somatic calls in the physically disjoint Somatic partition using:
//! - Tumor Log-Odds (`TLOD`, clamped to `0.0` when observed VAF `<=` base error rate) and
//!   Tumor-in-Normal (`TiN`)-aware Normal Log-Odds (`NLOD`),
//! - Chemistry-specific one-sided binomial read-orientation bias (`F1R2` for `G>T`/`C>T`,
//!   `F2R1` for `C>A`/`G>A` `OxoG`/FFPE damage per Picard `CollectOxoGMetrics` / GATK),
//! - Symmetric Odds Ratio (`SOR`) strand bias,
//! - Tumor/normal VAF ratio (`min_tumor_normal_vaf_ratio`) & max normal VAF,
//! - Allele-exact in-store Roaring [`PanelOfNormals`] artifact masking,
//! - Ultra-deep ctDNA/MRD precision (`vaf` as `f64`, supporting `0.01%–0.1%` duplex calls).

use serde::{Deserialize, Serialize};
use warptile_core::{AlleleUid, ContigId, GlobalSubjectId};

use crate::analytics_pon::PanelOfNormals;
use crate::analytics_stats::regularized_beta;

/// Clinical specimen role for matched tumor-normal and longitudinal ctDNA linkage.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SpecimenRole {
    /// Matched constitutional normal tissue/blood.
    Normal,
    /// Primary solid tumor biopsy/resection.
    PrimaryTumor,
    /// Metastatic lesion.
    Metastasis,
    /// Circulating tumor DNA (liquid biopsy / MRD duplex sequencing).
    CfDna,
}

/// Matched tumor-normal (or longitudinal liquid-biopsy) sample pairing metadata.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TumorNormalPair {
    /// Anonymized patient/case identifier linking paired specimens.
    pub patient_id: String,
    /// Tumor or ctDNA specimen subject ID.
    pub tumor_subject: GlobalSubjectId,
    /// Specimen role (`primary_tumor`, `metastasis`, `cf_dna`).
    pub specimen_role: SpecimenRole,
    /// Optional matched constitutional normal subject ID.
    pub matched_normal: Option<GlobalSubjectId>,
    /// Estimated tumor purity (`0.0..=1.0`), if known.
    pub purity: Option<f64>,
    /// Estimated average tumor ploidy, if known.
    pub ploidy: Option<f64>,
}

/// Full-precision somatic evidence for one candidate somatic variant call.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SomaticCallEvidence {
    /// Contig ID.
    pub contig: ContigId,
    /// 0-based position.
    pub pos_0based: u32,
    /// Reference bases (case-insensitive; normalized internally).
    pub ref_bases: String,
    /// Alternate bases (case-insensitive; normalized internally).
    pub alt_bases: String,
    /// Optional trinucleotide context (`5'-REF-3'`, e.g. `"ACG"`).
    #[serde(default)]
    pub trinuc_context: Option<String>,
    /// Optional universal `AlleleUid`.
    #[serde(default)]
    pub allele_uid: Option<AlleleUid>,
    /// Tumor reference read count.
    pub tumor_ref_reads: u32,
    /// Tumor alternate read count.
    pub tumor_alt_reads: u32,
    /// Normal reference read count (`0` for tumor-only).
    pub normal_ref_reads: u32,
    /// Normal alternate read count (`0` for tumor-only).
    pub normal_alt_reads: u32,
    /// Optional precomputed tumor log-odds (`TLOD`); calculated from read counts if `None`.
    #[serde(default)]
    pub tlod: Option<f64>,
    /// Optional precomputed normal log-odds (`NLOD`); calculated from read counts if `None`.
    #[serde(default)]
    pub nlod: Option<f64>,
    /// `F1R2` read-pair orientation alternate read count (detects `OxoG` `G>T` / FFPE `C>T`).
    pub f1r2_alt: u32,
    /// `F2R1` read-pair orientation alternate read count (detects `OxoG` `C>A` / FFPE `G>A`).
    pub f2r1_alt: u32,
    /// Forward-strand reference read count (for strand bias `SOR`).
    pub fwd_ref: u32,
    /// Reverse-strand reference read count.
    pub rev_ref: u32,
    /// Forward-strand alternate read count.
    pub fwd_alt: u32,
    /// Reverse-strand alternate read count.
    pub rev_alt: u32,
    /// Whether the variant lies within a coding/CDS target region for coding TMB (default `false`
    /// so unannotated intergenic calls are never silently inflated into coding TMB).
    #[serde(default)]
    pub in_coding_territory: bool,
}

impl SomaticCallEvidence {
    /// Total tumor read depth (`tumor_ref_reads + tumor_alt_reads`).
    #[must_use]
    pub const fn tumor_dp(&self) -> u32 {
        self.tumor_ref_reads.saturating_add(self.tumor_alt_reads)
    }

    /// Total normal read depth (`normal_ref_reads + normal_alt_reads`).
    #[must_use]
    pub const fn normal_dp(&self) -> u32 {
        self.normal_ref_reads.saturating_add(self.normal_alt_reads)
    }

    /// Full-precision tumor variant allele fraction (`0.0..=1.0`, supports `0.0001` ctDNA calls).
    #[must_use]
    pub fn tumor_vaf(&self) -> f64 {
        let dp = self.tumor_dp();
        if dp == 0 {
            0.0
        } else {
            f64::from(self.tumor_alt_reads) / f64::from(dp)
        }
    }

    /// Full-precision normal variant allele fraction (`0.0..=1.0`).
    #[must_use]
    pub fn normal_vaf(&self) -> f64 {
        let dp = self.normal_dp();
        if dp == 0 {
            0.0
        } else {
            f64::from(self.normal_alt_reads) / f64::from(dp)
        }
    }

    /// Computes or returns `TLOD` (log10 likelihood ratio of somatic variant at observed VAF vs.
    /// base sequencing error rate `err_rate`). Clamps to `0.0` when `f_hat <= e` so sub-error
    /// observations never yield positive somatic evidence.
    #[must_use]
    pub fn effective_tlod(&self, err_rate: f64) -> f64 {
        if let Some(t) = self.tlod {
            return t;
        }
        let k = f64::from(self.tumor_alt_reads);
        let r = f64::from(self.tumor_ref_reads);
        let dp = k + r;
        if dp <= 0.0 || k <= 0.0 {
            return 0.0;
        }
        let e = err_rate.clamp(1e-6, 0.25);
        let f_hat = (k / dp).clamp(1e-6, 1.0 - 1e-6);
        if f_hat <= e {
            return 0.0;
        }
        (k * (f_hat / e).log10() + r * ((1.0 - f_hat) / (1.0 - e)).log10()).max(0.0)
    }

    /// Computes or returns `NLOD` (log10 likelihood ratio of somatic/error model vs. heterozygous
    /// germline variant at `p = 0.5`), optionally accounting for Tumor-in-Normal (`TiN`)
    /// contamination `max_tin_fraction` (e.g. `0.0` for pure normal, `0.02` for 2% `TiN`).
    #[must_use]
    pub fn effective_nlod_with_tin(&self, err_rate: f64, max_tin_fraction: f64) -> f64 {
        if let Some(n) = self.nlod {
            return n;
        }
        let k = f64::from(self.normal_alt_reads);
        let r = f64::from(self.normal_ref_reads);
        if k + r <= 0.0 {
            return 0.0;
        }
        let tin = max_tin_fraction.clamp(0.0, 0.25);
        let p_somatic = (err_rate + tin * self.tumor_vaf()).clamp(1e-6, 0.45);
        k * (p_somatic / 0.5).log10() + r * ((1.0 - p_somatic) / 0.5).log10()
    }

    /// Computes or returns `NLOD` assuming zero Tumor-in-Normal contamination.
    #[must_use]
    pub fn effective_nlod(&self, err_rate: f64) -> f64 {
        self.effective_nlod_with_tin(err_rate, 0.0)
    }

    /// Computes Symmetric Odds Ratio (`SOR`) strand-bias statistic (GATK/Mutect2 standard).
    #[must_use]
    pub fn strand_odds_ratio(&self) -> f64 {
        let r_fwd = f64::from(self.fwd_ref) + 1.0;
        let r_rev = f64::from(self.rev_ref) + 1.0;
        let a_fwd = f64::from(self.fwd_alt) + 1.0;
        let a_rev = f64::from(self.rev_alt) + 1.0;
        let r = (r_fwd * a_rev) / (r_rev * a_fwd);
        let sym_ratio = r + (1.0 / r);
        let ref_ratio = r_fwd.min(r_rev) / r_fwd.max(r_rev);
        let alt_ratio = a_fwd.min(a_rev) / a_fwd.max(a_rev);
        (sym_ratio * (ref_ratio / alt_ratio)).max(1.0).ln()
    }

    /// Returns the expected artifact read count `(k_artifact, total)` for chemistry-specific
    /// `OxoG` (`G>T` -> `F1R2`, `C>A` -> `F2R1`) and FFPE deamination (`C>T` -> `F1R2`, `G>A` ->
    /// `F2R1`) orientation damage (Picard `CollectOxoGMetrics` / GATK standard), or `None` for
    /// non-artifact substitution classes.
    #[must_use]
    pub fn artifact_orientation_counts(&self) -> Option<(u32, u32)> {
        let r = self.ref_bases.trim().to_ascii_uppercase();
        let a = self.alt_bases.trim().to_ascii_uppercase();
        let total = self.f1r2_alt.saturating_add(self.f2r1_alt);
        match (r.as_str(), a.as_str()) {
            // OxoG G>T and FFPE C>T damage manifest specifically on F1R2 read pairs.
            ("G" | "C", "T") => Some((self.f1r2_alt, total)),
            // Complementary strand OxoG C>A and FFPE G>A manifest specifically on F2R1 read pairs.
            ("C" | "G", "A") => Some((self.f2r1_alt, total)),
            _ => None,
        }
    }

    /// Returns `true` if this SNV is susceptible to `OxoG` (`G>T`/`C>A`) or FFPE (`C>T`/`G>A`)
    /// read-orientation damage (case-insensitive).
    #[must_use]
    pub fn is_orientation_artifact_class(&self) -> bool {
        self.artifact_orientation_counts().is_some()
    }

    /// Exact one-sided binomial tail probability `P(Binomial(n, 0.5) >= k_artifact)` testing for
    /// enrichment strictly in the chemistry-expected artifact read orientation.
    ///
    /// Returns `1.0` for non-artifact substitution classes or when `f1r2 + f2r1 == 0`.
    #[must_use]
    pub fn orientation_artifact_p_value(&self) -> f64 {
        let Some((k_art, n)) = self.artifact_orientation_counts() else {
            return 1.0;
        };
        if n == 0 {
            return 1.0;
        }
        binomial_upper_tail_half(n, k_art)
    }

    /// Computes read-orientation skew fraction in the artifact orientation (`k_art / (f1r2+f2r1)`),
    /// or `0.5` when not an artifact class or total is zero.
    #[must_use]
    pub fn orientation_bias_fraction(&self) -> f64 {
        let Some((k_art, total)) = self.artifact_orientation_counts() else {
            return 0.5;
        };
        if total == 0 {
            return 0.5;
        }
        f64::from(k_art) / f64::from(total)
    }
}

/// Exact one-sided `P(Binomial(n, 0.5) >= k)`, which is an incomplete beta function.
fn binomial_upper_tail_half(n: u32, k: u32) -> f64 {
    if k == 0 {
        return 1.0;
    }
    if k > n {
        return 0.0;
    }
    regularized_beta(f64::from(k), f64::from(n - k) + 1.0, 0.5, 0.5)
}

/// Reason a somatic candidate was filtered out.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SomaticFilterFlag {
    /// Present in Panel of Normals (`PoN`).
    PanelOfNormals,
    /// Tumor log-odds below `min_tlod`.
    LowTlod,
    /// Normal log-odds below `min_nlod` (germline contamination risk).
    GermlineRisk,
    /// Tumor depth below `min_tumor_dp`.
    LowTumorDepth,
    /// Normal depth below `min_normal_dp`.
    LowNormalDepth,
    /// Tumor alt reads below `min_tumor_alt_reads`.
    LowAltReads,
    /// Tumor VAF below `min_tumor_vaf`.
    LowVaf,
    /// Normal VAF exceeds `max_normal_vaf` or tumor/normal VAF ratio below `min_tumor_normal_vaf_ratio`.
    NormalArtifact,
    /// `F1R2`/`F2R1` OxoG/FFPE read-orientation bias artifact (one-sided binomial test).
    OrientationBias,
    /// Strand bias (`SOR` exceeds `max_sor`).
    StrandBias,
}

/// Configurable somatic filtering thresholds (presets for solid tumor & ultra-deep ctDNA).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SomaticFilterConfig {
    /// Minimum tumor log-odds `TLOD` (default `6.3`).
    pub min_tlod: f64,
    /// Minimum normal log-odds `NLOD` when matched normal is present (default `2.2`).
    pub min_nlod: f64,
    /// Minimum tumor read depth (default `20`).
    pub min_tumor_dp: u32,
    /// Minimum matched-normal read depth when normal is present (default `10`).
    pub min_normal_dp: u32,
    /// Minimum alternate read support in tumor (default `3`).
    pub min_tumor_alt_reads: u32,
    /// Minimum tumor VAF (default `0.01` for solid tumor; `0.0005` for ctDNA duplex).
    pub min_tumor_vaf: f64,
    /// Maximum tolerated normal VAF (default `0.02`).
    pub max_normal_vaf: f64,
    /// Minimum tumor-to-normal VAF enrichment ratio when normal has `>= 1` alt read (default `5.0`).
    pub min_tumor_normal_vaf_ratio: f64,
    /// Expected Tumor-in-Normal (`TiN`) contamination fraction for NLOD adjustment (default `0.0`).
    pub max_tin_fraction: f64,
    /// One-sided binomial p-value threshold for chemistry-specific OxoG/FFPE orientation bias
    /// (default `0.005`, so unbiased 4/0 reads at `p = 0.0625` are NOT falsely rejected).
    pub max_orientation_p: f64,
    /// Maximum tolerated Symmetric Odds Ratio `SOR` (default `3.0`).
    pub max_sor: f64,
    /// Assumed base sequencing error rate for TLOD/NLOD calculation (default `0.001`).
    pub base_error_rate: f64,
    /// Require matched normal depth/NLOD checks (`true` for tumor-normal, `false` for tumor-only).
    pub matched_normal_mode: bool,
}

impl Default for SomaticFilterConfig {
    fn default() -> Self {
        Self {
            min_tlod: 6.3,
            min_nlod: 2.2,
            min_tumor_dp: 20,
            min_normal_dp: 10,
            min_tumor_alt_reads: 3,
            min_tumor_vaf: 0.01,
            max_normal_vaf: 0.02,
            min_tumor_normal_vaf_ratio: 5.0,
            max_tin_fraction: 0.0,
            max_orientation_p: 0.005,
            max_sor: 3.0,
            base_error_rate: 0.001,
            matched_normal_mode: true,
        }
    }
}

impl SomaticFilterConfig {
    /// Ultra-deep duplex ctDNA / MRD preset (supports `0.05%` VAF with strict orientation & `PoN` filtering).
    #[must_use]
    pub fn ctdna_duplex() -> Self {
        Self {
            min_tlod: 5.0,
            min_nlod: 2.0,
            min_tumor_dp: 500,
            min_normal_dp: 30,
            min_tumor_alt_reads: 2,
            min_tumor_vaf: 0.0005,
            max_normal_vaf: 0.005,
            min_tumor_normal_vaf_ratio: 5.0,
            max_tin_fraction: 0.0,
            max_orientation_p: 0.005,
            max_sor: 3.0,
            base_error_rate: 1e-5,
            matched_normal_mode: true,
        }
    }
}

/// Result of filtering one somatic candidate call.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FilteredSomaticCall {
    /// Original evidence.
    pub call: SomaticCallEvidence,
    /// Computed or provided `TLOD`.
    pub tlod: f64,
    /// Computed or provided `NLOD`.
    pub nlod: f64,
    /// Computed `SOR` strand bias.
    pub sor: f64,
    /// Computed orientation fraction in the chemistry-specific artifact orientation.
    pub orientation_bias: f64,
    /// Exact one-sided binomial p-value for chemistry-specific orientation damage.
    pub orientation_p_value: f64,
    /// Filter failure flags (empty => `PASS`).
    pub filters: Vec<SomaticFilterFlag>,
}

impl FilteredSomaticCall {
    /// Returns `true` iff no filter rejected this call (`PASS`).
    #[must_use]
    pub fn is_pass(&self) -> bool {
        self.filters.is_empty()
    }
}

/// Evaluates `calls` against `config` and an optional [`PanelOfNormals`].
#[must_use]
pub fn filter_somatic_calls(
    calls: &[SomaticCallEvidence],
    pon: Option<&PanelOfNormals>,
    config: &SomaticFilterConfig,
) -> Vec<FilteredSomaticCall> {
    let mut out = Vec::with_capacity(calls.len());
    for call in calls {
        let tlod = call.effective_tlod(config.base_error_rate);
        let nlod = call.effective_nlod_with_tin(config.base_error_rate, config.max_tin_fraction);
        let sor = call.strand_odds_ratio();
        let ob = call.orientation_bias_fraction();
        let ob_p = call.orientation_artifact_p_value();
        let mut filters = Vec::new();

        if let Some(p) = pon
            && p.contains_variant_bases(
                call.contig,
                call.pos_0based,
                &call.ref_bases,
                &call.alt_bases,
                call.allele_uid.as_ref(),
            )
        {
            filters.push(SomaticFilterFlag::PanelOfNormals);
        }
        if call.tumor_dp() < config.min_tumor_dp {
            filters.push(SomaticFilterFlag::LowTumorDepth);
        }
        if call.tumor_alt_reads < config.min_tumor_alt_reads {
            filters.push(SomaticFilterFlag::LowAltReads);
        }
        if call.tumor_vaf() < config.min_tumor_vaf {
            filters.push(SomaticFilterFlag::LowVaf);
        }
        if tlod < config.min_tlod {
            filters.push(SomaticFilterFlag::LowTlod);
        }
        if config.matched_normal_mode {
            if call.normal_dp() < config.min_normal_dp {
                filters.push(SomaticFilterFlag::LowNormalDepth);
            }
            if nlod < config.min_nlod {
                filters.push(SomaticFilterFlag::GermlineRisk);
            }
            let n_vaf = call.normal_vaf();
            let ratio_fail = call.normal_alt_reads > 0
                && call.tumor_vaf() < config.min_tumor_normal_vaf_ratio * n_vaf;
            if n_vaf > config.max_normal_vaf || ratio_fail {
                filters.push(SomaticFilterFlag::NormalArtifact);
            }
        }
        if call.is_orientation_artifact_class() && ob_p <= config.max_orientation_p {
            filters.push(SomaticFilterFlag::OrientationBias);
        }
        let strand_total = call
            .fwd_alt
            .saturating_add(call.rev_alt)
            .saturating_add(call.fwd_ref)
            .saturating_add(call.rev_ref);
        if strand_total > 0 && sor > config.max_sor {
            filters.push(SomaticFilterFlag::StrandBias);
        }

        out.push(FilteredSomaticCall {
            call: call.clone(),
            tlod,
            nlod,
            sor,
            orientation_bias: ob,
            orientation_p_value: ob_p,
            filters,
        });
    }
    out
}

/// Callable-territory-normalized Tumor Mutational Burden (`TMB`) report.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TmbReport {
    /// Total PASS somatic mutations inside callable coding territory.
    pub pass_coding_mutations: u64,
    /// Total PASS somatic mutations overall.
    pub pass_total_mutations: u64,
    /// Total candidate somatic calls evaluated.
    pub total_candidates: u64,
    /// Axis-3 callable coding territory in base pairs (tumor callable AND normal callable).
    pub callable_territory_bp: u64,
    /// Callable territory in megabases (`callable_territory_bp / 1_000_000.0`).
    pub callable_territory_mb: f64,
    /// Exact Tumor Mutational Burden (`pass_coding_mutations / callable_territory_mb`), or `None`
    /// when `callable_territory_bp == 0` (never silently reports `0.0` on missing denominator).
    pub tmb_mut_per_mb: Option<f64>,
}

/// Computes exact `TMB` (`mutations/Mb`) from filtered somatic calls and Axis-3 callable territory
/// (`callable_territory_bp`). Returns `tmb_mut_per_mb: None` when `callable_territory_bp == 0`.
#[must_use]
pub fn compute_tmb(filtered: &[FilteredSomaticCall], callable_territory_bp: u64) -> TmbReport {
    let total_candidates = u64::try_from(filtered.len()).unwrap_or(u64::MAX);
    let mut pass_total = 0_u64;
    let mut pass_coding = 0_u64;
    for f in filtered {
        if f.is_pass() {
            pass_total = pass_total.saturating_add(1);
            if f.call.in_coding_territory {
                pass_coding = pass_coding.saturating_add(1);
            }
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let mb = (callable_territory_bp as f64) / 1_000_000.0;
    let tmb = if callable_territory_bp > 0 {
        #[allow(clippy::cast_precision_loss)]
        {
            Some((pass_coding as f64) / mb)
        }
    } else {
        None
    };
    TmbReport {
        pass_coding_mutations: pass_coding,
        pass_total_mutations: pass_total,
        total_candidates,
        callable_territory_bp,
        callable_territory_mb: mb,
        tmb_mut_per_mb: tmb,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use warptile_core::{ContigId, GlobalSubjectId};

    use super::*;
    use crate::analytics_pon::{NormalSiteObservation, PanelOfNormals, PonBuildConfig};

    fn normal_obs(subject: u64, vaf: f64, alt_reads: u32) -> NormalSiteObservation {
        NormalSiteObservation {
            contig: ContigId(1),
            pos_0based: 500,
            allele_uid: None,
            ref_bases: Some("C".to_owned()),
            alt_bases: Some("T".to_owned()),
            subject: GlobalSubjectId(subject),
            normal_vaf: vaf,
            alt_reads,
        }
    }

    #[test]
    fn binomial_tails_are_exact_and_fast() {
        // Counted by hand: 11 of 1,024, and everything but the one way without any.
        assert!((binomial_upper_tail_half(10, 9) - 11.0 / 1_024.0).abs() < 1e-12);
        assert!((binomial_upper_tail_half(10, 1) - 1_023.0 / 1_024.0).abs() < 1e-12);
        assert!((binomial_upper_tail_half(7, 0) - 1.0).abs() < 1e-12);
        // scipy.stats.binom.sf(k - 1, n, 0.5)
        for (n, k, expected) in [
            (10_000, 5_300, 1.038_016_847_960_306e-9),
            (40_000, 19_000, 1.0),
            (2_000_000, 1_003_000, 1.107_996_570_822_274_6e-5),
        ] {
            let p = binomial_upper_tail_half(n, k);
            assert!((p / expected - 1.0).abs() < 1e-8, "{n} {k}: {p:e}");
        }
    }

    #[test]
    fn somatic_filter_uses_directional_binomial_orientation_and_exact_tmb() {
        let pon = PanelOfNormals::build(
            "TEST_PON",
            &[normal_obs(10, 0.05, 4), normal_obs(11, 0.04, 3)],
            PonBuildConfig::default(),
        );
        let clean = SomaticCallEvidence {
            contig: ContigId(1),
            pos_0based: 100,
            ref_bases: "C".to_owned(),
            alt_bases: "T".to_owned(),
            trinuc_context: Some("ACG".to_owned()),
            allele_uid: None,
            tumor_ref_reads: 80,
            tumor_alt_reads: 20,
            normal_ref_reads: 50,
            normal_alt_reads: 0,
            tlod: None,
            nlod: None,
            f1r2_alt: 10,
            f2r1_alt: 10,
            fwd_ref: 40,
            rev_ref: 40,
            fwd_alt: 10,
            rev_alt: 10,
            in_coding_territory: true,
        };
        let mut oxog_gt = clean.clone();
        (oxog_gt.pos_0based, oxog_gt.ref_bases, oxog_gt.alt_bases) = (200, "g".into(), "t".into());
        (oxog_gt.f1r2_alt, oxog_gt.f2r1_alt) = (19, 1);

        let mut oxog_ca = clean.clone();
        (oxog_ca.pos_0based, oxog_ca.ref_bases, oxog_ca.alt_bases) = (220, "C".into(), "A".into());
        (oxog_ca.f1r2_alt, oxog_ca.f2r1_alt) = (1, 19);

        let mut small_4_0 = clean.clone();
        (
            small_4_0.pos_0based,
            small_4_0.ref_bases,
            small_4_0.alt_bases,
        ) = (250, "G".into(), "T".into());
        (small_4_0.f1r2_alt, small_4_0.f2r1_alt) = (4, 0);

        let mut pon_hit = clean.clone();
        pon_hit.pos_0based = 500;
        let mut pon_other_alt = clean.clone();
        (pon_other_alt.pos_0based, pon_other_alt.alt_bases) = (500, "A".into());
        let mut germline = clean.clone();
        (
            germline.pos_0based,
            germline.normal_ref_reads,
            germline.normal_alt_reads,
        ) = (300, 25, 25);

        let res = filter_somatic_calls(
            &[
                clean,
                oxog_gt,
                oxog_ca,
                small_4_0,
                pon_hit,
                pon_other_alt,
                germline,
            ],
            Some(&pon),
            &SomaticFilterConfig::default(),
        );
        assert!(res[0].is_pass());
        assert!(res[1].filters.contains(&SomaticFilterFlag::OrientationBias));
        assert!(res[2].filters.contains(&SomaticFilterFlag::OrientationBias));
        assert!(res[3].is_pass());
        assert!(res[4].filters.contains(&SomaticFilterFlag::PanelOfNormals));
        assert!(res[5].is_pass());
        assert!(res[6].filters.contains(&SomaticFilterFlag::GermlineRisk));

        let tmb = compute_tmb(&res, 2_000_000);
        assert_eq!(tmb.pass_coding_mutations, 3);
        assert!((tmb.tmb_mut_per_mb.unwrap() - 1.5).abs() < 1e-9);
        assert!(compute_tmb(&res, 0).tmb_mut_per_mb.is_none());
    }
}
