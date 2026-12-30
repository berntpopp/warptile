//! Public types, Wigginton exact HWE mid-p delegation, `Ti/Tv` classifier, inline ROH tracker,
//! and exact jointly-called KING-robust kinship accumulator for single-pass `warptile qc`.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_catalog::AssumeHomRef;
use warptile_core::{AlleleUid, ContigId, GlobalSubjectId, ModalitySlot, WindowId};

use crate::analytics_depth::DepthFilter;
use crate::analytics_stats_count::types::{
    GT_ABSENT, GT_DOSAGE_MASK, GT_HAPLOID, GT_MISSING, GT_STAR,
};

/// Trio definition indexed into [`QcOptions::subjects`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QcTrio {
    /// Family identifier (real `FID` from PED/FAM).
    pub family_id: String,
    /// Subject index of the child.
    pub child_idx: u32,
    /// Subject index of the father.
    pub father_idx: u32,
    /// Subject index of the mother.
    pub mother_idx: u32,
}

/// Minimal allele base metadata needed for exact `Ti/Tv` classification during single-pass QC.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QcAlleleBases {
    /// Canonical allele identifier.
    pub allele_uid: AlleleUid,
    /// Reference bases.
    pub ref_bases: Vec<u8>,
    /// Alternate bases.
    pub alt_bases: Vec<u8>,
}

/// Options for [`crate::AnalyticsEngine::single_pass_qc`].
#[derive(Clone)]
pub struct QcOptions {
    /// Ordered subjects to evaluate (ascending).
    pub subjects: Vec<GlobalSubjectId>,
    /// Optional single modality filter.
    pub modality: Option<ModalitySlot>,
    /// Optional trio definitions for inline Mendelian error checking.
    pub trios: Vec<QcTrio>,
    /// Minimum physical length (bp) for inline autosomal ROH segments (`F_ROH`).
    pub roh_min_bp: u32,
    /// Minimum marker count for inline autosomal ROH segments (`F_ROH`).
    pub roh_min_sites: u32,
    /// Maximum inter-marker gap (bp) before closing an inline ROH run.
    pub roh_max_gap_bp: u32,
    /// Whether to compute inline KING-robust kinship summary (bounded to <= 4,096 samples).
    pub compute_kinship: bool,
    /// Kinship `phi` threshold for counting relatives (default `0.0884`, 2nd-degree).
    pub kinship_threshold: f64,
    /// Whether to retain per-site QC rows in [`QcReport::sites`].
    pub collect_sites: bool,
    /// Optional per-window allele allowlist (from `--where`, `--bed`, or `--regions`).
    pub allowed_alleles: Option<BTreeMap<WindowId, BTreeSet<AlleleUid>>>,
    /// Optional genomic target intervals (`--regions`/`--bed`) streamed per window without
    /// upfront site-index materialization.
    pub region_intervals: Option<AssumeHomRef>,
    /// Optional excluded genomic intervals (`--exclude-bed`) streamed per window.
    pub exclude_intervals: Option<AssumeHomRef>,
    /// Windows that can hold an allele overlapping `region_intervals` (`None` admits all).
    pub region_windows: Option<BTreeSet<WindowId>>,
    /// Optional set of allowed primary autosomal contigs (`None` accepts all autosomes).
    pub primary_autosomes: Option<BTreeSet<ContigId>>,
    /// Optional `.wcov` coverage depth filter (`--min-depth`).
    pub depth_filter: Option<DepthFilter>,
    /// Optional per-subject group index (`0..group_names.len()`) for `--group-by` cohort QC.
    pub subject_groups: Option<Vec<Option<u32>>>,
    /// Ordered group names corresponding to `subject_groups`.
    pub group_names: Vec<String>,
    /// Skip sites with zero carriers in the active subset (`--samples <subset>` fast path, `#82.4`).
    pub skip_zero_carrier_sites: bool,
}

/// Per-sample QC metrics computed in one streaming scan.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QcSampleMetrics {
    /// Global subject identifier.
    pub subject: GlobalSubjectId,
    /// Total eligible (non-absent) sites evaluated for this sample.
    pub n_sites: u64,
    /// Called genotypes.
    pub n_called: u64,
    /// Missing genotypes (excluding zero-copy absent loci such as female chrY).
    pub n_missing: u64,
    /// Sample call rate (`n_called / n_sites`).
    pub call_rate: f64,
    /// Sample missingness (`n_missing / n_sites`, `plink2 --missing` `F_MISS`).
    pub f_miss: f64,
    /// Homozygous reference genotypes (includes hemizygous ref on haploid loci).
    pub n_hom_ref: u64,
    /// Diploid heterozygous genotypes (haploid calls are never counted as het).
    pub n_het: u64,
    /// Homozygous alternate genotypes (includes hemizygous alt on haploid loci).
    pub n_hom_alt: u64,
    /// Transition alternate allele calls.
    pub n_ts: u64,
    /// Transversion alternate allele calls.
    pub n_tv: u64,
    /// Transition/transversion ratio (`n_ts / n_tv`).
    pub ti_tv: Option<f64>,
    /// Diploid heterozygous to homozygous-alt ratio (`n_het / n_hom_alt`).
    pub het_hom_ratio: Option<f64>,
    /// Number of cohort singleton (`AC == 1`) alleles carried.
    pub n_singletons: u64,
    /// Autosomal biallelic diploid method-of-moments inbreeding coefficient `F_het` (`plink2 --het`).
    pub inbreeding_f: Option<f64>,
    /// Called non-PAR `chrX` sites.
    pub x_called: u32,
    /// Diploid heterozygous non-PAR `chrX` sites.
    pub x_het: u32,
    /// Non-PAR `chrX` inbreeding coefficient `F_X`.
    pub x_f: Option<f64>,
    /// Called non-PAR `chrY` sites.
    pub y_called: u32,
    /// Inferred chromosomal sex (`"XX"`, `"XY"`, or `"unclear"`).
    pub inferred_sex: String,
    /// Number of inline autosomal ROH segments meeting length/site thresholds.
    pub roh_segments: u32,
    /// Total base pairs inside inline autosomal ROH segments.
    pub roh_total_bp: u64,
    /// Fraction of autosomal covered span in ROH (`F_ROH`).
    pub f_roh: f64,
    /// Maximum pairwise KING-robust kinship coefficient with any other sample (`None` if skipped).
    pub max_kinship: Option<f64>,
    /// Count of other samples with KING kinship `>= kinship_threshold` (`None` if kinship skipped).
    pub n_relatives: Option<u32>,
}

/// Per-site QC metrics computed in the same scan.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QcSiteMetrics {
    /// Contig identifier.
    pub contig: ContigId,
    /// 0-based genomic position.
    pub pos_0based: u32,
    /// Canonical allele identifier.
    pub allele_uid: AlleleUid,
    /// Alternate allele count in the evaluated cohort (ploidy- and `*`-aware).
    pub ac: u64,
    /// Total non-star allele number in the evaluated cohort (ploidy- and `*`-aware).
    pub an: u64,
    /// Alternate allele frequency (`ac / an`).
    pub af: f64,
    /// Called subjects (excluding absent zero-copy loci).
    pub n_called: u64,
    /// Missing subjects (excluding absent zero-copy loci).
    pub n_missing: u64,
    /// Site call rate (`n_called / (n_called + n_missing)`).
    pub call_rate: f64,
    /// Site missingness (`GENO = n_missing / (n_called + n_missing)`).
    pub geno_miss: f64,
    /// Diploid non-star homozygous reference subject count.
    pub n_hom_ref: u64,
    /// Diploid non-star heterozygous subject count.
    pub n_het: u64,
    /// Diploid non-star homozygous alternate subject count.
    pub n_hom_alt: u64,
    /// Exact Wigginton HWE mid-p value over diploid non-star calls (`None` on haploid/chrY/chrM/multiallelic).
    pub hwe_mid_p: Option<f64>,
    /// Site-level inbreeding coefficient `1 - O_het / E_het` over diploid non-star calls.
    pub inbreeding_f: Option<f64>,
    /// Per-group call rates in [`QcOptions::group_names`] order (`--group-by`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub group_call_rates: Vec<f64>,
    /// Maximum pairwise absolute call-rate difference across `--group-by` cohorts.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_call_rate_diff: Option<f64>,
    /// Exact two-sided Fisher differential-missingness p-value across `--group-by` cohorts.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diff_miss_p: Option<f64>,
}

/// Per-group cohort summary emitted when `warptile qc --group-by <col>` is active.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QcGroupSummary {
    /// Group label from the `--group-by` sample-table column.
    pub group: String,
    /// Number of evaluated samples in this group.
    pub n_samples: u64,
    /// Mean per-sample call rate.
    pub mean_call_rate: f64,
    /// Mean per-sample missingness (`F_MISS`).
    pub mean_f_miss: f64,
    /// Mean per-sample `Ti/Tv` over samples with non-zero transversions.
    pub mean_ti_tv: Option<f64>,
    /// Mean per-sample `Het/Hom` over samples with non-zero hom-alt calls.
    pub mean_het_hom: Option<f64>,
    /// Number of evaluated sites with differential-missingness Fisher `p < 0.05`.
    pub sites_diff_miss_p_lt_005: u64,
}

/// Per-trio Mendelian QC summary.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QcTrioMetrics {
    /// Family identifier (`FID` from PED/FAM).
    pub family_id: String,
    /// Child subject ID.
    pub child: GlobalSubjectId,
    /// Father subject ID.
    pub father: GlobalSubjectId,
    /// Mother subject ID.
    pub mother: GlobalSubjectId,
    /// Autosomal biallelic diploid sites where all three trio members were called.
    pub tested_sites: u64,
    /// Number of Mendelian genotype incompatibilities.
    pub mendel_errors: u64,
    /// Mendelian error rate (`mendel_errors / tested_sites`).
    pub mendel_error_rate: f64,
}

/// Complete single-pass QC report.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct QcReport {
    /// Per-sample QC rows (in ascending subject order).
    pub samples: Vec<QcSampleMetrics>,
    /// Per-site QC rows (populated when `collect_sites` is `true`).
    pub sites: Vec<QcSiteMetrics>,
    /// Per-trio Mendelian QC rows.
    pub trios: Vec<QcTrioMetrics>,
    /// Total variant alleles scanned across all contigs.
    pub total_sites: u64,
    /// Autosomal variant positions scanned.
    pub autosomal_sites: u64,
    /// Gap-excluded autosomal covered genomic span (bp) used for `F_ROH`.
    pub autosomal_covered_bp: u64,
    /// Polymorphic non-PAR `chrX` sites.
    pub x_sites: u32,
    /// Non-PAR `chrY` sites.
    pub y_sites: u32,
    /// Pairwise relationships exceeding `kinship_threshold` (`None` when kinship was skipped).
    pub kinship_pairs_above_threshold: Option<u64>,
    /// Per-group cohort QC summaries (populated when `--group-by` is set).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub groups: Vec<QcGroupSummary>,
}

/// Exact two-sided Fisher's exact test p-value for a 2×2 contingency table `[[a, b], [c, d]]`.
#[must_use]
pub fn fisher_exact_2x2(a: u64, b: u64, c: u64, d: u64) -> f64 {
    let r1 = a.saturating_add(b);
    let r2 = c.saturating_add(d);
    let c1 = a.saturating_add(c);
    let c2 = b.saturating_add(d);
    let total = r1.saturating_add(r2);
    if r1 == 0 || r2 == 0 || c1 == 0 || c2 == 0 {
        return 1.0;
    }
    let ln_denom = ln_choose(total, c1);
    let ln_p_obs = ln_choose(r1, a) + ln_choose(r2, c1.saturating_sub(a)) - ln_denom;
    let lo = c1.saturating_sub(r2);
    let hi = r1.min(c1);
    let mut sum = 0.0_f64;
    for x in lo..=hi {
        let lp = ln_choose(r1, x) + ln_choose(r2, c1.saturating_sub(x)) - ln_denom;
        if lp <= ln_p_obs + 1e-12 {
            sum += lp.exp();
        }
    }
    sum.min(1.0)
}

fn ln_choose(n: u64, k: u64) -> f64 {
    if k == 0 || k >= n {
        return 0.0;
    }
    ln_gamma_u64(n.saturating_add(1))
        - ln_gamma_u64(k.saturating_add(1))
        - ln_gamma_u64(n.saturating_sub(k).saturating_add(1))
}

fn ln_gamma_u64(n: u64) -> f64 {
    // Lanczos approximation (g = 7, 9 coefficients), accurate to ~1e-15 for all positive integers.
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let z = f64_u64(n) - 1.0;
    let mut x = COEFFS[0];
    for (i, &c) in COEFFS.iter().enumerate().skip(1) {
        x += c / (z + f64::from(u32::try_from(i).unwrap_or(u32::MAX)));
    }
    let t = z + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + x.ln()
}

/// Classifies a single-base substitution into transition (`Some(true)`), transversion
/// (`Some(false)`), or non-SNV (`None`).
#[must_use]
pub fn classify_ts_tv(ref_bases: &[u8], alt_bases: &[u8]) -> Option<bool> {
    if ref_bases.len() != 1 || alt_bases.len() != 1 {
        return None;
    }
    let r = ref_bases.first()?.to_ascii_uppercase();
    let a = alt_bases.first()?.to_ascii_uppercase();
    if r == a {
        return None;
    }
    match (r, a) {
        (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C') => Some(true),
        (b'A' | b'C' | b'G' | b'T', b'A' | b'C' | b'G' | b'T') => Some(false),
        _ => None,
    }
}

/// Exact Wigginton et al. (2005) Hardy-Weinberg equilibrium mid-p value from `(n_hom_ref, n_het, n_hom_alt)`.
///
/// Delegates to [`warptile_core::popgen::hwe_mid_p`].
#[must_use]
pub fn exact_hwe_mid_p(n_hom_ref: u64, n_het: u64, n_hom_alt: u64) -> f64 {
    warptile_core::popgen::hwe_mid_p(n_hom_ref, n_het, n_hom_alt)
}

pub(crate) fn f64_u64(v: u64) -> f64 {
    let hi = u32::try_from(v >> 32).unwrap_or(u32::MAX);
    let lo = u32::try_from(v & u64::from(u32::MAX)).unwrap_or(u32::MAX);
    f64::from(hi) * 4_294_967_296.0 + f64::from(lo)
}

#[derive(Debug, Default, Clone)]
pub(crate) struct RohTracker {
    contig: Option<ContigId>,
    start: u32,
    last: u32,
    sites: u32,
    pub(crate) segments: u32,
    pub(crate) total_bp: u64,
}

impl RohTracker {
    pub(crate) fn close(&mut self, min_bp: u32, min_sites: u32) {
        if self.contig.is_some() && self.sites >= min_sites {
            let span = self.last.saturating_sub(self.start);
            if span >= min_bp {
                self.segments = self.segments.saturating_add(1);
                self.total_bp = self.total_bp.saturating_add(u64::from(span));
            }
        }
        self.contig = None;
        self.sites = 0;
    }

    pub(crate) fn observe_hom(
        &mut self,
        contig: ContigId,
        pos: u32,
        min_bp: u32,
        min_sites: u32,
        max_gap: u32,
    ) {
        if self.contig == Some(contig) && pos.saturating_sub(self.last) <= max_gap {
            self.last = pos;
            self.sites = self.sites.saturating_add(1);
        } else {
            self.close(min_bp, min_sites);
            self.contig = Some(contig);
            self.start = pos;
            self.last = pos;
            self.sites = 1;
        }
    }
}

/// Dense upper-triangle KING-robust kinship accumulator with exact jointly-called per-pair
/// heterozygote denominators (`N_het_i_joint = total_het[i] - het_i_missing_j[i, j]`).
pub(crate) struct KinshipAcc {
    n: usize,
    het_total: Vec<u32>,
    het_both: Vec<u32>,
    ibs0: Vec<u32>,
    /// Sites where sample `i` (`i < j`) is diploid het AND sample `j` is uncalled.
    het_i_miss_j: Vec<u32>,
    /// Sites where sample `j` (`i < j`) is diploid het AND sample `i` is uncalled.
    het_j_miss_i: Vec<u32>,
}

impl KinshipAcc {
    pub(crate) fn new(n: usize) -> Self {
        let tri = n.saturating_mul(n.saturating_sub(1)) / 2;
        Self {
            n,
            het_total: vec![0; n],
            het_both: vec![0; tri],
            ibs0: vec![0; tri],
            het_i_miss_j: vec![0; tri],
            het_j_miss_i: vec![0; tri],
        }
    }

    fn pair_idx(&self, i: usize, j: usize) -> usize {
        let (a, b) = if i < j { (i, j) } else { (j, i) };
        a.saturating_mul(self.n.saturating_mul(2).saturating_sub(a).saturating_sub(1)) / 2
            + b.saturating_sub(a).saturating_sub(1)
    }

    /// Accumulates one autosomal biallelic diploid site using shared state bytes.
    pub(crate) fn add_site(&mut self, states: &[u8]) {
        let mut hets = Vec::new();
        let mut hom_refs = Vec::new();
        let mut hom_alts = Vec::new();
        let mut uncalled = Vec::new();
        for (i, &state) in states.iter().enumerate() {
            if (state & (GT_ABSENT | GT_MISSING | GT_HAPLOID | GT_STAR)) != 0 {
                uncalled.push(i);
                continue;
            }
            match state & GT_DOSAGE_MASK {
                0 => hom_refs.push(i),
                1 => {
                    if let Some(slot) = self.het_total.get_mut(i) {
                        *slot = slot.saturating_add(1);
                    }
                    hets.push(i);
                }
                _ => hom_alts.push(i),
            }
        }
        for (idx_a, &a) in hets.iter().enumerate() {
            for &b in hets.get(idx_a + 1..).unwrap_or_default() {
                let p = self.pair_idx(a, b);
                if let Some(slot) = self.het_both.get_mut(p) {
                    *slot = slot.saturating_add(1);
                }
            }
        }
        for &a in &hom_refs {
            for &b in &hom_alts {
                let p = self.pair_idx(a, b);
                if let Some(slot) = self.ibs0.get_mut(p) {
                    *slot = slot.saturating_add(1);
                }
            }
        }
        for &h in &hets {
            for &m in &uncalled {
                if h < m {
                    let p = self.pair_idx(h, m);
                    if let Some(slot) = self.het_i_miss_j.get_mut(p) {
                        *slot = slot.saturating_add(1);
                    }
                } else if m < h {
                    let p = self.pair_idx(m, h);
                    if let Some(slot) = self.het_j_miss_i.get_mut(p) {
                        *slot = slot.saturating_add(1);
                    }
                }
            }
        }
    }

    pub(crate) fn summarize(&self, threshold: f64) -> (Vec<Option<f64>>, Vec<Option<u32>>, u64) {
        let mut max_phi: Vec<Option<f64>> = vec![None; self.n];
        let mut rel_count: Vec<u32> = vec![0; self.n];
        let mut total_pairs = 0_u64;
        for i in 0..self.n {
            let het_a = u64::from(self.het_total.get(i).copied().unwrap_or(0));
            for j in (i + 1)..self.n {
                let het_b = u64::from(self.het_total.get(j).copied().unwrap_or(0));
                let p = self.pair_idx(i, j);
                let hi =
                    het_a.saturating_sub(u64::from(self.het_i_miss_j.get(p).copied().unwrap_or(0)));
                let hj =
                    het_b.saturating_sub(u64::from(self.het_j_miss_i.get(p).copied().unwrap_or(0)));
                let min_h = hi.min(hj);
                if min_h == 0 {
                    continue;
                }
                let n11 = u64::from(self.het_both.get(p).copied().unwrap_or(0));
                let n02 = u64::from(self.ibs0.get(p).copied().unwrap_or(0));
                let phi = 0.5
                    - (f64_u64(hi.saturating_add(hj)) - 2.0 * f64_u64(n11) + 4.0 * f64_u64(n02))
                        / (4.0 * f64_u64(min_h));
                for idx in [i, j] {
                    if let Some(slot) = max_phi.get_mut(idx) {
                        *slot = Some(slot.map_or(phi, |prev| prev.max(phi)));
                    }
                }
                if phi >= threshold {
                    total_pairs = total_pairs.saturating_add(1);
                    for idx in [i, j] {
                        if let Some(slot) = rel_count.get_mut(idx) {
                            *slot = slot.saturating_add(1);
                        }
                    }
                }
            }
        }
        (
            max_phi,
            rel_count.into_iter().map(Some).collect(),
            total_pairs,
        )
    }
}
