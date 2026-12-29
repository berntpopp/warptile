//! Public types, Wigginton exact HWE mid-p, `Ti/Tv` classifier, inline ROH tracker, and inline
//! KING-robust kinship accumulator for single-pass `warptile qc`.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::{AlleleUid, ContigId, GlobalSubjectId, ModalitySlot, WindowId};

/// Trio definition indexed into [`QcOptions::subjects`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QcTrio {
    /// Family identifier.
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
#[derive(Debug, Clone)]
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
    /// Optional set of allowed primary autosomal contigs (`None` accepts all autosomes).
    pub primary_autosomes: Option<BTreeSet<ContigId>>,
}

/// Per-sample QC metrics computed in one streaming scan.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QcSampleMetrics {
    /// Global subject identifier.
    pub subject: GlobalSubjectId,
    /// Total autosomal + evaluated sites.
    pub n_sites: u64,
    /// Called genotypes.
    pub n_called: u64,
    /// Missing genotypes.
    pub n_missing: u64,
    /// Sample call rate (`n_called / n_sites`).
    pub call_rate: f64,
    /// Sample missingness (`n_missing / n_sites`, `plink2 --missing` `F_MISS`).
    pub f_miss: f64,
    /// Homozygous reference genotypes.
    pub n_hom_ref: u64,
    /// Heterozygous genotypes.
    pub n_het: u64,
    /// Homozygous alternate genotypes.
    pub n_hom_alt: u64,
    /// Transition alternate allele calls.
    pub n_ts: u64,
    /// Transversion alternate allele calls.
    pub n_tv: u64,
    /// Transition/transversion ratio (`n_ts / n_tv`).
    pub ti_tv: Option<f64>,
    /// Heterozygous to homozygous-alt ratio (`n_het / n_hom_alt`).
    pub het_hom_ratio: Option<f64>,
    /// Number of cohort singleton (`AC == 1`) alleles carried.
    pub n_singletons: u64,
    /// Autosomal method-of-moments inbreeding coefficient `F_het` (`plink2 --het`).
    pub inbreeding_f: Option<f64>,
    /// Called non-PAR `chrX` sites.
    pub x_called: u32,
    /// Heterozygous non-PAR `chrX` sites.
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
    /// Maximum pairwise KING-robust kinship coefficient with any other sample.
    pub max_kinship: Option<f64>,
    /// Count of other samples with KING kinship `>= kinship_threshold`.
    pub n_relatives: u32,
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
    /// Alternate allele count in the evaluated cohort.
    pub ac: u64,
    /// Total allele number in the evaluated cohort.
    pub an: u64,
    /// Alternate allele frequency (`ac / an`).
    pub af: f64,
    /// Called diploid/haploid subjects.
    pub n_called: u64,
    /// Missing subjects.
    pub n_missing: u64,
    /// Site call rate.
    pub call_rate: f64,
    /// Site missingness (`GENO`).
    pub geno_miss: f64,
    /// Homozygous reference subject count.
    pub n_hom_ref: u64,
    /// Heterozygous subject count.
    pub n_het: u64,
    /// Homozygous alternate subject count.
    pub n_hom_alt: u64,
    /// Exact Wigginton HWE mid-p value (1.0 when non-polymorphic / < 2 diploid calls).
    pub hwe_mid_p: f64,
    /// Site-level inbreeding coefficient `1 - O_het / E_het`.
    pub inbreeding_f: Option<f64>,
}

/// Per-trio Mendelian QC summary.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QcTrioMetrics {
    /// Family identifier.
    pub family_id: String,
    /// Child subject ID.
    pub child: GlobalSubjectId,
    /// Father subject ID.
    pub father: GlobalSubjectId,
    /// Mother subject ID.
    pub mother: GlobalSubjectId,
    /// Autosomal sites where all three trio members were called.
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
    /// Total variant sites scanned across all contigs.
    pub total_sites: u64,
    /// Autosomal variant sites scanned.
    pub autosomal_sites: u64,
    /// Gap-excluded autosomal covered genomic span (bp) used for `F_ROH`.
    pub autosomal_covered_bp: u64,
    /// Polymorphic non-PAR `chrX` sites.
    pub x_sites: u32,
    /// Non-PAR `chrY` sites.
    pub y_sites: u32,
    /// Pairwise relationships exceeding `kinship_threshold`.
    pub kinship_pairs_above_threshold: u64,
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
#[must_use]
pub fn exact_hwe_mid_p(n_hom_ref: u64, n_het: u64, n_hom_alt: u64) -> f64 {
    let n = n_hom_ref.saturating_add(n_het).saturating_add(n_hom_alt);
    if n == 0 {
        return 1.0;
    }
    let obs_hom1 = n_hom_ref.min(n_hom_alt);
    let rare_copies = 2_u64.saturating_mul(obs_hom1).saturating_add(n_het);
    if rare_copies == 0 || rare_copies == 2_u64.saturating_mul(n) {
        return 1.0;
    }
    let Ok(rare_usize) = usize::try_from(rare_copies) else {
        return 1.0;
    };
    let mut probs = vec![0.0_f64; rare_usize.saturating_add(1)];
    let mut mid = u64::try_from(
        u128::from(rare_copies).saturating_mul(u128::from(
            2_u64.saturating_mul(n).saturating_sub(rare_copies),
        )) / u128::from(2_u64.saturating_mul(n)),
    )
    .unwrap_or(0);
    if (mid & 1) != (rare_copies & 1) {
        mid = mid.saturating_add(1);
    }
    mid = mid.min(rare_copies);
    if let Some(slot) = probs.get_mut(usize::try_from(mid).unwrap_or(0)) {
        *slot = 1.0;
    }
    let mut sum = 1.0_f64;

    let mut curr_hets = mid;
    let mut hom_rare = (rare_copies.saturating_sub(mid)) / 2;
    let mut hom_common = n.saturating_sub(curr_hets).saturating_sub(hom_rare);
    while curr_hets >= 2 {
        let p_curr = probs
            .get(usize::try_from(curr_hets).unwrap_or(0))
            .copied()
            .unwrap_or(0.0);
        let num = f64_u64(curr_hets) * f64_u64(curr_hets - 1);
        let den = 4.0 * f64_u64(hom_rare + 1) * f64_u64(hom_common + 1);
        let p_next = p_curr * num / den;
        if let Some(slot) = probs.get_mut(usize::try_from(curr_hets - 2).unwrap_or(0)) {
            *slot = p_next;
        }
        sum += p_next;
        curr_hets -= 2;
        hom_rare += 1;
        hom_common += 1;
    }

    curr_hets = mid;
    hom_rare = (rare_copies.saturating_sub(mid)) / 2;
    hom_common = n.saturating_sub(curr_hets).saturating_sub(hom_rare);
    while curr_hets + 2 <= rare_copies {
        let p_curr = probs
            .get(usize::try_from(curr_hets).unwrap_or(0))
            .copied()
            .unwrap_or(0.0);
        let num = 4.0 * f64_u64(hom_rare) * f64_u64(hom_common);
        let den = f64_u64(curr_hets + 2) * f64_u64(curr_hets + 1);
        let p_next = p_curr * num / den;
        if let Some(slot) = probs.get_mut(usize::try_from(curr_hets + 2).unwrap_or(0)) {
            *slot = p_next;
        }
        sum += p_next;
        curr_hets += 2;
        hom_rare = hom_rare.saturating_sub(1);
        hom_common = hom_common.saturating_sub(1);
    }

    let target = probs
        .get(usize::try_from(n_het).unwrap_or(0))
        .copied()
        .unwrap_or(0.0);
    let mut p_less = 0.0_f64;
    let mut p_eq = 0.0_f64;
    for &p in &probs {
        if p == 0.0 {
            continue;
        }
        if (p - target).abs() <= target * 1e-12 {
            p_eq += p;
        } else if p < target {
            p_less += p;
        }
    }
    ((p_less + 0.5 * p_eq) / sum).clamp(0.0, 1.0)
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

/// Dense upper-triangle KING-robust kinship accumulator for cohorts `<= 4,096` samples.
pub(crate) struct KinshipAcc {
    n: usize,
    het_count: Vec<u64>,
    het_both: Vec<u64>,
    ibs0: Vec<u64>,
}

impl KinshipAcc {
    pub(crate) fn new(n: usize) -> Self {
        let tri = n.saturating_mul(n.saturating_sub(1)) / 2;
        Self {
            n,
            het_count: vec![0; n],
            het_both: vec![0; tri],
            ibs0: vec![0; tri],
        }
    }

    fn pair_idx(&self, i: usize, j: usize) -> usize {
        let (a, b) = if i < j { (i, j) } else { (j, i) };
        a.saturating_mul(self.n.saturating_mul(2).saturating_sub(a).saturating_sub(1)) / 2
            + b.saturating_sub(a).saturating_sub(1)
    }

    pub(crate) fn add_site(&mut self, gt: &[u8]) {
        let mut hets = Vec::new();
        let mut hom_refs = Vec::new();
        let mut hom_alts = Vec::new();
        for (i, &g) in gt.iter().enumerate() {
            match g {
                0 => hom_refs.push(i),
                1 => {
                    if let Some(slot) = self.het_count.get_mut(i) {
                        *slot = slot.saturating_add(1);
                    }
                    hets.push(i);
                }
                2 => hom_alts.push(i),
                _ => {}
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
    }

    pub(crate) fn summarize(&self, threshold: f64) -> (Vec<Option<f64>>, Vec<u32>, u64) {
        let mut max_phi: Vec<Option<f64>> = vec![None; self.n];
        let mut rel_count: Vec<u32> = vec![0; self.n];
        let mut total_pairs = 0_u64;
        for i in 0..self.n {
            let hi = self.het_count.get(i).copied().unwrap_or(0);
            for j in (i + 1)..self.n {
                let hj = self.het_count.get(j).copied().unwrap_or(0);
                let min_h = hi.min(hj);
                if min_h == 0 {
                    continue;
                }
                let p = self.pair_idx(i, j);
                let n11 = self.het_both.get(p).copied().unwrap_or(0);
                let n02 = self.ibs0.get(p).copied().unwrap_or(0);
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
        (max_phi, rel_count, total_pairs)
    }
}
