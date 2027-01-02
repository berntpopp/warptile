//! Allele-specific BAF / `log2R` somatic Copy Number Alteration (`CNA`) & Loss of Heterozygosity
//! (`LOH`) segment caller with CBS t-statistic segmentation, folding-bias-corrected joint
//! `(total_cn, minor_cn, CCF)` likelihood fitting, optional haploid sex-chromosome baselines, and
//! honest `Option<u16>` allele-specific calls when heterozygous markers are absent.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_core::{ContigId, CoreError};

/// One germline heterozygous SNP / genomic bin observation in a matched tumor-normal pair.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CnaMarkerBin {
    /// Contig ID.
    pub contig: ContigId,
    /// 0-based bin start position.
    pub start_0based: u32,
    /// 0-based exclusive bin end position.
    pub end_0based: u32,
    /// Tumor read depth in this bin.
    pub tumor_dp: u32,
    /// Matched normal read depth in this bin.
    pub normal_dp: u32,
    /// Optional germline-het B-allele frequency (`0.0..=1.0`) in tumor (`None` if no het marker).
    pub tumor_baf: Option<f64>,
}

/// Biological classification of one somatic CNA/LOH segment.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CnaState {
    /// Neutral diploid (`total_cn == 2, minor_cn == 1` or marker-free neutral).
    DiploidBalanced,
    /// Neutral haploid baseline (`total_cn == 1` on a haploid contig such as male `chrX`/`chrY`).
    HaploidNeutral,
    /// Copy-neutral LOH (`total_cn == 2, minor_cn == 0`).
    CopyNeutralLoh,
    /// Hemizygous deletion (`total_cn == 1` on a diploid contig).
    HemizygousDeletion,
    /// Homozygous deletion (`total_cn == 0`).
    HomozygousDeletion,
    /// Focal/arm gain (`total_cn == 3` or `4` on diploid; `2..=4` on haploid).
    Gain,
    /// High-level amplification (`total_cn >= 5`).
    Amplification,
    /// Allelic imbalance / amplified LOH (`minor_cn == 0, total_cn >= 3`).
    AmplifiedLoh,
}

/// Called allele-specific copy-number & LOH segment.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CnaSegment {
    /// Contig ID.
    pub contig: ContigId,
    /// 0-based segment start.
    pub start_0based: u32,
    /// 0-based exclusive segment end.
    pub end_0based: u32,
    /// Number of bins merged into this segment.
    pub num_bins: u32,
    /// Number of germline-het BAF markers contributing to this segment.
    pub het_marker_count: u32,
    /// Mean depth-normalized `log2(tumor / normal)` ratio.
    pub mean_log2_r: f64,
    /// Mean mirrored B-allele frequency `|BAF - 0.5| + 0.5`, or `None` if zero het markers exist.
    pub mean_mbaf: Option<f64>,
    /// Called integer total copy number (`CN_t`).
    pub total_cn: u16,
    /// Called integer minor-allele copy number (`None` when `het_marker_count == 0` or haploid contig).
    pub minor_cn: Option<u16>,
    /// Called integer major-allele copy number (`None` when `het_marker_count == 0` or haploid contig).
    pub major_cn: Option<u16>,
    /// Estimated Cancer Cell Fraction (`0.0..=1.0`).
    pub ccf: f64,
    /// Classification label.
    pub state: CnaState,
}

/// Configuration for [`call_cna_segments`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CnaCallerConfig {
    /// Tumor purity (`0.05..=1.0`, default `0.7`).
    pub purity: f64,
    /// Baseline average tumor ploidy (`0.5..=8.0`, default `2.0`).
    pub ploidy: f64,
    /// Minimum bins per segment (default `3`).
    pub min_segment_bins: usize,
    /// Minimum variance-scaled CBS two-sample t-statistic to split a segment (default `4.0`).
    pub split_threshold: f64,
    /// Optional per-contig normal ploidy overrides (e.g. `1.0` for male `chrX`/`chrY`; default `2.0`).
    #[serde(default)]
    pub normal_ploidy_by_contig: BTreeMap<ContigId, f64>,
}

impl Default for CnaCallerConfig {
    fn default() -> Self {
        Self {
            purity: 0.7,
            ploidy: 2.0,
            min_segment_bins: 3,
            split_threshold: 4.0,
            normal_ploidy_by_contig: BTreeMap::new(),
        }
    }
}

/// Complete CNA/LOH report across all contigs.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CnaReport {
    /// Tumor purity used.
    pub purity: f64,
    /// Baseline tumor ploidy used.
    pub ploidy: f64,
    /// Called segments in genomic coordinate order.
    pub segments: Vec<CnaSegment>,
    /// Fraction of segmented genome with altered copy number or LOH (`FGA`).
    pub fraction_genome_altered: f64,
}

#[derive(Clone, Copy)]
struct NormBin {
    start: u32,
    end: u32,
    tumor_dp: u32,
    log2_r: f64,
    mbaf: Option<f64>,
}

/// Segments `bins` per contig via variance-scaled CBS binary segmentation on joint `(log2R, mBAF)`
/// and fits integer allele-specific `(total_cn, minor_cn, ccf, state)` by depth-aware likelihood
/// with mBAF folding-bias correction.
///
/// # Errors
/// Returns [`CoreError::Codec`] if `purity`, `ploidy`, or `split_threshold` is non-finite or out
/// of biologically valid bounds.
#[expect(
    clippy::too_many_lines,
    reason = "depth normalization, CBS segmentation, and FGA rollup"
)]
pub fn call_cna_segments(
    bins: &[CnaMarkerBin],
    config: &CnaCallerConfig,
) -> Result<CnaReport, CoreError> {
    if !config.purity.is_finite() || !(0.05..=1.0).contains(&config.purity) {
        return Err(CoreError::Codec(format!(
            "invalid CNA purity {} (expected finite value in 0.05..=1.0)",
            config.purity
        )));
    }
    if !config.ploidy.is_finite() || !(0.5..=8.0).contains(&config.ploidy) {
        return Err(CoreError::Codec(format!(
            "invalid CNA ploidy {} (expected finite value in 0.5..=8.0)",
            config.ploidy
        )));
    }
    if !config.split_threshold.is_finite() || config.split_threshold <= 0.0 {
        return Err(CoreError::Codec(format!(
            "invalid CNA split_threshold {} (expected finite > 0)",
            config.split_threshold
        )));
    }
    let purity = config.purity;
    let ploidy = config.ploidy;

    // Filter out zero-normal-depth bins BEFORE computing global tumor/normal depth normalization.
    let mut total_t = 0.0_f64;
    let mut total_n = 0.0_f64;
    for b in bins {
        if b.normal_dp > 0 {
            total_t += f64::from(b.tumor_dp);
            total_n += f64::from(b.normal_dp);
        }
    }
    let depth_norm = if total_t > 0.0 && total_n > 0.0 {
        total_n / total_t
    } else {
        1.0
    };

    let mut by_contig: BTreeMap<ContigId, Vec<NormBin>> = BTreeMap::new();
    for b in bins {
        if b.normal_dp == 0 {
            continue;
        }
        let ratio = ((f64::from(b.tumor_dp) + 0.5) / (f64::from(b.normal_dp) + 0.5)) * depth_norm;
        let log2_r = ratio.max(1e-4).log2();
        let mbaf = b
            .tumor_baf
            .filter(|v| v.is_finite())
            .map(|baf| (baf.clamp(0.0, 1.0) - 0.5).abs() + 0.5);
        by_contig.entry(b.contig).or_default().push(NormBin {
            start: b.start_0based,
            end: b.end_0based,
            tumor_dp: b.tumor_dp,
            log2_r,
            mbaf,
        });
    }

    let mut segments = Vec::new();
    for (contig, mut c_bins) in by_contig {
        c_bins.sort_by_key(|b| b.start);
        let normal_ploidy = config
            .normal_ploidy_by_contig
            .get(&contig)
            .copied()
            .filter(|v| v.is_finite() && *v > 0.0)
            .unwrap_or(2.0);
        let mut ranges = Vec::new();
        recursive_segment(
            &RunningSums::of(&c_bins),
            0,
            c_bins.len(),
            config.min_segment_bins.max(1),
            config.split_threshold,
            &mut ranges,
        );
        for (lo, hi) in ranges {
            if let Some(slice) = c_bins.get(lo..hi)
                && !slice.is_empty()
            {
                segments.push(summarize_segment(
                    contig,
                    slice,
                    purity,
                    ploidy,
                    normal_ploidy,
                ));
            }
        }
    }

    let mut total_bp = 0_u64;
    let mut altered_bp = 0_u64;
    for seg in &segments {
        let len = u64::from(seg.end_0based.saturating_sub(seg.start_0based));
        total_bp = total_bp.saturating_add(len);
        if !matches!(
            seg.state,
            CnaState::DiploidBalanced | CnaState::HaploidNeutral
        ) {
            altered_bp = altered_bp.saturating_add(len);
        }
    }
    let fga = if total_bp > 0 {
        #[allow(clippy::cast_precision_loss)]
        {
            (altered_bp as f64) / (total_bp as f64)
        }
    } else {
        0.0
    };

    Ok(CnaReport {
        purity,
        ploidy,
        segments,
        fraction_genome_altered: fga,
    })
}

/// Number, sum and sum of squares of values.
type Sums = [f64; 3];

/// Sums over the bins before each one and over all, so that those of any range are a difference.
struct RunningSums {
    log2_r: Vec<Sums>,
    mbaf: Vec<Sums>,
}

impl RunningSums {
    fn of(bins: &[NormBin]) -> Self {
        Self {
            log2_r: running(bins.iter().map(|b| Some(b.log2_r))),
            mbaf: running(bins.iter().map(|b| b.mbaf)),
        }
    }
}

fn running(values: impl Iterator<Item = Option<f64>>) -> Vec<Sums> {
    let mut sums = [0.0; 3];
    let after = values.map(|value| {
        if let Some(v) = value {
            let [n, sum, squares] = sums;
            sums = [n + 1.0, sum + v, v.mul_add(v, squares)];
        }
        sums
    });
    std::iter::once([0.0; 3]).chain(after).collect()
}

fn recursive_segment(
    sums: &RunningSums,
    lo: usize,
    hi: usize,
    min_bins: usize,
    threshold: f64,
    out: &mut Vec<(usize, usize)>,
) {
    let len = hi.saturating_sub(lo);
    if len < min_bins.saturating_mul(2) {
        out.push((lo, hi));
        return;
    }
    let mut best_split: Option<usize> = None;
    let mut best_score = 0.0_f64;

    for mid in (lo + min_bins)..=(hi - min_bins) {
        let t_logr = two_sample_t(&sums.log2_r, [lo, mid, hi], 0.05);
        // Ignore BAF difference whenever either side has zero germline-het markers!
        let t_baf = two_sample_t(&sums.mbaf, [lo, mid, hi], 0.025);
        let score = (t_logr * t_logr + t_baf * t_baf).sqrt();
        if score > best_score {
            best_score = score;
            best_split = Some(mid);
        }
    }

    if let Some(split) = best_split
        && best_score >= threshold
    {
        recursive_segment(sums, lo, split, min_bins, threshold, out);
        recursive_segment(sums, split, hi, min_bins, threshold, out);
    } else {
        out.push((lo, hi));
    }
}

/// Variance- and length-scaled CBS two-sample t-statistic of the values in `lo..mid` and `mid..hi`
/// with minimum noise floor `min_sd`.
fn two_sample_t(sums: &[Sums], [lo, mid, hi]: [usize; 3], min_sd: f64) -> f64 {
    // Number, mean and squares around the mean.
    let side = |from: usize, to: usize| {
        let (before, [n, sum, squares]) = (*sums.get(from)?, *sums.get(to)?);
        let (n, sum) = (n - before[0], sum - before[1]);
        (n > 0.0).then(|| (n, sum / n, (squares - before[2] - sum * sum / n).max(0.0)))
    };
    let (Some((nl, ml, ss_l)), Some((nr, mr, ss_r))) = (side(lo, mid), side(mid, hi)) else {
        return 0.0;
    };
    let df = (nl + nr - 2.0).max(1.0);
    let pooled_sd = ((ss_l + ss_r) / df).sqrt().max(min_sd);
    let se = pooled_sd * (1.0 / nl + 1.0 / nr).sqrt();
    if se <= 0.0 { 0.0 } else { (ml - mr).abs() / se }
}

/// Expected folded mirrored BAF `E[|p_hat - 0.5| + 0.5]` accounting for finite-depth binomial
/// variance around `p_true` (eliminates upward folding bias at balanced `p = 0.5`).
fn expected_folded_mbaf(p_true: f64, mean_depth: f64) -> f64 {
    let p = p_true.clamp(0.5, 1.0);
    let dp = mean_depth.max(10.0);
    let sigma = (p * (1.0 - p) / dp).sqrt().max(1e-6);
    let delta = p - 0.5;
    let z = delta / sigma;
    // Standard normal CDF and PDF.
    let cum_prob = f64::midpoint(1.0, erf_approx(z / std::f64::consts::SQRT_2));
    let density = (-0.5 * z * z).exp() / (2.0 * std::f64::consts::PI).sqrt();
    let folded_mean = delta * (2.0 * cum_prob - 1.0) + 2.0 * sigma * density;
    (0.5 + folded_mean).clamp(0.5, 1.0)
}

fn erf_approx(x: f64) -> f64 {
    let sign = if x < 0.0 { -1.0 } else { 1.0 };
    let ax = x.abs();
    let t = 1.0 / (1.0 + 0.327_591_1 * ax);
    let poly = t
        * (0.254_829_592
            + t * (-0.284_496_736
                + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
    sign * (1.0 - poly * (-ax * ax).exp())
}

#[expect(
    clippy::too_many_lines,
    reason = "joint allele-specific (total_cn, minor_cn, CCF) likelihood grid search"
)]
fn summarize_segment(
    contig: ContigId,
    slice: &[NormBin],
    purity: f64,
    ploidy: f64,
    normal_ploidy: f64,
) -> CnaSegment {
    let start_0based = slice.first().map_or(0, |b| b.start);
    let end_0based = slice.last().map_or(0, |b| b.end);
    #[allow(clippy::cast_precision_loss)]
    let n_bins_f = slice.len().max(1) as f64;
    let log2_r = slice.iter().map(|b| b.log2_r).sum::<f64>() / n_bins_f;
    let mean_dp = slice.iter().map(|b| f64::from(b.tumor_dp)).sum::<f64>() / n_bins_f;

    let mut mbaf_sum = 0.0_f64;
    let mut het_cnt = 0_u32;
    for b in slice {
        if let Some(m) = b.mbaf {
            mbaf_sum += m;
            het_cnt = het_cnt.saturating_add(1);
        }
    }
    let mean_mbaf = (het_cnt > 0).then(|| mbaf_sum / f64::from(het_cnt));

    let denom = purity * ploidy + (1.0 - purity) * 2.0;
    let is_haploid_normal = normal_ploidy < 1.5;
    // Account for normal_ploidy in depth-normalized tumor/normal ratio:
    // expected ratio = ((purity * eff_tumor_cn + (1 - purity) * normal_ploidy) / normal_ploidy) * (2.0 / denom).
    let obs_mix = log2_r.exp2() * denom * (normal_ploidy / 2.0);
    let rough_cn = ((obs_mix - (1.0 - purity) * normal_ploidy) / purity).clamp(0.0, 255.0);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let rough_cn_u16 = (rough_cn.round() as u16).min(255);

    // Always explore low copy states 0..=20 plus a window around any high-level amplification
    // (e.g. 50-copy MYCN/ERBB2 focal amplifications) without capping at 20!
    let mut cn_candidates: Vec<u16> = (0..=20_u16).collect();
    if rough_cn_u16 > 18 {
        let lo = rough_cn_u16.saturating_sub(4).max(21);
        let hi = rough_cn_u16.saturating_add(4).min(255);
        cn_candidates.extend(lo..=hi);
    }

    // Systematic-noise-floored standard errors so small residual log2R/mBAF bias across large
    // segments does not overpower clonal/subclonal model-selection parsimony.
    let se_logr = (0.08_f64 * 0.08 / n_bins_f + 0.05 * 0.05).sqrt();
    let se_mbaf = (0.04_f64 * 0.04 / f64::from(het_cnt.max(1)) + 0.015 * 0.015).sqrt();

    let mut best_loss = f64::INFINITY;
    let mut best_cn = if is_haploid_normal { 1_u16 } else { 2_u16 };
    let mut best_minor: Option<u16> = None;
    let mut best_ccf = 1.0_f64;

    // Joint grid search over discrete (total_cn, minor_cn) and CCF in {0.10, 0.15, ..., 1.00}.
    for cn_t in cn_candidates {
        let minor_candidates: Vec<Option<u16>> = if is_haploid_normal || mean_mbaf.is_none() {
            vec![None]
        } else {
            (0..=(cn_t / 2)).map(Some).collect()
        };
        for minor_opt in minor_candidates {
            let is_neutral =
                (f64::from(cn_t) - normal_ploidy).abs() < 1e-6 && minor_opt.is_none_or(|m| m == 1);
            let ccf_steps: &[f64] = if is_neutral {
                &[1.0]
            } else {
                &[
                    0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70,
                    0.75, 0.80, 0.85, 0.90, 0.95, 1.00,
                ]
            };
            for &ccf in ccf_steps {
                let eff_tumor_cn = ccf * f64::from(cn_t) + (1.0 - ccf) * normal_ploidy;
                let exp_mix = (purity * eff_tumor_cn + (1.0 - purity) * normal_ploidy).max(1e-4);
                let exp_ratio = (exp_mix / normal_ploidy) * (2.0 / denom);
                let exp_log2r = exp_ratio.max(1e-4).log2();
                let err_logr = (log2_r - exp_log2r) / se_logr;
                let mut loss = err_logr * err_logr;

                if let (Some(obs_m), Some(cn_min)) = (mean_mbaf, minor_opt) {
                    let cn_maj = f64::from(cn_t.saturating_sub(cn_min));
                    let eff_maj = ccf * cn_maj + (1.0 - ccf) * (normal_ploidy * 0.5);
                    let p_true = ((purity * eff_maj + (1.0 - purity) * (normal_ploidy * 0.5))
                        / exp_mix)
                        .clamp(0.5, 1.0);
                    let exp_m = expected_folded_mbaf(p_true, mean_dp);
                    let err_m = (obs_m - exp_m) / se_mbaf;
                    loss += err_m * err_m;
                }
                // Parsimony penalty favoring clonal (ccf = 1.0) and neutral states on noise.
                if !is_neutral && ccf < 0.999 {
                    loss += 2.5;
                }
                if !is_neutral {
                    loss += 0.05 * (f64::from(cn_t) - normal_ploidy).abs();
                }

                if loss < best_loss {
                    best_loss = loss;
                    best_cn = cn_t;
                    best_minor = minor_opt;
                    best_ccf = ccf;
                }
            }
        }
    }

    let major_cn = best_minor.map(|m| best_cn.saturating_sub(m));
    let state = if is_haploid_normal {
        match best_cn {
            0 => CnaState::HomozygousDeletion,
            1 => CnaState::HaploidNeutral,
            2..=4 => CnaState::Gain,
            _ => CnaState::Amplification,
        }
    } else {
        match (best_cn, best_minor) {
            (0, _) => CnaState::HomozygousDeletion,
            (1, _) => CnaState::HemizygousDeletion,
            (2, Some(0)) => CnaState::CopyNeutralLoh,
            (2, _) => CnaState::DiploidBalanced,
            (3..=4, Some(0)) => CnaState::AmplifiedLoh,
            (3..=4, _) => CnaState::Gain,
            (_, Some(0)) => CnaState::AmplifiedLoh,
            _ => CnaState::Amplification,
        }
    };

    CnaSegment {
        contig,
        start_0based,
        end_0based,
        num_bins: u32::try_from(slice.len()).unwrap_or(u32::MAX),
        het_marker_count: het_cnt,
        mean_log2_r: log2_r,
        mean_mbaf,
        total_cn: best_cn,
        minor_cn: best_minor,
        major_cn,
        ccf: best_ccf,
        state,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]
#[path = "analytics_cna_tests.rs"]
mod tests;
