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
    /// Copy-neutral LOH (`total_cn == 2, minor_cn == 0`).
    CopyNeutralLoh,
    /// Hemizygous deletion (`total_cn == 1`).
    HemizygousDeletion,
    /// Homozygous deletion (`total_cn == 0`).
    HomozygousDeletion,
    /// Focal/arm gain (`total_cn == 3` or `4`).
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
            &c_bins,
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
        if seg.state != CnaState::DiploidBalanced {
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

fn recursive_segment(
    bins: &[NormBin],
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
        let (Some(left), Some(right)) = (bins.get(lo..mid), bins.get(mid..hi)) else {
            continue;
        };
        let t_logr = two_sample_t(
            left.iter().map(|b| b.log2_r),
            right.iter().map(|b| b.log2_r),
            0.05,
        );
        // Ignore BAF difference whenever either side has zero germline-het markers!
        let t_baf = two_sample_t(
            left.iter().filter_map(|b| b.mbaf),
            right.iter().filter_map(|b| b.mbaf),
            0.025,
        );
        let score = (t_logr * t_logr + t_baf * t_baf).sqrt();
        if score > best_score {
            best_score = score;
            best_split = Some(mid);
        }
    }

    if let Some(split) = best_split
        && best_score >= threshold
    {
        recursive_segment(bins, lo, split, min_bins, threshold, out);
        recursive_segment(bins, split, hi, min_bins, threshold, out);
    } else {
        out.push((lo, hi));
    }
}

/// Variance- and length-scaled CBS two-sample t-statistic with minimum noise floor `min_sd`.
fn two_sample_t(
    left: impl Iterator<Item = f64>,
    right: impl Iterator<Item = f64>,
    min_sd: f64,
) -> f64 {
    let lv: Vec<f64> = left.collect();
    let rv: Vec<f64> = right.collect();
    if lv.is_empty() || rv.is_empty() {
        return 0.0;
    }
    #[allow(clippy::cast_precision_loss)]
    let nl = lv.len() as f64;
    #[allow(clippy::cast_precision_loss)]
    let nr = rv.len() as f64;
    let ml = lv.iter().sum::<f64>() / nl;
    let mr = rv.iter().sum::<f64>() / nr;
    let ss_l: f64 = lv.iter().map(|v| (v - ml) * (v - ml)).sum();
    let ss_r: f64 = rv.iter().map(|v| (v - mr) * (v - mr)).sum();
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
    let obs_mix = log2_r.exp2() * denom;
    let rough_cn = ((obs_mix - (1.0 - purity) * normal_ploidy) / purity).clamp(0.0, 255.0);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let max_cand_cn = ((rough_cn.ceil() as u16).saturating_add(2)).clamp(6, 20);
    let is_haploid_normal = normal_ploidy < 1.5;

    let mut best_loss = f64::INFINITY;
    let mut best_cn = 2_u16;
    let mut best_minor: Option<u16> = None;
    let mut best_ccf = 1.0_f64;

    // Joint grid search over discrete (total_cn, minor_cn) and CCF in {0.10, 0.15, ..., 1.00}.
    for cn_t in 0..=max_cand_cn {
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
                let exp_log2r = (exp_mix / denom).max(1e-4).log2();
                // Weight depth residual by segment bin count.
                let err_logr = (log2_r - exp_log2r) / 0.08;
                let mut loss = n_bins_f * err_logr * err_logr;

                if let (Some(obs_m), Some(cn_min)) = (mean_mbaf, minor_opt) {
                    let cn_maj = f64::from(cn_t.saturating_sub(cn_min));
                    let eff_maj = ccf * cn_maj + (1.0 - ccf) * (normal_ploidy * 0.5);
                    let p_true = ((purity * eff_maj + (1.0 - purity) * (normal_ploidy * 0.5))
                        / exp_mix)
                        .clamp(0.5, 1.0);
                    let exp_m = expected_folded_mbaf(p_true, mean_dp);
                    let err_m = (obs_m - exp_m) / 0.03;
                    loss += f64::from(het_cnt) * err_m * err_m;
                }
                // Mild parsimony penalty favoring clonal (ccf = 1.0) and lower copy states on ties.
                if !is_neutral && ccf < 0.999 {
                    loss += 1.5;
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
    let state = match (best_cn, best_minor) {
        (0, _) => CnaState::HomozygousDeletion,
        (1, _) => CnaState::HemizygousDeletion,
        (2, Some(0)) => CnaState::CopyNeutralLoh,
        (2, _) => CnaState::DiploidBalanced,
        (3..=4, Some(0)) => CnaState::AmplifiedLoh,
        (3..=4, _) => CnaState::Gain,
        (_, Some(0)) => CnaState::AmplifiedLoh,
        _ => CnaState::Amplification,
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
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use warptile_core::ContigId;

    use super::{CnaCallerConfig, CnaMarkerBin, CnaState, call_cna_segments};

    #[test]
    fn cna_caller_detects_diploid_cnloh_amplification_marker_free_and_subclonal_ccf() {
        let mut bins = Vec::new();
        let purity = 0.8_f64;
        for i in 0..10_u32 {
            bins.push(CnaMarkerBin {
                contig: ContigId(1),
                start_0based: i * 100_000,
                end_0based: (i + 1) * 100_000,
                tumor_dp: 100,
                normal_dp: 100,
                tumor_baf: Some(0.50),
            });
        }
        for i in 10..20_u32 {
            bins.push(CnaMarkerBin {
                contig: ContigId(1),
                start_0based: i * 100_000,
                end_0based: (i + 1) * 100_000,
                tumor_dp: 100,
                normal_dp: 100,
                tumor_baf: Some(0.90),
            });
        }
        for i in 20..30_u32 {
            bins.push(CnaMarkerBin {
                contig: ContigId(1),
                start_0based: i * 100_000,
                end_0based: (i + 1) * 100_000,
                tumor_dp: 260,
                normal_dp: 100,
                tumor_baf: Some(0.81),
            });
        }

        let report = call_cna_segments(
            &bins,
            &CnaCallerConfig {
                purity,
                ploidy: 10.0 / 3.0,
                min_segment_bins: 3,
                split_threshold: 4.0,
                ..CnaCallerConfig::default()
            },
        )
        .unwrap();
        assert_eq!(report.segments.len(), 3);
        assert_eq!(report.segments[0].state, CnaState::DiploidBalanced);
        assert_eq!(report.segments[1].state, CnaState::CopyNeutralLoh);
        assert_eq!(report.segments[1].minor_cn, Some(0));
        assert_eq!(report.segments[2].state, CnaState::Amplification);
        assert!(report.segments[2].total_cn >= 5);

        // Marker-free bins MUST return minor_cn: None and major_cn: None!
        let mf_bins: Vec<CnaMarkerBin> = (0..10_u32)
            .map(|i| CnaMarkerBin {
                contig: ContigId(2),
                start_0based: i * 50_000,
                end_0based: (i + 1) * 50_000,
                tumor_dp: 100,
                normal_dp: 100,
                tumor_baf: None,
            })
            .collect();
        let mf_rep = call_cna_segments(&mf_bins, &CnaCallerConfig::default()).unwrap();
        assert_eq!(mf_rep.segments[0].mean_mbaf, None);
        assert_eq!(mf_rep.segments[0].minor_cn, None);
        assert_eq!(mf_rep.segments[0].major_cn, None);

        // Subclonal CN-LOH (CCF = 0.40, purity = 0.80 -> mBAF = 0.5 + 0.5*0.8*0.4 = 0.66).
        let sub_bins: Vec<CnaMarkerBin> = (0..12_u32)
            .map(|i| CnaMarkerBin {
                contig: ContigId(3),
                start_0based: i * 50_000,
                end_0based: (i + 1) * 50_000,
                tumor_dp: 120,
                normal_dp: 120,
                tumor_baf: Some(0.66),
            })
            .collect();
        let sub_rep = call_cna_segments(
            &sub_bins,
            &CnaCallerConfig {
                purity: 0.8,
                ploidy: 2.0,
                ..CnaCallerConfig::default()
            },
        )
        .unwrap();
        assert_eq!(sub_rep.segments[0].state, CnaState::CopyNeutralLoh);
        assert!((sub_rep.segments[0].ccf - 0.40).abs() <= 0.06);

        // Non-finite purity must fail cleanly.
        assert!(
            call_cna_segments(
                &mf_bins,
                &CnaCallerConfig {
                    purity: f64::NAN,
                    ..CnaCallerConfig::default()
                }
            )
            .is_err()
        );
    }
}
