//! Allele-specific BAF / `log2R` somatic Copy Number Alteration (`CNA`) & Loss of Heterozygosity
//! (`LOH`) segment caller with purity/ploidy integer copy-number and Cancer Cell Fraction (`CCF`).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_core::ContigId;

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
    /// Neutral diploid (`total_cn == 2, minor_cn == 1`).
    DiploidBalanced,
    /// Copy-neutral LOH (`total_cn == 2, minor_cn == 0`).
    CopyNeutralLoh,
    /// Hemizygous deletion (`total_cn == 1, minor_cn == 0`).
    HemizygousDeletion,
    /// Homozygous deletion (`total_cn == 0, minor_cn == 0`).
    HomozygousDeletion,
    /// Focal/arm gain (`total_cn == 3` or `4`).
    Gain,
    /// High-level amplification (`total_cn >= 5`).
    Amplification,
    /// Allelic imbalance / subclonal LOH (`minor_cn == 0, total_cn >= 3`).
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
    /// Mean depth-normalized `log2(tumor / normal)` ratio.
    pub mean_log2_r: f64,
    /// Mean mirrored B-allele frequency `|BAF - 0.5| + 0.5` (`0.5` = balanced, `1.0` = pure LOH).
    pub mean_mbaf: f64,
    /// Called integer total copy number (`CN_t`).
    pub total_cn: u16,
    /// Called integer minor-allele copy number (`CN_minor`, `0` => LOH).
    pub minor_cn: u16,
    /// Called integer major-allele copy number (`total_cn - minor_cn`).
    pub major_cn: u16,
    /// Estimated Cancer Cell Fraction (`0.0..=1.0`).
    pub ccf: f64,
    /// Classification label.
    pub state: CnaState,
}

/// Configuration for [`call_cna_segments`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct CnaCallerConfig {
    /// Tumor purity (`0.05..=1.0`, default `0.7`).
    pub purity: f64,
    /// Baseline tumor ploidy (default `2.0`).
    pub ploidy: f64,
    /// Minimum bins per segment (default `3`).
    pub min_segment_bins: usize,
    /// Minimum `|delta log2R|` or `2 * |delta mBAF|` change-point score to split a segment (default `0.30`).
    pub split_threshold: f64,
}

impl Default for CnaCallerConfig {
    fn default() -> Self {
        Self {
            purity: 0.7,
            ploidy: 2.0,
            min_segment_bins: 3,
            split_threshold: 0.30,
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
    log2_r: f64,
    mbaf: Option<f64>,
}

/// Segments `bins` per contig via recursive binary change-point segmentation on joint
/// `(log2R, mBAF)` and calls integer allele-specific `(total_cn, minor_cn, ccf, state)`.
#[must_use]
pub fn call_cna_segments(bins: &[CnaMarkerBin], config: CnaCallerConfig) -> CnaReport {
    let purity = config.purity.clamp(0.05, 1.0);
    let ploidy = config.ploidy.clamp(1.0, 8.0);

    // Compute cohort-wide median/mean tumor and normal depth ratio for global normalization.
    let total_t: f64 = bins.iter().map(|b| f64::from(b.tumor_dp)).sum();
    let total_n: f64 = bins.iter().map(|b| f64::from(b.normal_dp)).sum();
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
            .map(|baf| (baf.clamp(0.0, 1.0) - 0.5).abs() + 0.5);
        by_contig.entry(b.contig).or_default().push(NormBin {
            start: b.start_0based,
            end: b.end_0based,
            log2_r,
            mbaf,
        });
    }

    let mut segments = Vec::new();
    for (contig, mut c_bins) in by_contig {
        c_bins.sort_by_key(|b| b.start);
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
                segments.push(summarize_segment(contig, slice, purity, ploidy));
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

    CnaReport {
        purity,
        ploidy,
        segments,
        fraction_genome_altered: fga,
    }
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
        let l_logr = mean_logr(left);
        let r_logr = mean_logr(right);
        let l_baf = mean_mbaf(left);
        let r_baf = mean_mbaf(right);
        // Joint change-point statistic combining depth shift and mirrored-BAF shift (detects CN-LOH!).
        let score = (l_logr - r_logr).abs() + 2.5 * (l_baf - r_baf).abs();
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

fn mean_logr(slice: &[NormBin]) -> f64 {
    if slice.is_empty() {
        return 0.0;
    }
    #[allow(clippy::cast_precision_loss)]
    let denom = slice.len() as f64;
    slice.iter().map(|b| b.log2_r).sum::<f64>() / denom
}

fn mean_mbaf(slice: &[NormBin]) -> f64 {
    let mut sum = 0.0_f64;
    let mut cnt = 0_u64;
    for b in slice {
        if let Some(m) = b.mbaf {
            sum += m;
            cnt = cnt.saturating_add(1);
        }
    }
    if cnt == 0 {
        0.5
    } else {
        #[allow(clippy::cast_precision_loss)]
        {
            sum / (cnt as f64)
        }
    }
}

fn summarize_segment(contig: ContigId, slice: &[NormBin], purity: f64, ploidy: f64) -> CnaSegment {
    let start_0based = slice.first().map_or(0, |b| b.start);
    let end_0based = slice.last().map_or(0, |b| b.end);
    let log2_r = mean_logr(slice);
    let mbaf = mean_mbaf(slice);

    // Solve total copy number from purity-adjusted depth ratio:
    // 2^log2R = (purity * CN_t + (1 - purity) * 2) / (purity * ploidy + (1 - purity) * 2)
    let denom = purity * ploidy + (1.0 - purity) * 2.0;
    let observed_cn_mix = log2_r.exp2() * denom;
    let cont_total_cn = ((observed_cn_mix - (1.0 - purity) * 2.0) / purity).clamp(0.0, 255.0);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let total_cn = cont_total_cn.round() as u16;

    // Solve minor copy number from purity-adjusted mirrored BAF:
    // mBAF = (purity * CN_major + (1 - purity) * 1) / (purity * CN_t + (1 - purity) * 2)
    let mix_denom = (purity * f64::from(total_cn) + (1.0 - purity) * 2.0).max(1e-6);
    let cont_major = ((mbaf * mix_denom) - (1.0 - purity)) / purity;
    let cont_minor = (f64::from(total_cn) - cont_major).clamp(0.0, f64::from(total_cn));
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let minor_cn = (cont_minor.round() as u16).min(total_cn / 2);
    let major_cn = total_cn.saturating_sub(minor_cn);

    let state = match (total_cn, minor_cn) {
        (0, _) => CnaState::HomozygousDeletion,
        (1, _) => CnaState::HemizygousDeletion,
        (2, 0) => CnaState::CopyNeutralLoh,
        (2, _) => CnaState::DiploidBalanced,
        (3..=4, 0) => CnaState::AmplifiedLoh,
        (3..=4, _) => CnaState::Gain,
        (_, 0) => CnaState::AmplifiedLoh,
        _ => CnaState::Amplification,
    };

    // Estimate Cancer Cell Fraction (CCF) for altered segments.
    let ccf = if state == CnaState::DiploidBalanced {
        1.0
    } else if total_cn == 2 && minor_cn == 0 {
        // CN-LOH CCF from mBAF shift: mBAF = 0.5 + 0.5 * purity * ccf.
        ((mbaf - 0.5) / (0.5 * purity)).clamp(0.0, 1.0)
    } else {
        let delta = (f64::from(total_cn) - 2.0).abs().max(1.0);
        ((cont_total_cn - 2.0).abs() / delta).clamp(0.0, 1.0)
    };

    CnaSegment {
        contig,
        start_0based,
        end_0based,
        num_bins: u32::try_from(slice.len()).unwrap_or(u32::MAX),
        mean_log2_r: log2_r,
        mean_mbaf: mbaf,
        total_cn,
        minor_cn,
        major_cn,
        ccf,
        state,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use warptile_core::ContigId;

    use super::{CnaCallerConfig, CnaMarkerBin, CnaState, call_cna_segments};

    #[test]
    fn cna_caller_detects_diploid_cnloh_and_amplification_segments() {
        let mut bins = Vec::new();
        let purity = 0.8_f64;
        // Region 1: Diploid balanced (10 bins): tumor_dp=100, normal_dp=100, BAF=0.50.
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
        // Region 2: Copy-neutral LOH (10 bins): total_cn=2, minor_cn=0 -> depth=100, BAF=0.90 (at purity=0.8).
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
        // Region 3: Amplification (10 bins): total_cn=6, minor_cn=1 -> at purity=0.8:
        // expected depth ratio = (0.8*6 + 0.2*2)/2 = 2.6 -> tumor_dp = 260, mBAF = (0.8*5 + 0.2)/5.2 = 0.808.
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

        // Baseline average ploidy across the 3 equal regions = (2 + 2 + 6)/3 = 3.333.
        let report = call_cna_segments(
            &bins,
            CnaCallerConfig {
                purity,
                ploidy: 10.0 / 3.0,
                min_segment_bins: 3,
                split_threshold: 0.30,
            },
        );
        assert_eq!(report.segments.len(), 3);
        assert_eq!(report.segments[0].state, CnaState::DiploidBalanced);
        assert_eq!(report.segments[1].state, CnaState::CopyNeutralLoh);
        assert_eq!(report.segments[1].minor_cn, 0);
        assert_eq!(report.segments[2].state, CnaState::Amplification);
        assert!(report.segments[2].total_cn >= 5);
    }
}
