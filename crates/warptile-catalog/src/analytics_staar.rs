//! Multi-annotation `STAAR-O` weighting and Cauchy omnibus aggregation (Li et al. 2020,
//! *Nature Methods*).
//!
//! Combines Burden, SKAT, and ACAT-V across two MAF-weight Beta densities (`Beta(1, 1)` and
//! `Beta(1, 25)`) and `Q` functional annotation tracks (plus unweighted `q = 0`) using a single
//! shared score vector and regional score covariance matrix per gene/mask.

use serde::{Deserialize, Serialize};

use crate::analytics::usize_to_f64;
use crate::analytics_genes::cauchy_combination;
use crate::analytics_kernel::{Excess, Kernel};
use crate::analytics_linalg::dot;
use crate::analytics_stats::chi_square_1_tail;

/// The two canonical MAF Beta weight parameter pairs of `STAAR-O`.
const BETA_PAIRS: [[f64; 2]; 2] = [[1.0, 1.0], [1.0, 25.0]];

/// Cap on Phred-scaled functional scores (`10^(40/10) = 10^4`) preventing float overflow.
const MAX_PHRED: f64 = 40.0;

/// Multi-annotation `STAAR` p-values for one gene/mask and trait.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct StaarResult {
    /// `STAAR-B`: Cauchy combination of Burden tests across `(Beta(1,1), Beta(1,25)) x tracks`.
    pub p_staar_b: Option<f64>,
    /// `STAAR-S`: Cauchy combination of SKAT tests across `(Beta(1,1), Beta(1,25)) x tracks`.
    pub p_staar_s: Option<f64>,
    /// `STAAR-A`: Cauchy combination of ACAT-V tests across `(Beta(1,1), Beta(1,25)) x tracks`.
    pub p_staar_a: Option<f64>,
    /// `STAAR-O`: omnibus Cauchy combination across `STAAR-B`, `STAAR-S`, and `STAAR-A`.
    pub p_staar_o: Option<f64>,
}

/// Marker-level inputs for multi-annotation `STAAR-O` computed once per gene/mask.
pub(crate) struct StaarInputs<'a> {
    /// Unweighted dispersion-standardized scores `U_j` (`length m`).
    pub(crate) scores: &'a [f64],
    /// Unweighted lower-triangular score covariance `Phi` (`m x m`).
    pub(crate) covariance: &'a [Vec<f64>],
    /// Minor allele frequencies `f_j` (`length m`, in `(0, 0.5]`).
    pub(crate) frequencies: &'a [f64],
    /// Single-marker p-values `p_j` (`length m`).
    pub(crate) marker_p: &'a [f64],
    /// Annotation tracks: `tracks[q][j]` is the positive weight (or `None` if missing) for marker
    /// `j` in annotation `q`.
    pub(crate) tracks: &'a [Vec<Option<f64>>],
}

/// Converts a raw Phred-scaled annotation score (e.g. CADD, functional Phred) into a positive
/// STAAR weight `10^(clamp(score, 0, 40) / 10)`.
#[must_use]
pub fn phred_to_weight(score: f64) -> Option<f64> {
    if !score.is_finite() {
        return None;
    }
    Some(10.0_f64.powf(score.clamp(0.0, MAX_PHRED) / 10.0))
}

/// Converts a probability-like score in `[0, 1]` (e.g. `AlphaMissense`, `SpliceAI`, REVEL) into a
/// Phred-equivalent STAAR weight `1 / (1 - clamp(score, 0, 0.9999))`.
#[must_use]
pub fn prob_to_weight(score: f64) -> Option<f64> {
    if !score.is_finite() {
        return None;
    }
    Some((1.0 - score.clamp(0.0, 0.9999)).recip())
}

/// Auto-scales an annotation track: if all finite values lie in `[0, 1]`, treats them as
/// probability scores (`prob_to_weight`); otherwise treats them as Phred scores (`phred_to_weight`).
/// Missing values receive the mean weight of the track, and all weights are normalized to mean 1.
#[must_use]
pub fn normalize_annotation_track(raw: &[Option<f64>]) -> Vec<f64> {
    let m = raw.len();
    if m == 0 {
        return Vec::new();
    }
    let is_prob = raw
        .iter()
        .flatten()
        .filter(|v| v.is_finite())
        .all(|&v| (0.0..=1.0).contains(&v));
    let mut positive: Vec<Option<f64>> = raw
        .iter()
        .map(|opt| {
            opt.and_then(|v| {
                if is_prob {
                    prob_to_weight(v)
                } else {
                    phred_to_weight(v)
                }
            })
        })
        .collect();
    let (mut sum, mut count) = (0.0_f64, 0_usize);
    for v in positive.iter().flatten() {
        sum += *v;
        count = count.saturating_add(1);
    }
    if count == 0 || sum <= 0.0 {
        return vec![1.0; m];
    }
    let mean = sum / usize_to_f64(count);
    for slot in &mut positive {
        if slot.is_none() {
            *slot = Some(mean);
        }
    }
    positive
        .into_iter()
        .map(|v| v.map_or(1.0, |x| x / mean))
        .collect()
}

/// Evaluates `STAAR-B`, `STAAR-S`, `STAAR-A`, and `STAAR-O` across `Beta(1,1)` and `Beta(1,25)`
/// combined with the unweighted track plus every supplied functional annotation track.
pub(crate) fn evaluate_staar_o(inputs: &StaarInputs<'_>) -> StaarResult {
    let m = inputs.scores.len();
    if m == 0
        || inputs.covariance.len() != m
        || inputs.frequencies.len() != m
        || inputs.marker_p.len() != m
    {
        return StaarResult::default();
    }
    let mut norm_tracks: Vec<Vec<f64>> = Vec::with_capacity(inputs.tracks.len().saturating_add(1));
    norm_tracks.push(vec![1.0; m]);
    for track in inputs.tracks {
        if track.len() == m {
            norm_tracks.push(normalize_annotation_track(track));
        }
    }

    let mut p_burdens = Vec::new();
    let mut p_skats = Vec::new();
    let mut p_acatvs = Vec::new();

    for beta_params in BETA_PAIRS {
        let maf_w: Vec<f64> = inputs
            .frequencies
            .iter()
            .map(|&f| {
                let maf = f.min(1.0 - f).clamp(1e-8, 0.5);
                maf.powf(beta_params[0] - 1.0) * (1.0 - maf).powf(beta_params[1] - 1.0)
            })
            .collect();
        for track in &norm_tracks {
            // Burden weights: w_maf * pi_q; SKAT/ACAT-V score weights: w_maf * sqrt(pi_q).
            let w_burden: Vec<f64> = maf_w.iter().zip(track).map(|(a, b)| a * b).collect();
            let w_skat: Vec<f64> = maf_w.iter().zip(track).map(|(a, b)| a * b.sqrt()).collect();

            if let Some(pb) = weighted_burden_p(inputs.scores, inputs.covariance, &w_burden) {
                p_burdens.push((pb, 1.0));
            }
            if let Some(ps) = weighted_skat_p(inputs.scores, inputs.covariance, &w_skat) {
                p_skats.push((ps, 1.0));
            }
            let acat_pairs = inputs
                .marker_p
                .iter()
                .zip(inputs.frequencies)
                .zip(&w_skat)
                .map(|((&p, &f), &w)| (p, w * w * f * (1.0 - f)));
            if let Some(pa) = cauchy_combination(acat_pairs) {
                p_acatvs.push((pa, 1.0));
            }
        }
    }

    let p_staar_b = cauchy_combination(p_burdens);
    let p_staar_s = cauchy_combination(p_skats);
    let p_staar_a = cauchy_combination(p_acatvs);
    let p_staar_o = cauchy_combination(
        [p_staar_b, p_staar_s, p_staar_a]
            .into_iter()
            .flatten()
            .map(|p| (p, 1.0)),
    );
    StaarResult {
        p_staar_b,
        p_staar_s,
        p_staar_a,
        p_staar_o,
    }
}

/// Weighted linear burden score test `U_B = w' U`, `V_B = w' Phi w`.
pub(crate) fn weighted_burden_p(
    scores: &[f64],
    covariance: &[Vec<f64>],
    weights: &[f64],
) -> Option<f64> {
    let u_b = dot(scores, weights);
    let v_b = lower_quadratic_form(covariance, weights);
    if !u_b.is_finite() || !v_b.is_finite() || v_b <= 0.0 {
        return None;
    }
    Some(chi_square_1_tail(u_b * u_b / v_b))
}

/// Evaluates `w' Phi w` for lower-triangular symmetric `Phi`.
pub(crate) fn lower_quadratic_form(covariance: &[Vec<f64>], weights: &[f64]) -> f64 {
    let mut sum = 0.0_f64;
    for (i, (row, &wi)) in covariance.iter().zip(weights).enumerate() {
        for (j, (&v, &wj)) in row.iter().zip(weights).enumerate() {
            let mult = if i == j { 1.0 } else { 2.0 };
            sum += mult * wi * wj * v;
        }
    }
    sum
}

/// Weighted SKAT p-value from unweighted scores `U` and lower-triangular `Phi`.
fn weighted_skat_p(scores: &[f64], covariance: &[Vec<f64>], weights: &[f64]) -> Option<f64> {
    let w_scores: Vec<f64> = scores.iter().zip(weights).map(|(s, w)| s * w).collect();
    let w_cov: Vec<Vec<f64>> = covariance
        .iter()
        .zip(weights)
        .map(|(row, &wi)| {
            row.iter()
                .zip(weights)
                .map(|(&v, &wj)| wi * wj * v)
                .collect()
        })
        .collect();
    let kernel = Kernel {
        scores: w_scores,
        covariance: w_cov,
        excess: Excess::default(),
    };
    kernel.skat()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn staar_o_boosts_power_when_annotation_marks_causal_variants() {
        // 5 independent variants: variant 0 is causal (Z = 4.0), variants 1..4 are null (Z ~ 0).
        let scores = [4.0, 0.2, -0.3, 0.1, -0.2];
        let cov: Vec<Vec<f64>> = (0..5)
            .map(|i| {
                let mut row = vec![0.0; i];
                row.push(1.0);
                row
            })
            .collect();
        let freqs = [0.005; 5];
        let marker_p: Vec<f64> = scores.iter().map(|s| chi_square_1_tail(s * s)).collect();

        let no_anno = evaluate_staar_o(&StaarInputs {
            scores: &scores,
            covariance: &cov,
            frequencies: &freqs,
            marker_p: &marker_p,
            tracks: &[],
        });
        let informative = vec![Some(30.0), Some(2.0), Some(1.0), Some(3.0), Some(2.0)];
        let with_anno = evaluate_staar_o(&StaarInputs {
            scores: &scores,
            covariance: &cov,
            frequencies: &freqs,
            marker_p: &marker_p,
            tracks: &[informative],
        });
        assert!(
            with_anno.p_staar_o.unwrap() < no_anno.p_staar_o.unwrap(),
            "with={with_anno:?} without={no_anno:?}"
        );
        assert!(with_anno.p_staar_s.unwrap() < no_anno.p_staar_s.unwrap());
    }
}
