//! Multi-annotation `STAAR-O` weighting and Cauchy omnibus aggregation (Li et al. 2020,
//! *Nature Methods*).
//!
//! Combines Burden, SKAT, and ACAT-V across two MAF-weight Beta densities (`Beta(1, 1)` and
//! `Beta(1, 25)`) and `Q` functional annotation tracks (plus unweighted `q = 0`), using STAAR's
//! canonical Phred-to-weight mapping `pi = 1 - 10^(-PHRED / 10)` (or raw probabilities in `[0, 1]`)
//! and full 4th-cumulant / SPA burden variance calibration on every weighted kernel.

use serde::{Deserialize, Serialize};

use crate::analytics::usize_to_f64;
use crate::analytics_genes::cauchy_combination;
use crate::analytics_kernel::{Excess, Kernel};
use crate::analytics_linalg::dot;
use crate::analytics_stats::chi_square_1_tail;

/// The two canonical MAF Beta weight parameter pairs of `STAAR-O`.
pub(crate) const BETA_PAIRS: [[f64; 2]; 2] = [[1.0, 1.0], [1.0, 25.0]];

/// Cap on Phred-scaled functional scores preventing float underflow in `10^(-PHRED/10)`.
const MAX_PHRED: f64 = 100.0;

/// Declared numerical scale of a functional annotation track (`#35 Part B M2`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum AnnotationScale {
    /// Non-negative Phred-scaled score (e.g. CADD): `pi = 1 - 10^(-score / 10)`.
    #[default]
    Phred,
    /// Probability-like deleteriousness score in `[0, 1]` (e.g. `AlphaMissense`, `SpliceAI`):
    /// `pi = score`.
    Prob,
}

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

/// Converts a non-negative Phred-scaled annotation score (e.g. CADD) into STAAR's bounded weight
/// `pi = 1 - 10^(-score / 10)` (Li et al. 2020; `#35 B-H2`). Rejects negative or non-finite values.
#[must_use]
pub fn phred_to_weight(score: f64) -> Option<f64> {
    if !score.is_finite() || score < 0.0 {
        return None;
    }
    let pi = 1.0 - 10.0_f64.powf(-score.min(MAX_PHRED) / 10.0);
    Some(pi.clamp(1e-6, 1.0))
}

/// Validates and converts a probability score in `[0, 1]` (e.g. `AlphaMissense`, `SpliceAI`, REVEL)
/// directly to a STAAR weight `pi = score` (`#35 B-H2`). Rejects out-of-range or non-finite values.
#[must_use]
pub fn prob_to_weight(score: f64) -> Option<f64> {
    if !score.is_finite() || !(0.0..=1.0).contains(&score) {
        return None;
    }
    Some(score.clamp(1e-6, 1.0))
}

/// Infers a global [`AnnotationScale`] across all finite values of a field (`Prob` iff all finite
/// values lie in `[0, 1]`, otherwise `Phred`).
#[must_use]
pub fn infer_annotation_scale(values: impl IntoIterator<Item = f64>) -> AnnotationScale {
    let mut saw_any = false;
    for v in values {
        if !v.is_finite() {
            continue;
        }
        saw_any = true;
        if !(0.0..=1.0).contains(&v) {
            return AnnotationScale::Phred;
        }
    }
    if saw_any {
        AnnotationScale::Prob
    } else {
        AnnotationScale::Phred
    }
}

/// Converts an annotation track using its declared [`AnnotationScale`], imputes missing values to
/// the track mean, and normalizes weights to mean `1.0`.
#[must_use]
pub fn normalize_annotation_track_scaled(raw: &[Option<f64>], scale: AnnotationScale) -> Vec<f64> {
    let m = raw.len();
    if m == 0 {
        return Vec::new();
    }
    let mut positive: Vec<Option<f64>> = raw
        .iter()
        .map(|opt| {
            opt.and_then(|v| match scale {
                AnnotationScale::Prob => prob_to_weight(v),
                AnnotationScale::Phred => phred_to_weight(v),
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

/// Convenience wrapper inferring scale on a single slice (kept for backward API compatibility).
#[must_use]
pub fn normalize_annotation_track(raw: &[Option<f64>]) -> Vec<f64> {
    let scale = infer_annotation_scale(raw.iter().flatten().copied());
    normalize_annotation_track_scaled(raw, scale)
}

/// Evaluates `STAAR-B`, `STAAR-S`, `STAAR-A`, and `STAAR-O` across `Beta(1,1)` and `Beta(1,25)`
/// combined with the unweighted track plus every supplied `(track, scale)` pair, delegating each
/// `(w_burden, w_skat)` pair to `eval_weighted` so callers supply full kurtosis `Excess` and
/// binary SPA/Firth burden variance calibration (`#35 BLOCKER 6`).
pub(crate) fn evaluate_staar_with_builder(
    frequencies: &[f64],
    marker_p: &[f64],
    tracks: &[(&[Option<f64>], AnnotationScale)],
    mut eval_weighted: impl FnMut(&[f64], &[f64]) -> (Option<f64>, Option<f64>),
) -> StaarResult {
    let m = frequencies.len();
    if m == 0 || marker_p.len() != m {
        return StaarResult::default();
    }
    let mut norm_tracks: Vec<Vec<f64>> = Vec::with_capacity(tracks.len().saturating_add(1));
    norm_tracks.push(vec![1.0; m]);
    for &(track, scale) in tracks {
        if track.len() == m {
            norm_tracks.push(normalize_annotation_track_scaled(track, scale));
        }
    }

    let mut p_burdens = Vec::new();
    let mut p_skats = Vec::new();
    let mut p_acatvs = Vec::new();

    for beta_params in BETA_PAIRS {
        let maf_w: Vec<f64> = frequencies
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
            let (pb, ps) = eval_weighted(&w_burden, &w_skat);
            if let Some(p) = pb {
                p_burdens.push((p, 1.0));
            }
            if let Some(p) = ps {
                p_skats.push((p, 1.0));
            }
            let acat_pairs = marker_p
                .iter()
                .zip(frequencies)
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

/// Weighted SKAT p-value from unweighted scores `U`, lower-triangular `Phi`, and per-variant 4th
/// cumulants `excess_4` (for meta-analysis kurtosis calibration).
pub(crate) fn weighted_skat_p_with_excess(
    scores: &[f64],
    covariance: &[Vec<f64>],
    weights: &[f64],
    excess_4: &[f64],
) -> Option<f64> {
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
    let aa: f64 = excess_4
        .iter()
        .zip(weights)
        .map(|(&e4, &w)| e4 * w.powi(4))
        .sum();
    let kernel = Kernel {
        scores: w_scores,
        covariance: w_cov,
        excess: Excess { aa, ab: aa, bb: aa },
    };
    kernel.skat()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn phred_and_prob_weights_follow_staar_specification() {
        // Li et al. 2020: pi = 1 - 10^(-PHRED / 10); reject negative PHRED and out-of-range probs.
        assert!(phred_to_weight(-1.0).is_none());
        assert!((phred_to_weight(10.0).unwrap() - 0.9).abs() < 1e-12);
        assert!((phred_to_weight(20.0).unwrap() - 0.99).abs() < 1e-12);
        assert!((phred_to_weight(30.0).unwrap() - 0.999).abs() < 1e-12);
        assert!(prob_to_weight(-0.1).is_none());
        assert!(prob_to_weight(1.2).is_none());
        assert!((prob_to_weight(0.75).unwrap() - 0.75).abs() < 1e-12);
    }

    #[test]
    fn staar_o_boosts_power_when_annotation_marks_causal_variants() {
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
        let zeros = [0.0; 5];

        let no_anno = evaluate_staar_with_builder(&freqs, &marker_p, &[], |wb, ws| {
            (
                weighted_burden_p(&scores, &cov, wb),
                weighted_skat_p_with_excess(&scores, &cov, ws, &zeros),
            )
        });
        let informative = vec![Some(30.0), Some(1.0), Some(1.0), Some(1.0), Some(1.0)];
        let with_anno = evaluate_staar_with_builder(
            &freqs,
            &marker_p,
            &[(informative.as_slice(), AnnotationScale::Phred)],
            |wb, ws| {
                (
                    weighted_burden_p(&scores, &cov, wb),
                    weighted_skat_p_with_excess(&scores, &cov, ws, &zeros),
                )
            },
        );
        assert!(
            with_anno.p_staar_o.unwrap() < no_anno.p_staar_o.unwrap(),
            "with={with_anno:?} without={no_anno:?}"
        );
        assert!(with_anno.p_staar_s.unwrap() < no_anno.p_staar_s.unwrap());
    }
}
