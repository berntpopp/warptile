//! Pre-collapse multi-annotation `STAAR-O` evaluation for [`super::Fitted`] (`#71`, Li et al.
//! 2020), applying functional annotation weights *before* ultra-rare (`MAC <= collapse_copies`)
//! collapsing and skipping exact Firth effect escalation where `marker.effect` is discarded.

use super::{Fitted, GeneTestOptions, Marker, Usable, cauchy_combination};
use crate::analytics::u64_to_f64;
use crate::analytics_case_control::TraitKind;
use crate::analytics_staar::{AnnotationScale, BETA_PAIRS, normalize_annotation_track_scaled};

impl Fitted<'_> {
    /// Evaluates calibrated multi-annotation `STAAR-O` applying functional annotation weights
    /// *before* ultra-rare (`MAC <= collapse_copies`) collapsing per Li et al. (2020) (`#71`),
    /// with per-weight kurtosis `Excess` and binary SPA/Firth burden calibration (`#35 BLOCKER 6`).
    #[allow(clippy::too_many_lines)]
    pub(super) fn staar_o(
        &self,
        common: &[(&Marker, usize)],
        few: &[(usize, &Usable<'_>)],
        tracks: &[Vec<Option<f64>>],
        scales: &[AnnotationScale],
        options: &GeneTestOptions,
    ) -> Option<f64> {
        let few_valid: Vec<(usize, &Usable<'_>)> = few
            .iter()
            .copied()
            .filter(|&(_, u)| u.frequency > 0.0 && u.frequency < 1.0)
            .collect();
        let m_common = common.len();
        let m_few = few_valid.len();
        let m_total = m_common.saturating_add(m_few);
        if m_total == 0 {
            return None;
        }
        let all_indices: Vec<usize> = common
            .iter()
            .map(|&(_, idx)| idx)
            .chain(few_valid.iter().map(|&(idx, _)| idx))
            .collect();
        let mut norm_tracks: Vec<Vec<f64>> = Vec::with_capacity(tracks.len().saturating_add(1));
        norm_tracks.push(vec![1.0; m_total]);
        for (t_idx, track) in tracks.iter().enumerate() {
            let raw: Vec<Option<f64>> = all_indices
                .iter()
                .map(|&idx| track.get(idx).copied().flatten())
                .collect();
            let scale = scales.get(t_idx).copied().unwrap_or(AnnotationScale::Phred);
            norm_tracks.push(normalize_annotation_track_scaled(&raw, scale));
        }

        let common_markers: Vec<&Marker> = common.iter().map(|&(m, _)| m).collect();
        let common_freqs: Vec<f64> = common.iter().map(|&(m, _)| m.frequency).collect();
        let few_usable: Vec<&Usable<'_>> = few_valid.iter().map(|&(_, u)| u).collect();
        let few_freqs: Vec<f64> = few_valid.iter().map(|&(_, u)| u.frequency).collect();
        let use_spa = self.uses_spa(options);
        let n_active = u64_to_f64(self.groups[0].saturating_add(self.groups[1]).max(1));

        let mut p_burdens = Vec::new();
        let mut p_skats = Vec::new();
        let mut p_acatvs = Vec::new();

        for beta_params in BETA_PAIRS {
            let beta_w = |f: f64| {
                let maf = f.min(1.0 - f).clamp(1e-8, 0.5);
                maf.powf(beta_params[0] - 1.0) * (1.0 - maf).powf(beta_params[1] - 1.0)
            };
            let maf_common: Vec<f64> = common_freqs.iter().map(|&f| beta_w(f)).collect();
            let maf_few: Vec<f64> = few_freqs.iter().map(|&f| beta_w(f)).collect();

            for pi in &norm_tracks {
                let (pi_common, pi_few) = pi.split_at_checked(m_common).unwrap_or((&[], &[]));
                let w_burden_c: Vec<f64> = maf_common
                    .iter()
                    .zip(pi_common)
                    .map(|(a, b)| a * b)
                    .collect();
                let w_skat_c: Vec<f64> = maf_common
                    .iter()
                    .zip(pi_common)
                    .map(|(a, b)| a * b.sqrt())
                    .collect();
                let w_burden_f: Vec<f64> = maf_few.iter().zip(pi_few).map(|(a, b)| a * b).collect();
                let w_skat_f: Vec<f64> = maf_few
                    .iter()
                    .zip(pi_few)
                    .map(|(a, b)| a * b.sqrt())
                    .collect();

                if let Some(pb) = self.weighted_burden_calibrated(
                    &common_markers,
                    &w_burden_c,
                    &few_usable,
                    &w_burden_f,
                    options,
                ) {
                    p_burdens.push((pb, 1.0));
                }

                let ur_marker = if few_usable.is_empty() {
                    None
                } else {
                    let entries = weighted_sum_alleles(self, &few_usable, &w_skat_f);
                    let copies: f64 = entries.iter().map(|e| e.1).sum();
                    let ur_freq = copies / (2.0 * n_active);
                    self.marker_with_firth(entries, ur_freq, options.calibrate, use_spa, false)
                };

                let mut skat_markers: Vec<&Marker> =
                    Vec::with_capacity(common_markers.len().saturating_add(1));
                let mut skat_weights: Vec<f64> =
                    Vec::with_capacity(w_skat_c.len().saturating_add(1));
                skat_markers.extend_from_slice(&common_markers);
                skat_weights.extend_from_slice(&w_skat_c);
                if let Some(ur) = &ur_marker {
                    skat_markers.push(ur);
                    skat_weights.push(1.0);
                }

                let ps = if let ([only], TraitKind::CaseControl) =
                    (skat_markers.as_slice(), self.of.kind)
                {
                    Some(only.p)
                } else {
                    self.kernel(&skat_markers, &skat_weights, options.calibrate)
                        .and_then(|k| k.skat())
                };
                if let Some(p) = ps {
                    p_skats.push((p, 1.0));
                }

                let mut acat_pairs: Vec<(f64, f64)> =
                    Vec::with_capacity(common_markers.len().saturating_add(1));
                for ((m, &f), &w) in common_markers.iter().zip(&common_freqs).zip(&w_skat_c) {
                    acat_pairs.push((m.p, w * w * f * (1.0 - f)));
                }
                if let Some(ur) = &ur_marker {
                    let ur_w: f64 = few_freqs
                        .iter()
                        .zip(&w_skat_f)
                        .map(|(&f, &w)| w * w * f * (1.0 - f))
                        .sum();
                    acat_pairs.push((ur.p, ur_w));
                }
                if let Some(pa) = cauchy_combination(acat_pairs) {
                    p_acatvs.push((pa, 1.0));
                }
            }
        }

        let p_staar_b = cauchy_combination(p_burdens);
        let p_staar_s = cauchy_combination(p_skats);
        let p_staar_a = cauchy_combination(p_acatvs);
        cauchy_combination(
            [p_staar_b, p_staar_s, p_staar_a]
                .into_iter()
                .flatten()
                .map(|p| (p, 1.0)),
        )
    }

    /// Calibrated weighted linear burden p-value across both individual markers and weighted
    /// ultra-rare alleles (skipping exact Firth effect escalation because `marker.effect` is
    /// discarded, `#71`).
    fn weighted_burden_calibrated(
        &self,
        markers: &[&Marker],
        weights: &[f64],
        few: &[&Usable<'_>],
        few_weights: &[f64],
        options: &GeneTestOptions,
    ) -> Option<f64> {
        let mut sums: Vec<(usize, f64)> = Vec::new();
        for (marker, &weight) in markers.iter().zip(weights) {
            if weight == 0.0 {
                continue;
            }
            sums.extend(marker.entries.iter().map(|&(s, d)| (s, d * weight)));
        }
        append_weighted_alleles(self, few, few_weights, &mut sums);
        sums.sort_unstable_by_key(|e| e.0);
        let collapsed: Vec<(usize, f64)> = sums
            .chunk_by(|a, b| a.0 == b.0)
            .filter_map(|own| Some((own.first()?.0, own.iter().map(|e| e.1).sum())))
            .collect();
        let use_spa = self.uses_spa(options);
        self.marker_with_firth(collapsed, 0.0, options.calibrate, use_spa, false)
            .map(|m| m.p)
    }
}

/// Appends weighted allele dosages (including mean-imputed missing calls) to `out`.
fn append_weighted_alleles(
    fitted: &Fitted<'_>,
    alleles: &[&Usable<'_>],
    weights: &[f64],
    out: &mut Vec<(usize, f64)>,
) {
    for (u, &weight) in alleles.iter().zip(weights) {
        if weight == 0.0 {
            continue;
        }
        for &(s, d) in &u.allele.carriers {
            if fitted.group(s).is_some()
                && d > 0
                && let Ok(idx) = usize::try_from(s)
            {
                out.push((idx, f64::from(d) * weight));
            }
        }
        for &(s, copies) in &u.allele.missing {
            if fitted.group(s).is_some()
                && copies > 0
                && let Ok(idx) = usize::try_from(s)
            {
                out.push((idx, u.frequency * f64::from(copies) * weight));
            }
        }
    }
}

/// Builds a weighted linear combination over `alleles` (for STAAR pre-collapse ultra-rare markers).
fn weighted_sum_alleles(
    fitted: &Fitted<'_>,
    alleles: &[&Usable<'_>],
    weights: &[f64],
) -> Vec<(usize, f64)> {
    let mut sums: Vec<(usize, f64)> = Vec::new();
    append_weighted_alleles(fitted, alleles, weights, &mut sums);
    sums.sort_unstable_by_key(|e| e.0);
    sums.chunk_by(|a, b| a.0 == b.0)
        .filter_map(|own| Some((own.first()?.0, own.iter().map(|e| e.1).sum())))
        .collect()
}
