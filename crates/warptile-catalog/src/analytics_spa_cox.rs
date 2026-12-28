//! `SPACox`: Cox proportional-hazards survival GWAS with empirical CGF saddlepoint approximation
//! (Bi et al. 2020, *AJHG*).
//!
//! 1. Fits a null Cox PH model on covariates alone via Breslow partial-likelihood Newton-Raphson,
//!    producing martingale residuals `m_i = delta_i - Lambda_0(t_i) * exp(eta_i)` with `sum m_i = 0`.
//! 2. Precomputes the empirical CGF of `m_i` on a reusable grid and evaluates the `O(k)` partial-sum
//!    saddlepoint approximation for variants with `|Z| > 2`.

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, ContigId, CoreError, ModalitySlot, PrecedenceOrder, VariantClass, WindowId,
};

use crate::analytics::usize_to_f64;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_linalg::{cholesky, dot, solve_lower, solve_lower_transposed};
use crate::analytics_sites::{SubjectIndex, for_each_site};
use crate::analytics_spa::{SPA_Z_CUTOFF, inv_normal_two_sided, lugannani_rice, solve_saddlepoint};
use crate::analytics_stats::chi_square_1_tail;
use crate::engine::WarptileEngine;
use crate::query_window::RegionRequest;

const MAX_COX_ITER: usize = 50;

/// Fitted null Cox proportional-hazards model (covariates only).
#[derive(Debug, Clone)]
pub struct CoxNullModel {
    /// Subject-level martingale residuals `m_i` (0 for excluded subjects).
    pub martingale: Vec<f64>,
    /// Participating mask (`true` when subject has finite time, event, and covariates).
    pub taking_part: Vec<bool>,
    /// Number of participating subjects.
    pub n_subjects: usize,
    /// Number of observed events (`event == 1`).
    pub n_events: usize,
    /// Mean squared martingale residual `sum(m_i^2) / n`.
    pub m_var: f64,
    /// Standardised covariate rows (`n * width`, intercept first).
    rows: Vec<f64>,
    /// Number of columns in `rows` (intercept + covariates).
    width: usize,
    /// Cholesky factor of `X' X` over participating subjects.
    lower: Vec<Vec<f64>>,
    /// Non-zero martingale residuals of participating subjects for empirical CGF evaluation.
    active_m: Vec<f64>,
}

/// Result of a single-variant `SPACox` survival test.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpaCoxResult {
    /// Score statistic `S = sum_i g_tilde_i * m_i`.
    pub score: f64,
    /// Null variance `V = m_var * sum_i g_tilde_i^2`.
    pub variance: f64,
    /// Equivalent signed standard normal z-score.
    pub z: f64,
    /// Two-sided `SPACox` p-value.
    pub p_value: f64,
    /// Whether the empirical CGF saddlepoint approximation was used (`|Z| > 2`).
    pub used_spa: bool,
}

impl CoxNullModel {
    /// Fits the null Cox proportional-hazards model on `(time, event)` and optional `covariates`.
    ///
    /// `time` must be finite and positive; `event` is `true` for an observed event and `false` for
    /// right-censoring. Returns `None` if fewer than 2 events or collinear covariates occur.
    #[must_use]
    pub fn fit(
        time: &[Option<f64>],
        event: &[Option<bool>],
        covariates: &[Vec<Option<f64>>],
    ) -> Option<Self> {
        let n_all = time.len();
        if event.len() != n_all || covariates.iter().any(|c| c.len() != n_all) {
            return None;
        }
        let mut taking_part = vec![false; n_all];
        let mut active: Vec<(usize, f64, bool)> = Vec::new();
        for i in 0..n_all {
            let (Some(t), Some(ev)) = (
                time.get(i).copied().flatten(),
                event.get(i).copied().flatten(),
            ) else {
                continue;
            };
            if !t.is_finite() || t < 0.0 {
                continue;
            }
            let cov_ok = covariates
                .iter()
                .all(|c| c.get(i).copied().flatten().is_some_and(f64::is_finite));
            if cov_ok {
                if let Some(slot) = taking_part.get_mut(i) {
                    *slot = true;
                }
                active.push((i, t, ev));
            }
        }
        let n_subjects = active.len();
        let n_events = active.iter().filter(|e| e.2).count();
        if n_subjects < 4 || n_events < 2 {
            return None;
        }
        // Standardise non-constant covariates over participating subjects.
        let n_f = usize_to_f64(n_subjects);
        let mut std_covs: Vec<Vec<f64>> = Vec::with_capacity(covariates.len());
        for col in covariates {
            let sum: f64 = active
                .iter()
                .filter_map(|&(s, _, _)| col.get(s).copied().flatten())
                .sum();
            let mean = sum / n_f;
            let ss: f64 = active
                .iter()
                .filter_map(|&(s, _, _)| col.get(s).copied().flatten())
                .map(|v| (v - mean).powi(2))
                .sum();
            let sd = (ss / n_f).sqrt();
            if sd <= 1e-12 {
                continue;
            }
            let mut full = vec![0.0_f64; n_all];
            for &(s, _, _) in &active {
                if let (Some(dst), Some(v)) = (full.get_mut(s), col.get(s).copied().flatten()) {
                    *dst = (v - mean) / sd;
                }
            }
            std_covs.push(full);
        }

        // Sort active subjects by descending survival time for O(N) risk-set sweeps.
        active.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

        let k = std_covs.len();
        let beta = if k > 0 {
            fit_cox_beta(&active, &std_covs)?
        } else {
            Vec::new()
        };
        let (martingale, active_m, m_var) =
            breslow_martingale(&active, &std_covs, &beta, n_all, n_f)?;
        let (rows, width, lower) = build_design_cholesky(&active, &std_covs, n_all, n_f)?;

        Some(Self {
            martingale,
            taking_part,
            n_subjects,
            n_events,
            m_var,
            rows,
            width,
            lower,
            active_m,
        })
    }

    /// Tests a single variant given its sparse carrier list `(subject_index, dosage)`.
    #[must_use]
    pub fn test_carriers(&self, carriers: &[(usize, f64)]) -> Option<SpaCoxResult> {
        let mut along = vec![0.0_f64; self.width];
        let (mut score, mut g_sq) = (0.0_f64, 0.0_f64);
        for &(s, dosage) in carriers {
            if self.taking_part.get(s) != Some(&true) || dosage == 0.0 {
                continue;
            }
            score += dosage * self.martingale.get(s).copied().unwrap_or(0.0);
            g_sq += dosage * dosage;
            let base = s.checked_mul(self.width)?;
            let row = self.rows.get(base..base.checked_add(self.width)?)?;
            for (acc, &x) in along.iter_mut().zip(row) {
                *acc += dosage * x;
            }
        }
        let explained = solve_lower(&self.lower, &along);
        let g_var = g_sq - dot(&explained, &explained);
        if !g_var.is_finite() || g_var <= 1e-10 * g_sq.max(1.0) {
            return None;
        }
        let variance = self.m_var * g_var;
        let z_score = score / variance.sqrt();
        let normal_p = chi_square_1_tail(z_score * z_score);
        if z_score.abs() <= SPA_Z_CUTOFF {
            return Some(SpaCoxResult {
                score,
                variance,
                z: z_score,
                p_value: normal_p,
                used_spa: false,
            });
        }
        // Covariate-adjusted genotype g_tilde_i = g_i - x_i' gamma for carriers, and residual
        // normal variance v0 on non-carriers.
        let gamma = solve_lower_transposed(&self.lower, &explained);
        let mut g_tilde = Vec::with_capacity(carriers.len());
        let mut carrier_sq = 0.0_f64;
        for &(s, dosage) in carriers {
            if self.taking_part.get(s) != Some(&true) || dosage == 0.0 {
                continue;
            }
            let base = s.checked_mul(self.width)?;
            let row = self.rows.get(base..base.checked_add(self.width)?)?;
            let gt = dosage - dot(row, &gamma);
            if gt != 0.0 {
                carrier_sq += gt * gt;
                g_tilde.push(gt);
            }
        }
        if g_tilde.is_empty() {
            return None;
        }
        let v0 = self.m_var * (g_var - carrier_sq).max(0.0);
        let abs_s = score.abs();
        let upper = self.empirical_tail(&g_tilde, v0, variance, abs_s, true);
        let lower = self.empirical_tail(&g_tilde, v0, variance, -abs_s, false);
        let p_value = (upper + lower).clamp(0.0, 1.0);
        let z = inv_normal_two_sided(p_value).copysign(score);
        Some(SpaCoxResult {
            score,
            variance,
            z,
            p_value,
            used_spa: true,
        })
    }

    /// Evaluates the empirical CGF `(K(u), K'(u), K''(u))` of the martingale residual distribution.
    fn emp_cgf_scalar(&self, u: f64) -> (f64, f64, f64) {
        if u == 0.0 {
            return (0.0, 0.0, self.m_var);
        }
        let max_um = self
            .active_m
            .iter()
            .fold(f64::NEG_INFINITY, |acc, &m| acc.max(u * m));
        let (mut s0, mut s1, mut s2) = (0.0_f64, 0.0_f64, 0.0_f64);
        for &m in &self.active_m {
            let e = (u * m - max_um).exp();
            s0 += e;
            s1 += m * e;
            s2 += m * m * e;
        }
        let n_f = usize_to_f64(self.active_m.len());
        let k = max_um + (s0 / n_f).ln();
        let k1 = s1 / s0;
        let k2 = (s2 / s0 - k1 * k1).max(0.0);
        (k, k1, k2)
    }

    fn empirical_tail(
        &self,
        g_tilde: &[f64],
        v0: f64,
        variance: f64,
        target: f64,
        upper: bool,
    ) -> f64 {
        let eval = |zeta: f64| {
            let mut k = 0.5 * v0 * zeta * zeta;
            let mut k1 = v0 * zeta;
            let mut k2 = v0;
            for &g in g_tilde {
                let (km, km1, km2) = self.emp_cgf_scalar(zeta * g);
                k += km;
                k1 += g * km1;
                k2 += g * g * km2;
            }
            (k, k1, k2)
        };
        let fallback = || 0.5 * chi_square_1_tail(target * target / variance);
        let Some(zeta) = solve_saddlepoint(eval, target, target / variance, upper) else {
            return fallback();
        };
        let (k, _, k2) = eval(zeta);
        lugannani_rice(zeta, target, k, k2, upper).unwrap_or_else(fallback)
    }
}

/// Computes Breslow baseline cumulative hazard and martingale residuals `M_i = delta_i - H_0(t_i) exp(eta_i)`.
fn breslow_martingale(
    active: &[(usize, f64, bool)],
    std_covs: &[Vec<f64>],
    beta: &[f64],
    n_all: usize,
    n_f: f64,
) -> Option<(Vec<f64>, Vec<f64>, f64)> {
    let n_subjects = active.len();
    let mut risk_score = Vec::with_capacity(n_subjects);
    for &(subj, _, _) in active {
        let mut eta = 0.0_f64;
        for (col, &coef) in std_covs.iter().zip(beta) {
            eta += coef * col.get(subj).copied().unwrap_or(0.0);
        }
        risk_score.push(eta.clamp(-40.0, 40.0).exp());
    }
    let mut cum_risk = vec![0.0_f64; n_subjects];
    let mut running = 0.0_f64;
    for (slot, &weight) in cum_risk.iter_mut().zip(&risk_score) {
        running += weight;
        *slot = running;
    }
    let mut idx = n_subjects;
    while idx > 0 {
        let end = idx;
        let t_bits = active.get(end.saturating_sub(1))?.1.to_bits();
        let mut start = end.saturating_sub(1);
        while start > 0 && active.get(start.saturating_sub(1))?.1.to_bits() == t_bits {
            start = start.saturating_sub(1);
        }
        let s0 = cum_risk.get(end.saturating_sub(1)).copied().unwrap_or(1.0);
        for slot in cum_risk.get_mut(start..end)? {
            *slot = s0;
        }
        idx = start;
    }
    let mut lambda0 = vec![0.0_f64; n_subjects];
    let mut h_cum = 0.0_f64;
    let mut pos = n_subjects;
    while pos > 0 {
        let end = pos;
        let t_bits = active.get(end.saturating_sub(1))?.1.to_bits();
        let mut start = end.saturating_sub(1);
        while start > 0 && active.get(start.saturating_sub(1))?.1.to_bits() == t_bits {
            start = start.saturating_sub(1);
        }
        let d_events = active.get(start..end)?.iter().filter(|e| e.2).count();
        if d_events > 0 {
            let s0 = cum_risk.get(start).copied().unwrap_or(1.0).max(1e-30);
            h_cum += usize_to_f64(d_events) / s0;
        }
        for slot in lambda0.get_mut(start..end)? {
            *slot = h_cum;
        }
        pos = start;
    }
    let mut martingale = vec![0.0_f64; n_all];
    let mut active_m = Vec::with_capacity(n_subjects);
    let mut m_sq = 0.0_f64;
    for ((&(subj, _, ev), &weight), &h0) in active.iter().zip(&risk_score).zip(&lambda0) {
        let resid = f64::from(u8::from(ev)) - h0 * weight;
        if let Some(slot) = martingale.get_mut(subj) {
            *slot = resid;
        }
        m_sq += resid * resid;
        active_m.push(resid);
    }
    let m_var = m_sq / n_f;
    (m_var.is_finite() && m_var > 0.0).then_some((martingale, active_m, m_var))
}

/// Builds `[1, covariates]` design matrix and Cholesky factor of `X' X` for genotype projection.
fn build_design_cholesky(
    active: &[(usize, f64, bool)],
    std_covs: &[Vec<f64>],
    n_all: usize,
    n_f: f64,
) -> Option<(Vec<f64>, usize, Vec<Vec<f64>>)> {
    let width = std_covs.len().saturating_add(1);
    let mut rows = vec![0.0_f64; n_all.saturating_mul(width)];
    let mut xtx: Vec<Vec<f64>> = (1..=width).map(|len| vec![0.0; len]).collect();
    for &(subj, _, _) in active {
        let base = subj.checked_mul(width)?;
        *rows.get_mut(base)? = 1.0;
        for (c_idx, col) in std_covs.iter().enumerate() {
            *rows.get_mut(base.saturating_add(c_idx).saturating_add(1))? =
                col.get(subj).copied().unwrap_or(0.0);
        }
        let row = rows.get(base..base.checked_add(width)?)?;
        for (line, &a) in xtx.iter_mut().zip(row) {
            for (sum, &b) in line.iter_mut().zip(row) {
                *sum += a * b;
            }
        }
    }
    let lower = cholesky(&xtx, 1e-8 * n_f)?;
    Some((rows, width, lower))
}

/// Newton-Raphson solver for Breslow partial likelihood on standardised covariates.
fn fit_cox_beta(active: &[(usize, f64, bool)], std_covs: &[Vec<f64>]) -> Option<Vec<f64>> {
    let n_cov = std_covs.len();
    let mut beta = vec![0.0_f64; n_cov];
    for _ in 0..MAX_COX_ITER {
        let mut s0 = 0.0_f64;
        let mut s1 = vec![0.0_f64; n_cov];
        let mut s2: Vec<Vec<f64>> = (1..=n_cov).map(|len| vec![0.0; len]).collect();
        let mut grad = vec![0.0_f64; n_cov];
        let mut info: Vec<Vec<f64>> = (1..=n_cov).map(|len| vec![0.0; len]).collect();

        let mut idx = 0_usize;
        while idx < active.len() {
            let t_bits = active.get(idx)?.1.to_bits();
            let mut end = idx;
            let mut d_events = 0_usize;
            let mut event_x = vec![0.0_f64; n_cov];
            while end < active.len() && active.get(end)?.1.to_bits() == t_bits {
                let (subj, _, ev) = *active.get(end)?;
                let mut eta = 0.0_f64;
                let mut x_row = Vec::with_capacity(n_cov);
                for (col, &coef) in std_covs.iter().zip(&beta) {
                    let xv = col.get(subj).copied().unwrap_or(0.0);
                    x_row.push(xv);
                    eta += coef * xv;
                }
                let weight = eta.clamp(-30.0, 30.0).exp();
                s0 += weight;
                for (slot, &xv) in s1.iter_mut().zip(&x_row) {
                    *slot += weight * xv;
                }
                for (row, &xa) in s2.iter_mut().zip(&x_row) {
                    for (slot, &xb) in row.iter_mut().zip(&x_row) {
                        *slot += weight * xa * xb;
                    }
                }
                if ev {
                    d_events = d_events.saturating_add(1);
                    for (slot, &xv) in event_x.iter_mut().zip(&x_row) {
                        *slot += xv;
                    }
                }
                end = end.saturating_add(1);
            }
            if d_events > 0 && s0 > 0.0 {
                let d_f = usize_to_f64(d_events);
                let mean_x: Vec<f64> = s1.iter().map(|v| v / s0).collect();
                for ((g_slot, &ex), &mx) in grad.iter_mut().zip(&event_x).zip(&mean_x) {
                    *g_slot += ex - d_f * mx;
                }
                for ((i_row, s2_row), &ma) in info.iter_mut().zip(&s2).zip(&mean_x) {
                    for ((slot, &s2_val), &mb) in i_row.iter_mut().zip(s2_row).zip(&mean_x) {
                        *slot += d_f * (s2_val / s0 - ma * mb);
                    }
                }
            }
            idx = end;
        }
        let lower = cholesky(&info, 1e-10)?;
        let step = solve_lower_transposed(&lower, &solve_lower(&lower, &grad));
        let max_step = step.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let scale = if max_step > 2.0 { 2.0 / max_step } else { 1.0 };
        for (b, &s) in beta.iter_mut().zip(&step) {
            *b += scale * s;
        }
        if max_step < 1e-8 {
            return Some(beta);
        }
    }
    Some(beta)
}

/// Per-site output of `SPACox` survival GWAS (`#27`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GwasSurvivalSite {
    /// Contig.
    pub contig: ContigId,
    /// Zero-based genomic position.
    pub pos_0based: u32,
    /// Canonical allele identifier.
    pub allele_uid: AlleleUid,
    /// Participating subjects with a genotype.
    pub n: u64,
    /// Alternate allele count.
    pub ac: u64,
    /// Score statistic `S = sum g_tilde_i m_i`.
    pub score: f64,
    /// Null variance `V`.
    pub variance: f64,
    /// Signed z-score.
    pub z: f64,
    /// Two-sided `SPACox` p-value.
    pub p_value: f64,
    /// Whether empirical-CGF SPA was used.
    pub used_spa: bool,
}

impl WarptileEngine {
    /// Scans `window` with a fitted [`CoxNullModel`] (`SPACox` survival GWAS).
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn gwas_survival_window(
        &self,
        null: &CoxNullModel,
        region: GwasRegion,
        window: WindowId,
        alleles: Option<&BTreeSet<AlleleUid>>,
        modality: Option<ModalitySlot>,
    ) -> Result<Vec<GwasSurvivalSite>, CoreError> {
        let index = SubjectIndex::live(self, modality)?;
        let request = RegionRequest {
            contig: window.contig,
            range: region.range(),
            order: PrecedenceOrder::default_for_class(VariantClass::Snv),
            only: modality,
            alleles,
        };
        let ctx = self.query_context();
        let mut out = Vec::new();
        self.leaving_tile_cache(window, || {
            for_each_site(ctx, &index, window, &request, |site| {
                let Some(uid) = site.uid else {
                    return Ok(());
                };
                if !site.known {
                    return Ok(());
                }
                let mut ac = 0_u64;
                let mut carriers = Vec::with_capacity(site.carriers.len());
                for &(s, copies) in &site.carriers {
                    if let Ok(idx) = usize::try_from(s)
                        && null.taking_part.get(idx) == Some(&true)
                    {
                        ac = ac.saturating_add(u64::from(copies));
                        carriers.push((idx, f64::from(copies)));
                    }
                }
                if carriers.is_empty() {
                    return Ok(());
                }
                let missing = site
                    .missing
                    .iter()
                    .chain(&site.absent)
                    .filter(|&&s| {
                        usize::try_from(s)
                            .ok()
                            .and_then(|i| null.taking_part.get(i))
                            == Some(&true)
                    })
                    .count();
                let n = u64::try_from(null.n_subjects.saturating_sub(missing)).unwrap_or(u64::MAX);
                if let Some(res) = null.test_carriers(&carriers) {
                    out.push(GwasSurvivalSite {
                        contig: window.contig,
                        pos_0based: site.pos,
                        allele_uid: uid,
                        n,
                        ac,
                        score: res.score,
                        variance: res.variance,
                        z: res.z,
                        p_value: res.p_value,
                        used_spa: res.used_spa,
                    });
                }
                Ok(())
            })
        })?;
        Ok(out)
    }
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]
mod tests {
    use super::*;

    #[test]
    fn spacox_controls_null_and_detects_hazard_signal() {
        let n = 400_usize;
        let mut time = Vec::with_capacity(n);
        let mut event = Vec::with_capacity(n);
        let mut cov = Vec::with_capacity(n);
        let mut causal_carriers = Vec::new();
        let mut null_carriers = Vec::new();
        for i in 0..n {
            let fi = i as f64;
            let age = ((fi * 1.37).sin() * 43_758.5).fract().abs();
            cov.push(Some(age));
            let is_causal = i % 20 == 0;
            if is_causal {
                causal_carriers.push((i, 1.0));
            }
            if i % 17 == 3 {
                null_carriers.push((i, 1.0));
            }
            // Causal carriers experience much earlier events.
            let t = if is_causal {
                0.2 + 0.1 * age
            } else {
                2.0 + 3.0 * ((fi * 2.91).cos() * 9_123.7).fract().abs() + 0.5 * age
            };
            let ev = is_causal || (i % 10 == 0);
            time.push(Some(t));
            event.push(Some(ev));
        }
        let null_model = CoxNullModel::fit(&time, &event, &[cov]).unwrap();
        assert_eq!(null_model.n_subjects, n);
        // Martingale residuals sum to 0 under Breslow estimator.
        let m_sum: f64 = null_model.martingale.iter().sum();
        assert!(m_sum.abs() < 1e-8, "martingale sum={m_sum}");
        let causal = null_model.test_carriers(&causal_carriers).unwrap();
        let null_res = null_model.test_carriers(&null_carriers).unwrap();
        assert!(causal.used_spa);
        assert!(causal.p_value < 1e-6, "causal={causal:?}");
        assert!(null_res.p_value > 0.05, "null={null_res:?}");
    }
}
