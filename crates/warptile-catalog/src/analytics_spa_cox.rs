//! `SPACox` time-to-event survival GWAS using Breslow martingale residuals and precomputed
//! empirical cumulant-generating-function Saddlepoint Approximation (`#27`).
//!
//! Fits the Cox proportional-hazards null model once per trait, tabulates the empirical CGF
//! `(K, K', K'')` of the martingale residuals on a dense sinh-stretched grid for `O(k)` per-site
//! SPA evaluation, excludes missing and absent subjects per site (recentering residuals and
//! refitting when missingness exceeds 10%), and uses safeguarded Newton-Raphson with Breslow
//! log-likelihood backtracking.

#[path = "analytics_spa_cox_fit.rs"]
mod fit;

use std::collections::{BTreeSet, HashMap};

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, ContigId, CoreError, ModalitySlot, PrecedenceOrder, VariantClass, WindowId,
};

use self::fit::{
    EmpiricalCgfTable, breslow_martingale, build_design_cholesky, fit_cox_beta,
    standardise_covariates,
};
use crate::analytics::usize_to_f64;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_linalg::{cholesky, dot, solve_lower, solve_lower_transposed};
use crate::analytics_sites::{SubjectIndex, for_each_site};
use crate::analytics_spa::{SPA_Z_CUTOFF, inv_normal_two_sided, lugannani_rice, solve_saddlepoint};
use crate::analytics_stats::chi_square_1_tail;
use crate::engine::WarptileEngine;
use crate::query_window::RegionRequest;

/// Fitted Cox proportional-hazards null model for `SPACox` survival GWAS (`#27`).
#[derive(Debug, Clone)]
pub struct CoxNullModel {
    /// Martingale residuals `M_i = delta_i - Lambda_0(t_i) * exp(X_i beta)` (`0.0` if excluded).
    pub martingale: Vec<f64>,
    /// Participating mask (`true` for subjects with finite `(time, event, covariates)`).
    pub taking_part: Vec<bool>,
    /// Number of participating subjects.
    pub n_subjects: usize,
    /// Number of observed events.
    pub n_events: usize,
    /// Empirical variance of martingale residuals `sum(M_i^2) / n_subjects`.
    m_var: f64,
    /// Total sum of squared martingale residuals `sum(M_i^2)`.
    m_sq_total: f64,
    /// Covariate design matrix `[1, covariates...]` row-major (`n_all x width`).
    rows: Vec<f64>,
    width: usize,
    /// Lower-triangular `X' X` matrix for fast per-site missingness downdates.
    xtx: Vec<Vec<f64>>,
    /// Cholesky factor of `X' X` over participating subjects.
    lower: Vec<Vec<f64>>,
    /// Precomputed `X' m` over participating subjects so `m` can be projected strictly orthogonal
    /// to `[1, X]` over called subjects (`#51 A-B2`).
    xm_all: Vec<f64>,
    /// Participating martingale residuals for exact out-of-grid CGF fallback.
    active_m: Vec<f64>,
    /// Precomputed empirical CGF lookup table (`O(1)` per evaluation).
    cgf_table: EmpiricalCgfTable,
    /// Original inputs stored to refit the null cleanly on sites with `> 10%` missingness/absence.
    raw_time: Vec<Option<f64>>,
    raw_event: Vec<Option<bool>>,
    raw_covs: Vec<Vec<Option<f64>>>,
}

/// Output of a `SPACox` single-variant survival association test.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SpaCoxResult {
    /// Score statistic `T = sum_i g_i M_i`.
    pub score: f64,
    /// Null variance `Var(T) = Var(M) * g' P_X g`.
    pub variance: f64,
    /// Signed standard normal deviate corresponding to `p_value`.
    pub z: f64,
    /// Two-sided `SPACox` p-value.
    pub p_value: f64,
    /// Whether the empirical CGF saddlepoint approximation was used (`|Z| > 2`).
    pub used_spa: bool,
}

type DowndatedCox = (Vec<f64>, f64, Option<Vec<Vec<f64>>>);

impl CoxNullModel {
    /// Fits the null Cox proportional-hazards model on `(time, event)` and optional `covariates`.
    ///
    /// Returns `None` if fewer than 2 events, collinear covariates, separation, or
    /// non-convergence occur.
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
        let n_f = usize_to_f64(n_subjects);
        let std_covs = standardise_covariates(n_all, &active, covariates, n_f);
        active.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

        let beta = if std_covs.is_empty() {
            Vec::new()
        } else {
            fit_cox_beta(&active, &std_covs)?
        };
        let (martingale, active_m, m_sq_total, m_var) =
            breslow_martingale(&active, &std_covs, &beta, n_all, n_f)?;
        let (rows, width, xtx, lower) = build_design_cholesky(&active, &std_covs, n_all, n_f)?;
        let mut xm_all = vec![0.0_f64; width];
        for &(subj, _, _) in &active {
            let mv = martingale.get(subj).copied().unwrap_or(0.0);
            let base = subj.checked_mul(width)?;
            if let Some(row) = rows.get(base..base.checked_add(width)?) {
                for (acc, &xv) in xm_all.iter_mut().zip(row) {
                    *acc += mv * xv;
                }
            }
        }
        let cgf_table = EmpiricalCgfTable::build(&active_m, m_var);

        Some(Self {
            martingale,
            taking_part,
            n_subjects,
            n_events,
            m_var,
            m_sq_total,
            rows,
            width,
            xtx,
            lower,
            xm_all,
            active_m,
            cgf_table,
            raw_time: time.to_vec(),
            raw_event: event.to_vec(),
            raw_covs: covariates.to_vec(),
        })
    }

    /// Tests a single variant with no missing/absent subjects among those in the null model.
    #[must_use]
    pub fn test_carriers(&self, carriers: &[(usize, f64)]) -> Option<SpaCoxResult> {
        self.test_site_carriers(carriers, &[])
    }

    /// Tests a single variant excluding `excluded` (missing and absent subjects) from the score,
    /// covariate projection `X' X`, and martingale residual distribution.
    ///
    /// When `> 10%` of participating subjects are missing/absent (e.g. `chrY` females or high
    /// differential missingness), refits the Cox null model on the called subjects.
    #[must_use]
    pub fn test_site_carriers(
        &self,
        carriers: &[(usize, f64)],
        excluded: &[usize],
    ) -> Option<SpaCoxResult> {
        let mut cache = HashMap::new();
        self.test_site_carriers_cached(carriers, excluded, &mut cache)
    }

    fn test_site_carriers_cached(
        &self,
        carriers: &[(usize, f64)],
        excluded: &[usize],
        refit_cache: &mut HashMap<Vec<usize>, Option<Self>>,
    ) -> Option<SpaCoxResult> {
        let mut active_excl: Vec<usize> = excluded
            .iter()
            .copied()
            .filter(|&s| self.taking_part.get(s) == Some(&true))
            .collect();
        active_excl.sort_unstable();
        active_excl.dedup();
        if active_excl.len().saturating_mul(10) > self.n_subjects {
            let cached = refit_cache.entry(active_excl.clone()).or_insert_with(|| {
                let mut sub_time = self.raw_time.clone();
                for &s in &active_excl {
                    if let Some(slot) = sub_time.get_mut(s) {
                        *slot = None;
                    }
                }
                Self::fit(&sub_time, &self.raw_event, &self.raw_covs)
            });
            return cached.as_ref()?.test_carriers(carriers);
        }
        let n_called = self.n_subjects.saturating_sub(active_excl.len());
        if n_called < 4 {
            return None;
        }
        let (m_proj_coef, m_var, lower_owned) =
            self.downdate_for_excluded(&active_excl, n_called)?;
        let lower: &[Vec<f64>] = lower_owned.as_deref().unwrap_or(&self.lower);
        self.score_and_spa(carriers, &active_excl, &m_proj_coef, m_var, lower)
    }

    fn downdate_for_excluded(
        &self,
        active_excl: &[usize],
        n_called: usize,
    ) -> Option<DowndatedCox> {
        let n_called_f = usize_to_f64(n_called);
        let mut xm_called = self.xm_all.clone();
        let mut excl_m_sq = 0.0_f64;
        let lower_owned = if active_excl.is_empty() {
            None
        } else {
            let mut xtx = self.xtx.clone();
            for &s in active_excl {
                let mv = self.martingale.get(s).copied().unwrap_or(0.0);
                excl_m_sq += mv * mv;
                let base = s.checked_mul(self.width)?;
                let row = self.rows.get(base..base.checked_add(self.width)?)?;
                for (acc, &xv) in xm_called.iter_mut().zip(row) {
                    *acc -= mv * xv;
                }
                for (line, &a) in xtx.iter_mut().zip(row) {
                    for (sum, &b) in line.iter_mut().zip(row) {
                        *sum -= a * b;
                    }
                }
            }
            Some(cholesky(&xtx, 1e-8 * n_called_f)?)
        };
        let lower: &[Vec<f64>] = lower_owned.as_deref().unwrap_or(&self.lower);
        // Project martingale residuals strictly orthogonal to `[1, X_called]` (`#51 A-B2`).
        let z_xm = solve_lower(lower, &xm_called);
        let m_proj_coef = solve_lower_transposed(lower, &z_xm);
        let called_sq = (self.m_sq_total - excl_m_sq - dot(&z_xm, &z_xm)).max(0.0);
        let m_var = called_sq / n_called_f;
        if !m_var.is_finite() || m_var <= 0.0 {
            return None;
        }
        Some((m_proj_coef, m_var, lower_owned))
    }

    fn score_and_spa(
        &self,
        carriers: &[(usize, f64)],
        active_excl: &[usize],
        m_proj_coef: &[f64],
        m_var: f64,
        lower: &[Vec<f64>],
    ) -> Option<SpaCoxResult> {
        let is_excl = |s: usize| !active_excl.is_empty() && active_excl.binary_search(&s).is_ok();
        let mut along = vec![0.0_f64; self.width];
        let (mut score, mut g_sq) = (0.0_f64, 0.0_f64);
        for &(s, dosage) in carriers {
            if self.taking_part.get(s) != Some(&true) || dosage == 0.0 || is_excl(s) {
                continue;
            }
            let base = s.checked_mul(self.width)?;
            let row = self.rows.get(base..base.checked_add(self.width)?)?;
            let resid = self.martingale.get(s).copied().unwrap_or(0.0) - dot(row, m_proj_coef);
            score += dosage * resid;
            g_sq += dosage * dosage;
            for (acc, &x) in along.iter_mut().zip(row) {
                *acc += dosage * x;
            }
        }
        let explained = solve_lower(lower, &along);
        let g_var = g_sq - dot(&explained, &explained);
        if !g_var.is_finite() || g_var <= 1e-10 * g_sq.max(1.0) {
            return None;
        }
        let variance = m_var * g_var;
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
        let gamma = solve_lower_transposed(lower, &explained);
        let mut g_tilde = Vec::with_capacity(carriers.len());
        let mut carrier_sq = 0.0_f64;
        for &(s, dosage) in carriers {
            if self.taking_part.get(s) != Some(&true) || dosage == 0.0 || is_excl(s) {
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
        g_tilde.sort_unstable_by(f64::total_cmp);
        let mut grouped: Vec<(f64, f64)> = Vec::new();
        for gt in g_tilde {
            if let Some(last) = grouped.last_mut()
                && (last.0 - gt).abs() <= 1e-10 * last.0.abs().max(1.0)
            {
                last.1 += 1.0;
            } else {
                grouped.push((gt, 1.0));
            }
        }
        let v0 = m_var * (g_var - carrier_sq).max(0.0);
        let abs_s = score.abs();
        let upper = self.empirical_tail(&grouped, v0, variance, abs_s, true);
        let lower_tail = self.empirical_tail(&grouped, v0, variance, -abs_s, false);
        let p_value = (upper + lower_tail).clamp(0.0, 1.0);
        let z = inv_normal_two_sided(p_value).copysign(score);
        Some(SpaCoxResult {
            score,
            variance,
            z,
            p_value,
            used_spa: true,
        })
    }

    fn empirical_tail(
        &self,
        grouped_g: &[(f64, f64)],
        v0: f64,
        variance: f64,
        target: f64,
        upper: bool,
    ) -> f64 {
        let eval = |zeta: f64| {
            let mut k = 0.5 * v0 * zeta * zeta;
            let mut k1 = v0 * zeta;
            let mut k2 = v0;
            for &(g, mult) in grouped_g {
                let (km, km1, km2) = self.cgf_table.eval(&self.active_m, self.m_var, zeta * g);
                k += mult * km;
                k1 += mult * g * km1;
                k2 += mult * g * g * km2;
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
    /// Cox martingale score statistic.
    pub score: f64,
    /// Null score variance.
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
        let mut refit_cache: HashMap<Vec<usize>, Option<CoxNullModel>> = HashMap::new();
        self.leaving_tile_cache(window, || {
            for_each_site(ctx, &index, window, &request, |site| {
                let Some(uid) = site.uid else {
                    return Ok(());
                };
                if !site.known {
                    return Ok(());
                }
                let mut excluded = Vec::new();
                for &s in site.missing.iter().chain(&site.absent) {
                    if let Ok(idx) = usize::try_from(s)
                        && null.taking_part.get(idx) == Some(&true)
                    {
                        excluded.push(idx);
                    }
                }
                excluded.sort_unstable();
                excluded.dedup();
                let mut ac = 0_u64;
                let mut carriers = Vec::with_capacity(site.carriers.len());
                for &(s, copies) in &site.carriers {
                    if let Ok(idx) = usize::try_from(s)
                        && null.taking_part.get(idx) == Some(&true)
                        && excluded.binary_search(&idx).is_err()
                    {
                        ac = ac.saturating_add(u64::from(copies));
                        carriers.push((idx, f64::from(copies)));
                    }
                }
                if carriers.is_empty() {
                    return Ok(());
                }
                let n = u64::try_from(null.n_subjects.saturating_sub(excluded.len()))
                    .unwrap_or(u64::MAX);
                if let Some(res) =
                    null.test_site_carriers_cached(&carriers, &excluded, &mut refit_cache)
                {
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

    fn hash01(seed: usize) -> f64 {
        (((seed as f64 + 1.0) * 12.9898).sin() * 43_758.545)
            .fract()
            .abs()
    }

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
            let t = if is_causal {
                0.2 + 0.1 * age
            } else {
                2.0 + 3.0 * ((fi * 2.91).cos() * 9_123.7).fract().abs() + 0.5 * age
            };
            let ev = is_causal || (i % 10 == 0);
            time.push(Some(t));
            event.push(Some(ev));
        }
        let model = CoxNullModel::fit(&time, &event, &[cov]).unwrap();
        let causal = model.test_carriers(&causal_carriers).unwrap();
        let null = model.test_carriers(&null_carriers).unwrap();
        assert!(causal.used_spa);
        assert!(causal.p_value < 1e-6, "{causal:?}");
        assert!(null.p_value > 0.05, "{null:?}");
    }

    #[test]
    fn spacox_null_calibration_with_differential_missingness_and_absent() {
        let n = 400_usize;
        let cov: Vec<_> = (0..n).map(|i| Some(hash01(i + 10))).collect();
        let event: Vec<_> = (0..n).map(|i| Some(i % 6 == 0)).collect();
        let time: Vec<_> = (0..n)
            .map(|i| {
                Some(if i % 6 == 0 {
                    0.5 + 2.0 * hash01(i + 500)
                } else {
                    1.5 + 3.0 * hash01(i + 900)
                })
            })
            .collect();
        let model = CoxNullModel::fit(&time, &event, &[cov]).unwrap();
        let mut excl: Vec<usize> = (0..n).filter(|&i| i % 6 == 0 && (i / 6) % 3 == 0).collect();
        excl.extend(300..n);
        excl.sort_unstable();
        excl.dedup();
        let called: Vec<usize> = (0..n).filter(|i| excl.binary_search(i).is_err()).collect();
        let (mut fp_01, mut fp_extreme) = (0_usize, 0_usize);
        for rep in 0..200_usize {
            let carriers: Vec<(usize, f64)> = called
                .iter()
                .copied()
                .filter(|&s| hash01(rep * 1009 + s * 37 + 11) < 0.08)
                .map(|s| (s, 1.0))
                .collect();
            if let Some(res) = model.test_site_carriers(&carriers, &excl) {
                if res.p_value < 0.01 {
                    fp_01 += 1;
                }
                if res.p_value < 5e-8 {
                    fp_extreme += 1;
                }
            }
        }
        assert_eq!(fp_extreme, 0, "differential missingness inflated SPACox!");
        assert!(fp_01 <= 8, "SPACox null FP at 0.01 too high: {fp_01}/200");
    }

    #[test]
    fn spacox_low_missingness_projects_covariates_and_hermite_cgf_is_accurate() {
        // 5% covariate-correlated missingness + covariate-correlated genotype (`#51 A-B2`):
        // without projecting `M` orthogonal to `[1, X]` over called subjects, mean(Z) drifts far
        // from 0 (`|mean(Z)| > 5`). Also checks cubic Hermite CGF accuracy `< 1e-8` (`#51 A-H1`).
        let n = 400_usize;
        let mut time = Vec::with_capacity(n);
        let mut event = Vec::with_capacity(n);
        let mut cov = Vec::with_capacity(n);
        for i in 0..n {
            let x: f64 = if i < n / 2 { -1.0 } else { 1.0 };
            cov.push(Some(x));
            let hazard = (1.5 * x).exp();
            let u = hash01(i * 13 + 7).clamp(1e-4, 0.9999);
            let t_ev = -u.ln() / hazard;
            let t_cens = 0.8 + 1.2 * hash01(i * 17 + 19);
            time.push(Some(t_ev.min(t_cens)));
            event.push(Some(t_ev <= t_cens));
        }
        let model = CoxNullModel::fit(&time, &event, &[cov]).unwrap();
        // Verify cubic Hermite CGF matches exact_emp_cgf across interior knots to < 1e-8.
        for u in [-2.37, -0.41, 0.17, 1.83, 5.12] {
            let interp = model.cgf_table.eval(&model.active_m, model.m_var, u);
            let exact = fit::exact_emp_cgf(&model.active_m, model.m_var, u);
            assert!(
                (interp.0 - exact.0).abs() < 1e-8,
                "K({u}): {interp:?} vs {exact:?}"
            );
            assert!(
                (interp.1 - exact.1).abs() < 1e-7,
                "K'({u}): {interp:?} vs {exact:?}"
            );
            assert!(
                (interp.2 - exact.2).abs() < 1e-5,
                "K''({u}): {interp:?} vs {exact:?}"
            );
        }
        // Exclude 5% of subjects (20 subjects, ALL in x = +1 arm and with events -> <= 10% path).
        let excl: Vec<usize> = (n / 2..n)
            .filter(|&i| event[i] == Some(true))
            .take(20)
            .collect();
        let called: Vec<usize> = (0..n).filter(|i| excl.binary_search(i).is_err()).collect();
        let (mut z_sum, mut tested, mut fp_01) = (0.0_f64, 0_usize, 0_usize);
        for rep in 0..200_usize {
            let carriers: Vec<(usize, f64)> = called
                .iter()
                .copied()
                .filter(|&s| {
                    let maf = if s < n / 2 { 0.05 } else { 0.45 };
                    hash01(rep * 997 + s * 31 + 3) < maf
                })
                .map(|s| (s, 1.0))
                .collect();
            if let Some(r) = model.test_site_carriers(&carriers, &excl) {
                z_sum += r.z;
                tested += 1;
                if r.p_value < 0.01 {
                    fp_01 += 1;
                }
            }
        }
        let mean_z = z_sum / (tested as f64);
        assert!(mean_z.abs() < 0.35, "biased mean Z={mean_z:.3} ({tested})");
        assert!(fp_01 <= 8, "cov-correlated missingness FP={fp_01}/{tested}");
    }
}
