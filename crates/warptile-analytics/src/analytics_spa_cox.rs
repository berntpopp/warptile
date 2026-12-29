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

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, ContigId, CoreError, ModalitySlot, PrecedenceOrder, VariantClass, WindowId,
};

use self::fit::{
    CoxRefitCache, EmpiricalCgfTable, EmpiricalSupport, breslow_martingale, build_design_cholesky,
    fit_cox_beta, standardise_covariates,
};
use crate::analytics::usize_to_f64;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_linalg::{cholesky, dot, solve_lower, solve_lower_transposed};
use crate::analytics_sites::{SubjectIndex, for_each_site};
use crate::analytics_spa::{SPA_Z_CUTOFF, inv_normal_two_sided, lugannani_rice, solve_saddlepoint};
use crate::analytics_stats::chi_square_1_tail;
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::query_window::RegionRequest;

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
    /// Empirical support extremes for exact discrete boundary tails when `v0 == 0` (`#67.4`).
    support: EmpiricalSupport,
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
        let support = EmpiricalSupport::of(&active_m);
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
            support,
            cgf_table,
            raw_time: time.to_vec(),
            raw_event: event.to_vec(),
            raw_covs: covariates.to_vec(),
        })
    }

    /// Drops retained raw inputs on cached refitted null models (which never refit again) so each
    /// cached slot uses ~65% less RAM.
    fn strip_raw_inputs(&mut self) {
        self.raw_time = Vec::new();
        self.raw_event = Vec::new();
        self.raw_covs = Vec::new();
    }

    /// Approximate heap footprint of a stripped refitted null model in bytes.
    fn stripped_bytes(&self) -> usize {
        self.rows
            .len()
            .saturating_add(self.martingale.len())
            .saturating_add(self.active_m.len())
            .saturating_mul(size_of::<f64>())
            .saturating_add(self.taking_part.len())
            .max(1)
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
        let mut cache = CoxRefitCache::with_model_bytes(self.stripped_bytes());
        self.test_site_carriers_cached(carriers, excluded, &mut cache)
    }

    fn test_site_carriers_cached(
        &self,
        carriers: &[(usize, f64)],
        excluded: &[usize],
        refit_cache: &mut CoxRefitCache<Self>,
    ) -> Option<SpaCoxResult> {
        let mut active_excl: Vec<usize> = excluded
            .iter()
            .copied()
            .filter(|&s| self.taking_part.get(s) == Some(&true))
            .collect();
        active_excl.sort_unstable();
        active_excl.dedup();
        if active_excl.len().saturating_mul(10) > self.n_subjects {
            let refitted = refit_cache.get_or_insert(active_excl, |excl| {
                let mut sub_time = self.raw_time.clone();
                for &s in excl {
                    if let Some(slot) = sub_time.get_mut(s) {
                        *slot = None;
                    }
                }
                let mut fitted = Self::fit(&sub_time, &self.raw_event, &self.raw_covs)?;
                fitted.strip_raw_inputs();
                Some(fitted)
            })?;
            return refitted.test_carriers(carriers);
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
        // Scale carrier CGF arguments by `sqrt(m_var / self.m_var)` so `K''(0) == variance`
        // exactly under `<= 10%` excluded missingness (`#65 M3`).
        let cgf_scale = (m_var / self.m_var).sqrt();
        if (cgf_scale - 1.0).abs() > 1e-12 {
            for (g, _) in &mut grouped {
                *g *= cgf_scale;
            }
        }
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
        if v0 <= 1e-12 * variance.max(1e-30)
            && let Some(boundary_p) = self
                .support
                .discrete_boundary_tail(grouped_g, target, upper)
        {
            return boundary_p;
        }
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

/// Reusable `SPACox` survival scan plan hoisting `SubjectIndex` once across all windows (`#67.4`).
pub struct SurvivalPlan {
    null: CoxNullModel,
    index: SubjectIndex,
    modality: Option<ModalitySlot>,
}

impl SurvivalPlan {
    /// Builds a [`SurvivalPlan`] once for `null`, avoiding per-window `SubjectIndex` rebuilds.
    ///
    /// # Errors
    /// Returns catalog subject-registry errors.
    pub fn new(
        engine: &WarptileEngine,
        null: CoxNullModel,
        modality: Option<ModalitySlot>,
    ) -> Result<Self, CoreError> {
        let index = SubjectIndex::live(engine, modality)?;
        Ok(Self {
            null,
            index,
            modality,
        })
    }

    /// Underlying fitted Cox proportional-hazards null model.
    #[must_use]
    pub const fn null(&self) -> &CoxNullModel {
        &self.null
    }

    /// Scans `window` with this plan's hoisted `SubjectIndex` and bounded per-window refit cache.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn scan_window(
        &self,
        engine: &WarptileEngine,
        region: GwasRegion,
        window: WindowId,
        alleles: Option<&BTreeSet<AlleleUid>>,
    ) -> Result<Vec<GwasSurvivalSite>, CoreError> {
        scan_survival_window(
            engine,
            &self.null,
            &self.index,
            region,
            window,
            alleles,
            self.modality,
        )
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

/// Implementation of [`crate::AnalyticsEngine::gwas_survival_window`].
pub(crate) fn gwas_survival_window(
    engine: &WarptileEngine,
    null: &CoxNullModel,
    region: GwasRegion,
    window: WindowId,
    alleles: Option<&BTreeSet<AlleleUid>>,
    modality: Option<ModalitySlot>,
) -> Result<Vec<GwasSurvivalSite>, CoreError> {
    let index = SubjectIndex::live(engine, modality)?;
    scan_survival_window(engine, null, &index, region, window, alleles, modality)
}

fn scan_survival_window(
    engine: &WarptileEngine,
    null: &CoxNullModel,
    index: &SubjectIndex,
    region: GwasRegion,
    window: WindowId,
    alleles: Option<&BTreeSet<AlleleUid>>,
    modality: Option<ModalitySlot>,
) -> Result<Vec<GwasSurvivalSite>, CoreError> {
    let request = RegionRequest {
        contig: window.contig,
        range: region.range(),
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: modality,
        alleles,
    };
    let ctx = engine.query_context();
    let mut out = Vec::new();
    let mut refit_cache = CoxRefitCache::with_model_bytes(null.stripped_bytes());
    engine.leaving_tile_cache(window, || {
        for_each_site(ctx, index, window, &request, |site| {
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
            let n =
                u64::try_from(null.n_subjects.saturating_sub(excluded.len())).unwrap_or(u64::MAX);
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

#[cfg(test)]
#[path = "analytics_spa_cox_tests.rs"]
mod tests;
