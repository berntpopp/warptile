//! `G x E` interaction GWAS with Huber-White HC3 heteroskedasticity-consistent sandwich SEs
//! (`#27`).

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, ContigId, CoreError, ModalitySlot, PrecedenceOrder, VariantClass, WindowId,
};

use crate::analytics::usize_to_f64;
use crate::analytics_covariates::GwasCovariates;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_linalg::dot;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};
use crate::analytics_stats::{StudentT, regularized_beta, slope_of};
use crate::engine::WarptileEngine;
use crate::query_window::RegionRequest;

/// Minimum non-zero genotype carriers required for an HC3 interaction test.
const MIN_GXE_CARRIERS: usize = 5;
/// Minimum carriers on each side of the exposure median to avoid single-arm HC3 collapse.
const MIN_ARM_CARRIERS: usize = 2;
/// Minimum allowable `1 - h_ii` leverage denominator before rejecting HC3 as degenerate.
const MIN_ONE_MINUS_H: f64 = 0.01;

/// Result of a `G x E` interaction regression with Huber-White HC3 sandwich SEs.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct InteractionResult {
    /// Main genotype effect `beta_G`.
    pub beta_g: f64,
    /// Sandwich SE of `beta_G`.
    pub se_g: f64,
    /// Interaction effect `beta_{G x E}`.
    pub beta_gxe: f64,
    /// Huber-White HC3 sandwich SE of `beta_{G x E}`.
    pub se_gxe: f64,
    /// Two-sided Wald t-statistic `beta_{G x E} / se_{G x E}`.
    pub z_gxe: f64,
    /// Two-sided `t(df)` p-value of the interaction term.
    pub p_gxe: f64,
}

/// Per-site output of `G x E` interaction GWAS with Huber-White HC3 sandwich SEs (`#27`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GwasInteractionSite {
    /// Contig.
    pub contig: ContigId,
    /// Zero-based genomic position.
    pub pos_0based: u32,
    /// Canonical allele identifier.
    pub allele_uid: AlleleUid,
    /// Participating subjects with a genotype (for trait 0).
    pub n: u64,
    /// Alternate allele count (for trait 0).
    pub ac: u64,
    /// Per-trait `(n, ac)` counts aligned with [`Self::traits`] (`#51 A-M3`).
    #[serde(default)]
    pub trait_counts: Vec<(u64, u64)>,
    /// Per-trait interaction results (`None` when undefined/collinear/high-leverage).
    pub traits: Vec<Option<InteractionResult>>,
}

/// Per-trait participating design for `G x E` interaction regression (avoids cross-trait dropping).
struct TraitEnvDesign {
    /// Participating live subject indices for this trait.
    active: Vec<usize>,
    /// Map `live_subject_idx -> position in active`.
    pos_of: Vec<Option<usize>>,
    /// Raw covariate columns `[covariates..., env]` over `active` (for exact missingness refit).
    cov_cols: Vec<Vec<f64>>,
    /// Centred interaction modifier `e` over `active` (mean 0).
    env: Vec<f64>,
    /// Orthonormal basis `Q` of `[1, covariates, env]` over `active`, row-major.
    q_rows: Vec<f64>,
    /// Number of columns in `Q`.
    rank: usize,
    /// Covariate leverage `h_ii = ||q_i||^2` over `active`.
    hat_diag: Vec<f64>,
    /// Raw trait values over `active` (used when site has missing/absent subjects).
    y_raw: Vec<f64>,
    /// Covariate-residualized trait values over `active`.
    y_resid: Vec<f64>,
}

/// Precomputed per-trait covariate projections for `G x E` interaction scans.
pub struct InteractionPlan {
    index: SubjectIndex,
    modality: Option<ModalitySlot>,
    traits: Vec<TraitEnvDesign>,
}

impl WarptileEngine {
    /// Prepares a `G x E` interaction scan for `phenotypes`, `covariates`, and `env_column`
    /// (which is automatically included in the covariate adjustment).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on dimension mismatch or too few complete subjects.
    pub fn interaction_plan(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        env_column: &[Option<f64>],
        modality: Option<ModalitySlot>,
    ) -> Result<InteractionPlan, CoreError> {
        let index = SubjectIndex::live(self, modality)?;
        let n_all = index.subjects.len();
        if env_column.len() != n_all || phenotypes.iter().any(|p| p.len() != n_all) {
            return Err(CoreError::Codec(
                "interaction plan column length mismatch".to_owned(),
            ));
        }
        let cov_cols = covariates.map_or(&[][..], |c| c.columns.as_slice());
        let mut designs = Vec::with_capacity(phenotypes.len());
        for pheno in phenotypes {
            designs.push(build_trait_env_design(n_all, pheno, cov_cols, env_column)?);
        }
        Ok(InteractionPlan {
            index,
            modality,
            traits: designs,
        })
    }

    /// Scans `window` for `G x E` interaction effects with Huber-White HC3 sandwich SEs.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn gwas_interaction_window(
        &self,
        plan: &InteractionPlan,
        region: GwasRegion,
        window: WindowId,
        alleles: Option<&BTreeSet<AlleleUid>>,
    ) -> Result<Vec<GwasInteractionSite>, CoreError> {
        let request = RegionRequest {
            contig: window.contig,
            range: region.range(),
            order: PrecedenceOrder::default_for_class(VariantClass::Snv),
            only: plan.modality,
            alleles,
        };
        let ctx = self.query_context();
        let mut out = Vec::new();
        self.leaving_tile_cache(window, || {
            for_each_site(ctx, &plan.index, window, &request, |site| {
                if let Some(res) = test_interaction_site(plan, window.contig, site) {
                    out.push(res);
                }
                Ok(())
            })
        })?;
        Ok(out)
    }
}

fn orthonormalize_basis(n: usize, cols: &[Vec<f64>]) -> (Vec<Vec<f64>>, Vec<f64>, Vec<f64>) {
    let n_f = usize_to_f64(n);
    let mut basis: Vec<Vec<f64>> = vec![vec![n_f.sqrt().recip(); n]];
    for col in cols {
        let col_norm = dot(col, col).sqrt();
        if !col_norm.is_finite() || col_norm <= 1e-12 {
            continue;
        }
        let mut q = col.clone();
        for b in &basis {
            let proj = dot(&q, b);
            for (qi, &bi) in q.iter_mut().zip(b) {
                *qi -= proj * bi;
            }
        }
        let norm = dot(&q, &q).sqrt();
        if norm > 1e-8 * col_norm {
            for qi in &mut q {
                *qi /= norm;
            }
            basis.push(q);
        }
    }
    let rank = basis.len();
    let mut q_rows = vec![0.0_f64; n.saturating_mul(rank)];
    let mut hat_diag = vec![0.0_f64; n];
    for (i, h) in hat_diag.iter_mut().enumerate() {
        let base = i.saturating_mul(rank);
        let mut sq = 0.0_f64;
        for (c, col) in basis.iter().enumerate() {
            let v = col.get(i).copied().unwrap_or(0.0);
            if let Some(dst) = q_rows.get_mut(base.saturating_add(c)) {
                *dst = v;
            }
            sq += v * v;
        }
        *h = sq;
    }
    (basis, q_rows, hat_diag)
}

fn build_trait_env_design(
    n_all: usize,
    pheno: &[Option<f64>],
    cov_cols: &[Vec<Option<f64>>],
    env_column: &[Option<f64>],
) -> Result<TraitEnvDesign, CoreError> {
    let active: Vec<usize> = (0..n_all)
        .filter(|&s| {
            env_column
                .get(s)
                .copied()
                .flatten()
                .is_some_and(f64::is_finite)
                && cov_cols
                    .iter()
                    .all(|c| c.get(s).copied().flatten().is_some_and(f64::is_finite))
                && pheno.get(s).copied().flatten().is_some_and(f64::is_finite)
        })
        .collect();
    if active.len() < 10 {
        return Err(CoreError::Codec(
            "interaction GWAS needs at least 10 complete subjects per trait".to_owned(),
        ));
    }
    let mut pos_of = vec![None; n_all];
    for (pos, &s) in active.iter().enumerate() {
        if let Some(slot) = pos_of.get_mut(s) {
            *slot = Some(pos);
        }
    }
    let n_f = usize_to_f64(active.len());
    let env_raw: Vec<f64> = active
        .iter()
        .filter_map(|&s| env_column.get(s).copied().flatten())
        .collect();
    let env_mean = env_raw.iter().sum::<f64>() / n_f;
    let env: Vec<f64> = env_raw.iter().map(|v| v - env_mean).collect();

    let mut design_cols: Vec<Vec<f64>> = Vec::with_capacity(cov_cols.len().saturating_add(1));
    let mut has_env = false;
    for col in cov_cols {
        let vals: Vec<f64> = active
            .iter()
            .filter_map(|&s| col.get(s).copied().flatten())
            .collect();
        if !has_env && vals == env_raw {
            has_env = true;
            design_cols.push(env.clone());
        } else {
            design_cols.push(vals);
        }
    }
    if !has_env {
        design_cols.push(env.clone());
    }
    let (basis, q_rows, hat_diag) = orthonormalize_basis(active.len(), &design_cols);
    let rank = basis.len();
    let y_raw: Vec<f64> = active
        .iter()
        .filter_map(|&s| pheno.get(s).copied().flatten())
        .collect();
    let mut y_resid = y_raw.clone();
    for b in &basis {
        let proj = dot(&y_resid, b);
        for (yi, &bi) in y_resid.iter_mut().zip(b) {
            *yi -= proj * bi;
        }
    }
    Ok(TraitEnvDesign {
        active,
        pos_of,
        cov_cols: design_cols,
        env,
        q_rows,
        rank,
        hat_diag,
        y_raw,
        y_resid,
    })
}

fn test_interaction_site(
    plan: &InteractionPlan,
    contig: ContigId,
    site: &SiteGenotypes,
) -> Option<GwasInteractionSite> {
    let uid = site.uid?;
    if !site.known || plan.traits.is_empty() {
        return None;
    }
    let mut first_n = 0_u64;
    let mut first_ac = 0_u64;
    let mut trait_counts = Vec::with_capacity(plan.traits.len());
    let mut results = Vec::with_capacity(plan.traits.len());
    for (idx, design) in plan.traits.iter().enumerate() {
        let (n_called, ac, res) = test_trait_interaction(design, site);
        if idx == 0 {
            first_n = n_called;
            first_ac = ac;
        }
        trait_counts.push((n_called, ac));
        results.push(res);
    }
    if trait_counts.iter().all(|&(_, ac)| ac == 0) && results.iter().all(Option::is_none) {
        return None;
    }
    Some(GwasInteractionSite {
        contig,
        pos_0based: site.pos,
        allele_uid: uid,
        n: first_n,
        ac: first_ac,
        trait_counts,
        traits: results,
    })
}

fn test_trait_interaction(
    design: &TraitEnvDesign,
    site: &SiteGenotypes,
) -> (u64, u64, Option<InteractionResult>) {
    let m = design.active.len();
    let mut excluded = vec![false; m];
    let mut n_excluded = 0_usize;
    for &s in site.missing.iter().chain(&site.absent) {
        if let Some(pos) = usize::try_from(s)
            .ok()
            .and_then(|i| design.pos_of.get(i).copied().flatten())
            && let Some(slot) = excluded.get_mut(pos)
            && !*slot
        {
            *slot = true;
            n_excluded = n_excluded.saturating_add(1);
        }
    }
    let n_called = m.saturating_sub(n_excluded);
    let n_called_u64 = u64::try_from(n_called).unwrap_or(u64::MAX);
    let mut g_full = vec![0.0_f64; m];
    let mut ac = 0_u64;
    let (mut n_carriers, mut lo_arm, mut hi_arm) = (0_usize, 0_usize, 0_usize);
    for &(s, copies) in &site.carriers {
        if let Some(pos) = usize::try_from(s)
            .ok()
            .and_then(|i| design.pos_of.get(i).copied().flatten())
            && excluded.get(pos) != Some(&true)
        {
            if let Some(slot) = g_full.get_mut(pos) {
                *slot = f64::from(copies);
            }
            ac = ac.saturating_add(u64::from(copies));
            if copies > 0 {
                n_carriers = n_carriers.saturating_add(1);
                let ev = design.env.get(pos).copied().unwrap_or(0.0);
                if ev > 0.0 {
                    hi_arm = hi_arm.saturating_add(1);
                } else {
                    lo_arm = lo_arm.saturating_add(1);
                }
            }
        }
    }
    if n_called < 10
        || n_carriers < MIN_GXE_CARRIERS
        || lo_arm < MIN_ARM_CARRIERS
        || hi_arm < MIN_ARM_CARRIERS
    {
        return (n_called_u64, ac, None);
    }
    if n_excluded == 0 {
        let mut g = g_full;
        let mut inter: Vec<f64> = g
            .iter()
            .zip(&design.env)
            .map(|(&gv, &ev)| gv * ev)
            .collect();
        project_out_q(&mut g, &mut inter, &design.q_rows, design.rank);
        let df = usize_to_f64(n_called) - usize_to_f64(design.rank.saturating_add(2));
        let res = interaction_ols(&g, &inter, &design.y_resid, Some(&design.hat_diag), df);
        return (n_called_u64, ac, res);
    }
    // Site has missing or absent subjects: exclude them completely and refit orthogonal basis.
    let kept: Vec<usize> = (0..m).filter(|&i| excluded.get(i) != Some(&true)).collect();
    let mut g: Vec<f64> = kept
        .iter()
        .map(|&i| g_full.get(i).copied().unwrap_or(0.0))
        .collect();
    let sub_env_raw: Vec<f64> = kept
        .iter()
        .map(|&i| design.env.get(i).copied().unwrap_or(0.0))
        .collect();
    let sub_env_mean = sub_env_raw.iter().sum::<f64>() / usize_to_f64(n_called);
    let sub_env: Vec<f64> = sub_env_raw.iter().map(|v| v - sub_env_mean).collect();
    let mut inter: Vec<f64> = g.iter().zip(&sub_env).map(|(&gv, &ev)| gv * ev).collect();
    let sub_cols: Vec<Vec<f64>> = design
        .cov_cols
        .iter()
        .map(|col| {
            kept.iter()
                .map(|&i| col.get(i).copied().unwrap_or(0.0))
                .collect()
        })
        .collect();
    let (basis, q_rows, hat_diag) = orthonormalize_basis(n_called, &sub_cols);
    let rank = basis.len();
    project_out_q(&mut g, &mut inter, &q_rows, rank);
    let mut y_sub: Vec<f64> = kept
        .iter()
        .map(|&i| design.y_raw.get(i).copied().unwrap_or(0.0))
        .collect();
    for b in &basis {
        let proj = dot(&y_sub, b);
        for (yi, &bi) in y_sub.iter_mut().zip(b) {
            *yi -= proj * bi;
        }
    }
    let df = usize_to_f64(n_called) - usize_to_f64(rank.saturating_add(2));
    let res = interaction_ols(&g, &inter, &y_sub, Some(&hat_diag), df);
    (n_called_u64, ac, res)
}

fn project_out_q(g: &mut [f64], inter: &mut [f64], q_rows: &[f64], rank: usize) {
    let mut proj_g = vec![0.0_f64; rank];
    let mut proj_inter = vec![0.0_f64; rank];
    for (i, (&gv, &gev)) in g.iter().zip(inter.iter()).enumerate() {
        let base = i.saturating_mul(rank);
        if let Some(row) = q_rows.get(base..base.saturating_add(rank)) {
            for ((pg, pge), &q) in proj_g.iter_mut().zip(&mut proj_inter).zip(row) {
                *pg += gv * q;
                *pge += gev * q;
            }
        }
    }
    for (i, (gv, gev)) in g.iter_mut().zip(inter.iter_mut()).enumerate() {
        let base = i.saturating_mul(rank);
        if let Some(row) = q_rows.get(base..base.saturating_add(rank)) {
            *gv -= dot(&proj_g, row);
            *gev -= dot(&proj_inter, row);
        }
    }
}

/// Fits `y ~ X alpha + beta_G g + beta_{GxE} (g * e)` after Frisch-Waugh projection onto the
/// orthogonal complement of `[1, covariates]` (including `e`) and returns Huber-White HC3 robust
/// sandwich standard errors with exact `t(df_resid)` two-sided p-value.
///
/// Returns `None` if `df_resid < 4` or if any observation has total leverage `h_ii > 0.99`
/// (preventing HC3 `0/0` collapse on rare / single-arm carriers).
#[must_use]
pub fn interaction_ols(
    g_resid: &[f64],
    inter_resid: &[f64],
    y_resid: &[f64],
    hat_diag: Option<&[f64]>,
    df_resid: f64,
) -> Option<InteractionResult> {
    let n = g_resid.len();
    if n < 8
        || inter_resid.len() != n
        || y_resid.len() != n
        || !df_resid.is_finite()
        || df_resid < 4.0
    {
        return None;
    }
    let a11 = dot(g_resid, g_resid);
    let a12 = dot(g_resid, inter_resid);
    let a22 = dot(inter_resid, inter_resid);
    let det = a11 * a22 - a12 * a12;
    if !det.is_finite() || det <= 1e-10 * a11 * a22 || a11 <= 0.0 || a22 <= 0.0 {
        return None;
    }
    let b1 = dot(g_resid, y_resid);
    let b2 = dot(inter_resid, y_resid);
    let inv11 = a22 / det;
    let inv12 = -a12 / det;
    let inv22 = a11 / det;
    let beta_g = inv11 * b1 + inv12 * b2;
    let beta_gxe = inv12 * b1 + inv22 * b2;

    // Huber-White HC3 meat matrix M = sum_i (r_i / (1 - h_ii))^2 z_i z_i'.
    // Reject whenever any observation has 1 - h_ii < 0.01 (never clamp to 1e-4!).
    // Also accumulate Welch-Satterthwaite effective degrees of freedom for beta_gxe so rare
    // carriers with small effective k use t(df_satt) instead of anti-conservative t(N).
    let (mut m11, mut m12, mut m22) = (0.0_f64, 0.0_f64, 0.0_f64);
    let (mut c2_sum, mut c4_sum) = (0.0_f64, 0.0_f64);
    for (i, ((&g, &ge), &y)) in g_resid.iter().zip(inter_resid).zip(y_resid).enumerate() {
        let r = y - beta_g * g - beta_gxe * ge;
        let h_cov = hat_diag.and_then(|h| h.get(i).copied()).unwrap_or(0.0);
        let h_g = g * (inv11 * g + inv12 * ge) + ge * (inv12 * g + inv22 * ge);
        // Skip 0-weight non-carriers sitting in a saturated covariate stratum (`h_cov >= 0.99`,
        // `h_g < 1e-10`) so a single-subject batch does not abort every variant (`#51 A-M3`).
        if h_cov >= 1.0 - MIN_ONE_MINUS_H && h_g < 1e-10 {
            continue;
        }
        let one_minus_h = 1.0 - (h_cov + h_g);
        if !one_minus_h.is_finite() || one_minus_h < MIN_ONE_MINUS_H {
            return None;
        }
        let w = (r / one_minus_h).powi(2);
        m11 += w * g * g;
        m12 += w * g * ge;
        m22 += w * ge * ge;
        let c_gxe = inv12 * g + inv22 * ge;
        let c2 = (c_gxe * c_gxe) / one_minus_h;
        c2_sum += c2;
        c4_sum += c2 * c2;
    }
    let var_g = inv11 * (inv11 * m11 + inv12 * m12) + inv12 * (inv11 * m12 + inv12 * m22);
    let var_gxe = inv12 * (inv12 * m11 + inv22 * m12) + inv22 * (inv12 * m12 + inv22 * m22);
    if !var_g.is_finite() || var_g <= 0.0 || !var_gxe.is_finite() || var_gxe <= 0.0 {
        return None;
    }
    let df_satt = if c4_sum > 0.0 {
        ((c2_sum * c2_sum) / c4_sum - 2.0).clamp(2.0, df_resid)
    } else {
        df_resid
    };
    let se_g = var_g.sqrt();
    let se_gxe = var_gxe.sqrt();
    let z_gxe = beta_gxe / se_gxe;
    let p_gxe = StudentT::new(df_satt).two_sided_p(z_gxe);
    Some(InteractionResult {
        beta_g,
        se_g,
        beta_gxe,
        se_gxe,
        z_gxe,
        p_gxe,
    })
}

/// Computes the 2-df joint genotypic F-test p-value (`y ~ X + g_add + g_dom`, matching
/// `plink2 --glm genotypic`) from residualized additive/dominance vectors and null RSS.
#[must_use]
pub fn genotypic_2df_f_test(
    g_add_resid: &[f64],
    g_dom_resid: &[f64],
    y_resid: &[f64],
    df_resid: f64,
) -> Option<(f64, f64, f64, f64)> {
    if df_resid < 1.0 {
        return None;
    }
    let a11 = dot(g_add_resid, g_add_resid);
    let a12 = dot(g_add_resid, g_dom_resid);
    let a22 = dot(g_dom_resid, g_dom_resid);
    let b1 = dot(g_add_resid, y_resid);
    let b2 = dot(g_dom_resid, y_resid);
    let syy = dot(y_resid, y_resid);
    if syy <= 0.0 {
        return None;
    }
    let det = a11 * a22 - a12 * a12;
    if !det.is_finite() || det <= 1e-12 * a11 * a22 || a11 <= 0.0 || a22 <= 0.0 {
        if a11 <= 0.0 {
            return None;
        }
        let slope = slope_of(a11, b1, syy, &StudentT::new(df_resid + 1.0));
        return Some((slope.beta, slope.se, slope.t, slope.p));
    }
    let inv11 = a22 / det;
    let inv12 = -a12 / det;
    let inv22 = a11 / det;
    let beta_add = inv11 * b1 + inv12 * b2;
    let beta_dom = inv12 * b1 + inv22 * b2;
    let ssr = (beta_add * b1 + beta_dom * b2).max(0.0);
    let sse = (syy - ssr).max(0.0);
    if sse <= 0.0 {
        return Some((beta_add, 0.0, f64::INFINITY, 0.0));
    }
    let f_stat = (ssr / 2.0) / (sse / df_resid);
    let se_add = (sse / df_resid * inv11).sqrt();
    let x = df_resid / (df_resid + 2.0 * f_stat);
    let y = (2.0 * f_stat) / (df_resid + 2.0 * f_stat);
    let p_2df = regularized_beta(0.5 * df_resid, 1.0, x, y).clamp(0.0, 1.0);
    Some((beta_add, se_add, (2.0 * f_stat).sqrt(), p_2df))
}

#[cfg(test)]
#[path = "analytics_spa_gxe_tests.rs"]
mod tests;
