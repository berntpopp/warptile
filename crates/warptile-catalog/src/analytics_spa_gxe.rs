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
use crate::analytics_stats::{StudentT, chi_square_1_tail, regularized_beta, slope_of};
use crate::engine::WarptileEngine;
use crate::query_window::RegionRequest;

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
    /// Two-sided Wald z-statistic `beta_{G x E} / se_{G x E}`.
    pub z_gxe: f64,
    /// Two-sided p-value of the interaction term.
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
    /// Participating subjects with a genotype.
    pub n: u64,
    /// Alternate allele count.
    pub ac: u64,
    /// Per-trait interaction results (`None` when undefined/collinear).
    pub traits: Vec<Option<InteractionResult>>,
}

/// Precomputed covariate projection for `G x E` interaction scans.
pub struct InteractionPlan {
    index: SubjectIndex,
    modality: Option<ModalitySlot>,
    /// Participating subject indices (`0..n_live`).
    active: Vec<usize>,
    /// Centred interaction modifier `e` over `active`.
    env: Vec<f64>,
    /// Orthonormal basis `Q` of `[1, covariates]` (including `e`) over `active`, row-major.
    q_rows: Vec<f64>,
    /// Number of columns in `Q`.
    rank: usize,
    /// Covariate leverage `h_ii = ||q_i||^2` over `active`.
    hat_diag: Vec<f64>,
    /// Covariate-residualized traits over `active`.
    y_resid: Vec<Vec<f64>>,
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
                    && phenotypes
                        .iter()
                        .all(|p| p.get(s).copied().flatten().is_some_and(f64::is_finite))
            })
            .collect();
        if active.len() < 8 {
            return Err(CoreError::Codec(
                "interaction GWAS needs at least 8 complete subjects".to_owned(),
            ));
        }
        let n_f = usize_to_f64(active.len());
        let env_raw: Vec<f64> = active
            .iter()
            .filter_map(|&s| env_column.get(s).copied().flatten())
            .collect();
        let env_mean = env_raw.iter().sum::<f64>() / n_f;
        let env: Vec<f64> = env_raw.iter().map(|v| v - env_mean).collect();
        // Orthonormalize [1, covariates..., env] via modified Gram-Schmidt.
        let mut basis: Vec<Vec<f64>> = vec![vec![n_f.sqrt().recip(); active.len()]];
        let mut add_col = |raw: Vec<f64>| {
            let mut q = raw;
            for b in &basis {
                let proj = dot(&q, b);
                for (qi, &bi) in q.iter_mut().zip(b) {
                    *qi -= proj * bi;
                }
            }
            let norm = dot(&q, &q).sqrt();
            if norm > 1e-8 {
                for qi in &mut q {
                    *qi /= norm;
                }
                basis.push(q);
            }
        };
        for col in cov_cols {
            let vals: Vec<f64> = active
                .iter()
                .filter_map(|&s| col.get(s).copied().flatten())
                .collect();
            add_col(vals);
        }
        add_col(env.clone());

        let rank = basis.len();
        let mut q_rows = vec![0.0_f64; active.len().saturating_mul(rank)];
        let mut hat_diag = vec![0.0_f64; active.len()];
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
        let mut y_resid = Vec::with_capacity(phenotypes.len());
        for pheno in phenotypes {
            let mut y: Vec<f64> = active
                .iter()
                .filter_map(|&s| pheno.get(s).copied().flatten())
                .collect();
            for b in &basis {
                let proj = dot(&y, b);
                for (yi, &bi) in y.iter_mut().zip(b) {
                    *yi -= proj * bi;
                }
            }
            y_resid.push(y);
        }
        Ok(InteractionPlan {
            index,
            modality,
            active,
            env,
            q_rows,
            rank,
            hat_diag,
            y_resid,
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
        let mut active_pos = vec![None; plan.index.subjects.len()];
        for (pos, &s) in plan.active.iter().enumerate() {
            if let Some(slot) = active_pos.get_mut(s) {
                *slot = Some(pos);
            }
        }
        let ctx = self.query_context();
        let mut out = Vec::new();
        self.leaving_tile_cache(window, || {
            for_each_site(ctx, &plan.index, window, &request, |site| {
                if let Some(res) = test_interaction_site(plan, &active_pos, window.contig, site) {
                    out.push(res);
                }
                Ok(())
            })
        })?;
        Ok(out)
    }
}

fn test_interaction_site(
    plan: &InteractionPlan,
    active_pos: &[Option<usize>],
    contig: ContigId,
    site: &SiteGenotypes,
) -> Option<GwasInteractionSite> {
    let uid = site.uid?;
    if !site.known {
        return None;
    }
    let m = plan.active.len();
    let mut g = vec![0.0_f64; m];
    let mut ac = 0_u64;
    for &(s, copies) in &site.carriers {
        if let Some(pos) = usize::try_from(s)
            .ok()
            .and_then(|i| active_pos.get(i).copied().flatten())
        {
            if let Some(slot) = g.get_mut(pos) {
                *slot = f64::from(copies);
            }
            ac = ac.saturating_add(u64::from(copies));
        }
    }
    if ac == 0 {
        return None;
    }
    let mut missing_pos = Vec::new();
    for &s in site.missing.iter().chain(&site.absent) {
        if let Some(pos) = usize::try_from(s)
            .ok()
            .and_then(|i| active_pos.get(i).copied().flatten())
        {
            missing_pos.push(pos);
        }
    }
    let n_called = m.saturating_sub(missing_pos.len());
    if n_called < 8 {
        return None;
    }
    if !missing_pos.is_empty() {
        let mean_g = g.iter().sum::<f64>() / usize_to_f64(n_called);
        for pos in missing_pos {
            if let Some(slot) = g.get_mut(pos) {
                *slot = mean_g;
            }
        }
    }
    let mut ge: Vec<f64> = g.iter().zip(&plan.env).map(|(&gv, &ev)| gv * ev).collect();
    let mut proj_g = vec![0.0_f64; plan.rank];
    let mut proj_ge = vec![0.0_f64; plan.rank];
    for (i, (&gv, &gev)) in g.iter().zip(&ge).enumerate() {
        let base = i.saturating_mul(plan.rank);
        if let Some(row) = plan.q_rows.get(base..base.saturating_add(plan.rank)) {
            for ((pg, pge), &q) in proj_g.iter_mut().zip(&mut proj_ge).zip(row) {
                *pg += gv * q;
                *pge += gev * q;
            }
        }
    }
    for (i, (gv, gev)) in g.iter_mut().zip(&mut ge).enumerate() {
        let base = i.saturating_mul(plan.rank);
        if let Some(row) = plan.q_rows.get(base..base.saturating_add(plan.rank)) {
            *gv -= dot(&proj_g, row);
            *gev -= dot(&proj_ge, row);
        }
    }
    let traits: Vec<Option<InteractionResult>> = plan
        .y_resid
        .iter()
        .map(|y| interaction_ols(&g, &ge, y, Some(&plan.hat_diag)))
        .collect();
    Some(GwasInteractionSite {
        contig,
        pos_0based: site.pos,
        allele_uid: uid,
        n: u64::try_from(n_called).unwrap_or(u64::MAX),
        ac,
        traits,
    })
}

/// Fits `y ~ X alpha + beta_G g + beta_{GxE} (g * e)` after Frisch-Waugh projection onto the
/// orthogonal complement of `[1, covariates]` (including `e`) and returns Huber-White HC3 robust
/// sandwich standard errors.
#[must_use]
pub fn interaction_ols(
    g_resid: &[f64],
    inter_resid: &[f64],
    y_resid: &[f64],
    hat_diag: Option<&[f64]>,
) -> Option<InteractionResult> {
    let n = g_resid.len();
    if n < 5 || inter_resid.len() != n || y_resid.len() != n {
        return None;
    }
    let a11 = dot(g_resid, g_resid);
    let a12 = dot(g_resid, inter_resid);
    let a22 = dot(inter_resid, inter_resid);
    let det = a11 * a22 - a12 * a12;
    if !det.is_finite() || det <= 1e-12 * a11 * a22 || a11 <= 0.0 || a22 <= 0.0 {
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
    let (mut m11, mut m12, mut m22) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (i, ((&g, &ge), &y)) in g_resid.iter().zip(inter_resid).zip(y_resid).enumerate() {
        let r = y - beta_g * g - beta_gxe * ge;
        let h_cov = hat_diag.and_then(|h| h.get(i).copied()).unwrap_or(0.0);
        let h_g = g * (inv11 * g + inv12 * ge) + ge * (inv12 * g + inv22 * ge);
        let denom = (1.0 - (h_cov + h_g)).max(1e-4);
        let w = (r / denom).powi(2);
        m11 += w * g * g;
        m12 += w * g * ge;
        m22 += w * ge * ge;
    }
    let var_g = inv11 * (inv11 * m11 + inv12 * m12) + inv12 * (inv11 * m12 + inv12 * m22);
    let var_gxe = inv12 * (inv12 * m11 + inv22 * m12) + inv22 * (inv12 * m12 + inv22 * m22);
    if !var_g.is_finite() || var_g <= 0.0 || !var_gxe.is_finite() || var_gxe <= 0.0 {
        return None;
    }
    let se_g = var_g.sqrt();
    let se_gxe = var_gxe.sqrt();
    let z_gxe = beta_gxe / se_gxe;
    let p_gxe = chi_square_1_tail(z_gxe * z_gxe);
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
#[allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]
mod tests {
    use super::*;

    #[test]
    fn interaction_ols_detects_gxe_signal() {
        let n = 400_usize;
        let mut g = Vec::with_capacity(n);
        let mut e = Vec::with_capacity(n);
        for i in 0..n {
            let fi = i as f64;
            g.push(f64::from(u8::from((fi * 1.7).sin() > 0.2)));
            e.push((fi * 0.31).cos());
        }
        let g_mean = g.iter().sum::<f64>() / n as f64;
        let e_mean = e.iter().sum::<f64>() / n as f64;
        let g_r: Vec<f64> = g.iter().map(|v| v - g_mean).collect();
        let inter_raw: Vec<f64> = g_r
            .iter()
            .zip(&e)
            .map(|(gv, ev)| gv * (ev - e_mean))
            .collect();
        let inter_mean = inter_raw.iter().sum::<f64>() / n as f64;
        let inter_r: Vec<f64> = inter_raw.iter().map(|v| v - inter_mean).collect();
        let y_r: Vec<f64> = (0..n)
            .map(|i| 0.3 * g_r[i] + 1.2 * inter_r[i] + 0.2 * ((i as f64) * 13.7).sin())
            .collect();
        let res = interaction_ols(&g_r, &inter_r, &y_r, None).unwrap();
        assert!((res.beta_gxe - 1.2).abs() < 0.08, "{res:?}");
        assert!(res.p_gxe < 1e-10, "{res:?}");
    }

    #[test]
    fn genotypic_2df_detects_overdominant_effect() {
        let n = 300_usize;
        let mut add = Vec::with_capacity(n);
        let mut dom = Vec::with_capacity(n);
        let mut y = Vec::with_capacity(n);
        for i in 0..n {
            let gt = i % 3;
            add.push(gt as f64 - 1.0);
            dom.push(if gt == 1 { 2.0 / 3.0 } else { -1.0 / 3.0 });
            y.push((if gt == 1 { 1.0 } else { 0.0 }) + 0.1 * ((i as f64) * 7.3).sin());
        }
        let y_mean = y.iter().sum::<f64>() / n as f64;
        for v in &mut y {
            *v -= y_mean;
        }
        let (_, _, _, p) = genotypic_2df_f_test(&add, &dom, &y, (n - 3) as f64).unwrap();
        assert!(p < 1e-20, "p={p:e}");
    }
}
