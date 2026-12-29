//! Breslow partial-likelihood Newton-Raphson fitter and tabulated empirical CGF lookup table
//! for `SPACox` (`analytics_spa_cox.rs`).

use crate::analytics::usize_to_f64;
use crate::analytics_linalg::{cholesky, solve_lower, solve_lower_transposed};

/// Maximum Newton-Raphson iterations for fitting the Cox null model.
const MAX_COX_ITER: usize = 40;
/// Unified linear-predictor clamp preventing `exp(eta)` overflow.
const ETA_CLAMP: f64 = 30.0;
/// Number of grid points on each side of zero in the tabulated empirical CGF (`2 * N + 1` total).
const CGF_HALF_GRID: usize = 256;
/// Sinh stretch scale for empirical CGF grid (`u(s) = sinh(s)`, covering `[-40, 40]`).
const CGF_GRID_S_MAX: f64 = 4.4;
/// Maximum number of missingness-pattern Cox null refits cached per window (`#67.4`).
const MAX_REFIT_CACHE_ENTRIES: usize = 16;
/// Per-window memory ceiling for cached Cox null refits (prevents 500k-scale OOM, `#65 H1`).
const REFIT_CACHE_MAX_BYTES: usize = 64 << 20;

/// Discrete empirical support extremes `(min, max)` and their log probabilities in `active_m`,
/// enabling exact discrete boundary probabilities when `v0 == 0` (`#67.4`).
#[derive(Debug, Clone, Copy)]
pub(super) struct EmpiricalSupport {
    pub(super) m_min: f64,
    pub(super) m_max: f64,
    pub(super) log_p_min: f64,
    pub(super) log_p_max: f64,
}

impl EmpiricalSupport {
    pub(super) fn of(active_m: &[f64]) -> Self {
        let mut m_min = f64::INFINITY;
        let mut m_max = f64::NEG_INFINITY;
        for &m in active_m {
            m_min = m_min.min(m);
            m_max = m_max.max(m);
        }
        let tol_min = 1e-12 * m_min.abs().max(1.0);
        let tol_max = 1e-12 * m_max.abs().max(1.0);
        let (mut c_min, mut c_max) = (0_usize, 0_usize);
        for &m in active_m {
            if (m - m_min).abs() <= tol_min {
                c_min = c_min.saturating_add(1);
            }
            if (m - m_max).abs() <= tol_max {
                c_max = c_max.saturating_add(1);
            }
        }
        let n_f = usize_to_f64(active_m.len().max(1));
        Self {
            m_min,
            m_max,
            log_p_min: (usize_to_f64(c_min.max(1)) / n_f).ln(),
            log_p_max: (usize_to_f64(c_max.max(1)) / n_f).ln(),
        }
    }

    /// Evaluates the discrete boundary probability when `v0 == 0` and `target` reaches or exceeds
    /// the finite empirical support of `sum_j g_j M_j`. Returns `None` when `target` lies strictly
    /// inside the support (requiring standard saddlepoint root-finding).
    pub(super) fn discrete_boundary_tail(
        self,
        grouped_g: &[(f64, f64)],
        target: f64,
        upper: bool,
    ) -> Option<f64> {
        let mut bound = 0.0_f64;
        let mut log_p = 0.0_f64;
        for &(g, mult) in grouped_g {
            let take_max = (upper && g > 0.0) || (!upper && g < 0.0);
            if take_max {
                bound += mult * g * self.m_max;
                log_p += mult * self.log_p_max;
            } else {
                bound += mult * g * self.m_min;
                log_p += mult * self.log_p_min;
            }
        }
        let tol = 1e-12 * bound.abs().max(1.0);
        if upper {
            if target > bound + tol {
                Some(0.0)
            } else if target >= bound - tol {
                Some(log_p.exp().clamp(f64::MIN_POSITIVE, 1.0))
            } else {
                None
            }
        } else if target < bound - tol {
            Some(0.0)
        } else if target <= bound + tol {
            Some(log_p.exp().clamp(f64::MIN_POSITIVE, 1.0))
        } else {
            None
        }
    }
}

/// Bounded LRU cache of refitted Cox null models keyed by missingness pattern (`#67.4`), avoiding
/// 1-slot thrashing on WES capture edges while respecting a per-window memory cap (`#65 H1`).
pub(super) struct CoxRefitCache<T> {
    capacity: usize,
    entries: Vec<(u64, Vec<usize>, Option<T>)>,
}

impl<T> CoxRefitCache<T> {
    pub(super) fn with_model_bytes(bytes_per_model: usize) -> Self {
        let cap =
            (REFIT_CACHE_MAX_BYTES / bytes_per_model.max(1)).clamp(1, MAX_REFIT_CACHE_ENTRIES);
        Self {
            capacity: cap,
            entries: Vec::with_capacity(cap),
        }
    }

    pub(super) fn get_or_insert(
        &mut self,
        key: Vec<usize>,
        build: impl FnOnce(&[usize]) -> Option<T>,
    ) -> Option<&T> {
        let hash = fnv_hash_usize(&key);
        if let Some(pos) = self
            .entries
            .iter()
            .position(|(h, k, _)| *h == hash && *k == key)
        {
            let last = self.entries.len().saturating_sub(1);
            if pos < last {
                let entry = self.entries.remove(pos);
                self.entries.push(entry);
            }
            return self.entries.last().and_then(|(_, _, val)| val.as_ref());
        }
        let value = build(&key);
        if self.entries.len() >= self.capacity {
            let _ = self.entries.remove(0);
        }
        self.entries.push((hash, key, value));
        self.entries.last().and_then(|(_, _, val)| val.as_ref())
    }
}

fn fnv_hash_usize(values: &[usize]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325_u64;
    for &v in values {
        h ^= u64::try_from(v).unwrap_or(u64::MAX);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h
}

/// Tabulated empirical CGF `(K(u), K'(u), K''(u))` on a sinh-stretched grid for `O(1)` cubic
/// Hermite interpolation (`O(h^4)` accuracy, `#51 A-H1`).
#[derive(Debug, Clone)]
pub(super) struct EmpiricalCgfTable {
    step_s: f64,
    u_max: f64,
    u_grid: Vec<f64>,
    k0: Vec<f64>,
    k1: Vec<f64>,
    k2: Vec<f64>,
}

impl EmpiricalCgfTable {
    pub(super) fn build(active_m: &[f64], m_var: f64) -> Self {
        let total = CGF_HALF_GRID.saturating_mul(2).saturating_add(1);
        let step_s = CGF_GRID_S_MAX / usize_to_f64(CGF_HALF_GRID);
        let mut u_grid = Vec::with_capacity(total);
        let mut k0 = Vec::with_capacity(total);
        let mut k1 = Vec::with_capacity(total);
        let mut k2 = Vec::with_capacity(total);
        for idx in 0..total {
            let signed = usize_to_f64(idx) - usize_to_f64(CGF_HALF_GRID);
            let u = (signed * step_s).sinh();
            let (v0, v1, v2) = exact_emp_cgf(active_m, m_var, u);
            u_grid.push(u);
            k0.push(v0);
            k1.push(v1);
            k2.push(v2);
        }
        let u_max = CGF_GRID_S_MAX.sinh();
        Self {
            step_s,
            u_max,
            u_grid,
            k0,
            k1,
            k2,
        }
    }

    pub(super) fn eval(&self, active_m: &[f64], m_var: f64, u: f64) -> (f64, f64, f64) {
        if u == 0.0 {
            return (0.0, 0.0, m_var);
        }
        if !u.is_finite() || u.abs() >= self.u_max {
            return exact_emp_cgf(active_m, m_var, u);
        }
        let pos = u.asinh() / self.step_s + usize_to_f64(CGF_HALF_GRID);
        let max_idx = self.k0.len().saturating_sub(2);
        #[allow(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "pos is strictly bounded within [0, k0.len() - 2] after clamp"
        )]
        let lo = (pos.floor().clamp(0.0, usize_to_f64(max_idx))) as usize;
        let hi = lo.saturating_add(1);
        let u_lo = self.u_grid.get(lo).copied().unwrap_or(0.0);
        let u_hi = self.u_grid.get(hi).copied().unwrap_or(u_lo);
        let h = u_hi - u_lo;
        if h <= 0.0 {
            return exact_emp_cgf(active_m, m_var, u);
        }
        let t = ((u - u_lo) / h).clamp(0.0, 1.0);
        let t2 = t * t;
        let t3 = t2 * t;
        let h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
        let h10 = t3 - 2.0 * t2 + t;
        let h01 = -2.0 * t3 + 3.0 * t2;
        let h11 = t3 - t2;

        let k0_lo = self.k0.get(lo).copied().unwrap_or(0.0);
        let k0_hi = self.k0.get(hi).copied().unwrap_or(k0_lo);
        let k1_lo = self.k1.get(lo).copied().unwrap_or(0.0);
        let k1_hi = self.k1.get(hi).copied().unwrap_or(k1_lo);
        let k2_lo = self.k2.get(lo).copied().unwrap_or(0.0);
        let k2_hi = self.k2.get(hi).copied().unwrap_or(k2_lo);

        // Cubic Hermite interpolation for K(u) from (K, K') and K'(u) from (K', K'') -> O(h^4).
        let k = h00 * k0_lo + h10 * h * k1_lo + h01 * k0_hi + h11 * h * k1_hi;
        let k1 = h00 * k1_lo + h10 * h * k2_lo + h01 * k1_hi + h11 * h * k2_hi;
        // Exact derivative of the cubic Hermite interpolant for K'(u) gives O(h^3) K''(u).
        let dh00 = (6.0 * t2 - 6.0 * t) / h;
        let dh10 = 3.0 * t2 - 4.0 * t + 1.0;
        let dh01 = (-6.0 * t2 + 6.0 * t) / h;
        let dh11 = 3.0 * t2 - 2.0 * t;
        let k2 = (dh00 * k1_lo + dh10 * k2_lo + dh01 * k1_hi + dh11 * k2_hi).max(0.0);
        (k, k1, k2)
    }
}

pub(super) fn exact_emp_cgf(active_m: &[f64], m_var: f64, u: f64) -> (f64, f64, f64) {
    if u == 0.0 {
        return (0.0, 0.0, m_var);
    }
    let max_um = active_m
        .iter()
        .fold(f64::NEG_INFINITY, |acc, &m| acc.max(u * m));
    let (mut s0, mut s1, mut s2) = (0.0_f64, 0.0_f64, 0.0_f64);
    for &m in active_m {
        let e = (u * m - max_um).exp();
        s0 += e;
        s1 += m * e;
        s2 += m * m * e;
    }
    let n_f = usize_to_f64(active_m.len());
    let k = max_um + (s0 / n_f).ln();
    let k1 = s1 / s0;
    let k2 = (s2 / s0 - k1 * k1).max(0.0);
    (k, k1, k2)
}

pub(super) fn standardise_covariates(
    n_all: usize,
    active: &[(usize, f64, bool)],
    covariates: &[Vec<Option<f64>>],
    n_f: f64,
) -> Vec<Vec<f64>> {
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
        for &(s, _, _) in active {
            if let (Some(dst), Some(v)) = (full.get_mut(s), col.get(s).copied().flatten()) {
                *dst = (v - mean) / sd;
            }
        }
        std_covs.push(full);
    }
    std_covs
}

/// Computes Breslow baseline cumulative hazard and martingale residuals `M_i = delta_i - H_0(t_i) exp(eta_i)`.
pub(super) fn breslow_martingale(
    active: &[(usize, f64, bool)],
    std_covs: &[Vec<f64>],
    beta: &[f64],
    n_all: usize,
    n_f: f64,
) -> Option<(Vec<f64>, Vec<f64>, f64, f64)> {
    let n_subjects = active.len();
    let mut risk_score = Vec::with_capacity(n_subjects);
    for &(subj, _, _) in active {
        let mut eta = 0.0_f64;
        for (col, &coef) in std_covs.iter().zip(beta) {
            eta += coef * col.get(subj).copied().unwrap_or(0.0);
        }
        risk_score.push(eta.clamp(-ETA_CLAMP, ETA_CLAMP).exp());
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
    (m_var.is_finite() && m_var > 0.0).then_some((martingale, active_m, m_sq, m_var))
}

pub(super) type DesignMatrix = (Vec<f64>, usize, Vec<Vec<f64>>, Vec<Vec<f64>>);

/// Builds `[1, covariates]` design matrix, `X' X`, and its Cholesky factor for projection.
pub(super) fn build_design_cholesky(
    active: &[(usize, f64, bool)],
    std_covs: &[Vec<f64>],
    n_all: usize,
    n_f: f64,
) -> Option<DesignMatrix> {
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
    Some((rows, width, xtx, lower))
}

fn breslow_derivatives(
    active: &[(usize, f64, bool)],
    std_covs: &[Vec<f64>],
    beta: &[f64],
) -> Option<(f64, Vec<f64>, Vec<Vec<f64>>)> {
    let n_cov = std_covs.len();
    let mut s0 = 0.0_f64;
    let mut s1 = vec![0.0_f64; n_cov];
    let mut s2: Vec<Vec<f64>> = (1..=n_cov).map(|len| vec![0.0; len]).collect();
    let mut grad = vec![0.0_f64; n_cov];
    let mut info: Vec<Vec<f64>> = (1..=n_cov).map(|len| vec![0.0; len]).collect();
    let mut loglik = 0.0_f64;

    let mut idx = 0_usize;
    while idx < active.len() {
        let t_bits = active.get(idx)?.1.to_bits();
        let mut end = idx;
        let mut d_events = 0_usize;
        let mut event_eta = 0.0_f64;
        let mut event_x = vec![0.0_f64; n_cov];
        while end < active.len() && active.get(end)?.1.to_bits() == t_bits {
            let (subj, _, ev) = *active.get(end)?;
            let mut eta = 0.0_f64;
            let mut x_row = Vec::with_capacity(n_cov);
            for (col, &coef) in std_covs.iter().zip(beta) {
                let xv = col.get(subj).copied().unwrap_or(0.0);
                x_row.push(xv);
                eta += coef * xv;
            }
            let eta_c = eta.clamp(-ETA_CLAMP, ETA_CLAMP);
            let weight = eta_c.exp();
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
                event_eta += eta_c;
                for (slot, &xv) in event_x.iter_mut().zip(&x_row) {
                    *slot += xv;
                }
            }
            end = end.saturating_add(1);
        }
        if d_events > 0 && s0 > 0.0 {
            let d_f = usize_to_f64(d_events);
            loglik += event_eta - d_f * s0.ln();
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
    Some((loglik, grad, info))
}

/// Safeguarded Newton-Raphson solver with backtracking step-halving for Breslow partial likelihood.
/// Returns `None` on separation (`|beta| > 25`) or non-convergence (`#35 Part A M7`).
pub(super) fn fit_cox_beta(
    active: &[(usize, f64, bool)],
    std_covs: &[Vec<f64>],
) -> Option<Vec<f64>> {
    let mut beta = vec![0.0_f64; std_covs.len()];
    let (mut curr_ll, mut grad, mut info) = breslow_derivatives(active, std_covs, &beta)?;
    for _ in 0..MAX_COX_ITER {
        let lower = cholesky(&info, 1e-10)?;
        let step = solve_lower_transposed(&lower, &solve_lower(&lower, &grad));
        let max_step = step.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        if !max_step.is_finite() {
            return None;
        }
        if max_step < 1e-8 {
            return Some(beta);
        }
        let mut scale = if max_step > 2.0 { 2.0 / max_step } else { 1.0 };
        let mut accepted = false;
        for _ in 0..12 {
            let cand: Vec<f64> = beta
                .iter()
                .zip(&step)
                .map(|(&b, &s)| b + scale * s)
                .collect();
            if cand.iter().any(|b| !b.is_finite() || b.abs() > 25.0) {
                scale *= 0.5;
                continue;
            }
            let (cand_ll, cand_grad, cand_info) = breslow_derivatives(active, std_covs, &cand)?;
            if cand_ll >= curr_ll - 1e-9 * curr_ll.abs().max(1.0) {
                beta = cand;
                curr_ll = cand_ll;
                grad = cand_grad;
                info = cand_info;
                accepted = true;
                break;
            }
            scale *= 0.5;
        }
        if !accepted {
            return None;
        }
    }
    None
}
