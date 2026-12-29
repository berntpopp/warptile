//! Online Augmentation, Decomposition, and Procrustes (OADP) PCA reference projection
//! (Zhang, Dey & Lee 2020, *AJHG*, "Fast and Robust Ancestry Prediction Using Principal Component
//! Analysis").
//!
//! When projecting new target samples onto a reference PCA basis in high-dimensional settings
//! (`M >> N_ref`), naive projection `a = V^T x` suffers severe shrinkage bias toward the origin
//! because the target's residual `x_perp = x - V (V^T x)` did not participate in the reference SVD.
//! OADP eliminates this bias in `O(K^3)` per sample by:
//! 1. **Online Augmentation**: forming the tiny `(K+1) x (K+1)` augmented block
//!    `B = [[S_K, 0], [a^T, r_perp]]` with `S_K = diag(s_k)` and `r_perp = ||x_perp||_2`.
//! 2. **Decomposition**: computing the exact symmetric eigendecomposition of `B B^T`.
//! 3. **Procrustes Alignment**: solving the `K x K` orthogonal Procrustes alignment
//!    `min_{Q^T Q = I, rho > 0} ||rho A Q - S_K||_F^2` and mapping the target's augmented
//!    coordinate back into the reference basis.

use std::collections::HashMap;

use rayon::prelude::*;
use warptile_catalog::engine::WarptileEngine;
use warptile_core::{AlleleUid, CoreError};

use crate::analytics::usize_to_f64;
use crate::analytics_loco_memory::as_u64;
use crate::analytics_pca::{PcaLoadings, Terms, add_to_people};
use crate::analytics_pca_basis::Wide;
use crate::analytics_pca_project::Projection;
use crate::analytics_site_planes::SitePlan;
use crate::analytics_subset_sums::COLUMNS;

/// Maximum OADP stretch factor relative to naive projection (guards pathological noise components).
const MAX_OADP_STRETCH: f64 = 10.0;
/// Maximum Jacobi sweeps for small dense symmetric eigendecomposition.
const MAX_JACOBI_SWEEPS: usize = 128;
/// Convergence tolerance for off-diagonal elements in symmetric Jacobi.
const JACOBI_TOL: f64 = 1e-13;

/// Computes all eigenvalues (sorted descending) and eigenvectors of a real symmetric `n x n`
/// row-major matrix `mat` using cyclic Jacobi rotations.
///
/// Returns `(eigenvalues, eigenvectors_row_major)` where column `j` of `eigenvectors` (elements
/// `eigenvectors[i * n + j]` for `i in 0..n`) is the unit eigenvector for `eigenvalues[j]`.
#[must_use]
#[expect(
    clippy::many_single_char_names,
    reason = "standard linear algebra notation for Jacobi eigendecomposition"
)]
pub fn symmetric_jacobi_eigen(mat: &[f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let mut a = mat.to_vec();
    let mut v = vec![0.0_f64; n.saturating_mul(n)];
    for i in 0..n {
        if let Some(slot) = v.get_mut(i.saturating_mul(n).saturating_add(i)) {
            *slot = 1.0;
        }
    }
    let scale = a.iter().map(|x| x.abs()).fold(0.0_f64, f64::max).max(1.0);
    let tol = JACOBI_TOL * scale;

    for _ in 0..MAX_JACOBI_SWEEPS {
        let mut max_off = 0.0_f64;
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a.get(p * n + q).copied().unwrap_or(0.0);
                if apq.abs() > max_off {
                    max_off = apq.abs();
                }
                if apq.abs() <= tol {
                    continue;
                }
                let app = a.get(p * n + p).copied().unwrap_or(0.0);
                let aqq = a.get(q * n + q).copied().unwrap_or(0.0);
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                if let Some(slot) = a.get_mut(p * n + p) {
                    *slot = app - t * apq;
                }
                if let Some(slot) = a.get_mut(q * n + q) {
                    *slot = aqq + t * apq;
                }
                if let Some(slot) = a.get_mut(p * n + q) {
                    *slot = 0.0;
                }
                if let Some(slot) = a.get_mut(q * n + p) {
                    *slot = 0.0;
                }
                for r in 0..n {
                    if r == p || r == q {
                        continue;
                    }
                    let arp = a.get(r * n + p).copied().unwrap_or(0.0);
                    let arq = a.get(r * n + q).copied().unwrap_or(0.0);
                    let nrp = c * arp - s * arq;
                    let nrq = s * arp + c * arq;
                    if let Some(slot) = a.get_mut(r * n + p) {
                        *slot = nrp;
                    }
                    if let Some(slot) = a.get_mut(p * n + r) {
                        *slot = nrp;
                    }
                    if let Some(slot) = a.get_mut(r * n + q) {
                        *slot = nrq;
                    }
                    if let Some(slot) = a.get_mut(q * n + r) {
                        *slot = nrq;
                    }
                }
                for r in 0..n {
                    let vrp = v.get(r * n + p).copied().unwrap_or(0.0);
                    let vrq = v.get(r * n + q).copied().unwrap_or(0.0);
                    if let Some(slot) = v.get_mut(r * n + p) {
                        *slot = c * vrp - s * vrq;
                    }
                    if let Some(slot) = v.get_mut(r * n + q) {
                        *slot = s * vrp + c * vrq;
                    }
                }
            }
        }
        if max_off <= tol {
            break;
        }
    }

    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| {
        let ei = a.get(i * n + i).copied().unwrap_or(0.0);
        let ej = a.get(j * n + j).copied().unwrap_or(0.0);
        ej.total_cmp(&ei)
    });
    let mut vals = Vec::with_capacity(n);
    let mut vecs = vec![0.0_f64; n.saturating_mul(n)];
    for (col_out, &col_in) in order.iter().enumerate() {
        vals.push(a.get(col_in * n + col_in).copied().unwrap_or(0.0));
        for row in 0..n {
            let val = v.get(row * n + col_in).copied().unwrap_or(0.0);
            if let Some(slot) = vecs.get_mut(row * n + col_out) {
                *slot = val;
            }
        }
    }
    (vals, vecs)
}

/// Solves orthogonal Procrustes with isotropic scaling:
/// `min_{Q^T Q = I_k, rho > 0} ||rho A Q - diag(s)||_F^2`.
///
/// Returns `(q_row_major, rho)`.
#[expect(
    clippy::many_single_char_names,
    reason = "standard linear algebra notation for Procrustes SVD alignment"
)]
fn procrustes_align(a: &[f64], s: &[f64], k: usize) -> (Vec<f64>, f64) {
    // C = A^T * diag(s) (k x k, row-major).
    let mut c = vec![0.0_f64; k * k];
    let mut a_frob_sq = 0.0_f64;
    for i in 0..k {
        for j in 0..k {
            let a_ji = a.get(j * k + i).copied().unwrap_or(0.0);
            a_frob_sq += a_ji * a_ji;
            let sj = s.get(j).copied().unwrap_or(0.0);
            if let Some(slot) = c.get_mut(i * k + j) {
                *slot = a_ji * sj;
            }
        }
    }
    if a_frob_sq <= 0.0 {
        let mut eye = vec![0.0_f64; k * k];
        for i in 0..k {
            if let Some(slot) = eye.get_mut(i * k + i) {
                *slot = 1.0;
            }
        }
        return (eye, 1.0);
    }

    // G = C^T * C (symmetric k x k).
    let mut g = vec![0.0_f64; k * k];
    for i in 0..k {
        for j in i..k {
            let mut sum = 0.0_f64;
            for r in 0..k {
                let cri = c.get(r * k + i).copied().unwrap_or(0.0);
                let crj = c.get(r * k + j).copied().unwrap_or(0.0);
                sum += cri * crj;
            }
            if let Some(slot) = g.get_mut(i * k + j) {
                *slot = sum;
            }
            if let Some(slot) = g.get_mut(j * k + i) {
                *slot = sum;
            }
        }
    }
    let (eigvals, w) = symmetric_jacobi_eigen(&g, k);
    let sigmas: Vec<f64> = eigvals.iter().map(|&ev| ev.max(0.0).sqrt()).collect();
    let max_sigma = sigmas.first().copied().unwrap_or(0.0);
    let eps = max_sigma * 1e-12;

    // P columns = C * W_j / sigma_j (for non-zero singular values); Gram-Schmidt for null columns.
    let mut p = vec![0.0_f64; k * k];
    let mut filled = vec![false; k];
    for j in 0..k {
        let sig = sigmas.get(j).copied().unwrap_or(0.0);
        if sig > eps {
            for r in 0..k {
                let mut sum = 0.0_f64;
                for m in 0..k {
                    let crm = c.get(r * k + m).copied().unwrap_or(0.0);
                    let wmj = w.get(m * k + j).copied().unwrap_or(0.0);
                    sum += crm * wmj;
                }
                if let Some(slot) = p.get_mut(r * k + j) {
                    *slot = sum / sig;
                }
            }
            if let Some(flag) = filled.get_mut(j) {
                *flag = true;
            }
        }
    }
    complete_orthonormal_columns(&mut p, &filled, k);

    // Q = P * W^T
    let mut q = vec![0.0_f64; k * k];
    for i in 0..k {
        for j in 0..k {
            let mut sum = 0.0_f64;
            for m in 0..k {
                let pim = p.get(i * k + m).copied().unwrap_or(0.0);
                let wjm = w.get(j * k + m).copied().unwrap_or(0.0);
                sum += pim * wjm;
            }
            if let Some(slot) = q.get_mut(i * k + j) {
                *slot = sum;
            }
        }
    }
    let trace_sum: f64 = sigmas.iter().sum();
    let rho = if trace_sum > 0.0 {
        trace_sum / a_frob_sq
    } else {
        1.0
    };
    (q, rho)
}

/// Fills any rank-deficient columns of `p` (`k x k`, row-major) via modified Gram-Schmidt.
fn complete_orthonormal_columns(p: &mut [f64], filled: &[bool], k: usize) {
    let mut done = filled.to_vec();
    for j in 0..k {
        if done.get(j).copied().unwrap_or(false) {
            continue;
        }
        // Pick standard basis vector with largest residual orthogonal to existing columns.
        let mut best_vec = vec![0.0_f64; k];
        let mut best_norm = -1.0_f64;
        for cand in 0..k {
            let mut v = vec![0.0_f64; k];
            if let Some(slot) = v.get_mut(cand) {
                *slot = 1.0;
            }
            for col in 0..k {
                if !done.get(col).copied().unwrap_or(false) {
                    continue;
                }
                let mut dot = 0.0_f64;
                for r in 0..k {
                    dot += v.get(r).copied().unwrap_or(0.0)
                        * p.get(r * k + col).copied().unwrap_or(0.0);
                }
                for r in 0..k {
                    let p_rc = p.get(r * k + col).copied().unwrap_or(0.0);
                    if let Some(slot) = v.get_mut(r) {
                        *slot -= dot * p_rc;
                    }
                }
            }
            let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            if norm > best_norm {
                best_norm = norm;
                best_vec = v;
            }
        }
        if best_norm > 0.0 {
            for r in 0..k {
                let val = best_vec.get(r).copied().unwrap_or(0.0) / best_norm;
                if let Some(slot) = p.get_mut(r * k + j) {
                    *slot = val;
                }
            }
        }
        if let Some(flag) = done.get_mut(j) {
            *flag = true;
        }
    }
}

/// Projects a single target sample using exact OADP given:
/// - `along`: `a = V^T x` (loading-weighted projection before dividing by `s_k`),
/// - `residual_norm`: `r_perp = sqrt(max(0, ||x||_2^2 - ||a||_2^2))`,
/// - `singular_values`: `s_k = sqrt(M * lambda_k)` for `k = 0..K`.
///
/// Returns `(u_oadp_scores, per_component_stretch_factors, limited_count)` where `u_oadp_scores`
/// are in Warptile's unit-norm `U`-score scale (`u_k = y_k / s_k`).
#[must_use]
#[expect(
    clippy::many_single_char_names,
    reason = "standard linear algebra notation for OADP augmented Gram block"
)]
pub fn oadp_project_one(
    along: &[f64],
    residual_norm: f64,
    singular_values: &[f64],
) -> (Vec<f64>, Vec<f64>, usize) {
    let k = singular_values.len().min(along.len());
    if k == 0 {
        return (Vec::new(), Vec::new(), 0);
    }
    if !residual_norm.is_finite() || residual_norm <= 1e-12 {
        let scores: Vec<f64> = (0..k)
            .map(|i| {
                let s = singular_values.get(i).copied().unwrap_or(0.0);
                let a = along.get(i).copied().unwrap_or(0.0);
                if s > 0.0 { a / s } else { 0.0 }
            })
            .collect();
        return (scores, vec![1.0; k], 0);
    }

    // 1. Form symmetric (k+1) x (k+1) Gram matrix M = B * B^T.
    let n = k + 1;
    let mut m = vec![0.0_f64; n * n];
    let mut along_sq = 0.0_f64;
    for i in 0..k {
        let si = singular_values.get(i).copied().unwrap_or(0.0);
        let ai = along.get(i).copied().unwrap_or(0.0);
        along_sq += ai * ai;
        if let Some(slot) = m.get_mut(i * n + i) {
            *slot = si * si;
        }
        if let Some(slot) = m.get_mut(i * n + k) {
            *slot = si * ai;
        }
        if let Some(slot) = m.get_mut(k * n + i) {
            *slot = si * ai;
        }
    }
    if let Some(slot) = m.get_mut(k * n + k) {
        *slot = along_sq + residual_norm * residual_norm;
    }

    // 2. Exact eigendecomposition of M = U_tilde * Sigma_tilde^2 * U_tilde^T.
    let (eigvals, u_tilde) = symmetric_jacobi_eigen(&m, n);
    let mut a_mat = vec![0.0_f64; k * k];
    let mut y_aug = vec![0.0_f64; k];
    for j in 0..k {
        let sig = eigvals.get(j).copied().unwrap_or(0.0).max(0.0).sqrt();
        for i in 0..k {
            let uij = u_tilde.get(i * n + j).copied().unwrap_or(0.0);
            if let Some(slot) = a_mat.get_mut(i * k + j) {
                *slot = uij * sig;
            }
        }
        let ukj = u_tilde.get(k * n + j).copied().unwrap_or(0.0);
        if let Some(slot) = y_aug.get_mut(j) {
            *slot = ukj * sig;
        }
    }

    // 3. Orthogonal Procrustes alignment back onto reference diagonal S_K.
    let (q, rho) = procrustes_align(&a_mat, singular_values, k);
    let mut scores = Vec::with_capacity(k);
    let mut factors = Vec::with_capacity(k);
    let mut limited = 0_usize;
    for col in 0..k {
        let mut y_proj = 0.0_f64;
        for j in 0..k {
            y_proj +=
                y_aug.get(j).copied().unwrap_or(0.0) * q.get(j * k + col).copied().unwrap_or(0.0);
        }
        y_proj *= rho;
        let s = singular_values.get(col).copied().unwrap_or(0.0);
        let a = along.get(col).copied().unwrap_or(0.0);
        let naive = if s > 0.0 { a / s } else { 0.0 };
        let oadp = if s > 0.0 && y_proj.is_finite() {
            y_proj / s
        } else {
            naive
        };
        let (final_score, factor) = if naive.abs() > 1e-12 {
            let ratio = oadp / naive;
            if ratio.is_finite() && ratio > 0.0 && ratio <= MAX_OADP_STRETCH {
                (oadp, ratio)
            } else if ratio > MAX_OADP_STRETCH {
                limited = limited.saturating_add(1);
                (naive * MAX_OADP_STRETCH, MAX_OADP_STRETCH)
            } else {
                (oadp, 1.0)
            }
        } else {
            (oadp, 1.0)
        };
        scores.push(final_score);
        factors.push(factor);
    }
    (scores, factors, limited)
}

/// Implementation of [`crate::AnalyticsEngine::project_pca_oadp`].
pub(crate) fn project_pca_oadp(
    engine: &WarptileEngine,
    plan: &SitePlan,
    loadings: &PcaLoadings,
) -> Result<Projection, CoreError> {
    let width = loadings.eigenvalues.len();
    let people = plan.subjects().len();
    let columns = width.saturating_mul(2).saturating_add(3);
    let blocks = columns.div_ceil(COLUMNS);
    let bytes = as_u64(columns.next_multiple_of(COLUMNS)).saturating_mul(8);
    let ahead = plan.check_memory(as_u64(people).saturating_mul(bytes))?;
    let known: HashMap<&AlleleUid, usize> = loadings.alleles.iter().zip(0_usize..).collect();
    let mut sums = vec![vec![[0.0; COLUMNS]; people]; blocks];
    let mut alleles = 0_usize;
    let frequency = |uid: &AlleleUid, _: &_| {
        let nth = known.get(uid)?;
        loadings.frequencies.get(*nth).copied()
    };
    crate::analytics_pca::scaled_sites(engine, plan, ahead, (0, 0), frequency, |sites, _| {
        let with_data = sites.iter().filter(|site| site.planes.called > 0);
        alleles = alleles.saturating_add(with_data.count());
        for (block, sums) in sums.iter_mut().enumerate() {
            let first = block.saturating_mul(COLUMNS);
            let terms = sites.iter().map(|site| {
                let nth = known.get(&site.uid).copied().unwrap_or(0);
                let row = loadings
                    .values
                    .chunks_exact(width)
                    .nth(nth)
                    .unwrap_or_default();
                let term = |value: f64| -> Wide {
                    let of = |column: usize| match column.checked_sub(width) {
                        None => value * row.get(column).copied().unwrap_or(0.0),
                        Some(square) => match row.get(square) {
                            Some(loading) => loading * loading,
                            None if square == width => value * value,
                            None if square == width.saturating_add(1) => 1.0,
                            None => value,
                        },
                    };
                    std::array::from_fn(|c| of(first.saturating_add(c)))
                };
                let [none, one, two] = site.values.map(term);
                Terms::new([none, one, two, [0.0; COLUMNS]])
            });
            add_to_people(&sites, &terms.collect::<Vec<Terms>>(), sums);
        }
    })?;
    Ok(finish_oadp_projection(&sums, loadings, people, alleles))
}

#[expect(
    clippy::too_many_lines,
    reason = "parallel per-sample OADP projection and summary aggregation"
)]
fn finish_oadp_projection(
    sums: &[Vec<[f64; COLUMNS]>],
    loadings: &PcaLoadings,
    people: usize,
    alleles: usize,
) -> Projection {
    let width = loadings.eigenvalues.len();
    let all = usize_to_f64(loadings.count);
    let singular_values: Vec<f64> = loadings
        .eigenvalues
        .iter()
        .map(|&ev| (ev.max(0.0) * all).sqrt())
        .collect();

    let per_person: Vec<_> = (0..people)
        .into_par_iter()
        .map(|person| {
            let row: Vec<f64> = sums
                .iter()
                .filter_map(|b| b.get(person))
                .flatten()
                .copied()
                .collect();
            let (along_raw, rest) = row.split_at_checked(width).unwrap_or_default();
            let (weights, rest) = rest.split_at_checked(width).unwrap_or_default();
            let [square, called, sum, ..] = *rest else {
                return (
                    0.0,
                    f64::NAN,
                    vec![f64::NAN; width],
                    vec![f64::NAN; width],
                    vec![1.0; width],
                    0_usize,
                    false,
                );
            };
            if called <= 0.0 {
                return (
                    0.0,
                    f64::NAN,
                    vec![f64::NAN; width],
                    vec![f64::NAN; width],
                    vec![1.0; width],
                    0_usize,
                    false,
                );
            }
            let along: Vec<f64> = along_raw
                .iter()
                .zip(weights)
                .map(|(&x, &w)| if w > 0.0 { x / w } else { 0.0 })
                .collect();
            let explained_sq: f64 = along.iter().map(|x| x * x).sum();
            let scaled_total_sq = square * (all / called);
            let resid_sq = (scaled_total_sq - explained_sq).max(0.0);
            let resid_norm = resid_sq.sqrt();
            let (scores, factors, limited) = oadp_project_one(&along, resid_norm, &singular_values);
            let left = (square / called - explained_sq / all).max(0.0);
            let more = left * (1.0 / called - 1.0 / all).max(0.0);
            let variances: Vec<f64> = factors
                .iter()
                .zip(&loadings.eigenvalues)
                .map(|(&f, &ev)| if ev > 0.0 { f * f * more / ev } else { 0.0 })
                .collect();
            (
                called / all,
                sum / called,
                scores,
                variances,
                factors,
                limited,
                true,
            )
        })
        .collect();

    let mut out = Projection {
        alleles,
        factors: vec![0.0; width],
        errors: vec![0.0; width],
        ..Projection::default()
    };
    let mut placed = 0_usize;
    let ref_people = usize_to_f64(loadings.people);
    for (called_frac, mean, scores, variances, factors, limited, is_placed) in per_person {
        out.called.push(called_frac);
        out.means.push(mean);
        out.scores.extend_from_slice(&scores);
        out.variances.extend_from_slice(&variances);
        out.limited = out.limited.saturating_add(limited);
        if is_placed {
            placed = placed.saturating_add(1);
            for ((f_sum, err_sum), (&f, &v)) in out
                .factors
                .iter_mut()
                .zip(&mut out.errors)
                .zip(factors.iter().zip(&variances))
            {
                *f_sum += f;
                *err_sum += v * ref_people;
            }
        }
    }
    let denom = usize_to_f64(placed.max(1));
    for f in &mut out.factors {
        *f /= denom;
    }
    for e in &mut out.errors {
        *e = (*e / denom).sqrt();
    }
    out
}

#[cfg(test)]
#[path = "analytics_pca_oadp_tests.rs"]
mod tests;
