//! Fast logistic CGF Saddlepoint Approximation (SPA), rank-m Woodbury missing-genotype
//! covariate updates, and `GxE` / 2-df genotypic association helpers.
//!
//! - **Partial-CGF Logistic SPA** (Dey et al. 2017; Zhou et al. 2018): for `|Z| > 2`, evaluates
//!   exact Bernoulli cumulant-generating-function terms over the `k` non-zero carriers in `O(k)`
//!   time and applies a normal CGF approximation over the remaining `N - k` subjects.
//! - **Woodbury Downdate**: when `m < K` subjects have missing genotypes, computes exact
//!   covariate-adjusted regression sums in `O(m^2 K + m^3 + T m^2)` using `(I_m - Q_M Q_M')^-1`
//!   instead of factoring a `K x K` matrix per site.
//! - **`GxE` Interaction**: OLS with Huber-White HC3 heteroskedasticity-consistent sandwich SEs.

use crate::analytics_firth::{Estimate, logistic, softplus};
use crate::analytics_linalg::{
    MAX_CORRELATION, MAX_INFLATION, cholesky, dot, solve_lower, solve_lower_transposed,
};
use crate::analytics_null::Null;
use crate::analytics_site_sums::SiteSums;
use crate::analytics_stats::{Slope, StudentT, chi_square_1_tail, slope_of};

/// Default `|Z|` threshold above which partial-CGF SPA replaces the Gaussian score test.
pub(crate) const SPA_Z_CUTOFF: f64 = 2.0;

/// Default SPA p-value threshold below which `warptile gwas --spa` escalates to exact Firth.
pub const DEFAULT_FIRTH_P_THRESHOLD: f64 = 0.01;

/// Maximum missing-subject count handled by the `m x m` Woodbury dual path.
pub(crate) const WOODBURY_MAX_M: usize = 64;

/// Output of a partial-CGF logistic saddlepoint test.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct SpaResult {
    /// Two-sided SPA p-value (or normal score p-value when `|Z| <= cutoff`).
    pub(crate) p_value: f64,
    /// Equivalent signed standard normal deviate `sign(score) * sqrt(F_chi2_1^-1(1 - p))`.
    pub(crate) z: f64,
    /// One-step log-OR estimate and SPA-calibrated SE (`|beta / z|`).
    pub(crate) estimate: Estimate,
    /// Variance inflation factor `score^2 / (z^2 * variance)` for SKAT / SKAT-O calibration.
    pub(crate) correction: f64,
    /// Whether SPA ran (`|Z| > cutoff` and converged).
    pub(crate) used_spa: bool,
}

/// Computes `z >= 0` such that `2 * Phi(-z) = p` to near machine precision down to `p ~ 1e-300`.
#[must_use]
pub(crate) fn inv_normal_two_sided(p: f64) -> f64 {
    if !p.is_finite() || p >= 1.0 {
        return 0.0;
    }
    if p <= 1e-308 {
        // Asymptotic bound for subnormal/underflowed probabilities.
        return 37.6;
    }
    let q = 0.5 * p;
    let mut z = if q > 1e-12 {
        acklam_upper(q)
    } else {
        // Asymptotic expansion: Phi(-z) ~ exp(-z^2/2) / (z * sqrt(2*pi)).
        let t = (-2.0 * (q * (2.0 * std::f64::consts::PI).sqrt()).ln()).sqrt();
        t - t.ln() / t
    };
    let ln_p = p.ln();
    let inv_sqrt_2pi = (2.0 / std::f64::consts::PI).sqrt();
    for _ in 0..8 {
        let tail = chi_square_1_tail(z * z);
        if tail <= 0.0 {
            z *= 0.95;
            continue;
        }
        let diff = tail.ln() - ln_p;
        if diff.abs() < 1e-13 {
            break;
        }
        // d/dz ln(erfc(z/sqrt(2))) = -sqrt(2/pi) * exp(-z^2/2) / erfc(z/sqrt(2)).
        let deriv = if z < 26.0 {
            -inv_sqrt_2pi * (-0.5 * z * z).exp() / tail
        } else {
            // Asymptotic Mills ratio avoids exp(-z^2/2) underflow for extreme tails.
            -(z + 1.0 / z - 2.0 / (z * z * z))
        };
        if deriv == 0.0 || !deriv.is_finite() {
            break;
        }
        let step = (diff / deriv).clamp(-2.0, 2.0);
        z = (z - step).max(0.0);
    }
    z
}

/// Acklam rational approximation to `Phi^-1(1 - q)` for `0 < q <= 0.5`.
fn acklam_upper(q: f64) -> f64 {
    const A: [f64; 6] = [
        -3.969_683_028_665_376e1,
        2.209_460_984_245_205e2,
        -2.759_285_104_469_687e2,
        1.383_577_518_672_69e2,
        -3.066_479_806_614_716e1,
        2.506_628_277_459_239,
    ];
    const B: [f64; 5] = [
        -5.447_609_879_822_406e1,
        1.615_858_368_580_409e2,
        -1.556_989_798_598_866e2,
        6.680_131_188_771_972e1,
        -1.328_068_155_288_572e1,
    ];
    const C: [f64; 6] = [
        -7.784_894_002_430_293e-3,
        -3.223_964_580_411_365e-1,
        -2.400_758_277_161_838,
        -2.549_732_539_343_734,
        4.374_664_141_464_968,
        2.938_163_982_698_783,
    ];
    const D: [f64; 4] = [
        7.784_695_709_041_462e-3,
        3.224_671_290_700_398e-1,
        2.445_134_137_142_996,
        3.754_408_661_907_416,
    ];
    const P_LOW: f64 = 0.02425;
    if q < P_LOW {
        let r = (-2.0 * q.ln()).sqrt();
        let num = ((((C[0] * r + C[1]) * r + C[2]) * r + C[3]) * r + C[4]) * r + C[5];
        let den = (((D[0] * r + D[1]) * r + D[2]) * r + D[3]) * r + 1.0;
        -(num / den)
    } else {
        let u = 0.5 - q;
        let r = u * u;
        let num = (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * u;
        let den = ((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0;
        num / den
    }
}

/// Evaluates partial-CGF logistic SPA on a score test result.
///
/// `carriers` holds `(subject_index, coded_dosage_diff)` for subjects whose dosage differs from
/// `common` (usually `0.0`). Works identically for independent and `--related` mixed models (using
/// SAIGE variance-ratio scaling when `null.relatives.is_some()`).
pub(crate) fn logistic_spa(
    null: &Null,
    rows: &[f64],
    carriers: &[(usize, f64)],
    score: f64,
    variance: f64,
    explained: &[f64],
    z_cutoff: f64,
) -> Option<SpaResult> {
    logistic_spa_shifted(
        null, rows, carriers, score, variance, explained, z_cutoff, None,
    )
}

/// Like [`logistic_spa`], with an optional `(lower, eta_step)` from [`crate::analytics_close::Close`]
/// so missing-genotype sites run `O(k)` SPA without allocating or refitting `null_without` (`#79`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn logistic_spa_shifted(
    null: &Null,
    rows: &[f64],
    carriers: &[(usize, f64)],
    score: f64,
    variance: f64,
    explained: &[f64],
    z_cutoff: f64,
    close_shift: Option<(&[Vec<f64>], &[f64])>,
) -> Option<SpaResult> {
    if !score.is_finite() || !variance.is_finite() || variance <= 0.0 {
        return None;
    }
    let z_score = score / variance.sqrt();
    let beta = score / variance;
    let normal_p = chi_square_1_tail(z_score * z_score);
    if z_score.abs() <= z_cutoff {
        return Some(SpaResult {
            p_value: normal_p,
            z: z_score,
            estimate: Estimate {
                beta,
                se: variance.sqrt().recip(),
                z: z_score,
            },
            correction: 1.0,
            used_spa: false,
        });
    }

    // Resolve independent Bernoulli variance and covariate projection gamma = (X' W X)^-1 X' W g.
    let (v_ind, s_eff, gamma) = if null.relatives.is_some() {
        let ind = null.project_without_relatives(carriers, rows)?;
        let v_ind = ind.left();
        if !v_ind.is_finite() || v_ind <= 0.0 {
            return None;
        }
        let ratio = variance / v_ind;
        if !ratio.is_finite() || ratio <= 0.0 {
            return None;
        }
        let gamma = solve_lower_transposed(&null.lower, &ind.explained);
        (v_ind, score / ratio.sqrt(), gamma)
    } else {
        let lower = close_shift.map_or(null.lower.as_slice(), |(l, _)| l);
        let gamma = solve_lower_transposed(lower, explained);
        (variance, score, gamma)
    };

    let width = null.coefficients.len();
    let eta_step = close_shift.map(|(_, step)| step);
    let mut terms: Vec<(f64, f64, f64)> = Vec::with_capacity(carriers.len());
    let mut v1 = 0.0_f64;
    for &(s, dosage) in carriers {
        let eta_base = *null.eta.get(s)?;
        if eta_base.is_nan() {
            continue;
        }
        let start = s.checked_mul(width)?;
        let row = rows.get(start..start.checked_add(width)?)?;
        let (eta, mu, weight) = if let Some(step) = eta_step {
            let e = eta_base + dot(row, step);
            let m = logistic(e);
            (e, m, m * (1.0 - m))
        } else {
            let w = *null.weight.get(s)?;
            (eta_base, logistic(eta_base), w)
        };
        if weight <= 0.0 {
            continue;
        }
        let g_tilde = dosage - dot(row, &gamma);
        if g_tilde == 0.0 {
            continue;
        }
        v1 += weight * g_tilde * g_tilde;
        terms.push((eta, mu, g_tilde));
    }
    if terms.is_empty() {
        return None;
    }
    let v0 = (v_ind - v1).max(0.0);
    let abs_s = s_eff.abs();
    let upper = saddlepoint_tail(&terms, v0, v_ind, abs_s, true);
    let lower = saddlepoint_tail(&terms, v0, v_ind, -abs_s, false);
    let p_value = (upper + lower).clamp(0.0, 1.0);
    let z_mag = inv_normal_two_sided(p_value);
    let z = z_mag.copysign(score);
    let se = if z_mag > 0.0 {
        (beta / z_mag).abs()
    } else {
        variance.sqrt().recip()
    };
    let correction = if z_mag > 0.0 && score != 0.0 {
        (score * score) / (z_mag * z_mag * variance)
    } else {
        1.0
    };
    Some(SpaResult {
        p_value,
        z,
        estimate: Estimate { beta, se, z },
        correction,
        used_spa: true,
    })
}

/// Evaluates `(K(zeta), K'(zeta), K''(zeta))` for the partial-sum Bernoulli + normal CGF.
#[inline]
fn eval_partial_cgf(terms: &[(f64, f64, f64)], v0: f64, zeta: f64) -> (f64, f64, f64) {
    let mut k = 0.5 * v0 * zeta * zeta;
    let mut k1 = v0 * zeta;
    let mut k2 = v0;
    for &(eta, mu, g) in terms {
        let delta = zeta * g;
        let eta_new = eta + delta;
        let mu_new = logistic(eta_new);
        k += softplus(eta_new) - softplus(eta) - delta * mu;
        k1 += g * (mu_new - mu);
        k2 += g * g * mu_new * (1.0 - mu_new);
    }
    (k, k1, k2)
}

/// Computes the one-sided Lugannani-Rice saddlepoint tail `P(T >= target)` (when `upper` is true)
/// or `P(T <= target)` (when `upper` is false).
pub(crate) fn saddlepoint_tail(
    terms: &[(f64, f64, f64)],
    v0: f64,
    v_total: f64,
    target: f64,
    upper: bool,
) -> f64 {
    let normal_fallback = || {
        let z = target.abs() / v_total.sqrt();
        0.5 * chi_square_1_tail(z * z)
    };
    // When v0 == 0, check whether target lies outside the exact discrete support of T.
    if v0 == 0.0 {
        let bound: f64 = if upper {
            terms.iter().map(|&(_, mu, g)| g.max(0.0) - mu * g).sum()
        } else {
            terms.iter().map(|&(_, mu, g)| g.min(0.0) - mu * g).sum()
        };
        if (upper && target >= bound - 1e-12 * bound.abs().max(1.0))
            || (!upper && target <= bound + 1e-12 * bound.abs().max(1.0))
        {
            return 0.0;
        }
    }

    let Some(zeta) = solve_saddlepoint(
        |z| eval_partial_cgf(terms, v0, z),
        target,
        target / v_total,
        upper,
    ) else {
        return normal_fallback();
    };
    let (k, _, k2) = eval_partial_cgf(terms, v0, zeta);
    lugannani_rice(zeta, target, k, k2, upper).unwrap_or_else(normal_fallback)
}

/// Safeguarded Newton-bisection root finder for `K'(zeta) = target` where `K'` is strictly
/// increasing and `K'(0) = 0`.
pub(crate) fn solve_saddlepoint(
    cgf: impl Fn(f64) -> (f64, f64, f64),
    target: f64,
    initial: f64,
    upper: bool,
) -> Option<f64> {
    let mut lo = if upper { 0.0 } else { initial.min(-1e-3) };
    let mut hi = if upper { initial.max(1e-3) } else { 0.0 };
    if upper {
        for _ in 0..80 {
            let (_, k1, _) = cgf(hi);
            if !k1.is_finite() {
                return None;
            }
            if k1 >= target {
                break;
            }
            lo = hi;
            hi *= 2.0;
            if hi > 1e8 {
                return None;
            }
        }
        if cgf(hi).1 < target {
            return None;
        }
    } else {
        for _ in 0..80 {
            let (_, k1, _) = cgf(lo);
            if !k1.is_finite() {
                return None;
            }
            if k1 <= target {
                break;
            }
            hi = lo;
            lo *= 2.0;
            if lo < -1e8 {
                return None;
            }
        }
        if cgf(lo).1 > target {
            return None;
        }
    }

    let mut zeta = initial.clamp(lo, hi);
    let tol = 1e-10 * (1.0 + target.abs());
    for _ in 0..80 {
        let (_, k1, k2) = cgf(zeta);
        let diff = k1 - target;
        if diff.abs() <= tol {
            return Some(zeta);
        }
        if diff < 0.0 {
            lo = zeta;
        } else {
            hi = zeta;
        }
        if (hi - lo) <= 1e-12 * (1.0 + zeta.abs()) {
            return Some(f64::midpoint(lo, hi));
        }
        let next = if k2 > 0.0 && k2.is_finite() {
            zeta - diff / k2
        } else {
            f64::midpoint(lo, hi)
        };
        zeta = if next > lo && next < hi {
            next
        } else {
            f64::midpoint(lo, hi)
        };
    }
    Some(f64::midpoint(lo, hi))
}

/// Evaluates the Lugannani-Rice one-sided tail probability from `(zeta, target, K(zeta), K''(zeta))`.
pub(crate) fn lugannani_rice(zeta: f64, target: f64, k: f64, k2: f64, upper: bool) -> Option<f64> {
    let arg = 2.0 * zeta.mul_add(target, -k);
    if !arg.is_finite() || arg <= 0.0 || !k2.is_finite() || k2 <= 0.0 {
        return None;
    }
    let w = arg.sqrt().copysign(zeta);
    let v = zeta * k2.sqrt();
    if w.abs() < 1e-8 {
        return None;
    }
    let ratio = v / w;
    if !ratio.is_finite() || ratio <= 0.0 {
        return None;
    }
    let z_star = w + ratio.ln() / w;
    if !z_star.is_finite() {
        return None;
    }
    let half = 0.5 * chi_square_1_tail(z_star * z_star);
    let tail = if upper {
        if z_star >= 0.0 { half } else { 1.0 - half }
    } else if z_star <= 0.0 {
        half
    } else {
        1.0 - half
    };
    Some(tail.clamp(0.0, 1.0))
}

/// Exact rank-`m` Sherman-Morrison-Woodbury downdate for linear regression with covariates when
/// `1 <= m < rank` and `m <= WOODBURY_MAX_M`.
///
/// Computes exact regression slopes in `O(m^2 K + m^3 + T m^2)` using `(I_m - Q_M Q_M')^-1`,
/// returning `None` if conditioning or collinearity bounds require the `K x K` fallback.
pub(crate) fn woodbury_downdate(
    sums: &SiteSums,
    residual_squares: &[f64],
    removed: &[(&[f64], &[f64])],
    max_full_vif: f64,
    min_remaining: f64,
    df: f64,
) -> Option<Vec<Option<Slope>>> {
    let onto_basis = &sums.onto_basis;
    let m = removed.len();
    let k = onto_basis.len();
    if m == 0 || m >= k || m > WOODBURY_MAX_M {
        return None;
    }
    let mut s_mat: Vec<Vec<f64>> = Vec::with_capacity(m);
    let mut h_sum = 0.0_f64;
    for (i, (qi, _)) in removed.iter().enumerate() {
        let mut row = Vec::with_capacity(i.saturating_add(1));
        for (qj, _) in removed.iter().take(i) {
            row.push(-dot(qi, qj));
        }
        let hii = dot(qi, qi);
        h_sum += hii;
        row.push(1.0 - hii);
        s_mat.push(row);
    }
    if h_sum >= 0.5 {
        return None;
    }
    let l_s = cholesky(&s_mat, min_remaining)?;
    let qm_u: Vec<f64> = removed.iter().map(|(qi, _)| dot(qi, onto_basis)).collect();
    let solved_u = solve_lower(&l_s, &qm_u);
    let n_rem = crate::analytics::usize_to_f64(sums.n);
    let total = sums.xx - sums.x * sums.x / n_rem;
    let left = sums.xx - dot(onto_basis, onto_basis) - dot(&solved_u, &solved_u);
    if !left.is_finite() || left <= 0.0 || !total.is_finite() || total <= 0.0 {
        return None;
    }
    let g_vif = total / left;
    let r2 = 1.0 - left / total;
    if g_vif >= MAX_INFLATION
        || r2 >= MAX_CORRELATION * MAX_CORRELATION
        || max_full_vif / (1.0 - h_sum) * g_vif >= MAX_INFLATION
    {
        return None;
    }
    let residuals = StudentT::new(df);
    let mut out = Vec::with_capacity(residual_squares.len());
    let mut e_m = vec![0.0_f64; m];
    for (t, (&yy, &xy)) in residual_squares.iter().zip(&sums.by_trait).enumerate() {
        if yy <= 0.0 {
            out.push(None);
            continue;
        }
        for (slot, (_, res)) in e_m.iter_mut().zip(removed) {
            *slot = res.get(t).copied().unwrap_or(0.0);
        }
        let a_t = solve_lower(&l_s, &e_m);
        let left_y = yy - dot(&a_t, &a_t);
        if left_y < min_remaining * yy {
            return None;
        }
        out.push(Some(slope_of(
            left,
            xy + dot(&a_t, &solved_u),
            left_y,
            &residuals,
        )));
    }
    Some(out)
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]
mod tests {
    use super::*;
    use crate::analytics_null::taking_part;

    #[test]
    fn inverse_normal_matches_chi_square_tail_across_range() {
        for p in [0.5, 0.05, 1e-3, 1e-8, 1e-20, 1e-50, 1e-150, 1e-280] {
            let z = inv_normal_two_sided(p);
            let back = chi_square_1_tail(z * z);
            assert!(
                (back.ln() - p.ln()).abs() < 1e-8,
                "p={p:e}, z={z}, back={back:e}"
            );
        }
    }

    #[test]
    fn spa_matches_exact_bernoulli_tail_under_extreme_imbalance() {
        // 1:100 ratio (20 cases, 2000 controls), 15 carriers, 3 cases -> exact binomial ~4.94e-4.
        let (n, cases) = (2_020_usize, 20_usize);
        let mut y = vec![0.0_f64; n];
        y[..cases].fill(1.0);
        let rows = vec![1.0_f64; n];
        let null = Null::fit(&y, &rows, None, &[0.0], &taking_part(&y, &[])).unwrap();
        let carriers: Vec<(usize, f64)> =
            (0..3).chain(cases..cases + 12).map(|s| (s, 1.0)).collect();
        let proj = null.project(&carriers, &rows).unwrap();
        let var = proj.variance().unwrap();
        let spa = logistic_spa(
            &null,
            &rows,
            &carriers,
            proj.score,
            var,
            &proj.explained,
            2.0,
        )
        .unwrap();
        assert!(spa.used_spa);
        assert!(chi_square_1_tail(proj.score * proj.score / var) < 1e-8);
        assert!(
            spa.p_value > 1e-4 && spa.p_value < 2e-3,
            "p={:e}",
            spa.p_value
        );
        assert!(spa.correction > 2.0, "correction={}", spa.correction);
    }

    #[test]
    fn woodbury_downdate_matches_full_refit_to_machine_precision() {
        let (n, k, rank) = (200_usize, 8_usize, 9_usize);
        let mut cols: Vec<Vec<f64>> = vec![vec![1.0 / (n as f64).sqrt(); n]];
        for c in 0..k {
            let mut v: Vec<f64> = (0..n)
                .map(|i| (((i * 7 + c * 31 + 1) as f64) * 1.2345).sin())
                .collect();
            for b in &cols {
                let p = dot(&v, b);
                v.iter_mut().zip(b).for_each(|(vi, &bi)| *vi -= p * bi);
            }
            let norm = dot(&v, &v).sqrt();
            cols.push(v.into_iter().map(|vi| vi / norm).collect());
        }
        let missing = [7_usize, 53, 141];
        let geno: Vec<f64> = (0..n)
            .map(|i| f64::from(u8::from(i % 5 == 0 && !missing.contains(&i))))
            .collect();
        let mut resid: Vec<f64> = (0..n)
            .map(|i| 0.5 * geno[i] + (((i * 19 + 3) as f64) * 0.777).cos())
            .collect();
        for b in &cols {
            let p = dot(&resid, b);
            resid.iter_mut().zip(b).for_each(|(ei, &bi)| *ei -= p * bi);
        }
        let onto_basis: Vec<f64> = cols.iter().map(|b| dot(b, &geno)).collect();
        let (xx, x_sum, yy, xy) = (
            dot(&geno, &geno),
            geno.iter().sum(),
            dot(&resid, &resid),
            dot(&geno, &resid),
        );
        let q_rows: Vec<Vec<f64>> = (0..n)
            .map(|i| (0..rank).map(|c| cols[c][i]).collect())
            .collect();
        let e_rows: Vec<[f64; 1]> = (0..n).map(|i| [resid[i]]).collect();
        let removed: Vec<(&[f64], &[f64])> = missing
            .iter()
            .map(|&m| (q_rows[m].as_slice(), e_rows[m].as_slice()))
            .collect();
        let df = (n - missing.len() - k - 2) as f64;
        let t_dist = StudentT::new(df);
        let sums = SiteSums {
            n: n - missing.len(),
            x: x_sum,
            xx,
            onto_basis: onto_basis.clone(),
            by_trait: vec![xy],
        };
        let fast = woodbury_downdate(&sums, &[yy], &removed, 1.5, 1e-6, df).unwrap()[0].unwrap();

        // Compare against K x K Gram Cholesky downdate (exact reference).
        let mut gram: Vec<Vec<f64>> = (0..rank)
            .map(|i| [vec![0.0; i], vec![1.0]].concat())
            .collect();
        for (q, _) in &removed {
            for (row, &a) in gram.iter_mut().zip(*q) {
                for (sum, &b) in row.iter_mut().zip(*q) {
                    *sum -= a * b;
                }
            }
        }
        let l_k = cholesky(&gram, 1e-6).unwrap();
        let u_k = solve_lower(&l_k, &onto_basis);
        let (mut along, mut left_y) = (vec![0.0; rank], yy);
        for (q, er) in &removed {
            left_y -= er[0] * er[0];
            for (a, &qi) in along.iter_mut().zip(*q) {
                *a -= er[0] * qi;
            }
        }
        let along_k = solve_lower(&l_k, &along);
        let ref_slope = slope_of(
            xx - dot(&u_k, &u_k),
            xy - dot(&along_k, &u_k),
            left_y - dot(&along_k, &along_k),
            &t_dist,
        );
        assert!(
            (fast.beta - ref_slope.beta).abs() < 1e-12
                && (fast.se - ref_slope.se).abs() < 1e-12
                && (fast.p - ref_slope.p).abs() < 1e-12
        );
    }
}
