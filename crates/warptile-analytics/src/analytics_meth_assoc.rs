//! Methylation-as-outcome FWL OLS association (`beta` / `M-value ~ trait + covars`) with exact
//! HC3 heteroskedasticity-consistent standard errors and genomic inflation (`lambda_GC`).

use serde::{Deserialize, Serialize};
use warptile_core::GlobalSubjectId;

use crate::analytics::{u64_to_f64, usize_to_f64};
use crate::analytics_linalg::{dot, is_explained, orthogonalise};
use crate::analytics_stats::StudentT;

/// Median of a 1-df chi-square distribution (`F^{-1}_{chi2(1)}(0.5)`).
const CHI2_1_MEDIAN: f64 = 0.454_936_423_119_572;
/// Pseudocount added to `k` and `n - k` for finite M-values (`log2((k + 0.5) / (n - k + 0.5))`).
const M_VALUE_ALPHA: f64 = 0.5;

/// Outcome transformation for `warptile meth assoc`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum MethAssocScale {
    /// Raw methylation proportion `beta = k / n` in `[0, 1]`.
    #[default]
    Beta,
    /// Logit-like M-value `log2((k + 0.5) / (n - k + 0.5))`.
    MValue,
}

impl MethAssocScale {
    /// Transforms `(valid_cov, mod_count)` into the regression outcome `y`.
    #[must_use]
    pub fn transform(self, valid_cov: u64, mod_count: u64) -> f64 {
        let n = u64_to_f64(valid_cov);
        let k = u64_to_f64(mod_count.min(valid_cov));
        match self {
            Self::Beta => {
                if valid_cov == 0 {
                    f64::NAN
                } else {
                    k / n
                }
            }
            Self::MValue => ((k + M_VALUE_ALPHA) / ((n - k) + M_VALUE_ALPHA)).log2(),
        }
    }

    /// Canonical label for output metadata.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Beta => "beta",
            Self::MValue => "m-value",
        }
    }
}

/// Aggregated `(valid_cov, mod_count)` observation for one subject in a tested region or site.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MethSubjectCounts {
    pub subject_id: GlobalSubjectId,
    pub n_cpg: u32,
    pub valid_cov: u64,
    pub mod_count: u64,
}

/// Configuration for [`run_meth_assoc`].
#[derive(Debug, Clone, Copy)]
pub struct MethAssocOptions {
    pub scale: MethAssocScale,
    /// Minimum subjects with non-missing `(y, trait, covars)` required to test a locus/region.
    pub min_subjects: usize,
}

impl Default for MethAssocOptions {
    fn default() -> Self {
        Self {
            scale: MethAssocScale::Beta,
            min_subjects: 4,
        }
    }
}

/// Result row for one tested methylation region or `CpG` site.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MethAssocRow {
    pub name: String,
    pub contig: String,
    pub start_0based: u32,
    pub end_0based_excl: u32,
    pub n_subjects: u32,
    pub mean_cpg: f64,
    pub mean_beta: f64,
    pub effect: f64,
    pub se_hc3: f64,
    pub t_stat: f64,
    pub p_value: f64,
}

/// Full association report including genomic inflation factor `lambda_gc`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MethAssocReport {
    pub rows: Vec<MethAssocRow>,
    pub lambda_gc: Option<f64>,
}

/// One FWL OLS + HC3 regression fit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FwlHc3Fit {
    pub beta: f64,
    pub se_hc3: f64,
    pub t_stat: f64,
    pub p_value: f64,
}

/// Fits `y ~ 1 + trait + covariates` via Frisch-Waugh-Lovell orthonormalization with exact
/// MacKinnon-White HC3 heteroskedasticity-consistent standard errors.
///
/// `covariates` is a slice of covariate columns, each of length `y.len()`.
/// Returns `None` when degrees of freedom `< 1`, `trait` is collinear with `[1, covariates]`, these
/// leave no variance of `y`,
/// or a leverage point has `1 - h_ii <= 1e-8`.
#[must_use]
pub fn fwl_ols_hc3(y: &[f64], trait_vals: &[f64], covariates: &[&[f64]]) -> Option<FwlHc3Fit> {
    let n = y.len();
    if n != trait_vals.len() || n < 3 {
        return None;
    }
    if covariates.iter().any(|c| c.len() != n) {
        return None;
    }
    let n_f = usize_to_f64(n);
    let inv_sqrt_n = 1.0 / n_f.sqrt();

    // Build orthonormal basis `Q_Z` for `[1, covariates]` (dropping collinear covariate columns).
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(covariates.len().saturating_add(1));
    basis.push(vec![inv_sqrt_n; n]);
    for col in covariates {
        let mean = col.iter().sum::<f64>() / n_f;
        let mut q: Vec<f64> = col.iter().map(|&v| v - mean).collect();
        let total = dot(&q, &q);
        if !total.is_finite() || total <= 0.0 {
            continue;
        }
        orthogonalise(&mut q, &basis);
        let norm = dot(&q, &q).sqrt();
        if !norm.is_finite() || norm <= 1e-7 * total.sqrt() {
            continue;
        }
        for v in &mut q {
            *v /= norm;
        }
        basis.push(q);
    }

    let p_full = basis.len().saturating_add(1);
    if n <= p_full {
        return None;
    }
    let df = usize_to_f64(n.saturating_sub(p_full));

    // Residualize `x` (trait) and `y` (methylation) against `Q_Z`.
    let x_mean = trait_vals.iter().sum::<f64>() / n_f;
    let mut x_tilde: Vec<f64> = trait_vals.iter().map(|&v| v - x_mean).collect();
    let x_total = dot(&x_tilde, &x_tilde);
    if !x_total.is_finite() || x_total <= 0.0 {
        return None;
    }
    orthogonalise(&mut x_tilde, &basis);
    let sxx = dot(&x_tilde, &x_tilde);
    if !sxx.is_finite() || sxx <= 1e-12 * x_total {
        return None;
    }

    let mut y_tilde = y.to_vec();
    orthogonalise(&mut y_tilde, &basis);
    if is_explained(dot(&y_tilde, &y_tilde), y.iter().copied()) {
        return None;
    }
    let sxy = dot(&x_tilde, &y_tilde);
    let beta = sxy / sxx;
    if !beta.is_finite() {
        return None;
    }

    // Full-model residuals `e = y_tilde - beta * x_tilde` and exact leverages `h_ii`.
    // Because `Q_X = [Q_Z, x_tilde / sqrt(sxx)]` is orthonormal, `h_ii = sum_j Q_Z[j][i]^2 + x_tilde[i]^2 / sxx`.
    let mut hc3_num = 0.0_f64;
    for i in 0..n {
        let xt = x_tilde.get(i).copied().unwrap_or(0.0);
        let yt = y_tilde.get(i).copied().unwrap_or(0.0);
        let resid = beta.mul_add(-xt, yt);
        let mut h_ii = (xt * xt) / sxx;
        for q in &basis {
            let qi = q.get(i).copied().unwrap_or(0.0);
            h_ii += qi * qi;
        }
        let one_minus_h = 1.0 - h_ii;
        if one_minus_h <= 1e-8 {
            return None;
        }
        let adj = resid / one_minus_h;
        hc3_num += xt * xt * adj * adj;
    }

    let var_hc3 = hc3_num / (sxx * sxx);
    if !var_hc3.is_finite() || var_hc3 <= 0.0 {
        return None;
    }
    let se_hc3 = var_hc3.sqrt();
    let t_stat = beta / se_hc3;
    let p_value = StudentT::new(df).two_sided_p(t_stat);
    Some(FwlHc3Fit {
        beta,
        se_hc3,
        t_stat,
        p_value,
    })
}

/// Runs FWL OLS + HC3 association across a slice of named loci/regions.
///
/// `trait_by_subject` and `covar_by_subject` map `GlobalSubjectId` -> trait / covariate values
/// (aligned to the same covariate order).
#[must_use]
pub fn run_meth_assoc(
    loci: &[(String, String, u32, u32, Vec<MethSubjectCounts>)],
    trait_by_subject: &std::collections::BTreeMap<GlobalSubjectId, f64>,
    covars_by_subject: &std::collections::BTreeMap<GlobalSubjectId, Vec<f64>>,
    n_covars: usize,
    opts: MethAssocOptions,
) -> MethAssocReport {
    let mut rows = Vec::with_capacity(loci.len());
    let mut p_values = Vec::with_capacity(loci.len());

    for (name, contig, start_0based, end_0based_excl, obs) in loci {
        let mut y_vals = Vec::with_capacity(obs.len());
        let mut x_vals = Vec::with_capacity(obs.len());
        let mut cov_cols: Vec<Vec<f64>> = (0..n_covars)
            .map(|_| Vec::with_capacity(obs.len()))
            .collect();
        let mut beta_sum = 0.0_f64;
        let mut cpg_sum = 0_u64;

        for c in obs {
            if c.valid_cov == 0 {
                continue;
            }
            let Some(&x) = trait_by_subject.get(&c.subject_id) else {
                continue;
            };
            if !x.is_finite() {
                continue;
            }
            let cov_row = if n_covars > 0 {
                let Some(row) = covars_by_subject.get(&c.subject_id) else {
                    continue;
                };
                if row.len() != n_covars || row.iter().any(|v| !v.is_finite()) {
                    continue;
                }
                Some(row)
            } else {
                None
            };
            let y = opts.scale.transform(c.valid_cov, c.mod_count);
            if !y.is_finite() {
                continue;
            }
            y_vals.push(y);
            x_vals.push(x);
            if let Some(row) = cov_row {
                for (dst, &v) in cov_cols.iter_mut().zip(row) {
                    dst.push(v);
                }
            }
            beta_sum += u64_to_f64(c.mod_count.min(c.valid_cov)) / u64_to_f64(c.valid_cov);
            cpg_sum = cpg_sum.saturating_add(u64::from(c.n_cpg));
        }

        if y_vals.len() < opts.min_subjects {
            continue;
        }
        let cov_slices: Vec<&[f64]> = cov_cols.iter().map(Vec::as_slice).collect();
        let Some(fit) = fwl_ols_hc3(&y_vals, &x_vals, &cov_slices) else {
            continue;
        };
        let n_sub = u32::try_from(y_vals.len()).unwrap_or(u32::MAX);
        let denom = usize_to_f64(y_vals.len());
        p_values.push(fit.p_value);
        rows.push(MethAssocRow {
            name: name.clone(),
            contig: contig.clone(),
            start_0based: *start_0based,
            end_0based_excl: *end_0based_excl,
            n_subjects: n_sub,
            mean_cpg: u64_to_f64(cpg_sum) / denom,
            mean_beta: beta_sum / denom,
            effect: fit.beta,
            se_hc3: fit.se_hc3,
            t_stat: fit.t_stat,
            p_value: fit.p_value,
        });
    }

    let lambda_gc = compute_lambda_gc(&p_values);
    MethAssocReport { rows, lambda_gc }
}

/// Computes the genomic inflation factor `lambda_GC = median(chi2_1) / 0.454936423119572` from
/// two-sided p-values. Returns `None` if no finite p-values are supplied.
#[must_use]
pub fn compute_lambda_gc(p_values: &[f64]) -> Option<f64> {
    let mut chi2s: Vec<f64> = p_values
        .iter()
        .copied()
        .filter(|p| p.is_finite() && *p > 0.0 && *p <= 1.0)
        .map(|p| {
            let z = inv_normal_cdf_upper_half(p * 0.5);
            z * z
        })
        .collect();
    if chi2s.is_empty() {
        return None;
    }
    chi2s.sort_by(f64::total_cmp);
    let mid = chi2s.len() / 2;
    let median = if chi2s.len().is_multiple_of(2) {
        let a = chi2s.get(mid.saturating_sub(1)).copied().unwrap_or(0.0);
        let b = chi2s.get(mid).copied().unwrap_or(0.0);
        f64::midpoint(a, b)
    } else {
        chi2s.get(mid).copied().unwrap_or(0.0)
    };
    Some(median / CHI2_1_MEDIAN)
}

/// Rational approximation (Acklam) to `Phi^{-1}(1 - q)` for `q in (0, 0.5]`.
fn inv_normal_cdf_upper_half(q: f64) -> f64 {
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
    let p = q.clamp(1e-300, 0.5);

    if p < 0.02425 {
        let r = (-2.0 * p.ln()).sqrt();
        let num = ((((C[0] * r + C[1]) * r + C[2]) * r + C[3]) * r + C[4]) * r + C[5];
        let den = (((D[0] * r + D[1]) * r + D[2]) * r + D[3]) * r + 1.0;
        -(num / den)
    } else {
        let r = p - 0.5;
        let s = r * r;
        let num = (((((A[0] * s + A[1]) * s + A[2]) * s + A[3]) * s + A[4]) * s + A[5]) * r;
        let den = ((((B[0] * s + B[1]) * s + B[2]) * s + B[3]) * s + B[4]) * s + 1.0;
        -(num / den)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn fwl_ols_hc3_recovers_exact_slope_and_robust_se() {
        // y = 0.2 + 0.3 * x + 0.1 * c + noise
        let x = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let c = [1.0, 2.0, 3.0, 4.0, 1.0, 2.0, 3.0, 4.0];
        let noise = [0.01, -0.01, 0.01, -0.01, 0.02, -0.02, 0.02, -0.02];
        let y: Vec<f64> = (0..8)
            .map(|i| 0.2 + 0.3 * x[i] + 0.1 * c[i] + noise[i])
            .collect();
        let fit = fwl_ols_hc3(&y, &x, &[&c]).unwrap();
        assert!((fit.beta - 0.3).abs() < 1e-10, "beta={}", fit.beta);
        assert!(fit.se_hc3 > 0.0 && fit.se_hc3 < 0.05, "se={}", fit.se_hc3);
        assert!(fit.p_value < 1e-4, "p={}", fit.p_value);
    }

    #[test]
    fn an_outcome_without_variance_left_is_not_tested() {
        let x = [0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0];
        let c = [
            41.3, 52.7, 38.1, 66.9, 45.2, 71.4, 59.8, 33.6, 48.5, 62.1, 55.7,
        ];
        for constant in [0.0, 0.3, 0.7, 1.0] {
            assert_eq!(fwl_ols_hc3(&[constant; 11], &x, &[&c]), None, "{constant}");
        }
        let explained = c.map(|c| 0.01f64.mul_add(c, 0.1));
        assert_eq!(fwl_ols_hc3(&explained, &x, &[&c]), None);
    }

    #[test]
    fn lambda_gc_is_unity_for_uniform_p_values() {
        let uniform_p: Vec<f64> = (1..=999).map(|i| f64::from(i) / 1000.0).collect();
        let lgc = compute_lambda_gc(&uniform_p).unwrap();
        assert!((lgc - 1.0).abs() < 0.01, "lambda_gc={lgc}");
    }
}
