//! Unit tests for OADP PCA reference projection.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;

#[test]
#[expect(
    clippy::many_single_char_names,
    clippy::cast_precision_loss,
    clippy::needless_range_loop,
    reason = "compact synthetic matrix test"
)]
fn oadp_reduces_high_dimensional_shrinkage_vs_naive_projection() {
    let n_ref = 20_usize;
    let m = 400_usize;
    let mut x_ref = vec![vec![0.0_f64; m]; n_ref];
    let mut rng_state = 0x1234_5678_9abc_def0_u64;
    let mut next_norm = || -> f64 {
        rng_state = rng_state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        let u1 = (f64::from(u32::try_from(rng_state >> 32).unwrap()) + 1.0) / 4_294_967_297.0;
        rng_state = rng_state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        let u2 = (f64::from(u32::try_from(rng_state >> 32).unwrap()) + 1.0) / 4_294_967_297.0;
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    };
    let signal: Vec<f64> = (0..m)
        .map(|j| if j % 2 == 0 { 0.6 } else { -0.6 })
        .collect();
    for i in 0..n_ref {
        let pop = if i < n_ref / 2 { 1.0 } else { -1.0 };
        for j in 0..m {
            x_ref[i][j] = pop * signal[j] + next_norm();
        }
    }
    let mut g = vec![0.0_f64; n_ref * n_ref];
    for i in 0..n_ref {
        for j in 0..n_ref {
            let dot: f64 = (0..m).map(|col| x_ref[i][col] * x_ref[j][col]).sum();
            g[i * n_ref + j] = dot / (m as f64);
        }
    }
    let (eigvals, u_all) = symmetric_jacobi_eigen(&g, n_ref);
    let k = 2;
    let s: Vec<f64> = (0..k).map(|c| (eigvals[c] * (m as f64)).sqrt()).collect();
    let mut v = vec![vec![0.0_f64; k]; m];
    for j in 0..m {
        for c in 0..k {
            let dot: f64 = (0..n_ref).map(|i| x_ref[i][j] * u_all[i * n_ref + c]).sum();
            v[j][c] = dot / s[c];
        }
    }
    let mean_ref_a: f64 = (0..n_ref / 2).map(|i| u_all[i * n_ref]).sum::<f64>()
        / f64::from(u32::try_from(n_ref / 2).unwrap());

    // Average over 60 independent out-of-sample Pop A targets to measure shrinkage bias cleanly.
    let n_targets = 60_usize;
    let mut sum_naive = 0.0_f64;
    let mut sum_oadp = 0.0_f64;
    let mut sum_factor = 0.0_f64;
    for _ in 0..n_targets {
        let target: Vec<f64> = (0..m).map(|j| signal[j] + next_norm()).collect();
        let along: Vec<f64> = (0..k)
            .map(|c| (0..m).map(|j| target[j] * v[j][c]).sum())
            .collect();
        let target_sq: f64 = target.iter().map(|x| x * x).sum();
        let along_sq: f64 = along.iter().map(|x| x * x).sum();
        let resid = (target_sq - along_sq).max(0.0).sqrt();

        let naive_pc1 = along[0] / s[0];
        let (oadp_scores, factors, _) = oadp_project_one(&along, resid, &s);
        sum_naive += naive_pc1;
        sum_oadp += oadp_scores[0];
        sum_factor += factors[0];
    }
    let denom = f64::from(u32::try_from(n_targets).unwrap());
    let mean_naive = sum_naive / denom;
    let mean_oadp = sum_oadp / denom;
    let mean_factor = sum_factor / denom;

    assert!(
        mean_factor > 1.05,
        "OADP should correct shrinkage: mean_factor={mean_factor:.4}"
    );
    assert!(
        (mean_oadp - mean_ref_a).abs() < (mean_naive - mean_ref_a).abs(),
        "OADP mean ({mean_oadp:.4}) should be closer to reference Pop A mean ({mean_ref_a:.4}) than naive mean ({mean_naive:.4})"
    );
}
