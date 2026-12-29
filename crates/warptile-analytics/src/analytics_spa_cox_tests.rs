#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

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
    // 5% covariate-correlated missingness + covariate-correlated genotype (`#51 A-B2`)
    // plus cubic Hermite CGF `< 1e-8` (`#51 A-H1`) and CGF variance ratio scaling (`#65 M3`).
    let n = 400_usize;
    let (mut time, mut event, mut cov) = (Vec::new(), Vec::new(), Vec::new());
    for i in 0..n {
        let x: f64 = if i < n / 2 { -1.0 } else { 1.0 };
        cov.push(Some(x));
        let t_ev = -hash01(i * 13 + 7).clamp(1e-4, 0.9999).ln() / (1.5 * x).exp();
        let t_cens = 0.8 + 1.2 * hash01(i * 17 + 19);
        time.push(Some(t_ev.min(t_cens)));
        event.push(Some(t_ev <= t_cens));
    }
    let model = CoxNullModel::fit(&time, &event, &[cov]).unwrap();
    for u in [-2.37, -0.41, 0.17, 1.83, 5.12] {
        let (k0, k1, k2) = model.cgf_table.eval(&model.active_m, model.m_var, u);
        let (e0, e1, e2) = fit::exact_emp_cgf(&model.active_m, model.m_var, u);
        assert!((k0 - e0).abs() < 1e-8 && (k1 - e1).abs() < 1e-7 && (k2 - e2).abs() < 1e-5);
    }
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
            .filter(|&s| hash01(rep * 997 + s * 31 + 3) < if s < n / 2 { 0.05 } else { 0.45 })
            .map(|s| (s, 1.0))
            .collect();
        if let Some(r) = model.test_site_carriers(&carriers, &excl) {
            z_sum += r.z;
            tested += 1;
            fp_01 += usize::from(r.p_value < 0.01);
        }
    }
    let mean_z = z_sum / (tested as f64);
    assert!(mean_z.abs() < 0.35, "biased mean Z={mean_z:.3} ({tested})");
    assert!(fp_01 <= 8, "cov-correlated missingness FP={fp_01}/{tested}");
}

#[test]
fn spacox_discrete_support_bound_and_lru_refit_cache() {
    // Support boundary test: when `v0 == 0.0` and `target` hits the discrete support maximum,
    // `empirical_tail` returns the exact log-space boundary probability instead of Gaussian fallback.
    let n = 100_usize;
    let time: Vec<Option<f64>> = (0..n)
        .map(|i| Some(if i < 5 { 1.0 } else { 10.0 }))
        .collect();
    let event: Vec<Option<bool>> = (0..n).map(|i| Some(i < 5)).collect();
    let model = CoxNullModel::fit(&time, &event, &[]).unwrap();
    let grouped = vec![(1.0_f64, 3.0_f64)];
    let max_bound = 3.0 * model.support.m_max;
    let p_at_bound = model.empirical_tail(&grouped, 0.0, 3.0 * model.m_var, max_bound, true);
    let expected = (5.0_f64 / 100.0).powi(3);
    assert!(
        (p_at_bound - expected).abs() < 1e-12,
        "got {p_at_bound}, expected {expected}"
    );
    let p_beyond = model.empirical_tail(&grouped, 0.0, 3.0 * model.m_var, max_bound + 0.5, true);
    assert!(
        (p_beyond - expected).abs() < 1e-12 && p_beyond > 0.0,
        "beyond-support tail should floor at discrete boundary mass {expected}, got {p_beyond}"
    );

    // Bounded LRU refit cache does not thrash on alternating WES missingness patterns.
    let mut cache = CoxRefitCache::with_model_bytes(1024);
    let mut builds = 0_usize;
    for _ in 0..5 {
        for pat in 0..8_usize {
            let key = vec![pat, pat + 100];
            let _ = cache.get_or_insert(key, |_| {
                builds += 1;
                Some(pat)
            });
        }
    }
    assert_eq!(builds, 8, "8 alternating patterns should build once each");
}
