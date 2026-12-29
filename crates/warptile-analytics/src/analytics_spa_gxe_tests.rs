#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use super::*;

fn box_muller(seed: usize) -> f64 {
    let u1 = (((seed as f64 + 1.0) * 12.9898).sin() * 43_758.545)
        .fract()
        .abs()
        .clamp(1e-4, 0.9999);
    let u2 = (((seed as f64 + 1.0) * 78.233).sin() * 19_191.321)
        .fract()
        .abs();
    (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}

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
    let res = interaction_ols(&g_r, &inter_r, &y_r, None, (n - 4) as f64).unwrap();
    assert!((res.beta_gxe - 1.2).abs() < 0.08, "{res:?}");
    assert!(res.p_gxe < 1e-10, "{res:?}");
}

#[test]
fn interaction_ols_rejects_high_leverage_doubletons_and_calibrates_null() {
    // Verify HC3 rejects doubletons (h_ii -> 1) instead of producing P < 5e-8 blowup,
    // and stays calibrated on null variants with 10 carriers via Welch-Satterthwaite df.
    let n = 400_usize;
    let env: Vec<Option<f64>> = (0..n)
        .map(|i| Some(if i % 2 == 0 { 1.0 } else { -1.0 }))
        .collect();
    let pheno: Vec<Option<f64>> = (0..n).map(|i| Some(box_muller(i + 500))).collect();
    let design = build_trait_env_design(n, &pheno, &[], &env).unwrap();

    for rep in 0..100_usize {
        let site = SiteGenotypes {
            known: true,
            uid: Some(AlleleUid::from_bytes([0; 64]).unwrap()),
            carriers: vec![
                (u32::try_from((rep * 2) % n).unwrap(), 1),
                (u32::try_from((rep * 2 + 1) % n).unwrap(), 1),
            ],
            ..SiteGenotypes::default()
        };
        let (_, _, res) = test_trait_interaction(&design, &site);
        assert!(res.is_none(), "doubleton rep {rep} should be rejected");
    }

    let mut tested = 0_usize;
    let mut fp_01 = 0_usize;
    let mut fp_extreme = 0_usize;
    for rep in 0..400_usize {
        let mut carriers = Vec::new();
        for k in 0..5_usize {
            let even = ((rep * 13 + k * 29) * 2) % n;
            let odd = (((rep * 17 + k * 31) * 2) + 1) % n;
            carriers.push((u32::try_from(even).unwrap(), 1));
            carriers.push((u32::try_from(odd).unwrap(), 1));
        }
        carriers.sort_unstable();
        carriers.dedup_by_key(|c| c.0);
        let site = SiteGenotypes {
            known: true,
            uid: Some(AlleleUid::from_bytes([0; 64]).unwrap()),
            carriers,
            ..SiteGenotypes::default()
        };
        if let (_, _, Some(res)) = test_trait_interaction(&design, &site) {
            tested += 1;
            if res.p_gxe < 0.01 {
                fp_01 += 1;
            }
            if res.p_gxe < 5e-8 {
                fp_extreme += 1;
            }
        }
    }
    assert!(tested >= 350, "tested={tested}");
    assert_eq!(fp_extreme, 0, "HC3 collapse produced extreme null hits");
    assert!(
        fp_01 <= 15,
        "null GxE FP at 0.01 too high: {fp_01}/{tested}"
    );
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
