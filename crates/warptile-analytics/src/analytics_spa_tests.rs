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
    let carriers: Vec<(usize, f64)> = (0..3).chain(cases..cases + 12).map(|s| (s, 1.0)).collect();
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

#[test]
fn saddlepoint_tail_returns_exact_discrete_boundary_probability() {
    // 4 positive-g subjects with mu = 0.05 and 1 negative-g subject with mu = 0.2.
    let eta_pos = (0.05_f64 / 0.95_f64).ln();
    let eta_neg = (0.20_f64 / 0.80_f64).ln();
    let terms = vec![
        (eta_pos, 0.05, 1.0),
        (eta_pos, 0.05, 1.0),
        (eta_pos, 0.05, 1.0),
        (eta_pos, 0.05, 1.0),
        (eta_neg, 0.20, -0.5),
    ];
    let v_total: f64 = terms
        .iter()
        .map(|&(_, mu, g)| g * g * mu * (1.0 - mu))
        .sum();
    let upper_bound: f64 = terms.iter().map(|&(_, mu, g)| g.max(0.0) - mu * g).sum();
    let lower_bound: f64 = terms.iter().map(|&(_, mu, g)| g.min(0.0) - mu * g).sum();

    let p_upper = saddlepoint_tail(&terms, 0.0, v_total, upper_bound, true);
    let expected_upper = 0.05_f64.powi(4) * 0.80;
    assert!(
        (p_upper - expected_upper).abs() < 1e-15,
        "p_upper={p_upper:e}, expected={expected_upper:e}"
    );
    assert!(p_upper > 0.0);

    let p_lower = saddlepoint_tail(&terms, 0.0, v_total, lower_bound, false);
    let expected_lower = 0.95_f64.powi(4) * 0.20;
    assert!(
        (p_lower - expected_lower).abs() < 1e-15,
        "p_lower={p_lower:e}, expected={expected_lower:e}"
    );

    // Strictly beyond the support must remain 0.0.
    assert_eq!(
        saddlepoint_tail(&terms, 0.0, v_total, upper_bound + 1e-3, true),
        0.0
    );
    assert_eq!(
        saddlepoint_tail(&terms, 0.0, v_total, lower_bound - 1e-3, false),
        0.0
    );
}
