use super::*;
use crate::analytics_stats::chi_square_1_tail;

fn close(a: f64, b: f64, tolerance: f64) -> bool {
    (a / b - 1.0).abs() < tolerance
}

#[test]
fn one_eigenvalue_is_a_chi_square() {
    for x in [1e-4, 0.01, 0.1, 0.5, 1.0, 3.84, 30.0, 300.0, 1400.0] {
        let p = mixture_tail(&[2.5], 1.0, 2.5 * x).unwrap();
        assert!(close(p, chi_square_1_tail(x), 1e-10), "{x}: {p:e}");
    }
}

#[test]
fn equal_eigenvalues_are_a_chi_square_with_more_degrees_of_freedom() {
    // For 2k degrees of freedom the tail is a Poisson sum.
    for (k, x) in [
        (1, 1e-3),
        (1, 700.0),
        (2, 1.0),
        (5, 60.0),
        (20, 25.0),
        (20, 400.0),
        (500, 1300.0),
    ] {
        let mut term = (-0.5_f64 * x).exp();
        let mut tail = 0.0;
        for i in 1..=k {
            tail += term;
            term *= 0.5 * x / f64::from(i);
        }
        let p = mixture_tail(&vec![1.0; 2 * k as usize], 1.0, x).unwrap();
        assert!(close(p, tail, 1e-9), "{k} {x}: {p:e} {tail:e}");
    }
}

#[test]
fn pairs_of_eigenvalues_are_a_sum_of_exponentials() {
    let lambda = [3.0, 1.0, 0.2];
    let doubled: Vec<f64> = lambda.iter().flat_map(|l| [*l, *l]).collect();
    for q in [0.5, 4.0, 8.4, 20.0, 200.0, 3000.0] {
        let terms = lambda.iter().map(|a| {
            let others = lambda.iter().filter(|b| *b != a);
            (-q / (2.0 * a)).exp() * others.map(|b| a / (a - b)).product::<f64>()
        });
        let expected: f64 = terms.sum();
        let p = mixture_tail(&doubled, 1.0, q).unwrap();
        assert!(close(p, expected, 1e-9), "{q}: {p:e} {expected:e}");
    }
}

#[test]
fn degrees_of_freedom_repeat_an_eigenvalue() {
    for q in [0.3, 5.0, 40.0, 500.0] {
        let repeated = mixture_tail(&[2.0, 2.0, 2.0, 0.5, 0.5, 0.5], 1.0, q).unwrap();
        let p = mixture_tail(&[2.0, 0.5], 3.0, q).unwrap();
        assert!(close(p, repeated, 1e-9), "{q}: {p:e} {repeated:e}");
        // One eighth of a degree of freedom, eight times.
        let p = mixture_tail(&[2.0; 8], 0.125, q).unwrap();
        assert!(close(p, chi_square_1_tail(0.5 * q), 1e-9), "{q}: {p:e}");
    }
}

#[test]
fn limits_are_defined() {
    assert_eq!(mixture_tail(&[1.0, 0.5], 1.0, 0.0), Some(1.0));
    assert_eq!(mixture_tail(&[], 1.0, 1.0), None);
    assert_eq!(mixture_tail(&[0.0], 1.0, 1.0), None);
    assert_eq!(mixture_tail(&[1.0], 1.0, f64::NAN), None);
    // Noise among the eigenvalues does not matter.
    let noisy = mixture_tail(&[1.0, 1e-17, -1e-17], 1.0, 10.0).unwrap();
    assert!(close(noisy, chi_square_1_tail(10.0), 1e-10));
}

#[test]
fn eigenvalues_match_known_matrices() {
    // The second difference matrix has the eigenvalues 2 - 2 cos(k pi / (n + 1)).
    let n = 40_usize;
    let rows: Vec<Vec<f64>> = (0..n)
        .map(|i| {
            let entry = |j: usize| match i - j {
                0 => 2.0,
                1 => -1.0,
                _ => 0.0,
            };
            (0..=i).map(entry).collect()
        })
        .collect();
    let mut found = symmetric_eigenvalues(rows).unwrap();
    found.sort_by(f64::total_cmp);
    for (k, v) in (1_u32..).zip(&found) {
        let expected = 2.0 - 2.0 * (f64::from(k) * std::f64::consts::PI / 41.0).cos();
        assert!((v - expected).abs() < 1e-13, "{k}: {v} {expected}");
    }
    // A dense matrix of low rank: trace and sum of squares are kept, and most eigenvalues are 0.
    let x = |i: usize, k: usize| ((i * 7 + k * 13 + 1) % 11) as f64 - 5.0;
    let rows: Vec<Vec<f64>> = (0..30)
        .map(|i| {
            (0..=i)
                .map(|j| (0..3).map(|k| x(i, k) * x(j, k)).sum())
                .collect()
        })
        .collect();
    let trace: f64 = rows.iter().map(|r| r.last().unwrap()).sum();
    let squares: f64 = rows
        .iter()
        .flat_map(|r| r.iter().rev().enumerate())
        .map(|(i, v)| if i == 0 { v * v } else { 2.0 * v * v })
        .sum();
    let found = symmetric_eigenvalues(rows).unwrap();
    assert!((found.iter().sum::<f64>() - trace).abs() < 1e-9 * trace);
    assert!((found.iter().map(|v| v * v).sum::<f64>() - squares).abs() < 1e-9 * squares);
    assert_eq!(found.iter().filter(|v| v.abs() > 1e-9 * trace).count(), 3);
    assert_eq!(symmetric_eigenvalues(vec![vec![4.0]]), Some(vec![4.0]));
    assert_eq!(symmetric_eigenvalues(Vec::new()), Some(Vec::new()));
    assert_eq!(
        symmetric_eigenvalues(vec![vec![0.0], vec![f64::NAN, 1.0]]),
        None
    );
}

#[test]
fn every_shape_converges() {
    for freedom in [1e-3, 0.01, 0.1, 0.5, 1.0, 7.0] {
        for count in [1, 2, 10, 300] {
            for decay in [1.0_f64, 0.9, 0.3] {
                let lambda: Vec<f64> = (0..count).map(|i| decay.powi(i)).collect();
                let mean = freedom * lambda.iter().sum::<f64>();
                let mut previous = 1.0;
                for i in -40..=60 {
                    let q = mean * (f64::from(i) * 0.25).exp();
                    let p = mixture_tail(&lambda, freedom, q);
                    assert!(p.is_some(), "{freedom} {count} {decay} {i}: {q:e}");
                    let p = p.unwrap();
                    assert!(
                        p <= previous * (1.0 + 1e-8),
                        "{freedom} {count} {decay} {i}: {p:e}"
                    );
                    previous = p;
                }
            }
        }
    }
}

#[test]
fn squares_with_a_mean_follow_the_normal_distribution() {
    let above = |x: f64| {
        let tail = 0.5 * crate::analytics_stats::chi_square_1_tail(x * x);
        if x > 0.0 { tail } else { 1.0 - tail }
    };
    for mean in [0.0, 0.3, 2.0, 9.0] {
        for root in [0.1_f64, 1.0, 3.0, 8.0, 15.0] {
            // (2 z + 2 mean)^2 > 4 root^2, and a mean without variance.
            let expected = above(root - mean) + above(root + mean);
            let shifts = [(4.0, 4.0 * mean * mean), (0.0, 0.7)];
            let q = 4.0 * root * root + 0.7;
            let p = shifted_tail(&[4.0], 1.0, &shifts, q).unwrap();
            assert!(
                (p - expected).abs() < 1e-8 * expected,
                "{mean} {root}: {p:e} {expected:e}"
            );
        }
    }
}

#[test]
fn a_vector_is_split_along_the_eigenvectors() {
    let along: Vec<f64> = (0..12_u32)
        .map(|i| f64::from((i * 5 + 2) % 7) - 2.5)
        .collect();
    let entry = |i: usize, j: usize| ((i * j + i + j) % 5) as f64 + if i == j { 9.0 } else { 0.0 };
    let rows: Vec<Vec<f64>> = (0..12)
        .map(|i| (0..=i).map(|j| entry(i, j)).collect())
        .collect();
    let (values, parts) = eigenvalues_along(rows, along.clone()).unwrap();
    // Products of the vector with powers of the matrix.
    let mut power = along.clone();
    for n in 0..5 {
        let expected = dot(&power, &along);
        let found: f64 = values
            .iter()
            .zip(&parts)
            .map(|(l, x)| l.powi(n) * x * x)
            .sum();
        assert!(
            (found / expected - 1.0).abs() < 1e-11,
            "{n}: {found} {expected}"
        );
        power = (0..12)
            .map(|i| (0..12).map(|j| entry(i, j) * power[j]).sum())
            .collect();
    }
}
