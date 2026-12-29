#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;
use crate::analytics::usize_to_f64;
use crate::analytics_linalg::{cholesky, inverse_from_factor};

/// Entries of families of `family` neighbours, whose members are linked with those of other families
/// `far` away.
fn entries(size: usize, family: usize, far: usize) -> Vec<(usize, usize, f64)> {
    let mut out = Vec::new();
    for a in 0..size {
        for b in 0..a {
            if a / family == b / family {
                out.push((a, b, 0.5));
            } else if (a * 7 + b * 3) % far == 0 {
                out.push((b, a, 0.125));
            }
        }
    }
    out
}

/// The inverse of `noise + scale * entries` without those who have no noise, and its determinant.
fn dense(noise: &[f64], scale: f64, entries: &[(usize, usize, f64)]) -> (Vec<Vec<f64>>, f64) {
    let size = noise.len();
    let mut rows: Vec<Vec<f64>> = (0..size).map(|i| vec![0.0; i + 1]).collect();
    for i in 0..size {
        rows[i][i] = if noise[i] > 0.0 {
            noise[i] + scale
        } else {
            1.0
        };
    }
    for &(a, b, v) in entries {
        if noise[a] > 0.0 && noise[b] > 0.0 {
            rows[a.max(b)][a.min(b)] = scale * v;
        }
    }
    let lower = cholesky(&rows, 1e-9).unwrap();
    let determinant = lower.iter().map(|row| 2.0 * row.last().unwrap().ln()).sum();
    (inverse_from_factor(&lower), determinant)
}

#[test]
fn a_sparse_factor_gives_the_dense_inverse() {
    // The last block has less than one panel, and several.
    for (size, family, far) in [
        (1, 1, 5),
        (2, 2, 5),
        (90, 4, 400),
        (400, 5, 1_000),
        (330, 3, 60),
    ] {
        let entries = entries(size, family, far);
        let noise = |i: usize| {
            if i % 11 == 7 {
                0.0
            } else {
                4.0 + usize_to_f64(i % 5)
            }
        };
        let noise: Vec<f64> = (0..size).map(noise).collect();
        let (inverse, determinant) = dense(&noise, 0.6, &entries);
        let at = |i: usize, j: usize| inverse[i.max(j)][i.min(j)];
        let matrix = Arc::new(SparseMatrix::new(size, &entries));
        assert!(matrix.structure.root > 0 || size < 3 || size == 90);
        let mut factor = matrix.factor(&noise, 0.6).unwrap();
        assert!((factor.log_determinant - determinant).abs() < 1e-9);
        for _ in 0..2 {
            for wanted in [
                vec![size - 1],
                (0..size).step_by(9).collect(),
                (0..size).collect(),
            ] {
                let mut x = vec![0.0; size];
                for i in &wanted {
                    x[*i] = usize_to_f64(i % 3) - 0.7;
                }
                let expected = |i: usize| (0..size).map(|j| at(i, j) * x[j]).sum::<f64>();
                let expected: Vec<f64> = wanted.iter().map(|i| expected(*i)).collect();
                let form: f64 = wanted.iter().zip(&expected).map(|(i, e)| x[*i] * e).sum();
                let pairs: Vec<(usize, f64)> = wanted.iter().map(|i| (*i, x[*i])).collect();
                let found = factor.quadratic_form(&pairs).unwrap();
                assert!((found - form).abs() < 1e-12 * form.max(1.0), "{size}");
                factor.solve(&wanted, &mut x).unwrap();
                for (i, e) in wanted.iter().zip(&expected) {
                    assert!((x[*i] - e).abs() < 1e-13, "{size}: {} {e}", x[*i]);
                }
            }
            factor.invert();
        }
        for (i, found) in factor.diagonal().unwrap().iter().enumerate() {
            assert!(
                (found - at(i, i)).abs() < 1e-14,
                "{size}: {found} {}",
                at(i, i)
            );
        }
    }
}

#[test]
fn a_matrix_that_is_no_covariance_has_no_factor() {
    let entries = [(0, 1, 0.9), (1, 2, 0.9), (0, 2, 0.0)];
    let matrix = Arc::new(SparseMatrix::new(3, &entries));
    assert!(matrix.factor(&[0.1; 3], 1.0).is_none());
    assert!(matrix.factor(&[1.0; 3], 1.0).is_some());
}

#[test]
fn a_chain_stays_sparse() {
    let size = 5_000;
    let entries: Vec<_> = (1..size).map(|i| (i - 1, i, 0.5)).collect();
    let matrix = SparseMatrix::new(size, &entries);
    assert!(
        matrix.structure.len() < 3 * size,
        "{}",
        matrix.structure.len()
    );
    let mut order = matrix.structure.order.clone();
    order.sort_unstable();
    assert!(order.into_iter().eq(0..size));
}
