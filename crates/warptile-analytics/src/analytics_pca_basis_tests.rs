use super::*;

/// `A = Q D Q'` with `Q = I - 2 v v'`, whose eigenvectors are the columns of `Q`.
fn known(size: usize, value: impl Fn(usize) -> f64) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let v: Vec<f64> = (0..size).map(|i| (usize_to_f64(i) * 1.7).sin()).collect();
    let sq: f64 = v.iter().map(|x| x * x).sum();
    let q: Vec<Vec<f64>> = (0..size)
        .map(|i| {
            let d = |j: usize| f64::from(u8::from(i == j)) - 2.0 * v[i] * v[j] / sq;
            (0..size).map(d).collect()
        })
        .collect();
    let a = (0..size)
        .map(|i| {
            let e = |j: usize| (0..size).map(|l| q[i][l] * value(l) * q[j][l]).sum();
            (0..size).map(e).collect()
        })
        .collect();
    (a, q)
}

fn times(a: &[Vec<f64>], block: &[Row]) -> Vec<Wide> {
    let row = |r: &Vec<f64>| {
        let mut out = [0.0; COLUMNS];
        r.iter()
            .zip(block)
            .for_each(|(x, b)| add_times(&mut out, *x, &b.map(f64::from)));
        out
    };
    a.iter().map(row).collect()
}

#[test]
fn known_eigenvectors_are_found_also_after_restarts() {
    let val = |i| {
        if i < 3 {
            40.0 / usize_to_f64(i + 1)
        } else {
            2.0 - usize_to_f64(i) / 400.0
        }
    };
    let (a, q) = known(400, val);
    let search = Search {
        people: 400,
        components: 6,
        tolerance: 1e-5,
        most_products: 100,
    };
    let found = leading(search, |block| Ok(times(&a, block))).unwrap();
    assert!(found.products > search.dimensions() / COLUMNS, "no restart");
    for c in 0..6 {
        assert!((found.values[c] - val(c)).abs() < 1e-6 * val(c));
        let own = found.vectors.iter().skip(c).step_by(6);
        assert!(own.zip(&q).map(|(x, r)| x * r[c]).sum::<f64>().abs() > 1.0 - 1e-6);
    }
}

#[test]
fn a_matrix_of_low_rank_has_no_more_components() {
    let (a, _) = known(90, |i| if i < 5 { 9.0 - usize_to_f64(i) } else { 0.0 });
    let s = |c| Search {
        people: 90,
        components: c,
        tolerance: 1e-4,
        most_products: 30,
    };
    assert!((leading(s(5), |b| Ok(times(&a, b))).unwrap().values[4] - 5.0).abs() < 1e-5);
    let err = leading(s(6), |b| Ok(times(&a, b))).unwrap_err();
    assert!(err.to_string().contains("only 5 components"), "{err}");
    let (a, _) = known(7, |i| usize_to_f64(9 - i));
    let few = Search { people: 7, ..s(3) };
    assert!((leading(few, |b| Ok(times(&a, b))).unwrap().values[2] - 7.0).abs() < 1e-5);
}

#[test]
fn eigen_satisfies_decomposition_and_orthogonality() {
    let check = |full: &[Vec<f64>]| {
        let n = full.len();
        let (vals, vecs) = eigen((0..n).map(|i| full[i][..=i].to_vec()).collect());
        assert_eq!((vals.len(), vecs.len()), (n, n));
        assert!(vals.windows(2).all(|w| w[0] >= w[1]), "{vals:?}");
        let norm_a = full.iter().flatten().map(|x| x * x).sum::<f64>().sqrt();
        for (k, (&lam, vec)) in vals.iter().zip(&vecs).enumerate() {
            let err = |i: usize| {
                let av: f64 = full[i].iter().zip(vec).map(|(a, v)| a * v).sum();
                (av - lam * vec[i]).powi(2)
            };
            assert!((0..n).map(err).sum::<f64>().sqrt() <= 1e-11 * (norm_a + 1.0));
            for (j, other) in vecs.iter().enumerate() {
                let dot: f64 = vec.iter().zip(other).map(|(a, b)| a * b).sum();
                assert!((dot - f64::from(u8::from(j == k))).abs() <= 1e-11);
            }
        }
    };
    let mut diag = vec![vec![0.0; 5]; 5];
    for (i, &v) in [1.0, 5.0, -2.0, 5.0, 0.0].iter().enumerate() {
        diag[i][i] = v;
    }
    let cases = [
        vec![],
        vec![vec![-3.5]],
        vec![vec![2.0, 1.0], vec![1.0, 2.0]],
        vec![vec![4.0, -2.0], vec![-2.0, 1.0]],
        diag,
        known(8, |i| [5.0, 5.0, 5.0, 2.0, 2.0, 0.0, 0.0, -1.0][i]).0,
        known(64, |i| 32.0 - usize_to_f64(i) * 0.75).0,
    ];
    for m in cases {
        check(&m);
    }
}
