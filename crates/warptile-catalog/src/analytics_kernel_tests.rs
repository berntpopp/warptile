use super::*;

fn kernel(scores: &[f64], covariance: &[&[f64]]) -> Kernel {
    Kernel {
        scores: scores.to_vec(),
        covariance: covariance.iter().map(|row| row.to_vec()).collect(),
        excess: Excess::default(),
    }
}

fn close(p: Option<f64>, expected: f64) {
    let p = p.unwrap();
    assert!((p / expected - 1.0).abs() < 1e-6, "{p:e} {expected:e}");
}

#[test]
fn one_marker_or_equal_ones_leave_no_choice() {
    for score in [0.1, 1.5, 6.0, 30.0] {
        let p = chi_square_1_tail(score * score / 2.0);
        close(kernel(&[score], &[&[2.0]]).skat_o(), p);
        // Three copies of the marker with weights 1, 2 and 0.5.
        let rows: [&[f64]; 3] = [&[2.0], &[4.0, 8.0], &[1.0, 2.0, 0.5]];
        let same = kernel(&[score, 2.0 * score, 0.5 * score], &rows);
        close(same.skat_o(), p);
    }
}

#[test]
fn scores_that_cancel_are_tested_by_their_squares() {
    // The sum of these has no variance.
    let kernel = kernel(&[2.0, -2.0], &[&[1.0], &[-1.0, 1.0]]);
    close(kernel.skat_o(), chi_square_1_tail(4.0));
}

#[test]
fn quantiles_are_inverted() {
    let mixture = Mixture {
        eigenvalues: vec![3.0, 1.0, 0.2, 1e-6],
        freedom: 1.0,
    };
    for q in [0.1, 1.0, 20.0, 300.0, 2_000.0] {
        let start = 0.05;
        let known = (start, mixture.tail(start).unwrap());
        let p = mixture.tail(q).unwrap();
        let found = quantile(|q| mixture.tail(q), known, p).unwrap();
        assert!((found / q - 1.0).abs() < 1e-6, "{q} {found}");
    }
}
