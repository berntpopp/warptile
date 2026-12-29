#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use crate::analytics::usize_to_f64;
use crate::analytics_clans::Clan;
use crate::analytics_null::Null;
use crate::analytics_relatives::{RelatedPair, Relatives};

const WIDTH: usize = 2;

/// Families of three, of whom one is also related to the next family, or to one far away.
fn chain(families: u32) -> Vec<RelatedPair> {
    let family = |f: u32| {
        let a = 3 * f;
        let next = [
            (a + 2, a + 3, 0.07),
            (a + 1, (a * 7 + 5) % (3 * families), 0.05),
        ];
        let next = next
            .into_iter()
            .filter(|(x, y, _)| x != y && *y < 3 * families);
        let own = [(a, a + 1, 0.25), (a + 1, a + 2, 0.125), (a, a + 2, 0.25)];
        own.into_iter().chain(next).collect::<Vec<_>>()
    };
    (0..families).flat_map(family).collect()
}

/// A number between 0 and 1 without a pattern.
fn noise(seed: usize) -> f64 {
    ((usize_to_f64(seed) * 12.9898).sin() * 43_758.545)
        .fract()
        .abs()
}

/// An intercept and a covariate for each subject.
fn covariates(n: usize) -> Vec<f64> {
    (0..n).flat_map(|s| [1.0, noise(9_000 + s) - 0.5]).collect()
}

fn traits(n: usize) -> [Vec<f64>; 2] {
    let quantity = |s: usize| noise(s) + 1.5 * noise(7_777 + s / 3) + 0.3 * noise(5_000 + s / 9);
    let level: Vec<f64> = (0..n).map(quantity).collect();
    let case = level
        .iter()
        .map(|y| f64::from(u8::from(*y > 1.6)))
        .collect();
    [level, case]
}

fn assert_close(a: f64, b: f64, tolerance: f64) {
    assert!((a - b).abs() <= tolerance * b.abs().max(1.0), "{a} {b}");
}

#[test]
fn a_sparse_factor_gives_the_same_tests_as_an_inverse() {
    let families = 90;
    let n = 270;
    let pairs = chain(families);
    let inverted = Relatives::with_limit(&pairs, n, usize::MAX);
    let sparse = Relatives::with_limit(&pairs, n, 1);
    let rows = covariates(n);
    // Some do not take part, and their relatives have fewer relatives then.
    let part: Vec<bool> = (0..n).map(|s| s % 13 != 4).collect();
    for (nth, y) in traits(n).iter().enumerate() {
        let start = (nth == 1).then(|| Null::fit(y, &rows, None, &[0.0; WIDTH], &part).unwrap());
        for fixed in [None, Some(0.3)] {
            let fit = |relatives: &Relatives| match &start {
                None => relatives.linear(y, &rows, WIDTH, &part, fixed).unwrap(),
                Some(start) => relatives.logistic(y, &rows, start, &part, fixed).unwrap(),
            };
            let (a, b) = (fit(&sparse), fit(&inverted));
            let [first, second] = [&a, &b].map(|null| null.relatives.as_ref().unwrap());
            assert!(!first.clans.is_empty() && second.clans.is_empty());
            // The search for the polygenic part has seven digits.
            let tolerance = if fixed.is_some() { 1e-11 } else { 1e-6 };
            assert!(first.polygenic > 0.01, "{}", first.polygenic);
            assert_close(first.polygenic, second.polygenic, tolerance);
            assert_close(a.squares(), b.squares(), tolerance);
            for (a, b) in a.precisions().iter().zip(b.precisions()) {
                assert_close(*a, *b, tolerance);
            }
            for (step, dosage) in [(1, 0.5), (4, 1.0), (60, 2.0), (200, 1.0)] {
                let carriers = (0..n).rev().step_by(step);
                let carriers: Vec<_> = carriers.map(|s| (s, dosage + noise(s))).collect();
                let [a, b] = [&a, &b].map(|null| null.project(&carriers, &rows).unwrap());
                assert_close(a.score, b.score, tolerance);
                assert_close(a.total, b.total, tolerance);
                assert_close(a.left(), b.left(), tolerance);
            }
            let has = |s: usize, column: usize| part[s] && noise(s * 5 + column) < 0.1;
            let entries = (0..n).flat_map(|s| (0..4).map(move |column| (s, column)));
            let entries = entries.filter(|(s, column)| has(*s, *column));
            let entries: Vec<_> = entries.map(|(s, c)| (s, c, 1.0 + noise(s))).collect();
            let covariance = |null: &Null| {
                let mut out: Vec<Vec<f64>> = (1..5).map(|len| vec![0.0; len]).collect();
                null.add_relatives(&entries, &mut out).unwrap();
                out.concat()
            };
            for (a, b) in covariance(&a).iter().zip(covariance(&b)) {
                assert_close(*a, b, tolerance);
            }
        }
    }
}

#[test]
fn thousands_can_be_linked_by_relatives_of_relatives() {
    let n = 3_000;
    let relatives = Relatives::new(&chain(1_000), n);
    let [level, _] = traits(n);
    let null = relatives.linear(&level, &covariates(n), WIDTH, &vec![true; n], None);
    let null = null.unwrap();
    let report = relatives.report(&level, &null);
    assert_eq!(
        (report.largest_group, report.subjects_with_relatives),
        (n, n)
    );
    assert!(report.polygenic_share > 0.3, "{}", report.polygenic_share);
}

#[test]
fn a_covariance_that_does_not_fit_is_refused() {
    let relatives = Relatives::with_limit(&chain(400), 1_200, 1);
    let refused = |traits, free| Clan::ensure_fit(&relatives.clans, traits, free);
    // The factor has at least the diagonal and one entry for each pair of a tree.
    assert!(refused(1, 8 * 2 * 1_199).is_err());
    // Must also cover the 2x peak copy in `Factor::diagonal()`.
    let factor_bytes: usize = relatives
        .clans
        .iter()
        .map(|c| c.shared().bytes_of_factor())
        .sum();
    let one_and_half = u64::try_from(factor_bytes + factor_bytes / 2).unwrap();
    let two_times = u64::try_from(factor_bytes * 2).unwrap();
    assert!(refused(1, one_and_half).is_err());
    assert!(refused(1, two_times).is_ok());
    assert!(refused(2, 10_000_000).is_ok());
    let error = refused(1_000, 10_000_000).unwrap_err().to_string();
    assert!(error.contains("for 1000 traits"), "{error}");
}

#[test]
fn pcg_fallback_matches_cholesky_for_mixed_model_scores_and_covariance() {
    let families = 60_u32;
    let n = 180_usize;
    let pairs = chain(families);
    let exact = Relatives::with_limit(&pairs, n, 1);
    let pcg = Relatives::with_limit(&pairs, n, 1);
    for clan in &pcg.clans {
        clan.enable_pcg();
    }
    let rows = covariates(n);
    let part: Vec<bool> = (0..n).map(|s| s % 17 != 3).collect();
    let [level, _] = traits(n);
    let a = exact
        .linear(&level, &rows, WIDTH, &part, Some(0.35))
        .unwrap();
    let b = pcg.linear(&level, &rows, WIDTH, &part, Some(0.35)).unwrap();
    assert_close(a.squares(), b.squares(), 1e-6);
    for step in [1, 7, 30] {
        let carriers: Vec<(usize, f64)> =
            (0..n).step_by(step).map(|s| (s, 1.0 + noise(s))).collect();
        let pa = a.project(&carriers, &rows).unwrap();
        let pb = b.project(&carriers, &rows).unwrap();
        assert_close(pa.score, pb.score, 1e-6);
        assert_close(pa.total, pb.total, 1e-6);
        assert_close(pa.left(), pb.left(), 1e-6);
    }
    // Lone carrier (singleton) inside a PCG clan must still solve exact V^-1 g without Hutchinson
    // diagonal noise in both `project` and `add_relatives` (#35 A-H2).
    for lone in [0_usize, 5, 41, 120] {
        if !part[lone] {
            continue;
        }
        let carriers = vec![(lone, 1.0)];
        let pa = a.project(&carriers, &rows).unwrap();
        let pb = b.project(&carriers, &rows).unwrap();
        assert_close(pa.total, pb.total, 1e-6);
        assert_close(pa.left(), pb.left(), 1e-6);
        let entries = vec![(lone, 0_usize, 1.0)];
        let mut cov_a = vec![vec![a.precision(lone).unwrap()]];
        let mut cov_b = vec![vec![b.precision(lone).unwrap()]];
        a.add_relatives(&entries, &mut cov_a).unwrap();
        b.add_relatives(&entries, &mut cov_b).unwrap();
        assert_close(cov_a[0][0], cov_b[0][0], 1e-6);
    }
    // Tight memory triggers automatic PCG fallback instead of hard-aborting, AND lazy AMD means
    // symbolic Cholesky is never constructed when a clan is switched to PCG upfront (`#67.5`).
    let pre_pcg = Relatives::with_limit(&pairs, n, 1);
    for clan in &pre_pcg.clans {
        clan.enable_pcg();
        assert!(clan.shared.get().is_none(), "PCG must skip symbolic AMD");
    }
    let tight = Relatives::with_limit(&pairs, n, 1);
    let tight_budget = u64::try_from(
        tight
            .clans
            .iter()
            .map(|c| c.pcg_bytes(10))
            .sum::<usize>()
            .saturating_add(1_024),
    )
    .unwrap();
    assert!(Clan::fit_or_use_pcg(&tight.clans, 10, tight_budget).is_ok());
    assert!(tight.clans.iter().all(|c| c.uses_pcg()));
    assert!(
        tight.clans.iter().all(|c| c.shared.get().is_none()),
        "clans exceeding budget on lower bound must switch to PCG before symbolic AMD"
    );
}
