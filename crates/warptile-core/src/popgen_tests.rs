//! Unit tests of the population-genetics statistics.
use std::time::Instant;

use super::{SitePopgenStats, hwe_exact_p, hwe_mid_p, inbreeding_coeff_f};

fn assert_rel_close(actual: f64, expected: f64, rel_tol: f64, label: &str) {
    assert!(actual.is_finite(), "{label}: actual is not finite");
    let denom = expected.abs().max(1e-300);
    let rel = (actual - expected).abs() / denom;
    assert!(
        rel <= rel_tol,
        "{label}: actual={actual:.15e}, expected={expected:.15e}, rel={rel:.3e} > {rel_tol:.1e}"
    );
}

/// Exact and mid-p value from whole numbers.
fn hwe_by_enumeration(n_hom_ref: u64, n_het: u64, n_hom_alt: u64) -> (f64, f64) {
    let (n, rare) = (n_hom_ref + n_het + n_hom_alt, 2 * n_hom_alt + n_het);
    let choose =
        |n: u64, k: u64| (0..k).fold(1_u128, |c, i| c * u128::from(n - i) / u128::from(i + 1));
    let ways = |het: u64| {
        let hom = (rare - het) / 2;
        (choose(n, hom) * choose(n - hom, het)) << het
    };
    let hets = (0..=rare.min(2 * n - rare)).filter(|het| het % 2 == rare % 2);
    let all: Vec<u128> = hets.map(ways).collect();
    let (seen, total) = (ways(n_het), all.iter().sum::<u128>());
    let below: u128 = all.iter().filter(|w| **w < seen).sum();
    let tied: u128 = all.iter().filter(|w| **w == seen).sum();
    let part = |twice: u128| super::u128_to_f64(twice) / super::u128_to_f64(2 * total);
    (part(2 * (below + tied)), part(2 * below + tied))
}

#[test]
fn hwe_equals_enumeration_also_for_outcomes_that_are_equally_likely() {
    for n in 1..=24_u64 {
        for het in 0..=n {
            for alt in 0..=n - het {
                let counts = (n - het - alt, het, alt);
                let (exact, mid) = hwe_by_enumeration(counts.0, counts.1, counts.2);
                let label = format!("{counts:?}");
                assert_rel_close(
                    hwe_exact_p(counts.0, counts.1, counts.2),
                    exact,
                    1e-12,
                    &label,
                );
                assert_rel_close(hwe_mid_p(counts.0, counts.1, counts.2), mid, 1e-12, &label);
            }
        }
    }
    // As plink2 --hardy midp.
    assert_rel_close(hwe_mid_p(2, 4, 0), 0.515_151_515, 1e-8, "2/4/0");
    assert_rel_close(hwe_mid_p(3, 2, 1), 0.515_151_515, 1e-8, "3/2/1");
}

#[test]
fn hwe_matches_wigginton_2005_textbook_values() {
    // (57, 14, 50): strong heterozygote deficit
    let p_ex = hwe_exact_p(57, 14, 50);
    let p_mid = hwe_mid_p(57, 14, 50);
    assert_rel_close(p_ex, 5.562_047_311_095_335e-19, 1e-12, "(57,14,50) exact");
    assert_rel_close(p_mid, 3.010_854_612_452_727e-19, 1e-12, "(57,14,50) mid");
    assert!(p_mid < p_ex);

    // (25, 50, 25): exact HWE mode
    let p_ex = hwe_exact_p(25, 50, 25);
    let p_mid = hwe_mid_p(25, 50, 25);
    assert_rel_close(p_ex, 1.0, 1e-15, "(25,50,25) exact");
    assert_rel_close(p_mid, 0.920_708_637_335_242, 1e-12, "(25,50,25) mid");
    assert!(p_mid < p_ex);

    // Monomorphic: the observed configuration is the only one, so mid-p = 1 - 1/2.
    for (a, b, c, mid) in [(100, 0, 0, 0.5), (0, 0, 100, 0.5), (0, 0, 0, 1.0)] {
        assert_rel_close(hwe_exact_p(a, b, c), 1.0, 1e-15, "mono exact");
        assert_rel_close(hwe_mid_p(a, b, c), mid, 1e-15, "mono mid");
    }

    // (0, 100, 0): 100% heterozygotes
    let p_ex = hwe_exact_p(0, 100, 0);
    let p_mid = hwe_mid_p(0, 100, 0);
    assert_rel_close(p_ex, 1.511_390_827_305_58e-29, 1e-12, "(0,100,0) exact");
    assert_rel_close(p_mid, 8.114_066_226_818_625e-30, 1e-12, "(0,100,0) mid");
    assert!(p_mid < p_ex);

    // (50, 0, 50): 0% heterozygotes at p = 0.5
    let p_ex = hwe_exact_p(50, 0, 50);
    let p_mid = hwe_mid_p(50, 0, 50);
    assert_rel_close(p_ex, 1.114_224_180_581_451e-30, 1e-12, "(50,0,50) exact");
    assert_rel_close(p_mid, 5.571_120_902_907_255e-31, 1e-12, "(50,0,50) mid");
    assert!(p_mid < p_ex);

    // Wigginton (2005) canonical example (1469, 138, 5) + ref/alt swap symmetry
    assert_rel_close(
        hwe_exact_p(1469, 138, 5),
        0.382_518_667_462_683_3,
        1e-12,
        "(1469,138,5) exact",
    );
    assert_rel_close(
        hwe_exact_p(5, 138, 1469),
        hwe_exact_p(1469, 138, 5),
        1e-15,
        "swap symmetry",
    );
    assert_rel_close(
        hwe_mid_p(1469, 138, 5),
        0.318_130_651_673_704_7,
        1e-12,
        "(1469,138,5) mid",
    );

    // Singleton (99, 1, 0): exact = 1.0, mid = 0.5
    assert_rel_close(hwe_exact_p(99, 1, 0), 1.0, 1e-15, "singleton exact");
    assert_rel_close(hwe_mid_p(99, 1, 0), 0.5, 1e-15, "singleton mid");
}

#[test]
fn inbreeding_coefficient_f_bounds_and_special_cases() {
    assert_eq!(inbreeding_coeff_f(0, 0, 0), None);
    assert_eq!(inbreeding_coeff_f(100, 0, 0), None);
    assert_eq!(inbreeding_coeff_f(0, 0, 100), None);

    let f_hwe = inbreeding_coeff_f(25, 50, 25);
    assert!(f_hwe.is_some_and(|v| v.abs() < 1e-15));

    let f_zero_het = inbreeding_coeff_f(50, 0, 50);
    assert!(f_zero_het.is_some_and(|v| (v - 1.0).abs() < 1e-15));

    let f_all_het = inbreeding_coeff_f(0, 100, 0);
    assert!(f_all_het.is_some_and(|v| (v + 1.0).abs() < 1e-15));

    // Heterozygote deficit -> F > 0; excess -> F < 0; always in [-1, 1]
    let f_def = inbreeding_coeff_f(57, 14, 50).unwrap_or(0.0);
    assert!(f_def > 0.7 && f_def <= 1.0);
    let f_exc = inbreeding_coeff_f(10, 80, 10).unwrap_or(0.0);
    assert!((-1.0..-0.5).contains(&f_exc));
}

#[test]
fn hwe_biobank_scale_1e8_is_fast_and_numerically_stable() {
    let cases = [
        (25_000_000_u64, 50_000_000_u64, 25_000_000_u64),
        (50_000_000, 0, 50_000_000),
        (0, 100_000_000, 0),
        (25_005_000, 49_990_000, 25_005_000),
        (99_999_000, 1_000, 0),
        (250_000_000, 500_000_000, 250_000_000),
        (500_000_000, 0, 500_000_000),
    ];
    let start = Instant::now();
    for (rr, ra, aa) in cases {
        let pe = hwe_exact_p(rr, ra, aa);
        let pm = hwe_mid_p(rr, ra, aa);
        assert!(
            pe.is_finite() && (0.0..=1.0).contains(&pe),
            "invalid exact p for ({rr},{ra},{aa}): {pe}"
        );
        assert!(
            pm.is_finite() && (0.0..=1.0).contains(&pm),
            "invalid mid p for ({rr},{ra},{aa}): {pm}"
        );
        assert!(pm <= pe + 1e-15);
    }
    assert!(
        start.elapsed().as_secs() < 5,
        "biobank-scale HWE batch took too long: {:?}",
        start.elapsed()
    );
    // Check chi-square/normal agreement for N=1e8 moderate deviation (z = 2.0 -> p ≈ 0.0455)
    let p_z2 = hwe_exact_p(25_005_000, 49_990_000, 25_005_000);
    assert!((p_z2 - 0.045_500_27).abs() < 1e-5, "p_z2={p_z2}");
}

#[test]
fn site_popgen_stats_stripe_merge_is_associative_and_commutative() {
    let s1 = SitePopgenStats {
        n_hom_ref: 10,
        n_het: 18,
        n_hom_alt: 7,
        ab_het_alt_sum: 270,
        ab_het_dp_sum: 540,
    };
    let s2 = SitePopgenStats {
        n_hom_ref: 9,
        n_het: 20,
        n_hom_alt: 11,
        ab_het_alt_sum: 290,
        ab_het_dp_sum: 600,
    };
    let s3 = SitePopgenStats {
        n_hom_ref: 6,
        n_het: 12,
        n_hom_alt: 7,
        ab_het_alt_sum: 190,
        ab_het_dp_sum: 360,
    };

    let mut left = s1;
    left.merge(&s2);
    left.merge(&s3);

    let mut right_tail = s2;
    right_tail.merge(&s3);
    let mut right = s1;
    right.merge(&right_tail);

    let mut rev = s3;
    rev.merge(&s2);
    rev.merge(&s1);

    assert_eq!(left, right);
    assert_eq!(left, rev);
    assert_eq!(left.n_called(), 100);
    assert_eq!(left.ac(), 100);
    assert_eq!(left.an(), 200);
    assert_rel_close(left.af(), 0.5, 1e-15, "af");
    assert_rel_close(left.hwe_exact_p(), 1.0, 1e-15, "merged hwe exact");
    assert_rel_close(
        left.hwe_mid_p(),
        hwe_mid_p(25, 50, 25),
        1e-15,
        "merged hwe mid",
    );
    assert!(left.inbreeding_f().is_some_and(|v| v.abs() < 1e-15));
    assert!(left.ab_het().is_some_and(|v| (v - 0.5).abs() < 1e-15));

    let empty = SitePopgenStats::default();
    assert_eq!(empty.n_called(), 0);
    assert_eq!(empty.ac(), 0);
    assert_eq!(empty.an(), 0);
    assert_rel_close(empty.af(), 0.0, 1e-15, "empty af");
    assert_eq!(empty.inbreeding_f(), None);
    assert_eq!(empty.ab_het(), None);
}
