//! Cohort population-genetics statistics: exact/mid-p Hardy-Weinberg Equilibrium, inbreeding
//! coefficient `F`, heterozygous allele balance `AB_het`, and associative stripe sufficient stats.

use serde::{Deserialize, Serialize};

/// Relative convergence threshold below which additional recurrence terms cannot alter an `f64`
/// cumulative probability sum.
const TAIL_REL_EPS: f64 = 1e-16;

/// Two outcomes are equally likely if their probabilities differ by at most this factor, which is
/// rounding. It is that of `plink2`, 1 + 2^-40.
const TIE_REL_TOL: f64 = 1.0 + 9.094_947_017_729_282e-13;

/// Strict log-probability upper bound below `f64` subnormal underflow (`ln(5e-324) ≈ -744.4`),
/// used with log-concavity to terminate extreme biobank tails in microseconds.
const UNDERFLOW_LOG_BOUND: f64 = -760.0;

/// Step cadence for checking the log-concavity underflow bound when walking toward an extreme tail.
const UNDERFLOW_CHECK_STRIDE: u32 = 1024;

#[inline]
fn u64_to_f64(value: u64) -> f64 {
    let hi = u32::try_from(value >> 32).unwrap_or(0);
    let lo = u32::try_from(value & u64::from(u32::MAX)).unwrap_or(0);
    f64::from(hi) * 4_294_967_296.0 + f64::from(lo)
}

#[inline]
fn u128_to_f64(value: u128) -> f64 {
    let hi = u64::try_from(value >> 64).unwrap_or(0);
    let lo = u64::try_from(value & u128::from(u64::MAX)).unwrap_or(0);
    u64_to_f64(hi) * 18_446_744_073_709_551_616.0 + u64_to_f64(lo)
}

#[inline]
fn ratio_down(hets: u128, rare_hom: u128, common_hom: u128) -> f64 {
    let num = u128_to_f64(hets) * u128_to_f64(hets - 1);
    let den = 4.0 * u128_to_f64(rare_hom + 1) * u128_to_f64(common_hom + 1);
    num / den
}

#[inline]
fn ratio_up(hets: u128, rare_hom: u128, common_hom: u128) -> f64 {
    let num = 4.0 * u128_to_f64(rare_hom) * u128_to_f64(common_hom);
    let den = u128_to_f64(hets + 1) * u128_to_f64(hets + 2);
    num / den
}

fn find_exact_mode(total_n: u128, n_rare: u128, n_common: u128) -> u128 {
    let mut mid = if total_n < (1_u128 << 60) {
        (n_rare * n_common) / (2 * total_n)
    } else {
        ((n_rare >> 16) * (n_common >> 16)) / ((2 * total_n) >> 32)
    };
    if mid > n_rare {
        mid = n_rare;
    }
    if (mid & 1) != (n_rare & 1) {
        if mid < n_rare {
            mid += 1;
        } else {
            mid = mid.saturating_sub(1);
        }
    }
    while mid + 2 <= n_rare {
        let rare_hom = (n_rare - mid) / 2;
        let common_hom = (n_common - mid) / 2;
        if ratio_up(mid, rare_hom, common_hom) > 1.0 {
            mid += 2;
        } else {
            break;
        }
    }
    while mid >= 2 {
        let rare_hom = (n_rare - mid) / 2;
        let common_hom = (n_common - mid) / 2;
        if ratio_down(mid, rare_hom, common_hom) > 1.0 {
            mid -= 2;
        } else {
            break;
        }
    }
    mid
}

fn hwe_at_mode(mid: u128, n_rare: u128, n_common: u128) -> (f64, f64) {
    let rare_mid = (n_rare - mid) / 2;
    let common_mid = (n_common - mid) / 2;
    let mut total_sum = 1.0_f64;
    // A neighbour of the mode can be as likely as the mode.
    let mut tied = 1.0_f64;

    let (mut hets, mut rare_hom, mut common_hom, mut curr) = (mid, rare_mid, common_mid, 1.0_f64);
    while hets >= 2 {
        curr *= ratio_down(hets, rare_hom, common_hom);
        hets -= 2;
        rare_hom += 1;
        common_hom += 1;
        total_sum += curr;
        if curr * TIE_REL_TOL >= 1.0 {
            tied += curr;
        }
        if curr <= TAIL_REL_EPS * total_sum || curr < f64::MIN_POSITIVE {
            break;
        }
    }

    let (mut hets, mut rare_hom, mut common_hom, mut curr) = (mid, rare_mid, common_mid, 1.0_f64);
    while hets + 2 <= n_rare {
        curr *= ratio_up(hets, rare_hom, common_hom);
        hets += 2;
        rare_hom -= 1;
        common_hom -= 1;
        total_sum += curr;
        if curr * TIE_REL_TOL >= 1.0 {
            tied += curr;
        }
        if curr <= TAIL_REL_EPS * total_sum || curr < f64::MIN_POSITIVE {
            break;
        }
    }

    let p_mid = (1.0 - 0.5 * tied / total_sum).clamp(0.0, 1.0);
    (1.0, p_mid)
}

fn hwe_left_of_mode(obs_het: u128, mid: u128, n_rare: u128, n_common: u128) -> (f64, f64) {
    let rare_mid = (n_rare - mid) / 2;
    let common_mid = (n_common - mid) / 2;
    let mut total_sum = 1.0_f64;

    let (mut hets, mut rare_hom, mut common_hom, mut curr) = (mid, rare_mid, common_mid, 1.0_f64);
    let mut steps: u32 = 0;
    while hets > obs_het {
        let ratio = ratio_down(hets, rare_hom, common_hom);
        curr *= ratio;
        hets -= 2;
        rare_hom += 1;
        common_hom += 1;
        total_sum += curr;
        steps = steps.wrapping_add(1);
        if curr < f64::MIN_POSITIVE {
            return (0.0, 0.0);
        }
        if steps.is_multiple_of(UNDERFLOW_CHECK_STRIDE) && hets > obs_het && ratio < 1.0 {
            let rem = u128_to_f64((hets - obs_het) / 2);
            if curr.ln() + rem * ratio.ln() < UNDERFLOW_LOG_BOUND {
                return (0.0, 0.0);
            }
        }
    }

    let obs_weight = curr;
    if obs_weight * TIE_REL_TOL >= 1.0 {
        return hwe_at_mode(mid, n_rare, n_common);
    }
    let mut tail_sum = obs_weight;
    while hets >= 2 {
        curr *= ratio_down(hets, rare_hom, common_hom);
        hets -= 2;
        rare_hom += 1;
        common_hom += 1;
        total_sum += curr;
        tail_sum += curr;
        if curr <= TAIL_REL_EPS * tail_sum || curr < f64::MIN_POSITIVE {
            break;
        }
    }

    let thresh = obs_weight * TIE_REL_TOL;
    let mut tied = obs_weight;
    let (mut hets, mut rare_hom, mut common_hom, mut curr) = (mid, rare_mid, common_mid, 1.0_f64);
    while hets + 2 <= n_rare {
        curr *= ratio_up(hets, rare_hom, common_hom);
        hets += 2;
        rare_hom -= 1;
        common_hom -= 1;
        total_sum += curr;
        if curr <= thresh {
            tail_sum += curr;
            if curr * TIE_REL_TOL >= obs_weight {
                tied += curr;
            }
            if curr <= TAIL_REL_EPS * tail_sum || curr < f64::MIN_POSITIVE {
                break;
            }
        } else if curr < f64::MIN_POSITIVE {
            break;
        }
    }

    let p_exact = (tail_sum / total_sum).clamp(0.0, 1.0);
    let p_mid = ((tail_sum - 0.5 * tied) / total_sum).clamp(0.0, 1.0);
    (p_exact, p_mid)
}

fn hwe_right_of_mode(obs_het: u128, mid: u128, n_rare: u128, n_common: u128) -> (f64, f64) {
    let rare_mid = (n_rare - mid) / 2;
    let common_mid = (n_common - mid) / 2;
    let mut total_sum = 1.0_f64;

    let (mut hets, mut rare_hom, mut common_hom, mut curr) = (mid, rare_mid, common_mid, 1.0_f64);
    let mut steps: u32 = 0;
    while hets < obs_het {
        let ratio = ratio_up(hets, rare_hom, common_hom);
        curr *= ratio;
        hets += 2;
        rare_hom -= 1;
        common_hom -= 1;
        total_sum += curr;
        steps = steps.wrapping_add(1);
        if curr < f64::MIN_POSITIVE {
            return (0.0, 0.0);
        }
        if steps.is_multiple_of(UNDERFLOW_CHECK_STRIDE) && hets < obs_het && ratio < 1.0 {
            let rem = u128_to_f64((obs_het - hets) / 2);
            if curr.ln() + rem * ratio.ln() < UNDERFLOW_LOG_BOUND {
                return (0.0, 0.0);
            }
        }
    }

    let obs_weight = curr;
    if obs_weight * TIE_REL_TOL >= 1.0 {
        return hwe_at_mode(mid, n_rare, n_common);
    }
    let mut tail_sum = obs_weight;
    while hets + 2 <= n_rare {
        curr *= ratio_up(hets, rare_hom, common_hom);
        hets += 2;
        rare_hom -= 1;
        common_hom -= 1;
        total_sum += curr;
        tail_sum += curr;
        if curr <= TAIL_REL_EPS * tail_sum || curr < f64::MIN_POSITIVE {
            break;
        }
    }

    let thresh = obs_weight * TIE_REL_TOL;
    let mut tied = obs_weight;
    let (mut hets, mut rare_hom, mut common_hom, mut curr) = (mid, rare_mid, common_mid, 1.0_f64);
    while hets >= 2 {
        curr *= ratio_down(hets, rare_hom, common_hom);
        hets -= 2;
        rare_hom += 1;
        common_hom += 1;
        total_sum += curr;
        if curr <= thresh {
            tail_sum += curr;
            if curr * TIE_REL_TOL >= obs_weight {
                tied += curr;
            }
            if curr <= TAIL_REL_EPS * tail_sum || curr < f64::MIN_POSITIVE {
                break;
            }
        } else if curr < f64::MIN_POSITIVE {
            break;
        }
    }

    let p_exact = (tail_sum / total_sum).clamp(0.0, 1.0);
    let p_mid = ((tail_sum - 0.5 * tied) / total_sum).clamp(0.0, 1.0);
    (p_exact, p_mid)
}

fn hwe_exact_and_mid_p(n_hom_ref: u64, n_het: u64, n_hom_alt: u64) -> (f64, f64) {
    let hom_ref = u128::from(n_hom_ref);
    let obs_het = u128::from(n_het);
    let hom_alt = u128::from(n_hom_alt);
    let total_n = hom_ref + obs_het + hom_alt;
    if total_n == 0 {
        return (1.0, 1.0);
    }

    let (min_hom, max_hom) = if hom_ref <= hom_alt {
        (hom_ref, hom_alt)
    } else {
        (hom_alt, hom_ref)
    };
    let n_rare = 2 * min_hom + obs_het;
    let n_common = 2 * max_hom + obs_het;
    // Only one genotype configuration is possible, so P_obs is 1 and the mid-p correction is 1/2.
    if n_rare <= 1 {
        return (1.0, 0.5);
    }

    let mid = find_exact_mode(total_n, n_rare, n_common);
    match obs_het.cmp(&mid) {
        std::cmp::Ordering::Equal => hwe_at_mode(mid, n_rare, n_common),
        std::cmp::Ordering::Less => hwe_left_of_mode(obs_het, mid, n_rare, n_common),
        std::cmp::Ordering::Greater => hwe_right_of_mode(obs_het, mid, n_rare, n_common),
    }
}

/// Computes the exact two-sided Hardy-Weinberg equilibrium p-value using the Wigginton et al.
/// (2005) mode-outward recurrence without factorial overflow.
///
/// Returns `1.0` for empty (`N == 0`) or monomorphic (`n_rare == 0`) sites, and always clamps the
/// result cleanly to `[0.0, 1.0]`.
#[must_use]
pub fn hwe_exact_p(n_hom_ref: u64, n_het: u64, n_hom_alt: u64) -> f64 {
    hwe_exact_and_mid_p(n_hom_ref, n_het, n_hom_alt).0
}

/// Computes the exact two-sided Hardy-Weinberg equilibrium mid-p value: outcomes less likely
/// than the observed one count in full, and those as likely, itself included, by half (Graffelman &
/// Moreno 2013).
///
/// Returns `1.0` for empty sites (`N == 0`) and, as `plink2 --hardy midp`, `0.5` for monomorphic
/// ones. The result is clamped to `[0.0, 1.0]`.
#[must_use]
pub fn hwe_mid_p(n_hom_ref: u64, n_het: u64, n_hom_alt: u64) -> f64 {
    hwe_exact_and_mid_p(n_hom_ref, n_het, n_hom_alt).1
}

/// Computes Wright's inbreeding coefficient `F = 1 - N_het / (2 * p * (1 - p) * N)`.
///
/// Returns `None` when `N == 0` or the site is monomorphic (`p == 0` or `p == 1`).
#[must_use]
pub fn inbreeding_coeff_f(n_hom_ref: u64, n_het: u64, n_hom_alt: u64) -> Option<f64> {
    let hom_ref = u128::from(n_hom_ref);
    let het = u128::from(n_het);
    let hom_alt = u128::from(n_hom_alt);
    let total_n = hom_ref + het + hom_alt;
    if total_n == 0 {
        return None;
    }
    let n_alt = 2 * hom_alt + het;
    let n_ref = 2 * hom_ref + het;
    if n_alt == 0 || n_ref == 0 {
        return None;
    }
    // 2 * p * (1 - p) * N = (n_alt / (2N)) * n_ref, avoiding cancellation near p = 0 or p = 1.
    let expected_het = (u128_to_f64(n_alt) / u128_to_f64(2 * total_n)) * u128_to_f64(n_ref);
    if expected_het <= 0.0 || !expected_het.is_finite() {
        return None;
    }
    Some((1.0 - u128_to_f64(het) / expected_het).clamp(-1.0, 1.0))
}

/// Associative, stripe-mergeable diploid sufficient statistics for a biallelic site.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SitePopgenStats {
    /// Count of homozygous-reference diploid subjects (`0/0`).
    pub n_hom_ref: u64,
    /// Count of heterozygous diploid subjects (`0/1`).
    pub n_het: u64,
    /// Count of homozygous-alternate diploid subjects (`1/1`).
    pub n_hom_alt: u64,
    /// Sum of alternate allele read depths across heterozygous calls.
    pub ab_het_alt_sum: u64,
    /// Sum of total read depths across heterozygous calls.
    pub ab_het_dp_sum: u64,
}

impl SitePopgenStats {
    /// Merges another stripe's sufficient statistics into `self` associatively and commutatively.
    pub fn merge(&mut self, other: &Self) {
        self.n_hom_ref = self.n_hom_ref.saturating_add(other.n_hom_ref);
        self.n_het = self.n_het.saturating_add(other.n_het);
        self.n_hom_alt = self.n_hom_alt.saturating_add(other.n_hom_alt);
        self.ab_het_alt_sum = self.ab_het_alt_sum.saturating_add(other.ab_het_alt_sum);
        self.ab_het_dp_sum = self.ab_het_dp_sum.saturating_add(other.ab_het_dp_sum);
    }

    /// Total called diploid subjects (`n_hom_ref + n_het + n_hom_alt`).
    #[must_use]
    pub const fn n_called(&self) -> u64 {
        self.n_hom_ref
            .saturating_add(self.n_het)
            .saturating_add(self.n_hom_alt)
    }

    /// Alternate allele count (`n_het + 2 * n_hom_alt`).
    #[must_use]
    pub const fn ac(&self) -> u64 {
        self.n_het.saturating_add(self.n_hom_alt.saturating_mul(2))
    }

    /// Total diploid allele number (`2 * n_called()`).
    #[must_use]
    pub const fn an(&self) -> u64 {
        self.n_called().saturating_mul(2)
    }

    /// Alternate allele frequency (`ac / an`), or `0.0` when `an == 0`.
    #[must_use]
    pub fn af(&self) -> f64 {
        let an =
            2 * (u128::from(self.n_hom_ref) + u128::from(self.n_het) + u128::from(self.n_hom_alt));
        if an == 0 {
            return 0.0;
        }
        let ac = u128::from(self.n_het) + 2 * u128::from(self.n_hom_alt);
        (u128_to_f64(ac) / u128_to_f64(an)).clamp(0.0, 1.0)
    }

    /// Exact two-sided Hardy-Weinberg equilibrium p-value for these genotype counts.
    #[must_use]
    pub fn hwe_exact_p(&self) -> f64 {
        hwe_exact_p(self.n_hom_ref, self.n_het, self.n_hom_alt)
    }

    /// Exact two-sided Hardy-Weinberg equilibrium mid-p value for these genotype counts.
    #[must_use]
    pub fn hwe_mid_p(&self) -> f64 {
        hwe_mid_p(self.n_hom_ref, self.n_het, self.n_hom_alt)
    }

    /// Wright's inbreeding coefficient `F` for these genotype counts.
    #[must_use]
    pub fn inbreeding_f(&self) -> Option<f64> {
        inbreeding_coeff_f(self.n_hom_ref, self.n_het, self.n_hom_alt)
    }

    /// Cohort-wide heterozygous allele balance (`ab_het_alt_sum / ab_het_dp_sum`), or `None` when
    /// `ab_het_dp_sum == 0`.
    #[must_use]
    pub fn ab_het(&self) -> Option<f64> {
        if self.ab_het_dp_sum == 0 {
            None
        } else {
            Some(u64_to_f64(self.ab_het_alt_sum) / u64_to_f64(self.ab_het_dp_sum))
        }
    }
}

#[cfg(test)]
mod tests {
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
}
