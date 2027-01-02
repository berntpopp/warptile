//! Ordinary least squares with an intercept, and the Student-t tail probability it needs.

use crate::analytics::u64_to_f64;

/// Accumulated sums of one regression of a phenotype on allele dosage.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct RegressionSums {
    /// Observations with both genotype and phenotype.
    pub(crate) n: f64,
    pub(crate) x: f64,
    pub(crate) xx: f64,
    pub(crate) y: f64,
    pub(crate) yy: f64,
    pub(crate) xy: f64,
}

/// Slope estimate of a simple linear regression.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Slope {
    pub(crate) beta: f64,
    pub(crate) se: f64,
    pub(crate) t: f64,
    pub(crate) p: f64,
}

impl RegressionSums {
    /// `None` when the slope is undefined: fewer than three observations, or a constant genotype
    /// or phenotype.
    pub(crate) fn slope(&self) -> Option<Slope> {
        let df = self.n - 2.0;
        if df < 1.0 {
            return None;
        }
        let sxx = self.xx - self.x * self.x / self.n;
        let syy = self.yy - self.y * self.y / self.n;
        let sxy = self.xy - self.x * self.y / self.n;
        if sxx <= 1e-12 * self.xx || syy <= 1e-12 * self.yy {
            return None;
        }
        Some(slope_of(sxx, sxy, syy, &StudentT::new(df)))
    }
}

/// Slope from sums of squares and products left after removing all other predictors. `residuals` has
/// the residual degrees of freedom.
pub(crate) fn slope_of(sxx: f64, sxy: f64, syy: f64, residuals: &StudentT) -> Slope {
    let beta = sxy / sxx;
    let residual = beta.mul_add(-sxy, syy).max(0.0);
    let se = (residual / residuals.df / sxx).sqrt();
    let t = beta / se;
    Slope {
        beta,
        se,
        t,
        p: residuals.two_sided_p(t),
    }
}

/// Student's t distribution.
#[derive(Debug, Clone, Copy)]
pub(crate) struct StudentT {
    pub(crate) df: f64,
    /// `-ln B(df / 2, 1 / 2)` with the beta function `B`, which takes longer than the rest.
    scale: f64,
}

impl StudentT {
    pub(crate) fn new(df: f64) -> Self {
        Self {
            df,
            scale: ln_inverse_beta(0.5 * df, 0.5),
        }
    }

    /// Two-sided tail probability `P(|T| >= |t|)`.
    pub(crate) fn two_sided_p(&self, t: f64) -> f64 {
        if t.is_nan() {
            return f64::NAN;
        }
        if t.is_infinite() {
            return 0.0;
        }
        let (df, t2) = (self.df, t * t);
        // P = I_x(df/2, 1/2) with x = df / (df + t^2); 1 - x is formed directly to stay exact near 1.
        let (x, y) = (df / (df + t2), t2 / (df + t2));
        incomplete_beta(0.5 * df, 0.5, x, y, self.scale)
    }
}

/// Tail probability `P(X >= x)` of the chi-square distribution with one degree of freedom.
pub(crate) fn chi_square_1_tail(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    let z = (0.5 * x.max(0.0)).sqrt();
    let front = (-z * z).exp() / std::f64::consts::PI.sqrt();
    if z < 2.0 {
        // erf(z) = 2 exp(-z^2) / sqrt(pi) * sum of 2^n z^(2n+1) / (2n+1)!!
        let (mut term, mut sum, mut odd) = (z, z, 1.0);
        while term > 1e-17 * sum {
            odd += 2.0;
            term *= 2.0 * z * z / odd;
            sum += term;
        }
        return (-2.0 * front).mul_add(sum, 1.0);
    }
    // Continued fraction of erfc, evaluated from a depth at which it has converged for z >= 2.
    let tail = (1..=80_u32)
        .rev()
        .fold(z, |tail, k| z + 0.5 * f64::from(k) / tail);
    front / tail
}

/// Two-sided Fisher's exact test of a 2x2 table: the probability, with the margins given, of all
/// tables that are no more likely than this one.
pub(crate) fn fisher_exact_two_sided([a, b]: [u64; 2], [c, d]: [u64; 2]) -> f64 {
    let (row, column, other) = (
        a.saturating_add(b),
        a.saturating_add(c),
        c.saturating_add(d),
    );
    if row == 0 || other == 0 || column == 0 || b.saturating_add(d) == 0 {
        return 1.0;
    }
    let low = column.saturating_sub(other);
    let high = row.min(column);
    // Probability of `k + 1` in the first cell over that of `k`.
    let ratio = |k: u64| {
        let up = u64_to_f64(row.saturating_sub(k)) * u64_to_f64(column.saturating_sub(k));
        let rest = other
            .saturating_add(k)
            .saturating_add(1)
            .saturating_sub(column);
        up / (u64_to_f64(k.saturating_add(1)) * u64_to_f64(rest))
    };
    // Relative to this table, so that a table far from the most likely one does not underflow.
    let (mut extreme, mut total) = (1.0, 1.0);
    let mut add = |relative: f64| {
        total += relative;
        if relative <= 1.0 + 1e-7 {
            extreme += relative;
        }
    };
    let mut relative = 1.0;
    for k in a..high {
        relative *= ratio(k);
        add(relative);
    }
    relative = 1.0;
    for k in (low..a).rev() {
        relative /= ratio(k);
        add(relative);
    }
    if total.is_finite() {
        extreme / total
    } else {
        0.0
    }
}

/// Logarithm of the inverse of the beta function.
fn ln_inverse_beta(a: f64, b: f64) -> f64 {
    ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b)
}

/// Regularized incomplete beta function `I_x(a, b)`; `y` must equal `1 - x`.
pub(crate) fn regularized_beta(a: f64, b: f64, x: f64, y: f64) -> f64 {
    incomplete_beta(a, b, x, y, ln_inverse_beta(a, b))
}

/// Regularized incomplete beta function `I_x(a, b)`; `y` must equal `1 - x`, and `scale`
/// [`ln_inverse_beta`].
fn incomplete_beta(a: f64, b: f64, x: f64, y: f64, scale: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if y <= 0.0 {
        return 1.0;
    }
    let ln_y = if y < 0.5 { y.ln() } else { (-x).ln_1p() };
    let ln_x = if x < 0.5 { x.ln() } else { (-y).ln_1p() };
    let front = b.mul_add(ln_y, a.mul_add(ln_x, scale)).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        front * beta_fraction(a, b, x) / a
    } else {
        1.0 - front * beta_fraction(b, a, y) / b
    }
}

/// Continued fraction of the incomplete beta function (modified Lentz method).
#[expect(
    clippy::many_single_char_names,
    reason = "names follow the published algorithm"
)]
fn beta_fraction(a: f64, b: f64, x: f64) -> f64 {
    const TINY: f64 = 1e-300;
    let guard = |v: f64| if v.abs() < TINY { TINY } else { v };
    let mut c = 1.0;
    let mut d = 1.0 / guard(1.0 - (a + b) * x / (a + 1.0));
    let mut h = d;
    for m in 1..=10_000_u32 {
        let m = f64::from(m);
        let even = m * (b - m) * x / ((a + 2.0 * m - 1.0) * (a + 2.0 * m));
        d = 1.0 / guard(even.mul_add(d, 1.0));
        c = guard(1.0 + even / c);
        h *= d * c;
        let odd = -(a + m) * (a + b + m) * x / ((a + 2.0 * m) * (a + 2.0 * m + 1.0));
        d = 1.0 / guard(odd.mul_add(d, 1.0));
        c = guard(1.0 + odd / c);
        let step = d * c;
        h *= step;
        if (step - 1.0).abs() < 1e-15 {
            break;
        }
    }
    h
}

/// Natural logarithm of the gamma function for `x > 0` (Stirling series after recurrence).
pub(crate) fn ln_gamma(x: f64) -> f64 {
    let mut shift = 0.0;
    let mut z = x;
    while z < 15.0 {
        shift += z.ln();
        z += 1.0;
    }
    let inv = 1.0 / z;
    let inv2 = inv * inv;
    let series = inv
        * (1.0 / 12.0
            - inv2 * (1.0 / 360.0 - inv2 * (1.0 / 1260.0 - inv2 * (1.0 / 1680.0 - inv2 / 1188.0))));
    (z - 0.5).mul_add(z.ln(), -z) + 0.5 * (2.0 * std::f64::consts::PI).ln() + series - shift
}

#[cfg(test)]
mod tests {
    use super::*;

    fn student_t_two_sided_p(t: f64, df: f64) -> f64 {
        StudentT::new(df).two_sided_p(t)
    }

    fn close(actual: f64, expected: f64, tol: f64) {
        assert!(
            (actual - expected).abs() <= tol * expected.abs(),
            "actual {actual:e}, expected {expected:e}"
        );
    }

    #[test]
    fn chi_square_tail_matches_known_values() {
        assert!((chi_square_1_tail(0.0) - 1.0).abs() < 1e-15);
        close(chi_square_1_tail(1.0), 0.317_310_507_862_914_1, 1e-14);
        close(chi_square_1_tail(3.841_458_820_694_124), 0.05, 1e-13);
        // Either side of the change of method, and far out.
        close(chi_square_1_tail(8.0), 0.004_677_734_981_047_266, 1e-13);
        close(
            chi_square_1_tail(8.0 - 1e-12),
            0.004_677_734_981_049_834,
            1e-11,
        );
        close(chi_square_1_tail(100.0), 1.523_970_604_832_105e-23, 1e-13);
    }

    #[test]
    fn fisher_matches_enumeration() {
        let binomial =
            |n: u64, k: u64| (0..k).fold(1.0, |b, i| b * u64_to_f64(n - i) / u64_to_f64(i + 1));
        for (a, b, c, d) in (0..2_401_u64).map(|i| (i % 7, i / 7 % 7, i / 49 % 7, i / 343)) {
            let (row, other, column) = (a + b, c + d, a + c);
            let p = |k: u64| {
                if k > row || k > column || column - k > other {
                    return 0.0;
                }
                binomial(row, k) * binomial(other, column - k) / binomial(row + other, column)
            };
            let expected: f64 = (0..=column)
                .map(p)
                .filter(|&q| q <= p(a) * (1.0 + 1e-7))
                .sum();
            close(fisher_exact_two_sided([a, b], [c, d]), expected, 1e-12);
        }
        assert!(fisher_exact_two_sided([3_000, 0], [0, 3_000]) < 1e-300);
    }

    #[test]
    fn t_tail_matches_closed_forms() {
        // df = 1 (Cauchy): P = 1 - 2/pi * atan(t); t = 1 gives 1/2.
        close(student_t_two_sided_p(1.0, 1.0), 0.5, 1e-13);
        // df = 2: P = 1 - t / sqrt(t^2 + 2).
        for t in [0.1_f64, 1.0, 3.0, 40.0] {
            let expected = 2.0 / ((t * t + 2.0) + t * (t * t + 2.0).sqrt());
            close(student_t_two_sided_p(t, 2.0), expected, 1e-12);
        }
        close(
            student_t_two_sided_p(-3.0, 2.0),
            student_t_two_sided_p(3.0, 2.0),
            1e-15,
        );
        close(student_t_two_sided_p(0.0, 7.0), 1.0, 1e-15);
        // df = 4: P = 1 - s * (3 - s^2) / 2 with s = t / sqrt(t^2 + 4); t = 2 gives s = 1/sqrt(2).
        let s = std::f64::consts::FRAC_1_SQRT_2;
        close(student_t_two_sided_p(2.0, 4.0), 1.0 - s * 2.5 / 2.0, 1e-13);
    }

    #[test]
    #[allow(clippy::unwrap_used)]
    fn slope_matches_hand_computed_regression() {
        // x = 0,1,2,1  y = 1,2,4,3: Sxx = 2, Sxy = 3, Syy = 5, SSE = 0.5, df = 2.
        let mut sums = RegressionSums::default();
        for (x, y) in [(0.0, 1.0), (1.0, 2.0), (2.0, 4.0), (1.0, 3.0)] {
            sums.n += 1.0;
            sums.x += x;
            sums.xx += x * x;
            sums.y += y;
            sums.yy += y * y;
            sums.xy += x * y;
        }
        let slope = sums.slope().unwrap();
        close(slope.beta, 1.5, 1e-14);
        close(slope.se, 0.125_f64.sqrt(), 1e-14);
        close(slope.t, 18.0_f64.sqrt(), 1e-13);
        // P(df = 2) = 1 - sqrt(18/20).
        close(slope.p, 1.0 - 0.9_f64.sqrt(), 1e-12);
    }

    #[test]
    fn slope_is_undefined_without_variation() {
        let constant = RegressionSums {
            n: 5.0,
            x: 5.0,
            xx: 5.0,
            y: 3.0,
            yy: 9.0,
            xy: 3.0,
        };
        assert!(constant.slope().is_none());
        assert!(RegressionSums::default().slope().is_none());
    }

    #[test]
    #[allow(clippy::unwrap_used)]
    fn mean_af_does_not_depend_on_how_windows_are_split() {
        use crate::analytics_stats_count::types::{StatsSummary, make_stats_site};
        let uid = warptile_core::AlleleUid::from_bytes([0; 64]).unwrap();
        let site = make_stats_site(0, uid, b"A", b"G", String::new(), None);
        let counts: Vec<u64> = (1..=5_000).map(|i| i * 7_919 % 6_404).collect();
        let mean = |chunk: usize| {
            let mut total = StatsSummary::default();
            for part in counts.chunks(chunk) {
                let mut acc = StatsSummary::default();
                for &ac in part {
                    acc.add_site(&site, ac, 6_404);
                }
                total.merge(&acc);
            }
            total.finalize();
            total.mean_af
        };
        let exact = f64::from(u32::try_from(counts.iter().sum::<u64>()).unwrap()) / 6_404.0 / 5e3;
        close(mean(5_000), exact, 1e-15);
        for chunk in [1, 7, 64, 999] {
            assert_eq!(mean(chunk).to_bits(), mean(5_000).to_bits(), "{chunk}");
        }
    }
}
