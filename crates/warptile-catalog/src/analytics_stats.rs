//! Ordinary least squares with an intercept, and the Student-t tail probability it needs.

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
        Some(slope_of(sxx, sxy, syy, df))
    }
}

/// Slope from sums of squares and products left after removing all other predictors, with `df`
/// residual degrees of freedom.
pub(crate) fn slope_of(sxx: f64, sxy: f64, syy: f64, df: f64) -> Slope {
    let beta = sxy / sxx;
    let residual = beta.mul_add(-sxy, syy).max(0.0);
    let se = (residual / df / sxx).sqrt();
    let t = beta / se;
    Slope {
        beta,
        se,
        t,
        p: student_t_two_sided_p(t, df),
    }
}

/// Two-sided tail probability `P(|T| >= |t|)` of Student's t distribution.
pub(crate) fn student_t_two_sided_p(t: f64, df: f64) -> f64 {
    if t.is_nan() {
        return f64::NAN;
    }
    if t.is_infinite() {
        return 0.0;
    }
    let t2 = t * t;
    // P = I_x(df/2, 1/2) with x = df / (df + t^2); 1 - x is formed directly to stay exact near 1.
    incomplete_beta(0.5 * df, 0.5, df / (df + t2), t2 / (df + t2))
}

/// Regularized incomplete beta function `I_x(a, b)`; `y` must equal `1 - x`.
fn incomplete_beta(a: f64, b: f64, x: f64, y: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if y <= 0.0 {
        return 1.0;
    }
    let ln_y = if y < 0.5 { y.ln() } else { (-x).ln_1p() };
    let ln_x = if x < 0.5 { x.ln() } else { (-y).ln_1p() };
    let front = b
        .mul_add(
            ln_y,
            a.mul_add(ln_x, ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b)),
        )
        .exp();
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
fn ln_gamma(x: f64) -> f64 {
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

    fn close(actual: f64, expected: f64, tol: f64) {
        assert!(
            (actual - expected).abs() <= tol * expected.abs(),
            "actual {actual:e}, expected {expected:e}"
        );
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
}
