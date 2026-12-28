//! Tests of the weighted scores of several markers together: SKAT, and SKAT-O.
//!
//! The scores have a normal distribution with a known covariance if no marker has an effect. SKAT (Wu
//! et al. 2011) adds up their squares, a burden test squares their sum. SKAT-O (Lee et al. 2012) takes
//! the best of several mixtures `(1 - r) * SKAT + r * burden` and corrects for the choice. Given the
//! sum of the scores, the choice comes down to a limit for the sum of their squares, so that the p-value
//! is an integral over one normal variable.
//!
//! The usual calculation takes the squares given the sum for independent of it, inverts the quantiles
//! by matched moments, and subtracts the integral from 1. In the tail that is off by a factor of two and
//! more. Here nothing is approximated: given the sum, the scores are normal with means in proportion to
//! it, and the integral is that of the upper tail.

use crate::analytics_linalg::dot;
use crate::analytics_quadratic::{
    eigenvalues_along, mixture_tail, shifted_tail, symmetric_eigenvalues,
};
use crate::analytics_stats::chi_square_1_tail;

/// Shares of the burden test that SKAT-O tries before 1.
const SHARES: [f64; 7] = [0.0, 0.01, 0.04, 0.09, 0.16, 0.25, 0.5];
/// Below this p-value, there is only an upper limit for that of SKAT-O.
const SMALLEST: f64 = 1e-290;
/// Largest difference of two rules for a part of the integral, which is far more than the error of the
/// better one, in units of the smallest p-value of the mixtures.
const ACCURACY: f64 = 1e-3;
/// The scores have no variation but that of their sum if less than this part is left.
const NEGLIGIBLE: f64 = 1e-10;
/// Nodes and weights of the Gauss-Legendre rule with six points on -1 to 1; both signs.
const NODES: [(f64, f64); 3] = [
    (0.238_619_186_083_196_9, 0.467_913_934_572_691),
    (0.661_209_386_466_264_5, 0.360_761_573_048_138_6),
    (0.932_469_514_203_152, 0.171_324_492_379_170_3),
];

/// Weighted scores of markers.
pub(crate) struct Kernel {
    pub(crate) scores: Vec<f64>,
    /// Their covariance without an effect; the lower rows.
    pub(crate) covariance: Vec<Vec<f64>>,
    /// Variance that sums of squares have beyond that of normal scores.
    pub(crate) excess: Excess,
}

/// Fourth cumulants of the residuals times the products of two coefficients of a subject: `a` is its
/// coefficient in the sum of squares, and `b` that in the square of the sum.
#[derive(Default, Clone, Copy)]
pub(crate) struct Excess {
    pub(crate) aa: f64,
    pub(crate) ab: f64,
    pub(crate) bb: f64,
}

/// Distribution of a sum of squares of normal variables.
struct Mixture {
    eigenvalues: Vec<f64>,
    freedom: f64,
}

impl Mixture {
    /// `excess` is the variance beyond that of the squares. Fewer degrees of freedom at the same mean
    /// raise the variance to the right value.
    fn new(covariance: Vec<Vec<f64>>, excess: f64) -> Option<Self> {
        symmetric_eigenvalues(covariance).map(|values| Self::of(values, excess))
    }

    fn of(mut eigenvalues: Vec<f64>, excess: f64) -> Self {
        let mut freedom = 1.0;
        if excess > 0.0 {
            let ratio = 1.0 + excess / (2.0 * dot(&eigenvalues, &eigenvalues));
            for l in &mut eigenvalues {
                *l *= ratio;
            }
            freedom = ratio.recip();
        }
        Self {
            eigenvalues,
            freedom,
        }
    }

    fn tail(&self, q: f64) -> Option<f64> {
        mixture_tail(&self.eigenvalues, self.freedom, q)
    }
}

impl Kernel {
    /// The p-value of SKAT.
    pub(crate) fn skat(&self) -> Option<f64> {
        let mixture = Mixture::new(self.covariance.clone(), self.excess.aa)?;
        mixture.tail(dot(&self.scores, &self.scores))
    }

    /// Raises the variance of the sum of the scores to `variance` if it is smaller, and that of the
    /// scores in proportion.
    pub(crate) fn raise_to(&mut self, variance: f64) {
        let ratio = variance / self.row_sums().iter().sum::<f64>();
        if ratio > 1.0 && ratio.is_finite() {
            for x in self.covariance.iter_mut().flatten() {
                *x *= ratio;
            }
            let Excess { aa, ab, bb } = &mut self.excess;
            for x in [aa, ab, bb] {
                *x *= ratio * ratio;
            }
        }
    }

    /// Covariance of each score with the sum of all.
    fn row_sums(&self) -> Vec<f64> {
        let mut out = vec![0.0; self.scores.len()];
        for (i, row) in self.covariance.iter().enumerate() {
            let mut own = 0.0;
            for (j, (x, sum)) in row.iter().zip(&mut out).enumerate() {
                own += x;
                if i != j {
                    *sum += x;
                }
            }
            if let Some(sum) = out.get_mut(i) {
                *sum += own;
            }
        }
        out
    }

    /// The p-value of SKAT-O.
    pub(crate) fn skat_o(&self) -> Option<f64> {
        let with_sum = self.row_sums();
        let of_sum: f64 = with_sum.iter().sum();
        let of_all: f64 = self.covariance.iter().filter_map(|row| row.last()).sum();
        if of_sum <= NEGLIGIBLE * of_all {
            return self.skat();
        }
        let squares = dot(&self.scores, &self.scores);
        let square = self.scores.iter().sum::<f64>().powi(2);
        let of_burden = |q: f64| chi_square_1_tail(q / of_sum);
        let burden = of_burden(square);
        let mut mixtures = Vec::with_capacity(SHARES.len());
        let mut least = burden;
        for share in SHARES {
            let mixture = self.mixture(share, &with_sum, of_sum)?;
            let q = (1.0 - share).mul_add(squares, share * square);
            let p = mixture.tail(q)?;
            least = least.min(p);
            mixtures.push((share, mixture, (q, p)));
        }
        let limit = 8.0 * least;
        if least < SMALLEST {
            return Some(limit);
        }
        // What is left of the scores without their sum.
        let mut rest = self.covariance.clone();
        for (row, x) in rest.iter_mut().zip(&with_sum) {
            for (value, y) in row.iter_mut().zip(&with_sum) {
                *value -= x * y / of_sum;
            }
        }
        let left: f64 = rest.iter().filter_map(|row| row.last()).sum();
        if left <= NEGLIGIBLE * of_all {
            return Some(least);
        }
        // The limit that the sum of squares must reach in each mixture is a line in the square of the
        // standardised sum.
        let mut limits = Vec::with_capacity(mixtures.len());
        for (share, mixture, known) in &mixtures {
            let q = quantile(|q| mixture.tail(q), *known, least)?;
            limits.push((q / (1.0 - share), share * of_sum / (1.0 - share)));
        }
        let end = quantile(|q| Some(of_burden(q)), (square, burden), least)?;
        let rest = Rest::new(rest, with_sum, of_sum, self.excess)?;
        let density = |z: f64| {
            let lines = limits.iter().map(|(q, slope)| slope.mul_add(-z * z, *q));
            let tail = rest.tail(z, lines.fold(f64::INFINITY, f64::min))?;
            Some(tail * (-0.5 * z * z).exp() * (2.0 / std::f64::consts::PI).sqrt())
        };
        let end = (end / of_sum).sqrt();
        let area = integrate(&density, (0.0, end), ACCURACY * least)?;
        // It is one of eight tests, and not better than the best of them.
        Some((least + area).clamp(least, limit.min(1.0)))
    }

    /// Distribution of a mixture. The burden is not corrected for its kurtosis, as if it were tested
    /// alone.
    fn mixture(&self, share: f64, with_sum: &[f64], of_sum: f64) -> Option<Mixture> {
        // With K = (1 - r) I + r 11', the eigenvalues are those of sqrt(K) * covariance * sqrt(K).
        // The root is a I + b 11'.
        let n = with_sum.iter().map(|_| 1.0).sum::<f64>();
        let a = (1.0 - share).sqrt();
        let b = (share.mul_add(n - 1.0, 1.0).sqrt() - a) / n;
        let rows = self.covariance.iter().zip(with_sum).map(|(row, x)| {
            let values = row.iter().zip(with_sum);
            let values = values.map(|(v, y)| a * a * v + a * b * (x + y) + b * b * of_sum);
            values.collect()
        });
        let Excess { aa, ab, .. } = self.excess;
        let excess = (1.0 - share) * (1.0 - share).mul_add(aa, 2.0 * share * ab);
        Mixture::new(rows.collect(), excess)
    }
}

/// The sum of the squares of the scores, given their standardised sum.
struct Rest {
    /// Of the part of the scores that does not depend on their sum.
    mixture: Mixture,
    /// Variances of this part, and the squared means that the scores have if the sum is 1.
    shifts: Vec<(f64, f64)>,
}

impl Rest {
    /// `covariance` is that of the scores without their sum.
    fn new(
        covariance: Vec<Vec<f64>>,
        mut with_sum: Vec<f64>,
        of_sum: f64,
        excess: Excess,
    ) -> Option<Self> {
        // This part of the squares is their sum less a multiple of the square of the sum.
        let less = dot(&with_sum, &with_sum) / (of_sum * of_sum);
        let excess = less.mul_add(less.mul_add(excess.bb, -2.0 * excess.ab), excess.aa);
        for x in &mut with_sum {
            *x /= of_sum.sqrt();
        }
        let (values, means) = eigenvalues_along(covariance, with_sum)?;
        let values: Vec<f64> = values.into_iter().map(|l| l.max(0.0)).collect();
        let shifts = values.iter().zip(means).map(|(l, x)| (*l, x * x));
        let shifts = shifts.collect();
        Some(Self {
            shifts,
            mixture: Mixture::of(values, excess),
        })
    }

    fn tail(&self, sum: f64, q: f64) -> Option<f64> {
        let shifts = self.shifts.iter().map(|(l, h)| (*l, h * sum * sum));
        let shifts: Vec<(f64, f64)> = shifts.collect();
        let Mixture {
            eigenvalues,
            freedom,
        } = &self.mixture;
        shifted_tail(eigenvalues, *freedom, &shifts, q)
    }
}

/// Where `tail`, which falls, reaches `p`. It is `at.1`, not less than `p`, at `at.0`.
fn quantile(tail: impl Fn(f64) -> Option<f64>, at: (f64, f64), p: f64) -> Option<f64> {
    let excess = |tail: f64| (tail / p).ln();
    let (mut low, mut above) = (at.0, excess(at.1));
    if above <= 1e-9 {
        return Some(low);
    }
    // An exponential tail is a line.
    let mut high = low.max(f64::MIN_POSITIVE) * 2.0;
    let mut below = excess(tail(high)?);
    while below > 0.0 {
        (low, above) = (high, below);
        high *= 2.0;
        below = excess(tail(high)?);
    }
    let mut last = 0_i8;
    for _ in 0..200 {
        let middle = (high - low).mul_add(above / (above - below), low);
        let value = excess(tail(middle)?);
        if value.abs() < 1e-6 || high - low <= 1e-14 * high {
            return Some(middle);
        }
        // An end that stays twice counts half, so that the interval shrinks from both sides.
        if value > 0.0 {
            (low, above) = (middle, value);
            if last > 0 {
                below *= 0.5;
            }
            last = 1;
        } else {
            (high, below) = (middle, value);
            if last < 0 {
                above *= 0.5;
            }
            last = -1;
        }
    }
    None
}

/// Integral of a smooth function with an error of about `accuracy`.
fn integrate(
    of: &impl Fn(f64) -> Option<f64>,
    (start, end): (f64, f64),
    accuracy: f64,
) -> Option<f64> {
    let rule = |from: f64, to: f64| {
        let (middle, half) = (f64::midpoint(from, to), 0.5 * (to - from));
        let mut sum = 0.0;
        for (node, weight) in NODES {
            sum += weight * (of(half.mul_add(-node, middle))? + of(half.mul_add(node, middle))?);
        }
        Some(sum * half)
    };
    // Pieces that are left, with their area by one rule and how often they were halved.
    let mut left = vec![(start, end, rule(start, end)?, 0_u8)];
    let mut area = 0.0;
    while let Some((from, to, whole, depth)) = left.pop() {
        let middle = f64::midpoint(from, to);
        let halves = [rule(from, middle)?, rule(middle, to)?];
        let sum: f64 = halves.iter().sum();
        if (sum - whole).abs() <= accuracy || depth >= 40 {
            area += sum;
            continue;
        }
        let depth = depth.saturating_add(1);
        let [first, second] = halves;
        left.push((middle, to, second, depth));
        left.push((from, middle, first, depth));
    }
    Some(area)
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]
#[path = "analytics_kernel_tests.rs"]
mod tests;
