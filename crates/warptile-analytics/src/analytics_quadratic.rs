//! Tail probability of a weighted sum of chi-square variables with `d` degrees of freedom,
//! `Q = sum(lambda_j * chi2_d)`. With `d = 1` it is the null distribution of variance component tests
//! such as SKAT.
//!
//! The usual chain of approximations (Davies, a saddlepoint formula, moment matching) loses
//! accuracy in the far tail or gives up there. Here the inversion integral of the moment generating
//! function `M(s) = prod((1 - 2 lambda_j s)^(-d/2))`,
//!
//! ```text
//! P(Q > q) = 1/(2 pi i) * integral of M(s) exp(-q s) / s ds,
//! ```
//!
//! is taken along a hyperbola that crosses the real axis at the minimum of the integrand and opens
//! towards positive `s`. Seen from any of the singularities, which all lie on the real axis, it stays
//! at a distance in proportion to their size, so that the trapezoidal rule converges geometrically
//! however different the eigenvalues are.

use crate::analytics_linalg::dot;

/// Eigenvalues below this part of the largest are rounding noise.
const NEGLIGIBLE: f64 = 1e-12;
const RELATIVE_ACCURACY: f64 = 1e-9;
/// Least bend of the hyperbola in units of its width; the number of evaluations hardly depends on it.
const BEND: f64 = 0.15;
const MAX_REFINEMENTS: usize = 10;
const MAX_EVALUATIONS: usize = 100_000;

/// `P(sum(lambda_j * chi2_d) > q)` for non-negative `lambda` and `d = freedom`. `None` if all are zero
/// or a value is not finite.
pub(crate) fn mixture_tail(lambda: &[f64], freedom: f64, q: f64) -> Option<f64> {
    shifted_tail(lambda, freedom, &[], q)
}

/// The same if the normal variables of the squares do not have mean 0. `shifts` are variances and
/// squared means. They multiply `M(s)` by `exp(h s / (1 - 2 l s))` each, for `l` not above the largest
/// of `lambda`.
pub(crate) fn shifted_tail(
    lambda: &[f64],
    freedom: f64,
    shifts: &[(f64, f64)],
    q: f64,
) -> Option<f64> {
    let largest = lambda.iter().copied().fold(0.0, f64::max);
    if !q.is_finite()
        || !freedom.is_finite()
        || freedom <= 0.0
        || !largest.is_finite()
        || largest <= 0.0
    {
        return None;
    }
    let lambda: Vec<f64> = lambda
        .iter()
        .map(|l| l / largest)
        .filter(|l| *l > NEGLIGIBLE)
        .collect();
    let q = q / largest;
    if q <= 0.0 {
        return Some(1.0);
    }
    let shifts = shifts.iter().map(|(l, h)| (l / largest, h / largest));
    let shifts: Vec<(f64, f64)> = shifts.collect();
    let mean = freedom.mul_add(lambda.iter().sum(), shifts.iter().map(|s| s.1).sum());
    let contour = Contour::new(lambda, freedom, shifts, q, q >= mean);
    let area = contour.integrate()?;
    Some(if q >= mean { area } else { 1.0 - area }.clamp(0.0, 1.0))
}

/// `s(u) = centre + reach (cosh(u) - 1) + i width sinh(u)`.
struct Contour {
    lambda: Vec<f64>,
    freedom: f64,
    shifts: Vec<(f64, f64)>,
    q: f64,
    centre: f64,
    reach: f64,
    /// Distance over which the integrand falls off.
    width: f64,
    /// Logarithm of the integrand at the centre.
    peak: f64,
}

impl Contour {
    /// Right of the pole at 0 for the upper tail, left of it for the lower one.
    fn new(lambda: Vec<f64>, freedom: f64, shifts: Vec<(f64, f64)>, q: f64, upper: bool) -> Self {
        // Squared means over a power of 1 - 2 l s, and times a power of l.
        let shifted = |s: f64, power: i32, of_variance: i32| {
            let terms = shifts.iter();
            let terms = terms
                .map(|(l, h)| h * l.powi(of_variance) / (2.0 * l).mul_add(-s, 1.0).powi(power));
            terms.sum::<f64>()
        };
        // The derivative of the logarithm of the integrand, which rises on either side of the pole.
        let slope = |s: f64| {
            let terms = lambda.iter().map(|l| l / (2.0 * l).mul_add(-s, 1.0));
            freedom * terms.sum::<f64>() + shifted(s, 2, 0) - q - s.recip()
        };
        let (mut low, mut high) = if upper { (0.0, 0.5) } else { (-1.0, 0.0) };
        while !upper && slope(low) > 0.0 {
            low *= 2.0;
        }
        for _ in 0..60 {
            let middle = f64::midpoint(low, high);
            if slope(middle) > 0.0 {
                high = middle;
            } else {
                low = middle;
            }
        }
        let centre = f64::midpoint(low, high);
        let ratios = || lambda.iter().map(|l| l / (2.0 * l).mul_add(-centre, 1.0));
        let second = 2.0 * freedom * ratios().map(|r| r * r).sum::<f64>()
            + 4.0 * shifted(centre, 3, 1)
            + centre.powi(-2);
        let third = 8.0 * freedom * ratios().map(|r| r * r * r).sum::<f64>()
            + 24.0 * shifted(centre, 4, 2)
            - 2.0 * centre.powi(-3);
        // No wider than the distance to the singularity that it goes round: the first branch point at
        // 1/2, or the pole.
        let distance = if upper { 0.5 - centre } else { -centre };
        let width = second.sqrt().recip().min(distance);
        let bend = (third / (6.0 * second)).max(BEND * second / q);
        let logs = lambda.iter().map(|l| (-2.0 * l * centre).ln_1p());
        Self {
            peak: -0.5 * freedom * logs.sum::<f64>() + centre * shifted(centre, 1, 0)
                - q * centre
                - centre.abs().ln(),
            // A wider angle to the imaginary axis than 45 degrees would come close to the real one.
            reach: (2.0 * bend * width * width).min(width),
            width,
            centre,
            freedom,
            lambda,
            shifts,
            q,
        }
    }

    /// Imaginary part of the integrand relative to its value at the centre, times `ds / du`.
    fn at(&self, u: f64) -> f64 {
        let (sinh, cosh) = (u.sinh(), u.cosh());
        let re = self.reach.mul_add(cosh - 1.0, self.centre);
        let im = self.width * sinh;
        // The logarithm of the product, whose factors all have a phase between -pi and 0. Multiplying
        // them saves most logarithms.
        let (mut log, mut phase) = (0.0, 0.0);
        let mut product = (1.0_f64, 0.0_f64);
        for chunk in self.lambda.chunks(8) {
            for l in chunk {
                let factor = ((2.0 * l).mul_add(-re, 1.0), -2.0 * l * im);
                let next = (
                    product.0 * factor.0 - product.1 * factor.1,
                    product.0 * factor.1 + product.1 * factor.0,
                );
                // The phase falls by less than pi per factor; it passed -pi if the sign flipped up.
                let below = product.1 < 0.0 || (product.1 <= 0.0 && product.0 > 0.0);
                if below && next.1 > 0.0 {
                    phase -= 2.0 * std::f64::consts::PI;
                }
                product = next;
            }
            let size = product.0.hypot(product.1);
            log += size.ln();
            product = (product.0 / size, product.1 / size);
        }
        phase += product.1.atan2(product.0);
        let (mut real, mut imaginary) = (0.0, 0.0);
        for (l, h) in &self.shifts {
            // s / (1 - 2 l s)
            let below = ((2.0 * l).mul_add(-re, 1.0), -2.0 * l * im);
            let part = h / below.0.mul_add(below.0, below.1 * below.1);
            real += part * re.mul_add(below.0, im * below.1);
            imaginary += part * im.mul_add(below.0, -re * below.1);
        }
        let sign = self.centre.signum();
        let exponent =
            -0.5 * self.freedom * log + real - self.q * re - re.hypot(im).ln() - self.peak;
        let angle =
            -0.5 * self.freedom * phase + imaginary - self.q * im - (sign * im).atan2(sign * re);
        let derivative = (self.reach * sinh, self.width * cosh);
        exponent.exp()
            * derivative
                .0
                .mul_add(angle.sin(), derivative.1 * angle.cos())
    }

    /// `None` if the sum does not converge.
    fn integrate(&self) -> Option<f64> {
        // The area is at most a few times the peak.
        if self.peak < 2.0 * f64::MIN_POSITIVE.ln() {
            return Some(0.0);
        }
        let mut spacing = 1.0;
        // The integrand is symmetric, so half of the line is enough.
        let mut sum = 0.5 * self.at(0.0);
        let (mut first, mut step) = (spacing, spacing);
        let mut previous = f64::NAN;
        let mut evaluations = 0_usize;
        for _ in 0..MAX_REFINEMENTS {
            let mut u = first;
            let mut small = 0_u8;
            while small < 3 {
                let value = self.at(u);
                sum += value;
                small = if value.abs() < 1e-14 * sum.abs() {
                    small.saturating_add(1)
                } else {
                    0
                };
                u += step;
                evaluations = evaluations.saturating_add(1);
                if evaluations > MAX_EVALUATIONS || value.is_nan() {
                    return None;
                }
            }
            let area = sum * spacing / std::f64::consts::PI;
            if (area - previous).abs() <= RELATIVE_ACCURACY * area.abs() {
                return Some(area * self.peak.exp());
            }
            previous = area;
            // Add the points halfway between the present ones.
            (first, step) = (0.5 * spacing, spacing);
            spacing *= 0.5;
        }
        None
    }
}

/// Eigenvalues of a symmetric matrix given by its lower rows: Householder's reduction to
/// tridiagonal form, then the implicit QL method. `None` on values that are not finite.
pub(crate) fn symmetric_eigenvalues(rows: Vec<Vec<f64>>) -> Option<Vec<f64>> {
    eigenvalues_along(rows, Vec::new()).map(|(values, _)| values)
}

/// Eigenvalues, and the parts of the vector `along` in the direction of each eigenvector.
pub(crate) fn eigenvalues_along(
    rows: Vec<Vec<f64>>,
    mut along: Vec<f64>,
) -> Option<(Vec<f64>, Vec<f64>)> {
    let (diagonal, below) = tridiagonal(rows, &mut along)?;
    along.reverse();
    let values = tridiagonal_eigenvalues(diagonal, below, &mut along)?;
    Some((values, along))
}

/// Diagonal, and the entries below it followed by a zero, of a similar tridiagonal matrix. Its order is
/// the opposite one. `along` is turned with it, unless it is empty.
fn tridiagonal(mut rows: Vec<Vec<f64>>, along: &mut [f64]) -> Option<(Vec<f64>, Vec<f64>)> {
    let mut diagonal = Vec::with_capacity(rows.len());
    let mut below = Vec::with_capacity(rows.len());
    let mut p = Vec::with_capacity(rows.len().saturating_sub(1));
    // Each step takes the last row off and reflects the others.
    while let Some(mut last) = rows.pop() {
        diagonal.push(last.pop()?);
        let Some(&end) = last.last() else {
            break;
        };
        let norm = dot(&last, &last).sqrt();
        if !norm.is_finite() {
            return None;
        }
        let alpha = -norm.copysign(end);
        below.push(alpha);
        if norm == 0.0 {
            continue;
        }
        let mut v = last;
        *v.last_mut()? -= alpha;
        let half = 0.5 * dot(&v, &v);
        if half == 0.0 {
            continue;
        }
        let turn = dot(along, &v) / half;
        for (x, v) in along.iter_mut().zip(&v) {
            *x -= turn * v;
        }
        // p = A v / half, w = p - (p'v / (2 half)) v, A -= v w' + w v'
        p.clear();
        p.resize(v.len(), 0.0);
        for (i, row) in rows.iter().enumerate() {
            let (vi, mut sum) = (*v.get(i)?, 0.0);
            let (own, before) = row.split_last()?;
            for ((a, x), target) in before.iter().zip(&v).zip(&mut p) {
                sum += a * x;
                *target += a * vi;
            }
            *p.get_mut(i)? += own.mul_add(vi, sum);
        }
        for x in &mut p {
            *x /= half;
        }
        let shift = dot(&p, &v) / (2.0 * half);
        for (x, v) in p.iter_mut().zip(&v) {
            *x -= shift * v;
        }
        for (row, (vi, wi)) in rows.iter_mut().zip(v.iter().zip(&p)) {
            for (a, (vj, wj)) in row.iter_mut().zip(v.iter().zip(&p)) {
                *a -= vi * wj + wi * vj;
            }
        }
    }
    below.push(0.0);
    Some((diagonal, below))
}

fn tridiagonal_eigenvalues(
    mut d: Vec<f64>,
    mut e: Vec<f64>,
    along: &mut [f64],
) -> Option<Vec<f64>> {
    for first in 0..d.len() {
        for sweep in 0.. {
            // The first block ends at a negligible entry below the diagonal.
            let pairs = d.iter().zip(d.iter().skip(1)).zip(&e).skip(first);
            let coupled = pairs.take_while(|((a, b), e)| {
                let size = a.abs() + b.abs();
                size + e.abs() > size
            });
            let last = first.saturating_add(coupled.count());
            if last == first {
                break;
            }
            if sweep >= 60 {
                return None;
            }
            sweep_block(&mut d, &mut e, along, first, last)?;
        }
    }
    d.iter().all(|v| v.is_finite()).then_some(d)
}

/// One implicit QL step on the block from `first` to `last`.
fn sweep_block(
    d: &mut [f64],
    e: &mut [f64],
    along: &mut [f64],
    first: usize,
    last: usize,
) -> Option<()> {
    let (now, off) = (*d.get(first)?, *e.get(first)?);
    let ratio = (d.get(first.checked_add(1)?)? - now) / (2.0 * off);
    let mut carried = d.get(last)? - now + off / (ratio + ratio.hypot(1.0).copysign(ratio));
    let (mut sine, mut cosine, mut shift) = (1.0, 1.0, 0.0);
    for i in (first..last).rev() {
        let above = i.saturating_add(1);
        let (bulge, below) = (sine * e.get(i)?, cosine * e.get(i)?);
        let length = bulge.hypot(carried);
        *e.get_mut(above)? = length;
        if length == 0.0 {
            // The block has come apart.
            *d.get_mut(above)? -= shift;
            *e.get_mut(last)? = 0.0;
            return Some(());
        }
        (sine, cosine) = (bulge / length, carried / length);
        let shifted = d.get(above)? - shift;
        let turned = (d.get(i)? - shifted).mul_add(sine, 2.0 * cosine * below);
        shift = sine * turned;
        *d.get_mut(above)? = shifted + shift;
        carried = cosine.mul_add(turned, -below);
        if let Some([x, y]) = along.get_mut(i..=above) {
            (*x, *y) = (cosine * *x - sine * *y, sine * *x + cosine * *y);
        }
    }
    *d.get_mut(first)? -= shift;
    *e.get_mut(first)? = carried;
    *e.get_mut(last)? = 0.0;
    Some(())
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss,
    clippy::float_cmp
)]
#[path = "analytics_quadratic_tests.rs"]
mod tests;
