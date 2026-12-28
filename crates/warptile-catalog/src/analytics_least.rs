//! The smallest value of a function of one number.

use crate::analytics::u64_to_f64;

/// The result is as close as this.
const PRECISION: f64 = 3e-8;
const MAX_STEPS: usize = 100;

/// Where `deviance` is least between 0 and `end`; points where it is `None` are not possible. `near` is a
/// point that is probably as close to the result as the second number. If that is so, the result is the
/// lowest point of a parabola, whose error falls with the square of the distance.
pub(crate) fn least(
    end: f64,
    near: Option<(f64, f64)>,
    deviance: impl Fn(f64) -> Option<f64>,
) -> f64 {
    const STEPS: u32 = 10;
    let value = |x: f64| {
        let found = deviance(x).filter(|v| !v.is_nan());
        (x, found.unwrap_or(f64::INFINITY))
    };
    if let Some((start, distance)) = near {
        let range = (start - distance, start + distance);
        if range.0 > 0.0 && range.1 < end {
            let points = [start, range.0, range.1].map(value);
            let lowest = start + to_lowest(points);
            if points.iter().all(|p| p.1 < f64::INFINITY)
                && curves_up(points)
                && lowest > range.0
                && lowest < range.1
            {
                return lowest;
            }
        }
    }
    let grid = |i: u32| end * u64_to_f64(u64::from(i)) / f64::from(STEPS);
    let points: Vec<(f64, f64)> = (0..=STEPS).map(|i| value(grid(i))).collect();
    // The first of the lowest.
    let lower = |a: usize, b: usize| {
        let at = |nth: usize| points.get(nth).map_or(f64::INFINITY, |p| p.1);
        if at(b) < at(a) { b } else { a }
    };
    let nth = (0..points.len()).fold(0, lower);
    let first = nth.saturating_sub(1).min(points.len().saturating_sub(3));
    if let Some(&[low, middle, high]) = points.get(first..).and_then(|p| p.first_chunk()) {
        if nth == first + 1 {
            return within((low.0, high.0), [middle, low, high], value).0;
        }
        let (border, inner) = if nth == first {
            (low, middle)
        } else {
            (high, middle)
        };
        let range = (border.0.min(inner.0), border.0.max(inner.0));
        let golden = GOLDEN.mul_add(inner.0 - border.0, border.0);
        let found = within(range, [value(golden); 3], value);
        // At a border the search only comes close.
        return if border.1 <= found.1 {
            border.0
        } else {
            found.0
        };
    }
    0.0
}

/// The part of the longer side of a range at which the golden section divides it.
const GOLDEN: f64 = 0.381_966_011_250_105_1;

/// Numerator and half of the denominator of the way from the first of three points to the lowest point of
/// their parabola.
fn parabola([a, b, c]: [(f64, f64); 3]) -> (f64, f64) {
    let of_b = (a.0 - b.0) * (a.1 - c.1);
    let of_c = (a.0 - c.0) * (a.1 - b.1);
    ((a.0 - b.0) * of_b - (a.0 - c.0) * of_c, of_c - of_b)
}

/// The way from the first of three points to the lowest point of their parabola.
fn to_lowest(points: [(f64, f64); 3]) -> f64 {
    let (up, down) = parabola(points);
    0.5 * up / down
}

/// Whether the parabola through three points has a lowest point.
fn curves_up([a, b, c]: [(f64, f64); 3]) -> bool {
    let slope = |p: (f64, f64)| (p.1 - a.1) / (p.0 - a.0);
    (slope(c) - slope(b)) * (c.0 - b.0) > 0.0
}

/// The least value within a range, by parabolas through the three best points, and by the golden
/// section where these do not help (Brent 1973). The three points are the best so far, inside of the
/// range, and the next two.
fn within(
    (mut low, mut high): (f64, f64),
    [mut best, mut second, mut third]: [(f64, f64); 3],
    value: impl Fn(f64) -> (f64, f64),
) -> (f64, f64) {
    // The last two steps.
    let (mut step, mut before) = (high - low, high - low);
    for _ in 0..MAX_STEPS {
        let middle = f64::midpoint(low, high);
        if (best.0 - middle).abs() + 0.5 * (high - low) <= 2.0 * PRECISION {
            break;
        }
        let to = best.0 + to_lowest([best, second, third]);
        // A parabola has to make steps shorter, or it may never end. NaN fails every comparison.
        let is_useful = (to - best.0).abs() < 0.5 * before.abs() && to > low && to < high;
        before = step;
        step = if is_useful {
            to - best.0
        } else {
            before = if best.0 < middle { high } else { low } - best.0;
            GOLDEN * before
        };
        if step.abs() < PRECISION {
            step = PRECISION.copysign(if is_useful { step } else { middle - best.0 });
        }
        let next = value(best.0 + step);
        if next.1 <= best.1 {
            if next.0 < best.0 {
                high = best.0;
            } else {
                low = best.0;
            }
            (third, second, best) = (second, best, next);
        } else {
            if next.0 < best.0 {
                low = next.0;
            } else {
                high = next.0;
            }
            if next.1 <= second.1 || second.0.to_bits() == best.0.to_bits() {
                (third, second) = (second, next);
            } else if next.1 <= third.1
                || third.0.to_bits() == best.0.to_bits()
                || third.0.to_bits() == second.0.to_bits()
            {
                third = next;
            }
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use std::cell::Cell;

    use super::*;

    #[test]
    fn the_least_value_is_found_in_few_steps() {
        for (at, expected) in [
            (0.0, 0.0),
            (-1.0, 0.0),
            (0.31, 0.31),
            (0.95, 0.95),
            (3.0, 0.99),
        ] {
            let calls = Cell::new(0);
            let deviance = |x: f64| {
                calls.set(calls.get() + 1);
                Some((x - at).powi(2) + (x - at).powi(4) + 5.0)
            };
            let found = least(0.99, None, deviance);
            assert!((found - expected).abs() < 1e-7, "{at}: {found}");
            assert!(calls.get() < 45, "{at}: {}", calls.get());
            // Close to it, and not.
            for near in [found + 1e-3, 0.5] {
                let again = least(0.99, Some((near, 2e-3)), deviance);
                assert!((again - found).abs() < 1e-5, "{at}: {again}");
            }
        }
    }

    #[test]
    fn impossible_points_are_avoided() {
        // Possible below 0.5, with the least value close to that or before.
        for weight in [0.0, 1e-3] {
            let deviance = |x: f64| (x < 0.5).then(|| (x - 0.25).powi(2) - weight * (0.5 - x).ln());
            let found = least(0.99, None, deviance);
            let slope = |x: f64| 2.0 * (x - 0.25) + weight / (0.5 - x);
            assert!(slope(found).abs() < 1e-6, "{found}");
        }
    }
}
