//! The sparse burden association test (Ziyatdinov et al. 2024): several overlapping burdens together,
//! with effects in one direction.
//!
//! The effects are fitted by least squares under the condition that none is negative. Without an
//! effect, the reduction of the squares has a mixture of chi-square distributions, one per number of
//! effects that are not 0. The shares of the mixture are found by fitting random scores. The other
//! direction is tested in the same way, and the two p-values are combined.

use crate::analytics::u64_to_f64;
use crate::analytics_genes::cauchy_combination;
use crate::analytics_linalg::{cholesky, dot, solve_lower, solve_lower_transposed};
use crate::analytics_stats::chi_square_1_tail;

/// Random scores for the shares at first, and if the p-value may be below [`REFINE_BELOW`].
const DRAWS: [u32; 2] = [1_000, 20_000];
const REFINE_BELOW: f64 = 0.02;
/// A burden is a combination of others if less than this part of its variance is left.
const COLLINEAR: f64 = 1e-9;

/// The p-value of burdens with these scores and their covariance (lower rows).
pub(crate) fn sbat(scores: &[f64], covariance: &[Vec<f64>]) -> Option<f64> {
    let deviations: Vec<f64> = covariance
        .iter()
        .filter_map(|row| row.last().map(|v| v.sqrt()))
        .collect();
    if deviations.is_empty() || deviations.iter().any(|d| d.is_nan() || *d <= 0.0) {
        return None;
    }
    let n = scores.len();
    let mut correlation = vec![vec![0.0; n]; n];
    for (i, row) in covariance.iter().enumerate() {
        for (j, value) in row.iter().enumerate() {
            let value = value / (deviations.get(i)? * deviations.get(j)?);
            *correlation.get_mut(i)?.get_mut(j)? = value;
            *correlation.get_mut(j)?.get_mut(i)? = value;
        }
    }
    let scores: Vec<f64> = scores.iter().zip(&deviations).map(|(s, d)| s / d).collect();
    let less: Vec<f64> = scores.iter().map(|s| -s).collect();
    let statistics = [fit(&correlation, &scores).0, fit(&correlation, &less).0];
    if n == 1 {
        let shares = [0.5, 0.5];
        return cauchy_combination(statistics.map(|t| (tail(&shares, t), 1.0)));
    }
    let factor = factor(&correlation);
    let mut random = Random(0x5BA7);
    let mut counts = vec![0_u32; n.saturating_add(1)];
    let mut total = 0_u32;
    let mut p = None;
    for target in DRAWS {
        let more = target.saturating_sub(total);
        add_draws(&correlation, &factor, more, &mut random, &mut counts)?;
        total = total.saturating_add(more);
        let shares: Vec<f64> = counts
            .iter()
            .map(|c| f64::from(*c) / f64::from(total))
            .collect();
        let ps = statistics.map(|t| (tail(&shares, t), 1.0));
        p = cauchy_combination(ps);
        if p.is_some_and(|p| p >= REFINE_BELOW) {
            break;
        }
    }
    p
}

/// Tail of the mixture whose shares are those of 0, 1, 2 and so on degrees of freedom. If no effect is
/// above 0 it is the probability of any, as in REGENIE: with 1 instead, this direction would hide the
/// other one in their combination.
fn tail(shares: &[f64], q: f64) -> f64 {
    let half = 0.5 * q;
    // The tail with two more degrees of freedom has one more term.
    let mut odd = (
        chi_square_1_tail(q),
        (-half).exp() * (half / std::f64::consts::PI).sqrt() * 2.0,
    );
    let mut even = ((-half).exp(), (-half).exp() * half);
    let mut sum = 0.0;
    for (freedom, share) in (0_u32..).zip(shares).skip(1) {
        let series = if freedom % 2 == 1 {
            &mut odd
        } else {
            &mut even
        };
        sum += share * series.0;
        series.0 += series.1;
        series.1 *= half / (0.5 * f64::from(freedom) + 1.0);
    }
    sum
}

/// Adds `draws` random score draws into `counts`.
fn add_draws(
    correlation: &[Vec<f64>],
    factor: &[Vec<f64>],
    draws: u32,
    random: &mut Random,
    counts: &mut [u32],
) -> Option<()> {
    for _ in 0..draws {
        let normal: Vec<f64> = factor.iter().map(|_| random.normal()).collect();
        let scores: Vec<f64> = factor.iter().map(|row| dot(row, &normal)).collect();
        let count = counts.get_mut(fit(correlation, &scores).1)?;
        *count = count.saturating_add(1);
    }
    Some(())
}

/// Part of random scores for which each number of effects is above 0.
#[cfg(test)]
fn shares(correlation: &[Vec<f64>], factor: &[Vec<f64>], draws: u32) -> Option<Vec<f64>> {
    let mut random = Random(0x5BA7);
    let mut counts = vec![0_u32; factor.len().saturating_add(1)];
    add_draws(correlation, factor, draws, &mut random, &mut counts)?;
    let total = f64::from(draws);
    Some(counts.into_iter().map(|c| f64::from(c) / total).collect())
}

/// Reduction of the squares by effects that are not negative, and how many are above 0 (Lawson and
/// Hanson 1974).
fn fit(correlation: &[Vec<f64>], scores: &[f64]) -> (f64, usize) {
    let mut active: Vec<usize> = Vec::new();
    let mut effects: Vec<f64> = Vec::new();
    let mut excluded = vec![false; scores.len()];
    // Each round raises the reduction, and there are few sets of effects.
    for _ in 0..scores.len().saturating_mul(10) {
        let gain = |i: usize| {
            let row = correlation.get(i)?;
            let explained = active.iter().zip(&effects);
            let explained: f64 = explained.filter_map(|(j, e)| Some(e * row.get(*j)?)).sum();
            Some(scores.get(i)? - explained)
        };
        let others = (0..scores.len())
            .filter(|i| !active.contains(i) && !excluded.get(*i).copied().unwrap_or(true));
        let gains = others.filter_map(|i| Some((gain(i)?, i)));
        let Some((best, next)) = gains.max_by(|a, b| a.0.total_cmp(&b.0)) else {
            break;
        };
        if best <= 1e-9 {
            break;
        }
        active.push(next);
        effects.push(0.0);
        loop {
            let Some(free) = solve(correlation, &active, scores) else {
                // The new one is a combination of the others: exclude it and continue considering
                // remaining non-collinear burdens.
                if let Some(dropped) = active.pop() {
                    effects.pop();
                    if let Some(slot) = excluded.get_mut(dropped) {
                        *slot = true;
                    }
                }
                break;
            };
            let step = effects
                .iter()
                .zip(&free)
                .filter(|(_, new)| **new <= 0.0)
                .map(|(old, new)| old / (old - new))
                .fold(1.0, |a: f64, b| if b < a { b } else { a });
            let is_done = free.iter().all(|e| *e > 0.0);
            for (old, new) in effects.iter_mut().zip(&free) {
                *old += step * (new - *old);
            }
            if is_done {
                effects = free;
                break;
            }
            let kept: Vec<(usize, f64)> = active
                .iter()
                .copied()
                .zip(effects.iter().copied())
                .zip(&free)
                .filter(|((_, now), new)| **new > 0.0 || *now > 1e-14)
                .map(|(kept, _)| kept)
                .collect();
            if kept.is_empty() {
                return (0.0, 0);
            }
            if kept.len() == active.len() {
                return (reduction(&active, &effects, scores), active.len());
            }
            (active, effects) = kept.into_iter().unzip();
        }
    }
    (reduction(&active, &effects, scores), active.len())
}

fn reduction(active: &[usize], effects: &[f64], scores: &[f64]) -> f64 {
    let pairs = active.iter().zip(effects);
    pairs.filter_map(|(i, e)| Some(e * scores.get(*i)?)).sum()
}

/// Effects of some burdens without a condition. `None` if they are collinear.
fn solve(correlation: &[Vec<f64>], active: &[usize], scores: &[f64]) -> Option<Vec<f64>> {
    let rows = active.iter().enumerate().map(|(n, i)| {
        let row = correlation.get(*i)?;
        let columns = active.iter().take(n.saturating_add(1));
        columns.map(|j| row.get(*j).copied()).collect()
    });
    let rows: Vec<Vec<f64>> = rows.collect::<Option<_>>()?;
    let lower = cholesky(&rows, COLLINEAR)?;
    let own: Vec<f64> = active
        .iter()
        .filter_map(|i| scores.get(*i).copied())
        .collect();
    Some(solve_lower_transposed(&lower, &solve_lower(&lower, &own)))
}

/// A matrix whose product with its transpose is `correlation`, which may be singular.
fn factor(correlation: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let mut out: Vec<Vec<f64>> = Vec::with_capacity(correlation.len());
    for (i, row) in correlation.iter().enumerate() {
        let mut own: Vec<f64> = Vec::with_capacity(correlation.len());
        for (earlier, value) in out.iter().zip(row) {
            let diagonal = earlier.get(own.len()).copied().unwrap_or(0.0);
            let left = value - dot(&own, earlier.get(..own.len()).unwrap_or_default());
            own.push(if diagonal > 0.0 { left / diagonal } else { 0.0 });
        }
        let left = row.get(i).copied().unwrap_or(0.0) - dot(&own, &own);
        own.push(if left > COLLINEAR { left.sqrt() } else { 0.0 });
        own.resize(correlation.len(), 0.0);
        out.push(own);
    }
    out
}

/// `SplitMix64`, so that a test always gives the same result.
struct Random(u64);

impl Random {
    /// Between 0 and 1, but not 0.
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        (u64_to_f64(z >> 12) + 0.5) / 4_503_599_627_370_496.0
    }

    fn normal(&mut self) -> f64 {
        let radius = (-2.0 * self.uniform().ln()).sqrt();
        radius * (std::f64::consts::TAU * self.uniform()).cos()
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn tails_are_those_of_chi_square() {
        // pchisq(x, k, lower.tail = FALSE) of R.
        for (q, freedom, expected) in [
            (3.0, 1, 0.083_264_516_663_550_4),
            (3.0, 2, 0.223_130_160_148_429_8),
            (3.0, 3, 0.391_625_176_271_089),
            (11.070_497_693_516_35, 5, 0.05),
            (12.591_587_243_743_98, 6, 0.05),
        ] {
            let mut shares = vec![0.0; 8];
            shares[freedom] = 1.0;
            let p = tail(&shares, q);
            assert!((p / expected - 1.0).abs() < 1e-9, "{q} {freedom}: {p}");
        }
    }

    #[test]
    fn effects_are_not_negative() {
        // Without correlation, only positive scores count.
        let one = vec![
            vec![1.0, 0.0, 0.0],
            vec![0.0, 1.0, 0.0],
            vec![0.0, 0.0, 1.0],
        ];
        let (t, n) = fit(&one, &[2.0, -5.0, 1.0]);
        assert!((t - 5.0).abs() < 1e-12 && n == 2);
        // The free solution (7/3, -5/3) of the pair is not allowed; the first alone reduces by 2.25.
        let two = vec![vec![1.0, 0.5], vec![0.5, 1.0]];
        let (t, n) = fit(&two, &[1.5, -0.5]);
        assert!((t - 2.25).abs() < 1e-12 && n == 1);
        // Equal burdens count once.
        let (t, n) = fit(&[vec![1.0, 1.0], vec![1.0, 1.0]], &[2.0, 2.0]);
        assert!((t - 4.0).abs() < 1e-12 && n == 1);
    }

    #[test]
    fn shares_of_two_burdens_are_known() {
        // The cone of two effects has the angle acos(r).
        for r in [-0.7_f64, 0.0, 0.8] {
            let rows = [vec![1.0, r], vec![r, 1.0]];
            let shares = shares(&rows, &factor(&rows), 200_000).unwrap();
            let both = r.acos() / std::f64::consts::TAU;
            for (share, expected) in shares.iter().zip([0.5 - both, 0.5, both]) {
                assert!((share - expected).abs() < 0.005, "{r}: {shares:?} {both}");
            }
        }
    }

    #[test]
    fn a_direction_without_an_effect_does_not_hide_the_other() {
        // Shares of 0.25, 0.5 and 0.25; the other direction has nothing and counts as 0.75.
        let p = sbat(&[1.5, 1.5], &[vec![1.0], vec![0.0, 1.0]]).unwrap();
        let one = 0.5 * chi_square_1_tail(4.5) + 0.25 * (-2.25_f64).exp();
        let expected = cauchy_combination([(one, 1.0), (0.75, 1.0)]).unwrap();
        assert!((p / expected - 1.0).abs() < 0.1, "{p} {expected}");
    }

    #[test]
    fn one_burden_is_tested_in_both_directions() {
        for score in [0.5, 2.0, 6.0, -6.0] {
            let p = sbat(&[score * 3.0], &[vec![9.0]]).unwrap();
            let one_sided = 0.5 * chi_square_1_tail(score * score);
            let expected = cauchy_combination([(one_sided, 1.0), (0.5, 1.0)]).unwrap();
            assert!(
                (p / expected - 1.0).abs() < 1e-12,
                "{score}: {p} {expected}"
            );
        }
    }

    #[test]
    fn collinear_burden_does_not_abort_remaining_independent_burdens() {
        // Burden 2 = (burden 0 + burden 1) / sqrt(2) is collinear with {0, 1}, while burden 3 is
        // orthogonal with a small positive score. Burdens 0 and 1 enter first; then burden 2 has
        // higher gain than burden 3, fails Cholesky as collinear, is excluded, and burden 3 enters.
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let corr = vec![
            vec![1.0, 0.0, s, 0.0],
            vec![0.0, 1.0, s, 0.0],
            vec![s, s, 1.0, 0.0],
            vec![0.0, 0.0, 0.0, 1.0],
        ];
        let scores = [11.0, 4.0, 10.8, 0.1];
        let (t, k) = fit(&corr, &scores);
        assert!(
            k == 3 && (t - (121.0 + 16.0 + 0.01)).abs() < 1e-9,
            "expected orthogonal burden 3 to enter after collinear burden 2 is excluded: t={t}, k={k}"
        );
    }
}
