//! Rank-based inverse normal transformation, excess kurtosis, and Acklam's normal quantile
//! helper for [`super`].

/// Replaces each value by the normal quantile of its rank `r` among `n`, `(r - 3/8) / (n + 1/4)`;
/// equal values get the mean of their ranks.
pub(super) fn to_normal_ranks(column: &mut [Option<f64>]) {
    let mut order: Vec<(f64, usize)> = Vec::with_capacity(column.len());
    order.extend(
        column
            .iter()
            .enumerate()
            .filter_map(|(i, v)| Some(((*v)?, i))),
    );
    order.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let n = count(order.len());
    let mut below = 0_usize;
    for equal in order.chunk_by(|a, b| a.0 >= b.0) {
        let rank = count(below) + f64::midpoint(count(equal.len()), 1.0);
        let value = normal_quantile((rank - 0.375) / (n + 0.25));
        for (_, i) in equal {
            if let Some(cell) = column.get_mut(*i) {
                *cell = Some(value);
            }
        }
        below = below.saturating_add(equal.len());
    }
}

/// Fourth moment beyond that of a normal distribution.
pub(super) fn excess_kurtosis(column: &[Option<f64>]) -> f64 {
    let n = count(column.iter().flatten().count());
    let mean = column.iter().flatten().sum::<f64>() / n;
    let moment = |k| {
        column
            .iter()
            .flatten()
            .map(|v| (v - mean).powi(k))
            .sum::<f64>()
            / n
    };
    let variance = moment(2);
    if variance > 0.0 {
        moment(4) / (variance * variance) - 3.0
    } else {
        0.0
    }
}

fn count(n: usize) -> f64 {
    f64::from(u32::try_from(n).unwrap_or(u32::MAX))
}

/// Quantile of the standard normal distribution for `0 < p < 1`, by Acklam's rational
/// approximation (relative error below 1.2e-9).
pub fn normal_quantile(p: f64) -> f64 {
    let horner = |c: &[f64], x: f64| c.iter().fold(0.0_f64, |sum, c| sum.mul_add(x, *c));
    let tail = |p: f64| {
        let q = (-2.0 * p.ln()).sqrt();
        let above = [
            -7.784_894_002_430_293e-3,
            -3.223_964_580_411_365e-1,
            -2.400_758_277_161_838,
            -2.549_732_539_343_734,
            4.374_664_141_464_968,
            2.938_163_982_698_783,
        ];
        let below = [
            7.784_695_709_041_462e-3,
            3.224_671_290_700_398e-1,
            2.445_134_137_142_996,
            3.754_408_661_907_416,
            1.0,
        ];
        horner(&above, q) / horner(&below, q)
    };
    if p < 0.02425 {
        return tail(p);
    }
    if p > 1.0 - 0.02425 {
        return -tail(1.0 - p);
    }
    let q = p - 0.5;
    let above = [
        -3.969_683_028_665_376e1,
        2.209_460_984_245_205e2,
        -2.759_285_104_469_687e2,
        1.383_577_518_672_69e2,
        -3.066_479_806_614_716e1,
        2.506_628_277_459_239,
    ];
    let below = [
        -5.447_609_879_822_406e1,
        1.615_858_368_580_409e2,
        -1.556_989_798_598_866e2,
        6.680_131_188_771_972e1,
        -1.328_068_155_288_572e1,
        1.0,
    ];
    q * horner(&above, q * q) / horner(&below, q * q)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::super::HEAVY_TAILS;
    use super::*;

    #[test]
    fn quantiles_match_tables() {
        for (p, z) in [
            (1e-10, -6.361_340_902_404),
            (0.001, -3.090_232_306_168),
            (0.024_25, -1.972_961_057),
            (0.025, -1.959_963_984_540),
            (0.3, -0.524_400_512_708),
            (0.5, 0.0),
            (0.975, 1.959_963_984_540),
            (0.999, 3.090_232_306_168),
        ] {
            let got = normal_quantile(p);
            assert!((got - z).abs() < 1e-8, "{p}: {got} {z}");
        }
    }

    #[test]
    fn ranks_keep_ties_and_missing_values() {
        let mut column = vec![Some(5.0), None, Some(1e9), Some(-3.0), Some(5.0)];
        to_normal_ranks(&mut column);
        assert_eq!(column[1], None);
        assert_eq!(column[0], column[4]);
        assert!(column[0].unwrap().abs() < 1e-12);
        assert!((column[2].unwrap() - normal_quantile(3.625 / 4.25)).abs() < 1e-12);
        assert!((column[2].unwrap() + column[3].unwrap()).abs() < 1e-9);
    }

    #[test]
    fn heavy_tails_are_seen() {
        let mut column: Vec<Option<f64>> = (1..100).map(|i| Some(f64::from(i))).collect();
        assert!(excess_kurtosis(&column) < 0.0);
        column.push(Some(10_000.0));
        assert!(excess_kurtosis(&column) > HEAVY_TAILS);
        assert!(excess_kurtosis(&[Some(1.0), None]) <= 0.0);
        assert!(excess_kurtosis(&[]) <= 0.0);
    }
}
