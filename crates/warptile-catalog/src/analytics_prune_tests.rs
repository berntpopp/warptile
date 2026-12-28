#![allow(clippy::indexing_slicing)]

use warptile_core::{ContigId, CoordSystemDigest};

use super::*;
use crate::analytics_sites::SiteGenotypes;

fn lcg(st: &mut u64, n: u64) -> u64 {
    *st = st
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    (*st >> 33) % n
}

fn sites() -> Vec<(Correlated, Vec<Option<i64>>)> {
    let mut st = 7_u64;
    let shared: Vec<i64> = (0..200)
        .map(|_| i64::try_from(lcg(&mut st, 3)).unwrap_or(0))
        .collect();
    let mut out = Vec::new();
    for miss in [0, 1, 5, 40, 90] {
        for own in [0, 3, 10, 30, 60, 100] {
            let g = shared.iter().map(|&s| {
                let c = if lcg(&mut st, 100) < own {
                    i64::try_from(lcg(&mut st, 3)).unwrap_or(0)
                } else {
                    s
                };
                (lcg(&mut st, 100) >= miss).then_some(c)
            });
            out.push(site_of(g.collect()));
        }
    }
    out
}

fn exact_above(ca: &[Option<i64>], cb: &[Option<i64>], h: i64) -> bool {
    let both: Vec<_> = ca.iter().zip(cb).filter_map(|(a, b)| a.zip(*b)).collect();
    let sum = |f: fn(&(i64, i64)) -> i64| both.iter().map(f).sum::<i64>();
    let (n, sx, sy) = (sum(|_| 1), sum(|(a, _)| *a), sum(|(_, b)| *b));
    let cov = n * sum(|(a, b)| a * b) - sx * sy;
    let (vx, vy) = (
        n * sum(|(a, _)| a * a) - sx * sx,
        n * sum(|(_, b)| b * b) - sy * sy,
    );
    100 * cov.pow(2) > h * vx * vy
}

fn site_of(copies: Vec<Option<i64>>) -> (Correlated, Vec<Option<i64>>) {
    let mut site = SiteGenotypes::default();
    for (s, &c) in (0_u32..).zip(&copies) {
        match c {
            None => site.missing.push(s),
            Some(c @ (1 | 2)) => site.carriers.push((s, u8::try_from(c).unwrap_or(0))),
            _ => {}
        }
    }
    (
        Correlated::from(&SitePlanes::new(&site, copies.len())),
        copies,
    )
}

#[test]
fn a_correlation_is_above_a_limit_as_by_its_definition() {
    let (sites, mut found, mut skipped, mut st) = (sites(), [0_usize; 2], 0_usize, 19_u64);
    let mut check = |group: &[(Correlated, Vec<Option<i64>>)], lims: &[(f64, i64)], cnt: bool| {
        for (a, ca) in group {
            for (b, cb) in group {
                for &(lim, h) in lims {
                    let exp = exact_above(ca, cb, h);
                    if a.is_surely_below_marginals(b, lim) {
                        assert!(!exp);
                        skipped += usize::from(!cnt);
                    }
                    assert_eq!(a.is_above(b, lim), exp, "{lim}");
                    found[usize::from(exp)] += usize::from(cnt);
                }
            }
        }
    };
    check(
        &sites,
        &[(0.0, 0), (0.1, 10), (0.2, 20), (0.5, 50), (0.9, 90)],
        true,
    );
    let mut diverse = Vec::new();
    for maf in [2, 5, 15, 45] {
        for miss in [0, 2] {
            let g = (0..200).map(|_| {
                let v = i64::from(lcg(&mut st, 100) < maf) + i64::from(lcg(&mut st, 100) < maf);
                (lcg(&mut st, 100) >= miss).then_some(v)
            });
            diverse.push(site_of(g.collect()));
        }
    }
    check(&diverse, &[(0.1, 10), (0.2, 20), (0.5, 50)], false);
    assert!(
        found.iter().all(|&n| n > 500) && skipped >= 10,
        "{found:?} {skipped}"
    );
    let cs = CoordSystemDigest::from_descriptor("GRCh38");
    let limits = SiteLimits {
        min_maf: 0.0,
        min_call_rate: 0.0,
    };
    for window in [
        PruneWindow::Bases(8),
        PruneWindow::Sites { size: 12, step: 4 },
    ] {
        let pruning = Pruning {
            limits,
            window,
            max_r2: 0.2,
        };
        let run = |pw| {
            let mut p = Pruner::new(&pruning);
            for (nth, (site, _)) in sites.iter().enumerate() {
                let pos = u32::try_from(nth).unwrap_or(0);
                p.push(
                    pos,
                    AlleleUid::compute_linear(cs, ContigId(1), pos, b"A", b"G"),
                    site.clone(),
                );
                p.compare_with(pw);
            }
            p.compare_with(pw);
            p.finish()
        };
        assert_eq!(run(usize::MAX), run(1), "{window:?}");
    }
}
