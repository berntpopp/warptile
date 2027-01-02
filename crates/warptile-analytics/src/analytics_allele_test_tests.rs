#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;
use crate::analytics_covariates::GwasCovariates;
use crate::analytics_relatives::Relatives;

const SUBJECTS: u32 = 240;
/// Enough for the faster tests of traits without relatives.
const MANY: u32 = 6_400;

/// A number between 0 and 1 without a pattern.
fn noise(seed: u32) -> f64 {
    ((f64::from(seed) * 12.9898).sin() * 43_758.545)
        .fract()
        .abs()
}

fn model(kind: TraitKind, n: u32) -> CaseControlModel {
    model_with(kind, n, false)
}

/// `own`: whether each trait has a covariate of its own, like the prediction of `--loco`.
fn model_with(kind: TraitKind, n: u32, own: bool) -> CaseControlModel {
    let value = |t: u32, s: u32| {
        // Families of three share a part of the trait.
        let value = noise(1_000 * t + s) + noise(7_777 + 100 * t + s / 3);
        // The last trait has other subjects.
        let is_left_out = s % 11 == 4 || (t == 4 && s.is_multiple_of(7));
        let value = match kind {
            TraitKind::Quantitative => value,
            TraitKind::CaseControl => {
                let few: f64 = if n == SUBJECTS { 0.0 } else { 0.17 };
                f64::from(u8::from(value > few.mul_add(f64::from(t), 1.1)))
            }
        };
        (!is_left_out).then_some(value)
    };
    let phenotypes: Vec<Vec<Option<f64>>> = (0..5)
        .map(|t| (0..n).map(|s| value(t, s)).collect())
        .collect();
    // One who often lacks a genotype has much influence on the covariates' effects.
    let age = |s: u32| {
        if n == MANY && s == 5 {
            12.0
        } else {
            noise(90_000 + s)
        }
    };
    let covariates = GwasCovariates {
        names: vec!["age".to_owned(), "sex".to_owned()],
        columns: vec![
            (0..n).map(|s| Some(age(s))).collect(),
            (0..n).map(|s| Some(f64::from(s % 2))).collect(),
        ],
    };
    let subjects = usize::try_from(n).unwrap();
    // Half of the families are known to be related.
    let families = (0..n / 6).map(|f| 3 * f);
    let pairs: Vec<(u32, u32, f64)> = families
        .flat_map(|f| [(f, f + 1, 0.25), (f + 1, f + 2, 0.125), (f, f + 2, 0.25)])
        .collect();
    let relatives = Relatives::new(&pairs, subjects);
    let own: Vec<Vec<Option<f64>>> = (0..if own { 5 } else { 0 })
        .map(|t| (0..n).map(|s| Some(noise(40_000 * t + s))).collect())
        .collect();
    let mut model =
        CaseControlModel::new(kind, &phenotypes, Some(&covariates), &own, subjects).unwrap();
    if n == SUBJECTS {
        model.correct_for(&relatives).unwrap();
    }
    model
}

/// `frequency` of the allele, and whether some subjects lack a copy of the locus.
fn site(seed: u32, frequency: f64, some_absent: bool) -> SiteGenotypes {
    let mut site = SiteGenotypes::default();
    for s in 0..SUBJECTS {
        let copies = [1, 2].map(|k| u8::from(noise(seed * 5_000 + k * 1_300 + s) < frequency));
        if some_absent && s % 23 == 5 {
            site.absent.push(s);
        } else if s % 19 == 7 {
            site.missing.push(s);
        } else if copies[0] + copies[1] > 0 {
            site.carriers.push((s, copies[0] + copies[1]));
        }
    }
    site
}

#[test]
fn traits_have_the_same_results_together_as_alone() {
    for kind in [TraitKind::Quantitative, TraitKind::CaseControl] {
        let together = model(kind, SUBJECTS);
        let sizes: Vec<usize> = together.batches.iter().map(|b| b.traits.len()).collect();
        assert_eq!(sizes, [4], "the trait with other subjects is on its own");
        let mut alone = model(kind, SUBJECTS);
        alone.batches.clear();
        alone.alike = (0..alone.traits.len()).map(|nth| vec![nth]).collect();
        let (mut first_cache, mut second_cache) = (Vec::new(), Vec::new());
        let mut tested = 0;
        for (nth, frequency) in [0.0, 0.01, 0.03, 0.2, 0.5, 0.8, 0.97].iter().enumerate() {
            for some_absent in [false, true] {
                let site = site(u32::try_from(nth).unwrap(), *frequency, some_absent);
                let (first, first_counts) = together.regress(&site, |_| 2, &mut first_cache);
                let (second, second_counts) = alone.regress(&site, |_| 2, &mut second_cache);
                assert_eq!(first_counts, second_counts);
                for (a, b) in first.iter().zip(&second) {
                    assert_eq!([a.n, a.ac, a.an], [b.n, b.ac, b.an]);
                    assert!((a.xty - b.xty).abs() < 1e-9);
                    let statistics = |r: &GwasTraitResult| [r.beta, r.se, r.t_stat, r.p_value];
                    for (a, b) in statistics(a).into_iter().zip(statistics(b)) {
                        assert_eq!(a.is_some(), b.is_some());
                        let (a, b) = (a.unwrap_or(0.0), b.unwrap_or(0.0));
                        assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} {b}");
                    }
                    tested += usize::from(a.beta.is_some());
                }
            }
        }
        assert!(tested >= 50, "{tested}");
    }
}

/// A few subjects lack a genotype. Alleles are rare or common, with and without an effect.
#[test]
fn traits_without_relatives_share_work_and_keep_their_results() {
    use FirthAccuracy::{Exact, Fast, Standard};
    for (own, firth) in [
        (false, Fast),
        (true, Fast),
        (false, Standard),
        (true, Standard),
        (false, Exact),
    ] {
        share_work(own, firth);
    }
}

fn share_work(own: bool, firth: FirthAccuracy) {
    let mut together = model_with(TraitKind::CaseControl, MANY, own);
    together.firth = firth;
    assert_eq!(together.alike, [vec![0, 1, 2, 3], vec![4]]);
    let mut alone = model_with(TraitKind::CaseControl, MANY, own);
    alone.firth = firth;
    alone.alike = (0..5).map(|nth| vec![nth]).collect();
    let (mut first_cache, mut second_cache) = (Vec::new(), Vec::new());
    let mut tests = [0; 2];
    for (nth, frequency) in [0.01, 0.03, 0.2, 0.5, 0.97].into_iter().enumerate() {
        for missing in [0, 2, 9, 200] {
            let seed = u32::try_from(nth).unwrap() * 4 + 3;
            let mut site = SiteGenotypes::default();
            for s in 0..MANY {
                // The allele is more frequent in the cases of the first trait.
                let case = together.traits[0].y(s).is_some_and(|y| y > 0.5);
                let odds = if case { 1.25 } else { 1.0 };
                let has = |k: u32| noise(seed * 9_000 + k * 7_300 + s) < frequency * odds;
                let copies = u8::from(has(1)) + u8::from(has(2) && s % 5 != 0);
                if s % 31 == 5 && s / 31 < missing {
                    let is_absent = s % 2 == 0;
                    if is_absent {
                        &mut site.absent
                    } else {
                        &mut site.missing
                    }
                    .push(s);
                } else if copies > 0 {
                    site.carriers.push((s, copies));
                }
            }
            site.haploid.extend((0..MANY).step_by(5));
            site.haploid
                .retain(|s| !site.absent.contains(s) && !site.missing.contains(s));
            let first = together.regress(&site, |_| 2, &mut first_cache);
            let second = alone.regress(&site, |_| 2, &mut second_cache);
            assert_eq!(first, second);
            let mut gone: Vec<u32> = site.missing.iter().chain(&site.absent).copied().collect();
            gone.sort_unstable();
            for (t, (result, counts)) in together.traits.iter().zip(first.0.iter().zip(&first.1)) {
                // The same with a new fit and without sharing.
                let gone: Vec<u32> = gone.iter().copied().filter(|s| t.y(*s).is_some()).collect();
                let null = t.null_without(&gone).unwrap();
                let others = site.carriers.iter().filter(|c| t.y(c.0).is_some());
                let others = others.map(|c| (usize::try_from(c.0).unwrap(), f64::from(c.1)));
                let coded = Coded {
                    common: 0.0,
                    others: others.collect(),
                };
                let groups = [counts.cases.n, counts.controls.n];
                let mut effort = t.effort(groups, u64::try_from(coded.others.len()).unwrap());
                effort.visit_all |= firth != FirthAccuracy::Fast;
                let (test, exact) = t.test(&null, &coded, effort, None).unwrap();
                assert_eq!(test, counts.test);
                tests[usize::from(test == CaseControlTest::Firth)] += 1;
                let [beta, se, z] = [result.beta, result.se, result.t_stat].map(Option::unwrap);
                assert!((beta - exact.beta).abs() < 1e-6 * exact.se);
                assert!((se / exact.se - 1.0).abs() < 1e-6);
                assert!((z * z - exact.z * exact.z).abs() < 1e-6, "{z} {}", exact.z);
            }
        }
    }
    assert!(tests.iter().all(|n| *n >= 15), "{tests:?}");
}

/// One subject has a large part of the information on a covariate and lacks a genotype. The search with sums
/// has to end where that with all subjects does.
#[test]
fn a_missing_subject_with_much_influence_counts() {
    let n = 20_000;
    let age = |s: u32| if s == 7 { 6.0 } else { noise(90_000 + s) };
    let covariates = GwasCovariates {
        names: vec!["age".to_owned()],
        columns: vec![(0..n).map(|s| Some(age(s))).collect()],
    };
    let case = |s: u32| f64::from(u8::from(s != 7 && noise(s) > 0.99));
    let y = [(0..n).map(|s| Some(case(s))).collect()];
    let subjects = usize::try_from(n).unwrap();
    let kind = TraitKind::CaseControl;
    let model = CaseControlModel::new(kind, &y, Some(&covariates), &[], subjects).unwrap();
    let t = &model.traits[0];
    let close = t.close(&[7]).unwrap();
    assert!(close.is_tiny());
    let has = |s: &usize| *s != 7 && noise(60_000 + u32::try_from(*s).unwrap()) < 0.3;
    let others: Vec<(usize, f64)> = (0..subjects).filter(has).map(|s| (s, 1.0)).collect();
    let effort = t.effort([t.cases, t.controls], u64::try_from(others.len()).unwrap());
    let coded = Coded {
        common: 0.0,
        others: others.into(),
    };
    let null = t.null_without(&[7]).unwrap();
    let (test, exact) = t.test(&null, &coded, effort, None).unwrap();
    assert_eq!(test, CaseControlTest::Firth);
    let quick = t.near(&coded, &[7], Some(&close)).unwrap();
    let difference = quick.z * quick.z - exact.z * exact.z;
    assert!(difference.abs() < 3e-7, "{difference}");
}

/// Counting the other allele has to turn the sign and nothing else. It has many carriers, so that everybody
/// is visited, while a rare allele is visited in full only if asked for.
#[test]
fn an_exact_test_does_not_depend_on_the_counted_allele() {
    for n in [SUBJECTS, MANY] {
        let mut model = model(TraitKind::CaseControl, n);
        let mut largest = [0.0_f64; 2];
        for (nth, firth) in [FirthAccuracy::Fast, FirthAccuracy::Standard]
            .into_iter()
            .enumerate()
        {
            model.firth = firth;
            for seed in 0..4 {
                let mut site = SiteGenotypes::default();
                let mut other = SiteGenotypes::default();
                for s in 0..n {
                    let case = model.traits[0].y(s).is_some_and(|y| y > 0.5);
                    let frequency = if case { 0.05 } else { 0.01 };
                    let copies = u8::from(noise(seed * 9_000 + s) < frequency);
                    if s % 97 == 5 {
                        site.missing.push(s);
                        other.missing.push(s);
                        continue;
                    }
                    other.carriers.push((s, 2 - copies));
                    if copies > 0 {
                        site.carriers.push((s, copies));
                    }
                }
                let [(rare, counts), (common, _)] =
                    [&site, &other].map(|site| model.regress(site, |_| 2, &mut Vec::new()));
                for ((a, b), counts) in rare.iter().zip(&common).zip(&counts) {
                    if counts.test == CaseControlTest::Firth {
                        let difference = (a.t_stat.unwrap() + b.t_stat.unwrap()).abs();
                        largest[nth] = largest[nth].max(difference);
                    }
                }
            }
        }
        assert!(largest[0] > 1e-5, "{largest:?}");
        assert!(largest[1] < 1e-6, "{largest:?}");
    }
}

/// Everybody is linked by relatives of relatives, with a sparse factor or an inverse.
#[test]
fn a_large_group_of_relatives_has_the_same_results() {
    let families = (0..SUBJECTS / 3).map(|f| 3 * f);
    let pairs =
        families.flat_map(|f| [(f, f + 1, 0.25), (f + 1, f + 2, 0.125), (f + 2, f + 3, 0.1)]);
    let pairs: Vec<_> = pairs.collect();
    let subjects = usize::try_from(SUBJECTS).unwrap();
    for kind in [TraitKind::Quantitative, TraitKind::CaseControl] {
        let results = [1, usize::MAX].map(|limit| {
            let mut model = model(kind, SUBJECTS);
            let relatives = Relatives::with_limit(&pairs, subjects, limit);
            model.correct_for(&relatives).unwrap();
            assert_eq!(model.batches.len(), 1);
            let mut cache = Vec::new();
            let sites = [0.01, 0.1, 0.5, 0.97].into_iter().zip(0..);
            let sites = sites.flat_map(|(f, nth)| [site(nth, f, false), site(nth, f, true)]);
            let results = sites.flat_map(|site| model.regress(&site, |_| 2, &mut cache).0);
            results.collect::<Vec<_>>()
        });
        let [sparse, inverted] = &results;
        let mut tested = 0;
        for (a, b) in sparse.iter().zip(inverted) {
            assert_eq!(a.beta.is_some(), b.beta.is_some());
            if let (Some(z), Some(expected)) = (a.t_stat, b.t_stat) {
                assert!((z - expected).abs() < 1e-6, "{z} {expected}");
                tested += 1;
            }
        }
        assert!(tested >= 30, "{tested}");
    }
}

/// `#79`: `--spa` with missing genotypes hitting the Woodbury `Close` path must match exact
/// `null_without(missing)` refit on Score, SPA, and Firth escalation WITHOUT allocating a `Null`.
#[test]
fn spa_with_missing_genotypes_uses_close_and_matches_exact_refit() {
    let mut spa_model = model(TraitKind::CaseControl, MANY);
    spa_model.firth = FirthAccuracy::Spa;
    let t = &spa_model.traits[0];
    let missing: Vec<u32> = (0..MANY)
        .filter(|&s| s % 101 == 3 && t.y(s).is_some())
        .take(40)
        .collect();
    let close = t.close(&missing).unwrap();
    let exact_null = t.null_without(&missing).unwrap();

    let (mut saw_score, mut saw_spa, mut saw_firth) = (0_usize, 0_usize, 0_usize);
    for (seed, odds) in [
        (1_u32, 1.0_f64),
        (2, 1.35),
        (3, 1.55),
        (4, 1.9),
        (5, 2.8),
        (6, 3.5),
    ] {
        let mut carriers = Vec::new();
        for s in 0..MANY {
            if t.y(s).is_none() || missing.binary_search(&s).is_ok() {
                continue;
            }
            let is_case = t.y(s).is_some_and(|y| y > 0.5);
            let freq = if is_case { 0.015 * odds } else { 0.015 };
            if noise(seed * 17_003 + s * 13 + 7) < freq {
                carriers.push((usize::try_from(s).unwrap(), 1.0));
            }
        }
        let coded = Coded {
            common: 0.0,
            others: Cow::Borrowed(&carriers),
        };
        let effort = t.effort(
            [t.cases, t.controls],
            u64::try_from(carriers.len()).unwrap(),
        );
        // Fast path via `Close`: `cache` MUST stay `None` (zero `Null` allocation!).
        let mut fast_cache = None;
        let (fast_kind, fast_est) = t
            .regress_spa(
                &coded,
                &missing,
                Some(&close),
                effort,
                None,
                &mut fast_cache,
                1e-4,
            )
            .unwrap();
        assert!(
            fast_cache.is_none(),
            "regress_spa allocated Null on Close path (seed={seed}, test={fast_kind:?})"
        );
        // Exact refit baseline (passing `close = None`, forcing `exact_null`).
        let mut ref_cache = Some((missing.clone(), Some(exact_null.clone())));
        let (ref_kind, ref_est) = t
            .regress_spa(&coded, &missing, None, effort, None, &mut ref_cache, 1e-4)
            .unwrap();
        assert_eq!(fast_kind, ref_kind, "seed={seed}");
        assert!(
            (fast_est.z - ref_est.z).abs() < 1e-5,
            "seed={seed} {fast_kind:?}: fast_z={} vs ref_z={}",
            fast_est.z,
            ref_est.z
        );
        assert!(
            (fast_est.beta - ref_est.beta).abs() < 1e-5 * ref_est.se.max(1.0),
            "seed={seed}: fast_beta={} vs ref_beta={}",
            fast_est.beta,
            ref_est.beta
        );
        assert!(
            (fast_est.se / ref_est.se - 1.0).abs() < 1e-5,
            "seed={seed}: fast_se={} vs ref_se={}",
            fast_est.se,
            ref_est.se
        );
        match fast_kind {
            CaseControlTest::Score => saw_score += 1,
            CaseControlTest::Spa => saw_spa += 1,
            CaseControlTest::Firth => saw_firth += 1,
            CaseControlTest::ApproximateFirth
            | CaseControlTest::Undefined
            | CaseControlTest::Failed => {}
        }
    }
    assert!(
        saw_score >= 1 && saw_spa >= 1 && saw_firth >= 1,
        "expected Score, SPA, and Firth coverage; got score={saw_score} spa={saw_spa} firth={saw_firth}"
    );
}
