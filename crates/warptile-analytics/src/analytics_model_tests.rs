//! Unit tests for genetic models and exact 2-df joint genotypic regression (`analytics_model.rs`).

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss,
    clippy::too_many_lines
)]

use super::*;

#[test]
fn genotypes_are_coded_alike_in_lists_and_planes() {
    // 0/0, 0/1, 1/1, haploid 1, half-called 1, missing, and the same from 70 on.
    let mut listed = SiteGenotypes {
        haploid: vec![73, 74, 4, 3],
        missing: vec![5, 75],
        ..SiteGenotypes::default()
    };
    listed.carriers = vec![
        (1, 1),
        (3, 1),
        (4, 1),
        (71, 1),
        (73, 1),
        (74, 1),
        (2, 2),
        (72, 2),
    ];
    let mut planes = SiteGenotypes {
        planes: [vec![0; 2], vec![0; 2]],
        carriers: Vec::new(),
        ..listed.clone()
    };
    for &(s, copies) in &listed.carriers {
        let word = usize::try_from(s / 64).unwrap();
        planes.planes[usize::from(copies - 1)][word] |= 1 << (s % 64);
    }
    for (model, expected) in [
        (GeneticModel::Dominant, vec![1, 2, 3, 71, 72, 73]),
        (GeneticModel::Recessive, vec![2, 3, 72, 73]),
        (GeneticModel::HetOnly, vec![1, 71]),
    ] {
        let [a, b] = [&listed, &planes].map(|site| model.code(&without(site, &[4, 74])));
        let mut found: Vec<u32> = a.carriers.iter().map(|c| c.0).collect();
        found.sort_unstable();
        assert_eq!(found, expected, "{model:?}");
        assert!(a.carriers.iter().all(|c| c.1 == 1));
        let bits = |s: &u32| b.planes[0][usize::try_from(s / 64).unwrap()] >> (s % 64) & 1 == 1;
        assert_eq!((0..128).filter(bits).collect::<Vec<_>>(), expected);
        assert_eq!(b.planes[1], [0, 0]);
        for site in [a, b] {
            assert_eq!(site.missing, [5, 75, 4, 74]);
            assert_eq!(site.haploid, [] as [u32; 0]);
        }
    }
}

#[test]
fn dosages_are_coded_between_whole_copies() {
    let difference = |subject, copies, more| Difference {
        subject,
        copies,
        more,
    };
    let site = SiteGenotypes {
        haploid: vec![9],
        differences: vec![
            difference(0, 0.0, 0.25),
            difference(1, 1.0, 0.25),
            difference(2, 1.0, -0.25),
            difference(3, 2.0, -0.25),
            difference(9, 1.0, -0.25),
        ],
        ..SiteGenotypes::default()
    };
    for (model, expected) in [
        (
            GeneticModel::Dominant,
            vec![(0, 0.0, 0.25), (2, 1.0, -0.25), (9, 1.0, -0.25)],
        ),
        (
            GeneticModel::Recessive,
            vec![(1, 0.0, 0.25), (3, 1.0, -0.25), (9, 1.0, -0.25)],
        ),
        (
            GeneticModel::HetOnly,
            vec![
                (0, 0.0, 0.25),
                (1, 1.0, -0.25),
                (2, 1.0, -0.25),
                (3, 0.0, 0.25),
            ],
        ),
    ] {
        let expected = expected.into_iter().map(|(s, c, m)| difference(s, c, m));
        let found = model.code(&site).differences;
        assert_eq!(found, expected.collect::<Vec<_>>(), "{model:?}");
    }
}

#[test]
fn genotypic_2df_is_calibrated_under_stratification_and_rejects_degenerate_loci() {
    use crate::analytics_case_control::fit_traits;
    use crate::analytics_covariates::GwasCovariates;

    let n = 400_usize;
    let hash = |seed: usize| {
        (((seed as f64 + 1.0) * 12.9898).sin() * 43_758.545)
            .fract()
            .abs()
    };
    let gauss = |seed: usize| {
        let u1 = hash(seed * 7 + 3).clamp(1e-4, 0.9999);
        let u2 = hash(seed * 11 + 19);
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    };
    let pc1: Vec<Option<f64>> = (0..n)
        .map(|i| Some(if i < n / 2 { 0.0 } else { 1.0 }))
        .collect();
    let y: Vec<Option<f64>> = (0..n)
        .map(|i| Some(3.0 * pc1[i].unwrap() + gauss(i + 50)))
        .collect();
    let covs = GwasCovariates {
        names: vec!["pc1".to_owned()],
        columns: vec![pc1],
    };
    let (traits, _) = fit_traits(TraitKind::Quantitative, &[y], Some(&covs), &[], n).unwrap();
    let t = &traits[0];

    let mut fp_01 = 0_usize;
    let mut fp_1e4 = 0_usize;
    let mut slot = None;
    for rep in 0..400_usize {
        let mut carriers = Vec::new();
        for s in 0..n {
            let af = if s < n / 2 { 0.05 } else { 0.65 };
            let a1 = u8::from(hash(rep * 997 + s * 13 + 1) < af);
            let a2 = u8::from(hash(rep * 997 + s * 17 + 2) < af);
            if a1 + a2 > 0 {
                carriers.push((u32::try_from(s).unwrap(), a1 + a2));
            }
        }
        let site = SiteGenotypes {
            carriers,
            ..SiteGenotypes::default()
        };
        let het = GeneticModel::HetOnly.code(&site);
        let sum = GeneticModel::code_sum_add_het(&site);
        if let Some((_, p)) = project_genotypic_trait(t, &site, &het, &sum, &mut slot) {
            if p < 0.01 {
                fp_01 += 1;
            }
            if p < 1e-4 {
                fp_1e4 += 1;
            }
        }
    }
    assert_eq!(fp_1e4, 0, "stratified genotypic 2-df inflated at 1e-4");
    assert!(
        fp_01 <= 12,
        "stratified genotypic 2-df FP at 0.01: {fp_01}/400"
    );

    // Degenerate chrX-male-only haploid locus (no heterozygotes) must return None.
    let hap = SiteGenotypes {
        haploid: (0..n).map(|i| u32::try_from(i).unwrap()).collect(),
        carriers: (0..n)
            .step_by(5)
            .map(|i| (u32::try_from(i).unwrap(), 1))
            .collect(),
        ..SiteGenotypes::default()
    };
    assert!(
        project_genotypic_trait(
            t,
            &hap,
            &GeneticModel::HetOnly.code(&hap),
            &GeneticModel::code_sum_add_het(&hap),
            &mut slot
        )
        .is_none()
    );
}

#[test]
fn genotypic_case_control_and_related_match_between_carriers_and_planes_with_dosages() {
    use crate::analytics_case_control::fit_traits;

    let n = 256_usize;
    let words = n.div_ceil(64);
    let mut carriers = Vec::new();
    let mut planes = [vec![0_u64; words], vec![0_u64; words]];
    let mut y_qt = Vec::with_capacity(n);
    let mut y_cc = Vec::with_capacity(n);
    for s in 0..n {
        let g = s % 3;
        if g > 0 && s != 17 {
            carriers.push((u32::try_from(s).unwrap(), u8::try_from(g).unwrap()));
            planes[g - 1][s / 64] |= 1_u64 << (s % 64);
        }
        let noise = (((s as f64 + 3.0) * 19.31).sin() * 43_758.5).fract();
        y_qt.push(Some(if g == 1 { 1.4 } else { 0.0 } + 0.3 * noise));
        y_cc.push(Some(f64::from(u8::from(g == 1 || s.is_multiple_of(5)))));
    }
    let mut diffs = Vec::new();
    let mut dense_dosage = vec![0.0_f64; n];
    for (s, slot) in dense_dosage.iter_mut().enumerate() {
        if s == 17 {
            continue;
        }
        let g = s % 3;
        let ds = match g {
            0 if s % 6 == 0 => 0.25,
            1 if s % 4 == 1 => 0.82,
            2 if s % 5 == 2 => 1.78,
            _ => g as f64,
        };
        *slot = ds;
        if (ds - g as f64).abs() > 1e-12 {
            diffs.push(Difference {
                subject: u32::try_from(s).unwrap(),
                copies: g as f64,
                more: ds - g as f64,
            });
        }
    }
    let listed = SiteGenotypes {
        carriers,
        missing: vec![17],
        differences: diffs.clone(),
        ..SiteGenotypes::default()
    };
    let bitplaned = SiteGenotypes {
        planes,
        missing: vec![17],
        differences: diffs,
        ..SiteGenotypes::default()
    };
    // Verify `extract_genotypic_entries` matches dense dosages with zero duplicate subjects (`#65 B1`).
    let (qt_traits, _) =
        fit_traits(TraitKind::Quantitative, &[y_qt.clone()], None, &[], n).unwrap();
    let extracted = extract_genotypic_entries(&qt_traits[0], &bitplaned, &[17]);
    let expected: Vec<(usize, f64)> = dense_dosage
        .iter()
        .enumerate()
        .filter(|&(s, &v)| s != 17 && v != 0.0)
        .map(|(s, &v)| (s, v))
        .collect();
    assert_eq!(extracted.len(), expected.len());
    for ((es, ev), (xs, xv)) in extracted.iter().zip(&expected) {
        assert_eq!(es, xs);
        assert!((ev - xv).abs() < 1e-12, "subject {es}: {ev} vs {xv}");
    }
    for (kind, y) in [
        (TraitKind::Quantitative, y_qt),
        (TraitKind::CaseControl, y_cc),
    ] {
        let (traits, _) = fit_traits(kind, &[y], None, &[], n).unwrap();
        let t = &traits[0];
        let mut c1 = None;
        let mut c2 = None;
        let (z_list, p_list) = project_genotypic_trait(
            t,
            &listed,
            &GeneticModel::HetOnly.code(&listed),
            &GeneticModel::code_sum_add_het(&listed),
            &mut c1,
        )
        .unwrap();
        let (z_plane, p_plane) = project_genotypic_trait(
            t,
            &bitplaned,
            &GeneticModel::HetOnly.code(&bitplaned),
            &GeneticModel::code_sum_add_het(&bitplaned),
            &mut c2,
        )
        .unwrap();
        assert!(
            (z_list - z_plane).abs() < 1e-12,
            "{kind:?}: {z_list} vs {z_plane}"
        );
        assert!(
            (p_list - p_plane).abs() < 1e-12,
            "{kind:?}: {p_list} vs {p_plane}"
        );
        assert!(p_plane < 1e-10, "{kind:?}: p={p_plane:e}");
    }
}

#[test]
fn genotypic_case_control_is_not_significant_for_one_homozygous_case() {
    // 20 cases among 1,000: one of them is the only homozygote, and no case is among 10
    // heterozygotes. The score test gives 2e-11.
    let y = (0..1_000).map(|s| Some(f64::from(u8::from(s < 20))));
    let model =
        CaseControlModel::new(TraitKind::CaseControl, &[y.collect()], None, &[], 1_000).unwrap();
    let site = SiteGenotypes {
        carriers: std::iter::once((0, 2))
            .chain((500..510).map(|s| (s, 1)))
            .collect(),
        ..SiteGenotypes::default()
    };
    let (het, sum) = (
        GeneticModel::HetOnly.code(&site),
        GeneticModel::code_sum_add_het(&site),
    );
    let (found, groups) =
        test_genotypic_model(&model, &site, &het, &sum, true, &mut NullCache::new());
    // From an independent fit with `scipy`.
    let expected = 0.007_919_647;
    let p = found[0].p_value.unwrap();
    assert!((p - expected).abs() < 1e-5, "{p}");
    assert_eq!(groups[0].test, crate::CaseControlTest::Firth);
}

#[test]
fn an_allele_that_all_cases_and_hardly_any_control_have_gets_a_result() {
    let mut state = 1_u32;
    let mut uniform = || {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        f64::from(state >> 8) / f64::from(1 << 24)
    };
    let y: Vec<Option<f64>> = (0..2_000)
        .map(|s| Some(f64::from(u8::from(s < 8))))
        .collect();
    for n_covariates in [4, 10] {
        let covariates = crate::GwasCovariates {
            names: (0..n_covariates).map(|i| format!("c{i}")).collect(),
            columns: (0..n_covariates)
                .map(|_| {
                    let normal = |_| Some((0..12).map(|_| uniform()).sum::<f64>() - 6.0);
                    (0..2_000).map(normal).collect()
                })
                .collect(),
        };
        let kind = TraitKind::CaseControl;
        let y = std::slice::from_ref(&y);
        let model = CaseControlModel::new(kind, y, Some(&covariates), &[], 2_000).unwrap();
        for nth in 0..12 {
            let frequency = 0.005 + 0.004 * f64::from(nth);
            let site = SiteGenotypes {
                carriers: (0..2_000)
                    .map(|s| {
                        let copies =
                            u8::from(uniform() < frequency) + u8::from(uniform() < frequency);
                        (
                            s,
                            match s {
                                0..8 => 2,
                                8 => 1,
                                _ => copies,
                            },
                        )
                    })
                    .filter(|(_, copies)| *copies > 0)
                    .collect(),
                ..SiteGenotypes::default()
            };
            let (het, sum) = (
                GeneticModel::HetOnly.code(&site),
                GeneticModel::code_sum_add_het(&site),
            );
            let cache = &mut NullCache::new();
            let recessive = GeneticModel::Recessive.code(&site);
            for (found, groups) in [
                test_genotypic_model(&model, &site, &het, &sum, true, cache),
                model.regress(&site, |_| 2, cache),
                model.regress(&recessive, |_| 2, cache),
            ] {
                assert_eq!(groups[0].test, crate::CaseControlTest::Firth);
                assert!(found[0].p_value.unwrap() < 1e-6, "{:?}", found[0]);
            }
        }
    }
}

#[test]
fn constant_and_explained_traits_are_untestable() {
    let values =
        |f: &dyn Fn(u32) -> f64| -> Vec<Option<f64>> { (0..50).map(|s| Some(f(s))).collect() };
    let noise = |s: u32| f64::from(s * 37 % 61);
    // Only an extreme value of one person is left of the last trait, whom the covariate marks.
    let traits = [
        values(&noise),
        values(&|_| 3.0),
        values(&|s| if s == 7 { -1e9 } else { noise(s) }),
    ];
    let covariates = crate::GwasCovariates {
        names: vec!["c".to_owned()],
        columns: vec![values(&|s| f64::from(u8::from(s == 7)))],
    };
    assert_eq!(crate::untestable_traits(&traits, None).unwrap(), [1]);
    let mut found = crate::untestable_traits(&traits, Some(&covariates)).unwrap();
    found.sort_unstable();
    assert_eq!(found, [1, 2]);
}
