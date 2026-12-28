use super::*;
use warptile_core::GlobalSubjectId;

struct Cohort {
    y: Vec<Option<f64>>,
    covariates: GwasCovariates,
    genotypes: Vec<Vec<Option<u8>>>,
}

/// Columns `y`, `x*` and `g*` of a table.
fn read(name: &str) -> Cohort {
    let path = format!(
        "{}/tests/fixtures/skat/{name}.csv",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let names: Vec<&str> = lines.next().unwrap().split(',').collect();
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split(',').collect()).collect();
    let column = |c: usize| rows.iter().map(move |r| r[c].parse::<f64>().ok());
    let names = &names;
    let with = |prefix: char| (0..names.len()).filter(move |&c| names[c].starts_with(prefix));
    Cohort {
        y: column(0).collect(),
        covariates: GwasCovariates {
            names: with('x').map(|c| names[c].to_owned()).collect(),
            columns: with('x').map(|c| column(c).collect()).collect(),
        },
        genotypes: with('g')
            .map(|c| rows.iter().map(|r| r[c].parse().ok()).collect())
            .collect(),
    }
}

impl Cohort {
    fn alleles(&self) -> Vec<GeneAllele> {
        let subjects = |g: &[Option<u8>], keep: fn(Option<u8>) -> bool| -> Vec<(u32, u8)> {
            let all = (0_u32..).zip(g).filter(|(_, g)| keep(**g));
            all.map(|(s, g)| (s, g.unwrap_or(2))).collect()
        };
        let alleles = (0_u32..).zip(&self.genotypes);
        let alleles = alleles.map(|(pos, g)| GeneAllele {
            pos_0based: pos,
            allele_uid: AlleleUid::from_bytes([0; 64]).unwrap(),
            carriers: subjects(g, |g| g.is_some_and(|g| g > 0)),
            missing: subjects(g, |g| g.is_none()),
            absent: Vec::new(),
            haploid: Vec::new(),
        });
        alleles.collect()
    }

    fn plan(&self, kind: TraitKind) -> GenePlan {
        let n = self.y.len();
        let subjects: Vec<GlobalSubjectId> = (0..n as u64).map(GlobalSubjectId).collect();
        let y = std::slice::from_ref(&self.y);
        let (traits, constant_covariates) =
            fit_traits(kind, y, Some(&self.covariates), &[], n).unwrap();
        GenePlan {
            index: SubjectIndex::new(subjects).unwrap(),
            modality: None,
            traits,
            constant_covariates,
        }
    }
}

const PLAIN: GeneTestOptions = GeneTestOptions {
    collapse_copies: 0,
    weights: [1.0, 25.0],
    min_call_rate: 0.85,
    max_call_rate_difference: 1.0,
    calibrate: false,
    skat_o: true,
    sbat: false,
    spa: false,
    recessive_compound_het: false,
    staar_o: false,
};

#[test]
fn skat_equals_the_r_package() {
    let text = include_str!("../tests/fixtures/skat/r_reference.csv");
    let mut seen = 0;
    for line in text.lines().skip(2) {
        let (name, expected) = line.split_once(',').unwrap();
        let expected: f64 = expected.parse().unwrap();
        let cohort = read(name);
        let kind = if name.contains("binary") {
            TraitKind::CaseControl
        } else {
            TraitKind::Quantitative
        };
        let alleles = cohort.alleles();
        let alleles: Vec<&GeneAllele> = alleles.iter().collect();
        let set: Vec<usize> = (0..alleles.len()).collect();
        let result = cohort.plan(kind).test_sets(0, &alleles, &[set], &PLAIN).0;
        let p = result[0].p_skat.unwrap();
        // R's method is accurate to 1e-6.
        assert!(
            (p - expected).abs() < 2e-6,
            "{name}: {p} instead of {expected}"
        );
        seen += 1;
    }
    assert_eq!(seen, 11);
}

#[test]
fn cauchy_combination_equals_the_r_package() {
    // ACAT() of yaowuliu/ACAT, except for p = 1, which gives 1 there.
    let six = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 6.0];
    let tiny = [0.01, 0.05, 0.001, 0.1, 0.005, 0.02, 1e-200];
    let p = cauchy_combination(tiny.into_iter().zip(six)).unwrap();
    assert!((p / 2e-200 - 1.0).abs() < 1e-12, "{p:e}");
    let p = cauchy_combination([(5e-16, 1.0), (0.5, 3.0)]).unwrap();
    assert!((p / 2e-15 - 1.0).abs() < 1e-12, "{p:e}");
    // Equal p-values combine to themselves.
    for p in [0.9, 0.5, 0.3, 1e-3, 1e-20] {
        let combined = cauchy_combination([(p, 1.0), (p, 2.0)]).unwrap();
        assert!((combined / p - 1.0).abs() < 1e-12, "{p}: {combined}");
    }
    assert_eq!(cauchy_combination([]), None);
    assert_eq!(cauchy_combination([(1.0, 1.0)]), Some(1.0));
    assert_eq!(cauchy_combination([(0.2, 1.0), (0.4, 0.0)]), Some(0.2));
    assert!(cauchy_combination([(1.0, 1.0), (1e-9, 1.0)]).unwrap() < 1e-8);
}

#[test]
fn the_burden_is_tested_like_an_allele() {
    // One allele makes every test the test of that allele.
    for (name, kind) in [
        ("binary_n300_cov3_sig1", TraitKind::CaseControl),
        ("quantitative_n300_cov3_sig1", TraitKind::Quantitative),
    ] {
        let cohort = read(name);
        let alleles = cohort.alleles();
        let alleles: Vec<&GeneAllele> = alleles.iter().collect();
        let plan = cohort.plan(kind);
        let options = GeneTestOptions::default();
        let results = plan
            .test_sets(0, &alleles, &[vec![3], vec![0, 1, 2, 3], vec![]], &options)
            .0;
        let one = results[0];
        assert_eq!(one.alleles, 1);
        let p = one.p_burden.unwrap();
        assert!((one.p_acatv.unwrap() / p - 1.0).abs() < 1e-12);
        // SKAT takes the variance of a quantitative trait as known, so it differs a little.
        assert!((one.p_skat.unwrap() / p - 1.0).abs() < 0.05, "{one:?}");
        let carried = |s: usize| cohort.genotypes[..4].iter().any(|g| g[s] > Some(0));
        let all = (0..300).filter(|&s| carried(s)).count() as u64;
        assert_eq!(
            results[1].cases.carriers + results[1].controls.carriers,
            all
        );
        assert_eq!(results[1].cases.n + results[1].controls.n, 300);
        assert_eq!(results[2].p, None);
        assert_eq!(results[2].alleles, 0);
    }
}

#[test]
fn alleles_with_missing_genotypes_in_one_group_are_left_out() {
    let mut cohort = read("binary_n300_cov3_sig1");
    let cases: Vec<usize> = (0..300).filter(|&s| cohort.y[s] == Some(1.0)).collect();
    // 11% of the cases, but far less than 10% of all subjects.
    for &s in cases.iter().take(cases.len() * 11 / 100 + 1) {
        cohort.genotypes[0][s] = None;
    }
    let alleles = cohort.alleles();
    let alleles: Vec<&GeneAllele> = alleles.iter().collect();
    let plan = cohort.plan(TraitKind::CaseControl);
    let sets = [vec![0, 1], vec![1]];
    let results = plan
        .test_sets(0, &alleles, &sets, &GeneTestOptions::default())
        .0;
    assert_eq!((results[0].alleles, results[0].low_call_rate), (1, 1));
    assert_eq!(results[0].p, results[1].p);
}

#[test]
fn skat_o_equals_simulated_values() {
    let text = include_str!("../tests/fixtures/skat/skato_reference.csv");
    let mut seen = 0;
    for line in text.lines().skip(1) {
        let cells: Vec<&str> = line.split(',').collect();
        let mut cohort = read(cells[0]);
        let added: f64 = cells[1].parse().unwrap();
        for (s, y) in cohort.y.iter_mut().enumerate() {
            let copies = cohort.genotypes.iter().filter_map(|g| g[s]);
            let copies: f64 = copies.map(f64::from).sum();
            *y = y.map(|y| y + added * copies);
        }
        let kind = if cells[0].contains("binary") {
            TraitKind::CaseControl
        } else {
            TraitKind::Quantitative
        };
        let alleles = cohort.alleles();
        let alleles: Vec<&GeneAllele> = alleles.iter().collect();
        let set: Vec<usize> = (0..alleles.len()).collect();
        let result = cohort.plan(kind).test_sets(0, &alleles, &[set], &PLAIN).0;
        let p = result[0].p_skato.unwrap();
        println!("{line},{p:e}");
        if let (Ok(expected), Ok(error)) = (cells[2].parse::<f64>(), cells[3].parse::<f64>()) {
            let difference = (p - expected).abs();
            assert!(difference < 4.5 * error + 1e-3 * expected, "{line}: {p:e}");
        } else {
            // R approximates the calculation.
            let expected: f64 = cells[4].parse().unwrap();
            assert!((p / expected - 1.0).abs() < 0.04, "{line}: {p:e}");
        }
        seen += 1;
    }
    assert_eq!(seen, 30);
}

#[test]
fn spanning_deletions_count_as_missing_in_gene_alleles() {
    let uid = AlleleUid::from_bytes([1; 64]).unwrap();
    let site = SiteGenotypes {
        pos: 42,
        uid: Some(uid),
        carriers: vec![(0, 1), (1, 1), (2, 2)],
        missing: vec![3],
        star: vec![1, 3, 4],
        haploid: vec![4, 5],
        ..SiteGenotypes::default()
    };
    let allele = GeneAllele::new(&site, |s| Some((s, 2))).unwrap();
    assert_eq!(allele.carriers, vec![(0, 1), (2, 2)]);
    assert_eq!(allele.missing, vec![(1, 2), (3, 2), (4, 2)]);
    assert_eq!(allele.haploid, vec![5]);
    // If all carriers also carry `*`, the allele has no usable carriers left.
    let all_star = SiteGenotypes {
        pos: 42,
        uid: Some(uid),
        carriers: vec![(1, 1)],
        star: vec![1],
        ..SiteGenotypes::default()
    };
    assert!(GeneAllele::new(&all_star, |s| Some((s, 2))).is_none());
}

#[test]
fn beta_weights_below_one_do_not_produce_nan() {
    let cohort = read("quantitative_n300_cov3_sig1");
    let n = cohort.y.len();
    let mut alleles = cohort.alleles();
    // Subject 0 is haploid with 1 copy and all others are diploid with 2 copies: the dosage varies
    // (1 vs 2) so `marker()` accepts it, yet `copies / number == (2n - 1) / (2n - 1) == 1.0`.
    // Without skipping `f >= 1.0` before `beta_density`, Beta(0.5, 0.5) yields `inf` -> `NaN`.
    let mut carriers: Vec<(u32, u8)> = (1..n as u32).map(|s| (s, 2)).collect();
    carriers.insert(0, (0, 1));
    alleles.push(GeneAllele {
        pos_0based: 999,
        allele_uid: AlleleUid::from_bytes([2; 64]).unwrap(),
        carriers,
        missing: Vec::new(),
        absent: Vec::new(),
        haploid: vec![0],
    });
    let refs: Vec<&GeneAllele> = alleles.iter().collect();
    let set: Vec<usize> = (0..refs.len()).collect();
    let options = GeneTestOptions {
        weights: [0.5, 0.5],
        skat_o: true,
        ..GeneTestOptions::default()
    };
    let results = cohort
        .plan(TraitKind::Quantitative)
        .test_sets(0, &refs, &[set], &options)
        .0;
    let r = results[0];
    for p in [r.p_burden, r.p_skat, r.p_acatv, r.p_skato, r.p] {
        assert!(p.is_some_and(f64::is_finite), "{r:?}");
    }
}
