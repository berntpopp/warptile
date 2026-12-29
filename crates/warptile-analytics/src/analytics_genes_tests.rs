use super::*;
use crate::analytics_sites::SiteGenotypes;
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
            true_haploid: Vec::new(),
            phased_hap: Vec::new(),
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
            phase_mode: GenePhaseMode::Off,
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
    // `1/*` (subject 1) stays a carrier and is marked `true_haploid` (biallelic); `0/*`/`*/*` stay missing.
    assert_eq!(allele.carriers, vec![(0, 1), (1, 1), (2, 2)]);
    assert_eq!(allele.missing, vec![(3, 2), (4, 2)]);
    assert_eq!(allele.haploid, vec![5]);
    assert_eq!(allele.true_haploid, vec![1]);
    let only_star_carrier = SiteGenotypes {
        pos: 42,
        uid: Some(uid),
        carriers: vec![(1, 1)],
        star: vec![1],
        ..SiteGenotypes::default()
    };
    let star_allele = GeneAllele::new(&only_star_carrier, |s| Some((s, 2))).unwrap();
    assert_eq!(
        (star_allele.carriers, star_allele.true_haploid),
        (vec![(1, 1)], vec![1])
    );
    let no_carriers = SiteGenotypes {
        pos: 42,
        uid: Some(uid),
        star: vec![1],
        ..SiteGenotypes::default()
    };
    assert!(GeneAllele::new(&no_carriers, |s| Some((s, 2))).is_none());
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
        true_haploid: vec![0],
        phased_hap: Vec::new(),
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

fn mc_hash(seed: usize) -> f64 {
    (((seed as f64 + 1.0) * 12.9898).sin() * 43_758.545)
        .fract()
        .abs()
}

fn mc_gauss(seed: usize) -> f64 {
    let u1 = mc_hash(seed * 7 + 3).clamp(1e-4, 0.9999);
    let u2 = mc_hash(seed * 11 + 19);
    (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}

#[test]
#[allow(clippy::too_many_lines)]
fn issue48_quantitative_mixed_related_monte_carlo_calibration() {
    // 2,000 null gene x trait draws (100 null genes x 20 independent simulated traits) on a
    // mixed-ancestry + related-families cohort (400 subjects, 2 ancestries, 200 sibling pairs).
    // Verifies unadjusted SKAT/SKAT-O inflates sharply (>3x), while --related + PC1 calibrates
    // Burden, SKAT, SKAT-O, and ACAT-V within tight binomial bounds at alpha = 0.01 and 0.001.
    let n = 400_usize;
    let n_traits = 20_usize;
    let n_genes = 100_usize;
    let subjects: Vec<GlobalSubjectId> = (0..n as u64).map(GlobalSubjectId).collect();
    let pairs: Vec<(u32, u32, f64)> = (0..(n / 2))
        .map(|f| {
            (
                u32::try_from(2 * f).unwrap(),
                u32::try_from(2 * f + 1).unwrap(),
                0.25,
            )
        })
        .collect();
    let pc1: Vec<Option<f64>> = (0..n)
        .map(|i| Some(if i < n / 2 { 0.0 } else { 1.0 }))
        .collect();
    let covs = GwasCovariates {
        names: vec!["pc1".to_owned()],
        columns: vec![pc1.clone()],
    };
    let mut phenos: Vec<Vec<Option<f64>>> = Vec::with_capacity(n_traits);
    // Exact additive genetic covariance for full siblings (`kinship = 0.25`, `h^2 = 0.8`):
    // `Corr(y_sib1, y_sib2) = 0.5 * h^2 = 0.40`, `Var_shared = 0.40`, `Var_indiv = 0.60`.
    let sd_shared = 0.40_f64.sqrt();
    let sd_indiv = 0.60_f64.sqrt();
    for t in 0..n_traits {
        let mut col = Vec::with_capacity(n);
        for (s, pop_opt) in pc1.iter().enumerate() {
            let pop = pop_opt.unwrap();
            let fam_eff = sd_shared * mc_gauss(t * 10_000 + (s / 2) + 500);
            let eps = sd_indiv * mc_gauss(t * 10_000 + s + 5_000);
            col.push(Some(2.5 * pop + fam_eff + eps));
        }
        phenos.push(col);
    }
    let (unadj_traits, _) = fit_traits(TraitKind::Quantitative, &phenos, None, &[], n).unwrap();
    let unadj_plan = GenePlan {
        index: SubjectIndex::new(subjects.clone()).unwrap(),
        modality: None,
        traits: unadj_traits,
        constant_covariates: vec![Vec::new(); n_traits],
        phase_mode: GenePhaseMode::Off,
    };
    let (cal_traits, _) =
        fit_traits(TraitKind::Quantitative, &phenos, Some(&covs), &[], n).unwrap();
    let mut cal_plan = GenePlan {
        index: SubjectIndex::new(subjects).unwrap(),
        modality: None,
        traits: cal_traits,
        constant_covariates: vec![Vec::new(); n_traits],
        phase_mode: GenePhaseMode::Off,
    };
    cal_plan.correct_for_relatives(&pairs).unwrap();

    // Build 100 null genes (4 rare family- and ancestry-stratified Mendelian variants each:
    // parental carrier status transmitted independently with prob 0.5 to each full sibling).
    let mut genes: Vec<Vec<GeneAllele>> = Vec::with_capacity(n_genes);
    for g in 0..n_genes {
        let mut gene_alleles = Vec::new();
        for v in 0..4_usize {
            let mut carriers = Vec::new();
            for fam in 0..(n / 2) {
                let s0 = 2 * fam;
                let s1 = s0 + 1;
                let af = if s0 >= n / 2 { 0.06 } else { 0.005 };
                if mc_hash(g * 10_000 + v * 1_000 + fam + 77_777) < af {
                    if mc_hash(g * 10_000 + v * 1_000 + s0 + 99_000) < 0.5 {
                        carriers.push((u32::try_from(s0).unwrap(), 1));
                    }
                    if mc_hash(g * 10_000 + v * 1_000 + s1 + 99_000) < 0.5 {
                        carriers.push((u32::try_from(s1).unwrap(), 1));
                    }
                }
            }
            if !carriers.is_empty() {
                gene_alleles.push(GeneAllele {
                    pos_0based: u32::try_from(g * 100 + v).unwrap(),
                    allele_uid: AlleleUid::from_bytes([0; 64]).unwrap(),
                    carriers,
                    missing: Vec::new(),
                    absent: Vec::new(),
                    haploid: Vec::new(),
                    true_haploid: Vec::new(),
                    phased_hap: Vec::new(),
                });
            }
        }
        genes.push(gene_alleles);
    }

    let opts = GeneTestOptions {
        collapse_copies: 5,
        skat_o: true,
        ..GeneTestOptions::default()
    };
    let (mut unadj_skat_01, mut total_draws) = (0_usize, 0_usize);
    let (mut cal_bur, mut cal_skat, mut cal_omnibus, mut cal_acat) = (0, 0, 0, 0);
    let (mut tail_skat, mut tail_omnibus) = (0, 0);
    for gene in &genes {
        let refs: Vec<&GeneAllele> = gene.iter().collect();
        let set: Vec<usize> = (0..refs.len()).collect();
        for t in 0..n_traits {
            let u = unadj_plan
                .test_sets(t, &refs, std::slice::from_ref(&set), &opts)
                .0[0];
            let c = cal_plan
                .test_sets(t, &refs, std::slice::from_ref(&set), &opts)
                .0[0];
            let (Some(ps_u), Some(ps_c)) = (u.p_skat, c.p_skat) else {
                continue;
            };
            total_draws += 1;
            if ps_u < 0.01 {
                unadj_skat_01 += 1;
            }
            if c.p_burden.is_some_and(|p| p < 0.01) {
                cal_bur += 1;
            }
            if ps_c < 0.01 {
                cal_skat += 1;
            }
            if c.p_skato.is_some_and(|p| p < 0.01) {
                cal_omnibus += 1;
            }
            if c.p_acatv.is_some_and(|p| p < 0.01) {
                cal_acat += 1;
            }
            if ps_c < 0.001 {
                tail_skat += 1;
            }
            if c.p_skato.is_some_and(|p| p < 0.001) {
                tail_omnibus += 1;
            }
        }
    }
    assert!(total_draws >= 1_800, "total_draws={total_draws}");
    // Unadjusted must clearly inflate (> 2.5x expected = 50+ at alpha=0.01 on ~2000 draws).
    assert!(
        unadj_skat_01 >= total_draws * 25 / 1000,
        "expected unadjusted inflation: {unadj_skat_01}/{total_draws}"
    );
    // Calibrated (--related + PC1): expected ~20 at 0.01 (tight upper bound <= 38 = 1.9x),
    // expected ~2 at 0.001 (tight upper bound <= 9).
    let cap_pct = total_draws * 19 / 1000 + 2;
    let cap_tail = total_draws * 45 / 10_000 + 2;
    assert!(
        cal_bur <= cap_pct,
        "cal burden 0.01: {cal_bur}/{total_draws}"
    );
    assert!(
        cal_skat <= cap_pct,
        "cal skat 0.01: {cal_skat}/{total_draws}"
    );
    assert!(
        cal_omnibus <= cap_pct,
        "cal skato 0.01: {cal_omnibus}/{total_draws}"
    );
    assert!(
        cal_acat <= cap_pct,
        "cal acatv 0.01: {cal_acat}/{total_draws}"
    );
    assert!(
        tail_skat <= cap_tail,
        "cal skat 0.001: {tail_skat}/{total_draws}"
    );
    assert!(
        tail_omnibus <= cap_tail,
        "cal skato 0.001: {tail_omnibus}/{total_draws}"
    );
}

#[test]
fn recessive_compound_het_excludes_cis_and_autosomal_half_calls() {
    let n = 100_usize;
    let subjects: Vec<GlobalSubjectId> = (0..n as u64).map(GlobalSubjectId).collect();
    let y: Vec<Option<f64>> = (0..n)
        .map(|s| Some(if s < 10 { 3.0 } else { 0.0 } + 0.1 * mc_gauss(s + 5)))
        .collect();
    let (traits, _) = fit_traits(TraitKind::Quantitative, &[y], None, &[], n).unwrap();
    let plan = GenePlan {
        index: SubjectIndex::new(subjects).unwrap(),
        modality: None,
        traits,
        constant_covariates: vec![Vec::new()],
        phase_mode: GenePhaseMode::Off,
    };
    // Subjects 0..5: confirmed trans on PS=100 (1|0 at v0, 0|1 at v1) -> MUST be biallelic.
    // Subjects 5..10: cross-PS same-hap (1|0 PS=100 at v0, 1|0 PS=200 at v1) -> MUST be biallelic (#51 B-H5)!
    // Subjects 10..20: confirmed cis on PS=100 (1|0 at v0, 1|0 at v1) -> MUST be excluded!
    // Subjects 20..25: autosomal half-call `./1` (`haploid` set, `true_haploid` empty) -> MUST be excluded!
    let mut c0 = Vec::new();
    let mut p0 = Vec::new();
    let mut h0 = Vec::new();
    let mut c1 = Vec::new();
    let mut p1 = Vec::new();
    for s in 0..5_u32 {
        c0.push((s, 1));
        p0.push((s, 0, Some(100)));
        c1.push((s, 1));
        p1.push((s, 1, Some(100)));
    }
    for s in 5..10_u32 {
        c0.push((s, 1));
        p0.push((s, 0, Some(100)));
        c1.push((s, 1));
        p1.push((s, 0, Some(200)));
    }
    for s in 10..20_u32 {
        c0.push((s, 1));
        p0.push((s, 0, Some(100)));
        c1.push((s, 1));
        p1.push((s, 0, Some(100)));
    }
    for s in 20..25_u32 {
        c0.push((s, 1));
        h0.push(s);
    }
    let a0 = GeneAllele {
        pos_0based: 100,
        allele_uid: AlleleUid::from_bytes([1; 64]).unwrap(),
        carriers: c0,
        missing: Vec::new(),
        absent: Vec::new(),
        haploid: h0,
        true_haploid: Vec::new(),
        phased_hap: p0,
    };
    let a1 = GeneAllele {
        pos_0based: 200,
        allele_uid: AlleleUid::from_bytes([2; 64]).unwrap(),
        carriers: c1,
        missing: Vec::new(),
        absent: Vec::new(),
        haploid: Vec::new(),
        true_haploid: Vec::new(),
        phased_hap: p1,
    };
    let opts = GeneTestOptions {
        recessive_compound_het: true,
        skat_o: true,
        ..GeneTestOptions::default()
    };
    let r = plan.test_sets(0, &[&a0, &a1], &[vec![0, 1]], &opts).0[0];
    // Pure biallelic burden only (no additive SKAT/SKAT-O/ACAT-V mixed in).
    assert!(r.p_skat.is_none() && r.p_skato.is_none() && r.p_acatv.is_none());
    assert_eq!(r.p, r.p_burden);
    // Exact recovery of the 10 trans carriers (beta ~ 3.0, NOT diluted to ~1.2 by cis/half-calls).
    assert!((r.beta.unwrap() - 3.0).abs() < 0.2, "{r:?}");
    assert!(r.p_burden.unwrap() < 1e-30, "{r:?}");
}

#[test]
fn unbalanced_binary_staar_o_kurtosis_calibration() {
    // 2% case-control prevalence (20 cases / 980 controls) across 150 null permutations with 4
    // rare annotated variants: STAAR-O MUST pass per-weight kurtosis `Excess` + SPA-calibrated
    // weighted burden so Type-I error stays calibrated instead of blowing up 12x-18x (#35 BLOCKER 6).
    let n = 1_000_usize;
    let subjects: Vec<GlobalSubjectId> = (0..n as u64).map(GlobalSubjectId).collect();
    let alleles: Vec<GeneAllele> = (0..4_u32)
        .map(|v| {
            let carriers: Vec<(u32, u8)> = (0..25_u32)
                .map(|k| ((v * 100 + k * 7) % (n as u32), 1))
                .collect();
            GeneAllele {
                pos_0based: 1_000 + v * 100,
                allele_uid: AlleleUid::from_bytes([v as u8 + 10; 64]).unwrap(),
                carriers,
                missing: Vec::new(),
                absent: Vec::new(),
                haploid: Vec::new(),
                true_haploid: Vec::new(),
                phased_hap: Vec::new(),
            }
        })
        .collect();
    let refs: Vec<&GeneAllele> = alleles.iter().collect();
    let tracks = vec![vec![Some(28.0), Some(15.0), Some(32.0), Some(10.0)]];
    let scales = [crate::analytics_staar::AnnotationScale::Phred];
    let opts = GeneTestOptions {
        collapse_copies: 0,
        calibrate: true,
        spa: true,
        staar_o: true,
        ..GeneTestOptions::default()
    };

    let mut state = 0x51AA_u64;
    let mut next_usize = |bound: usize| -> usize {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        ((state >> 33) as usize) % bound
    };
    let (mut hits_01, mut extreme) = (0_usize, 0_usize);
    let mut order: Vec<usize> = (0..n).collect();
    for _ in 0..150 {
        for i in 0..20 {
            let j = i + next_usize(n - i);
            order.swap(i, j);
        }
        let mut y = vec![Some(0.0); n];
        for &idx in &order[..20] {
            y[idx] = Some(1.0);
        }
        let (traits, _) = fit_traits(TraitKind::CaseControl, &[y], None, &[], n).unwrap();
        let plan = GenePlan {
            index: SubjectIndex::new(subjects.clone()).unwrap(),
            modality: None,
            traits,
            constant_covariates: vec![Vec::new()],
            phase_mode: GenePhaseMode::Off,
        };
        let r = plan
            .test_sets_with_annotations(0, &refs, &[vec![0, 1, 2, 3]], &tracks, &scales, &opts)
            .0[0];
        let p = r.p_staar_o.unwrap();
        if p < 0.01 {
            hits_01 += 1;
        }
        if p < 1e-4 {
            extreme += 1;
        }
    }
    assert!(
        hits_01 <= 6,
        "unbalanced binary STAAR-O inflated: {hits_01}/150 at 0.01"
    );
    assert_eq!(
        extreme, 0,
        "unbalanced binary STAAR-O extreme FP: {extreme}/150"
    );
}
