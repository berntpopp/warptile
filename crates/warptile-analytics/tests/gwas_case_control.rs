//! `WarptileEngine::case_control_plan` against closed forms: with one dosage and no covariates, the
//! logistic model has one free probability among carriers and one among the others.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::many_single_char_names
)]

use warptile_analytics::AnalyticsEngine;
use warptile_analytics::{
    CaseControlTest, FirthAccuracy, GwasCovariates, GwasPlan, GwasRegion, GwasSite,
};
use warptile_catalog::{CallsetSubmission, CompactionOptions, EngineConfig, WarptileEngine};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallsetId, CapsuleVariantRecord, ContigId,
    CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocalSubjectId, LocusAnchor, MissingQuality,
    ModalitySlot, PartitionKind, PhaseInfo, SubjectStripeId,
};

const CHR1: ContigId = ContigId(1);

/// Dosage of a subject at a site; `None` is a missing genotype.
type Dosage = Option<u16>;
type Column = Vec<Option<f64>>;

fn record(site: usize, dosage: u16) -> CapsuleVariantRecord {
    let anchor = LocusAnchor::Linear {
        contig: CHR1,
        pos_0based: u32::try_from(site * 9_000 + 100).unwrap(),
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: b"G".to_vec(),
    };
    CapsuleVariantRecord {
        allele_uid: AlleleUid::compute(
            CoordSystemDigest::from_descriptor("GRCh38"),
            &anchor,
            &payload,
        ),
        anchor,
        payload,
        flags: AlleleFlags::empty(),
        partition: PartitionKind::GermlineDiploid,
        gt: GenotypeCall::diploid(Some(dosage / 2), Some(dosage.min(1)), false),
        phase: PhaseInfo::default(),
        filter: vec!["PASS".to_owned()],
        gq: 50,
        dp: 30,
        alt_depth: None,
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: None,
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        missing: MissingQuality::empty(),
        ext_tags: Vec::new(),
    }
}

/// Store with `sites[site][subject]`; the later half of the subjects is in a second stripe.
async fn store(sites: &[Vec<Dosage>]) -> WarptileEngine {
    let mut engine = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    let n = sites[0].len();
    for s in 0..n {
        let stripe = SubjectStripeId(u32::from(s >= n / 2));
        let local = LocalSubjectId(u16::try_from(s).unwrap());
        let mut submission = CallsetSubmission::new(
            CallsetId(u64::try_from(s).unwrap() + 1),
            GlobalSubjectId::from_stripe_and_local(stripe, local),
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        submission.records = sites
            .iter()
            .enumerate()
            .filter_map(|(i, site)| Some(record(i, site[s]?)))
            .collect();
        engine.ingest_callset(submission).await.unwrap();
    }
    engine
}

async fn compact(engine: &mut WarptileEngine) {
    let stripes = engine.known_stripes();
    engine
        .compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await
        .unwrap();
    engine.flush().await.unwrap();
}

/// Carriers and other subjects among cases, then among controls.
type Table = [usize; 4];

/// Genotypes of the first `cases` subjects and the controls after them; the rest of each group is
/// missing.
fn site([a, b, c, d]: Table, cases: usize, n: usize) -> Vec<Dosage> {
    let genotype = |i: usize, carriers: usize, others: usize| {
        (i < carriers + others).then_some(u16::from(i < carriers))
    };
    (0..n)
        .map(|s| {
            if s < cases {
                genotype(s, a, b)
            } else {
                genotype(s - cases, c, d)
            }
        })
        .collect()
}

fn trait_of(cases: usize, n: usize) -> Vec<Column> {
    vec![
        (0..n)
            .map(|s| Some(f64::from(u8::from(s < cases))))
            .collect(),
    ]
}

fn test(engine: &WarptileEngine, plan: &GwasPlan) -> Vec<GwasSite> {
    let windows = engine.gwas_windows(GwasRegion::default());
    let sites = windows.into_iter();
    sites
        .flat_map(|w| {
            engine
                .gwas_window(plan, GwasRegion::default(), w, None)
                .unwrap()
        })
        .collect()
}

/// Effect and signed root of the likelihood ratio by Firth's method. The penalty of a saturated
/// 2x2 table adds half a subject to every cell; without an effect it adds one to each margin.
fn firth(table: Table) -> (f64, f64) {
    let [a, b, c, d] = table.map(|v| f64::from(u32::try_from(v).unwrap()));
    let beta = ((a + 0.5) * (d + 0.5) / ((b + 0.5) * (c + 0.5))).ln();
    let (carriers, others) = (a + c, b + d);
    let (p, q) = ((a + 0.5) / (carriers + 1.0), (b + 0.5) / (others + 1.0));
    let with = (a + 0.5) * p.ln()
        + (c + 0.5) * (1.0 - p).ln()
        + (b + 0.5) * q.ln()
        + (d + 0.5) * (1.0 - q).ln();
    let r = (a + b + 1.0) / (carriers + others + 2.0);
    let without = (a + b + 1.0) * r.ln() + (c + d + 1.0) * (1.0 - r).ln();
    (
        beta,
        (2.0 * (with - without)).max(0.0).sqrt().copysign(beta),
    )
}

fn score(table: Table) -> (f64, f64) {
    let [a, b, c, d] = table.map(|v| f64::from(u32::try_from(v).unwrap()));
    let (n, carriers) = (a + b + c + d, a + c);
    let p = (a + b) / n;
    let variance = p * (1.0 - p) * (carriers - carriers * carriers / n);
    let u = a - carriers * p;
    (u / variance, u / variance.sqrt())
}

async fn check(tables: &[(Table, CaseControlTest, f64)], cases: usize, n: usize) {
    let sites: Vec<_> = tables.iter().map(|(t, ..)| site(*t, cases, n)).collect();
    let mut engine = store(&sites).await;
    for (compacted, firth_accuracy) in [
        (false, FirthAccuracy::Fast),
        (true, FirthAccuracy::Fast),
        (false, FirthAccuracy::Standard),
        (true, FirthAccuracy::Standard),
        (true, FirthAccuracy::Exact),
    ] {
        if compacted {
            compact(&mut engine).await;
        }
        let mut plan = engine
            .case_control_plan(&trait_of(cases, n), None, None)
            .unwrap();
        plan.set_firth(firth_accuracy);
        let results = test(&engine, &plan);
        assert_eq!(results.len(), tables.len());
        for (result, &(table, expected, tolerance)) in results.iter().zip(tables) {
            let (r, groups) = (&result.traits[0], &result.case_control[0]);
            assert_eq!(groups.test, expected, "{table:?}");
            let [a, b, c, d] = table.map(|v| u64::try_from(v).unwrap());
            let n = u64::try_from(n).unwrap();
            let cases = u64::try_from(cases).unwrap();
            let counts = [groups.cases, groups.controls].map(|g| (g.n, g.ac, g.an, g.missing));
            let expected_counts = [
                (a + b, a, 2 * (a + b), cases - a - b),
                (c + d, c, 2 * (c + d), n - cases - c - d),
            ];
            assert_eq!(counts, expected_counts, "{table:?}");
            let (beta, z) = match expected {
                CaseControlTest::Firth | CaseControlTest::ApproximateFirth => firth(table),
                CaseControlTest::Score | CaseControlTest::Spa => score(table),
                CaseControlTest::Undefined => {
                    assert_eq!((r.beta, r.p_value), (None, None));
                    continue;
                }
                CaseControlTest::Failed => panic!("{table:?}"),
            };
            let tolerance = if firth_accuracy == FirthAccuracy::Fast {
                tolerance
            } else {
                tolerance.min(1e-7)
            };
            for (actual, expected) in [(r.beta, beta), (r.t_stat, z)] {
                let actual = actual.unwrap();
                assert!(
                    (actual - expected).abs() <= tolerance * expected.abs().max(1.0),
                    "{table:?}: {actual} instead of {expected}"
                );
            }
        }
    }
}

#[tokio::test]
async fn enough_cases_get_a_score_test_and_firth_where_it_matters() {
    use CaseControlTest::{Firth, Score, Undefined};
    let tables = [
        ([4, 76, 12, 208], Score, 1e-9),
        // Rare: `Fast` visits only the carriers, and the rest is an expansion.
        ([9, 71, 5, 215], Firth, 2e-3),
        ([8, 72, 0, 220], Firth, 2e-3),
        // Common: every subject is visited.
        ([45, 35, 60, 160], Firth, 1e-7),
        ([0, 80, 40, 180], Firth, 1e-7),
        // Missing genotypes, here in cases only, change the fit without the allele.
        ([30, 20, 60, 160], Firth, 1e-7),
        ([5, 45, 20, 200], Score, 1e-9),
        ([6, 44, 3, 217], Firth, 2e-3),
        // Nothing to compare.
        ([80, 0, 220, 0], Undefined, 0.0),
        ([0, 0, 20, 200], Undefined, 0.0),
    ];
    check(&tables, 80, 300).await;
}

#[tokio::test]
async fn few_cases_always_get_firth() {
    use CaseControlTest::Firth;
    let tables = [
        ([1, 5, 30, 164], Firth, 1e-7),
        ([2, 4, 1, 193], Firth, 1e-7),
        ([0, 6, 1, 193], Firth, 1e-7),
        ([0, 2, 5, 189], Firth, 1e-7),
    ];
    check(&tables, 6, 200).await;
}

/// A large cohort gets a faster test where nothing is close to significant.
#[tokio::test]
async fn few_cases_among_many_people_get_an_approximation_far_from_significance() {
    let (cases, n) = (8, 1_200);
    let tables: [(Table, CaseControlTest); 5] = [
        ([1, 7, 180, 1_012], CaseControlTest::ApproximateFirth),
        ([3, 5, 600, 592], CaseControlTest::ApproximateFirth),
        // Missing genotypes in both groups.
        ([1, 6, 170, 980], CaseControlTest::ApproximateFirth),
        ([5, 3, 100, 1_092], CaseControlTest::Firth),
        ([1, 7, 2, 1_190], CaseControlTest::Firth),
    ];
    let sites: Vec<_> = tables.iter().map(|(t, _)| site(*t, cases, n)).collect();
    let engine = store(&sites).await;
    let mut plan = engine
        .case_control_plan(&trait_of(cases, n), None, None)
        .unwrap();
    for exact in [false, true] {
        if exact {
            plan.set_firth(FirthAccuracy::Exact);
        }
        for (result, (table, expected)) in test(&engine, &plan).iter().zip(tables) {
            let kind = result.case_control[0].test;
            let expected = if exact {
                CaseControlTest::Firth
            } else {
                expected
            };
            assert_eq!(kind, expected, "{table:?}");
            let tolerance = if kind == CaseControlTest::Firth {
                1e-7
            } else {
                0.1
            };
            let (beta, z) = firth(table);
            let r = &result.traits[0];
            let actual = [r.beta.unwrap(), r.t_stat.unwrap()];
            assert!(
                (actual[0] - beta).abs() < 1.5 * tolerance * r.se.unwrap().max(1.0),
                "{table:?} {actual:?} {beta}"
            );
            assert!(
                (actual[1] - z).abs() < tolerance,
                "{table:?} {actual:?} {z}"
            );
        }
    }
}

#[tokio::test]
async fn unusable_traits_and_covariates_are_reported() {
    let engine = store(&[site([4, 16, 5, 35], 20, 60)]).await;
    let message = |traits: &[Column], covariate: Option<Column>| {
        let covariates = covariate.map(|c| GwasCovariates {
            names: vec!["C".to_owned()],
            columns: vec![c],
        });
        match engine.case_control_plan(traits, covariates.as_ref(), None) {
            Ok(_) => panic!("accepted"),
            Err(e) => e.to_string(),
        }
    };
    let mut other = trait_of(20, 60);
    other[0][3] = Some(0.5);
    assert!(message(&other, None).contains("values 0 and 1, not 0.5"));
    assert!(message(&trait_of(60, 60), None).contains("60 cases and 0 controls"));
    let separating = (0..60).map(|s| Some(f64::from(s))).collect();
    assert!(message(&trait_of(20, 60), Some(separating)).contains("separate cases"));
}
