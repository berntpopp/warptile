//! `WarptileEngine::gwas_linear_covariates` against hand calculation and against a dense
//! least-squares fit written independently of the engine.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::many_single_char_names
)]

use std::f64::consts::PI;
use warptile_analytics::AnalyticsEngine;

use warptile_analytics::{GwasCovariates, GwasRegion, GwasTraitResult};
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

fn covariates(columns: &[Column]) -> GwasCovariates {
    GwasCovariates {
        names: (1..=columns.len()).map(|i| format!("C{i}")).collect(),
        columns: columns.to_vec(),
    }
}

fn close(actual: Option<f64>, expected: f64, scale: f64, what: &str) {
    let actual = actual.unwrap_or_else(|| panic!("{what}: undefined, expected {expected}"));
    assert!(
        (actual - expected).abs() <= 1e-9 * scale,
        "{what}: actual {actual:e}, expected {expected:e}"
    );
}

/// Two-sided p-value of Student's t from the finite trigonometric series for whole `df`.
fn t_p_value(t: f64, df: usize) -> f64 {
    let nu = f64::from(u32::try_from(df).unwrap());
    let theta = (t.abs() / nu.sqrt()).atan();
    let (sin, cos) = theta.sin_cos();
    let odd = df % 2 == 1;
    // 1 + 1/2 cos^2 + (1*3)/(2*4) cos^4 ... for even df, cos + 2/3 cos^3 + ... for odd df.
    let mut term = if odd { cos } else { 1.0 };
    let mut sum = if df == 1 { 0.0 } else { term };
    let mut step = if odd { 3.0 } else { 2.0 };
    while step <= nu - 2.0 + 0.5 {
        term *= cos * cos * (step - 1.0) / step;
        sum += term;
        step += 2.0;
    }
    let inside = if odd {
        2.0 / PI * (theta + sin * sum)
    } else {
        sin * sum
    };
    1.0 - inside
}

#[test]
fn t_series_matches_known_values() {
    // df = 1: 1 - 2/pi * atan(1) = 1/2; df = 2: 1 - t / sqrt(t^2 + 2) = 1/2 for t^2 = 2/3.
    assert!((t_p_value(1.0, 1) - 0.5).abs() < 1e-14);
    assert!((t_p_value((2.0_f64 / 3.0).sqrt(), 2) - 0.5).abs() < 1e-14);
    // Critical values of printed tables for p = 0.05.
    for (t, df) in [
        (3.182_446, 3),
        (2.776_445, 4),
        (2.570_582, 5),
        (2.228_139, 10),
    ] {
        assert!((t_p_value(t, df) - 0.05).abs() < 1e-7, "df {df}");
    }
}

#[tokio::test]
async fn a_covariate_changes_the_fit_as_calculated_by_hand() {
    // c = -1, 1, -1, 1, -1, 1 is orthogonal to x = 0, 0, 1, 1, 2, 2, and so is the residual
    // 1, 1, -2, -2, 1, 1 to both. With y = 5 + 2x + 3c + residual: beta = 2, Sxx = 4, SSE = 12,
    // df = 6 - 3, so se = sqrt(12 / 3 / 4) = 1 and t = 2.
    // The last three subjects lack the covariate, the phenotype and the genotype.
    let x = [0, 0, 1, 1, 2, 2, 2, 1, 0].map(Some).to_vec();
    let mut x = vec![x];
    x[0][8] = None;
    let y = [3.0, 9.0, 2.0, 8.0, 7.0, 13.0, 99.0, 0.0, -50.0].map(Some);
    let mut y = y.to_vec();
    y[7] = None;
    let mut c = [-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, 0.0, 4.0, 0.5]
        .map(Some)
        .to_vec();
    c[6] = None;
    let mut engine = store(&x).await;
    for _ in 0..2 {
        let region = GwasRegion::default();
        let columns = covariates(&[c.clone(), vec![Some(7.0); 9]]);
        let got = engine
            .gwas_linear_covariates(std::slice::from_ref(&y), &columns, region, None)
            .unwrap();
        assert_eq!(got.constant_covariates, [["C2"]]);
        let r = got.sites[0].traits[0];
        assert_eq!((r.n, r.ac, r.an), (6, 6, 12));
        // 1*2 + 1*8 + 2*7 + 2*13.
        close(Some(r.xty), 50.0, 1.0, "xty");
        close(r.beta, 2.0, 1.0, "beta");
        close(r.se, 1.0, 1.0, "se");
        close(r.t_stat, 2.0, 1.0, "t");
        // df = 3: 1 - 2/pi * (theta + sin * cos) with tan(theta) = 2 / sqrt(3).
        let theta = (2.0 / 3.0_f64.sqrt()).atan();
        let p = 1.0 - 2.0 / PI * (theta + 2.0 * 3.0_f64.sqrt() / 7.0);
        close(r.p_value, p, 1.0, "p");
        compact(&mut engine).await;
    }
}

#[tokio::test]
async fn unusable_covariates_are_reported() {
    let engine = store(&[[0, 1, 2, 0, 1, 2, 0, 1].map(Some).to_vec()]).await;
    let y = vec![[1.0, 3.0, 2.0, 5.0, 4.0, 6.0, 8.0, 7.0].map(Some).to_vec()];
    let a = [1.0, 2.0, 4.0, 3.0, 5.0, 9.0, 7.0, 6.0].map(Some).to_vec();
    let b = [2.0, 1.0, 1.0, 5.0, 3.0, 4.0, 1.0, 2.0].map(Some).to_vec();
    let combine = |f: &dyn Fn(f64, f64) -> f64| -> Column {
        let pairs = a.iter().zip(&b);
        pairs
            .map(|(a, b)| Some(f(a.unwrap(), b.unwrap())))
            .collect()
    };
    let run = |columns: &[Column]| {
        engine.gwas_linear_covariates(&y, &covariates(columns), GwasRegion::default(), None)
    };
    let message = |columns: &[Column]| run(columns).unwrap_err().to_string();
    let copy = message(&[a.clone(), combine(&|a, _| 1.0 - 2.0 * a)]);
    assert!(
        copy.contains("\"C1\" and \"C2\"") && copy.contains("-1.000000"),
        "{copy}"
    );
    let sum = message(&[a.clone(), b.clone(), combine(&|a, b| a + b)]);
    assert!(sum.contains("\"C3\"") && sum.contains("inflation"), "{sum}");
    assert!(message(&[a[..7].to_vec()]).contains("length 7"));
    assert!(message(&[vec![Some(f64::INFINITY); 8]]).contains("non-finite"));
    // Six covariates and eight subjects leave no residual degree of freedom.
    let six = [
        a.clone(),
        a.clone(),
        b.clone(),
        a.clone(),
        b.clone(),
        a.clone(),
    ];
    let r = run(&six).unwrap().sites[0].traits[0];
    assert_eq!((r.n, r.beta, r.p_value), (8, None, None));
    // The genotype is the covariate: not distinguishable, but not an error of the whole run.
    let genotype = [0.0, 1.0, 2.0, 0.0, 1.0, 2.0, 0.0, 1.0].map(Some).to_vec();
    assert_eq!(run(&[genotype]).unwrap().sites[0].traits[0].beta, None);
}

/// Inverse by Gauss-Jordan elimination with row exchanges; `None` when singular.
fn invert(mut a: Vec<Vec<f64>>) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    for (i, row) in a.iter_mut().enumerate() {
        row.extend((0..n).map(|j| f64::from(u8::from(i == j))));
    }
    for c in 0..n {
        let pivot = (c..n).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        a.swap(c, pivot);
        let p = a[c][c];
        if p.abs() < 1e-10 {
            return None;
        }
        a[c].iter_mut().for_each(|v| *v /= p);
        let row = a[c].clone();
        for (i, other) in a.iter_mut().enumerate() {
            if i != c {
                let f = other[c];
                other.iter_mut().zip(&row).for_each(|(v, r)| *v -= f * r);
            }
        }
    }
    Some(a.into_iter().map(|row| row[n..].to_vec()).collect())
}

/// `(beta, se, t, p)` of the genotype from the correlation matrix of all predictors, or `None` by
/// the rules of plink2: a constant predictor, no residual degree of freedom, a correlation above
/// 0.999 or a variance inflation factor above 50.
fn dense_fit(x: &[f64], y: &[f64], covariates: &[Vec<f64>]) -> Option<[f64; 4]> {
    let centre = |v: &[f64]| -> Vec<f64> {
        let mean = v.iter().sum::<f64>() / f64::from(u32::try_from(v.len()).unwrap());
        v.iter().map(|v| v - mean).collect()
    };
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let df = x
        .len()
        .checked_sub(covariates.len() + 2)
        .filter(|&df| df > 0)?;
    let mut predictors = vec![centre(x)];
    predictors.extend(covariates.iter().map(|c| centre(c)));
    let norms: Vec<f64> = predictors.iter().map(|p| dot(p, p).sqrt()).collect();
    if norms.iter().any(|&n| n < 1e-9) {
        return None;
    }
    let correlations: Vec<Vec<f64>> = predictors
        .iter()
        .zip(&norms)
        .map(|(a, na)| {
            let with = predictors.iter().zip(&norms);
            with.map(|(b, nb)| dot(a, b) / (na * nb)).collect()
        })
        .collect();
    for (i, row) in correlations.iter().enumerate() {
        if row[..i].iter().any(|r| r.abs() > 0.999) {
            return None;
        }
    }
    let inverse = invert(correlations)?;
    if inverse.iter().enumerate().any(|(i, row)| row[i] > 50.0) {
        return None;
    }
    let y = centre(y);
    let along: Vec<f64> = predictors
        .iter()
        .zip(&norms)
        .map(|(p, n)| dot(p, &y) / n)
        .collect();
    let effects: Vec<f64> = inverse.iter().map(|row| dot(row, &along)).collect();
    let mut residual = y;
    for ((p, n), e) in predictors.iter().zip(&norms).zip(&effects) {
        residual
            .iter_mut()
            .zip(p)
            .for_each(|(r, p)| *r -= e * p / n);
    }
    let variance = dot(&residual, &residual) / f64::from(u32::try_from(df).unwrap());
    let beta = effects[0] / norms[0];
    let se = (variance * inverse[0][0]).sqrt() / norms[0];
    Some([beta, se, beta / se, t_p_value(beta / se, df)])
}

struct Cohort {
    sites: Vec<Vec<Dosage>>,
    phenotypes: Vec<Column>,
    covariates: Vec<Column>,
}

/// 48 subjects, 4 covariates and 3 traits with random gaps, and sites that are common, rare,
/// nearly fixed, poorly called, collinear with a covariate, or called in one batch only.
fn random_cohort(rng: &mut fastrand::Rng) -> Cohort {
    const N: usize = 48;
    let mut normal = {
        let mut rng = rng.fork();
        move || (0..12).map(|_| rng.f64()).sum::<f64>() - 6.0
    };
    let mut covariates: Vec<Column> = Vec::new();
    covariates.push((0..N).map(|_| Some(1_950.0 + 20.0 * normal())).collect());
    covariates.push((0..N).map(|_| Some(1e-3 * normal())).collect());
    // Batch: the last 12 subjects against the rest.
    covariates.push(
        (0..N)
            .map(|s| Some(if s >= 36 { 2.0 } else { 1.0 }))
            .collect(),
    );
    let blend = |z: f64, c: Option<f64>| c.map(|c| (c - 1_950.0) / 20.0 + 0.4 * z);
    covariates.push((0..N).map(|s| blend(normal(), covariates[0][s])).collect());
    // One extreme covariate value and one extreme phenotype; site 7 lacks their genotypes.
    covariates[1][5] = Some(4e4);
    let mut phenotypes: Vec<Column> = (0..3)
        .map(|_| {
            let effect = normal();
            let value = |s: usize| covariates[3][s].map(|c| 170.0 + effect * c + normal());
            (0..N).map(value).collect()
        })
        .collect();
    phenotypes[2][6] = Some(-3e7);
    for s in 0..N {
        for column in phenotypes.iter_mut().take(2).chain(&mut covariates) {
            if s != 5 && s != 6 && rng.u8(..) < 8 {
                column[s] = None;
            }
        }
    }
    let mut site = |frequency: f64, missing: f64| -> Vec<Dosage> {
        (0..N)
            .map(|_| {
                let copies = u16::from(rng.f64() < frequency) + u16::from(rng.f64() < frequency);
                (rng.f64() >= missing).then_some(copies)
            })
            .collect()
    };
    let mut sites = vec![
        site(0.4, 0.0),
        site(0.03, 0.0),
        site(0.97, 0.0),
        site(0.3, 0.1),
        site(0.95, 0.2),
        site(0.5, 0.86),
        site(0.4, 0.05),
        site(0.4, 0.0),
        site(0.4, 0.0),
        vec![Some(1); N],
    ];
    for s in 0..N {
        let late = s >= 36;
        if late {
            sites[6][s] = None;
        }
        sites[8][s] = Some(if late { 2 } else { 0 });
    }
    (sites[7][5], sites[7][6]) = (None, None);
    Cohort {
        sites,
        phenotypes,
        covariates,
    }
}

fn check(r: &GwasTraitResult, cohort: &Cohort, site: usize, trait_idx: usize) -> bool {
    let what = format!("site {site} trait {trait_idx}");
    let y = &cohort.phenotypes[trait_idx];
    let complete = |s: &usize| {
        cohort.sites[site][*s].is_some()
            && y[*s].is_some()
            && cohort.covariates.iter().all(|c| c[*s].is_some())
    };
    let subjects: Vec<usize> = (0..y.len()).filter(complete).collect();
    let pick = |c: &Column| {
        subjects
            .iter()
            .map(|&s| c[s].unwrap())
            .collect::<Vec<f64>>()
    };
    let dosages: Vec<u16> = subjects
        .iter()
        .map(|&s| cohort.sites[site][s].unwrap())
        .collect();
    let x: Vec<f64> = dosages.iter().map(|&d| f64::from(d)).collect();
    let n = u64::try_from(subjects.len()).unwrap();
    let ac = dosages.iter().map(|&d| u64::from(d)).sum::<u64>();
    assert_eq!((r.n, r.ac, r.an), (n, ac, 2 * n), "{what}");
    let y = pick(y);
    let xty: f64 = x.iter().zip(&y).map(|(x, y)| x * y).sum();
    close(Some(r.xty), xty, xty.abs().max(1.0), &what);
    let columns: Vec<Vec<f64>> = cohort.covariates.iter().map(pick).collect();
    let Some([beta, se, t, p]) = dense_fit(&x, &y, &columns) else {
        assert_eq!(
            (r.beta, r.se, r.t_stat, r.p_value),
            (None, None, None, None),
            "{what}"
        );
        return false;
    };
    // The residual is what is left of `e'e` after removing `t^2 / df` times itself, so its relative
    // rounding error grows with `t^2`.
    let scale = 1.0 + 1e-5 * t * t;
    close(r.beta, beta, se * scale, &what);
    close(r.se, se, se * scale, &what);
    close(r.t_stat, t, t.abs().max(1.0) * scale, &what);
    close(r.p_value, p, 1.0, &what);
    true
}

#[tokio::test]
async fn random_cohorts_match_a_dense_least_squares_fit() {
    let mut rng = fastrand::Rng::with_seed(20_261_224);
    let mut defined = [0_u32; 10];
    for round in 0..24 {
        let cohort = random_cohort(&mut rng);
        let mut engine = store(&cohort.sites).await;
        if round % 2 == 1 {
            compact(&mut engine).await;
        }
        let covariates = covariates(&cohort.covariates);
        let got = engine
            .gwas_linear_covariates(&cohort.phenotypes, &covariates, GwasRegion::default(), None)
            .unwrap();
        assert!(got.constant_covariates.iter().all(Vec::is_empty));
        for result in &got.sites {
            let site = usize::try_from(result.pos_0based / 9_000).unwrap();
            for (t, r) in result.traits.iter().enumerate() {
                defined[site] += u32::from(check(r, &cohort, site, t));
            }
        }
    }
    // The ordinary sites are tested in every round; the batch-only (6), batch-coded (8) and
    // constant (9) ones never are.
    assert_eq!([defined[0], defined[3], defined[7]], [72; 3], "{defined:?}");
    assert_eq!([defined[6], defined[8], defined[9]], [0; 3], "{defined:?}");
    assert!([1, 2, 4, 5].iter().all(|&s| defined[s] > 0), "{defined:?}");
}
