//! Region summaries, polygenic scores and association tests checked against naive per-subject loops
//! over [`ReferenceOracle::genotype`].

use std::collections::{BTreeMap, BTreeSet};
use warptile_analytics::AnalyticsEngine;

use warptile_analytics::{BatchPrsTraitSpec, GwasRegion, PrsOptions};
use warptile_catalog::{
    LocusQuery, RegionSiteSummary, SiteCounts, WarptileEngine, allele_list_digest,
};
use warptile_core::popgen::{hwe_mid_p, inbreeding_coeff_f};
use warptile_core::{
    AlleleUid, ContigPloidyKind, GlobalSubjectId, ModalitySlot, SexKaryotype, VariantClass,
    WindowId,
};

use super::oracle::ReferenceOracle;
use super::oracle_query::OracleGenotype;
use super::{CHR1, CHRX, CHRY, ProbeLocus, Universe};

const TOL: f64 = 1e-9;

fn query(locus: &ProbeLocus, alt_idx: u8) -> LocusQuery {
    LocusQuery::at(locus.contig, locus.pos_0based, VariantClass::Snv)
        .with_allele(locus.allele(alt_idx))
}

/// Every row of `query_region_summary` equals a naive count, and no carried allele lacks a row.
pub fn assert_region_summaries(
    engine: &WarptileEngine,
    oracle: &ReferenceOracle,
    universe: &Universe,
    ctx: &str,
) {
    let mut rows = BTreeMap::new();
    for contig in [CHR1, CHRX, CHRY] {
        for row in engine
            .query_region_summary(contig, 0, 196_608, VariantClass::Snv)
            .unwrap()
        {
            assert!(
                rows.insert(row.allele_uid, row).is_none(),
                "[{ctx}] duplicate row"
            );
        }
    }
    for locus in &universe.loci {
        for alt_idx in 0..2 {
            let q = query(locus, alt_idx);
            let (expected, carriers) = oracle.evaluate_locus(&q).unwrap();
            let Some(row) = rows.get(&locus.allele(alt_idx)) else {
                assert!(carriers.is_empty(), "[{ctx}] missing row for {q:?}");
                continue;
            };
            assert_eq!(
                (
                    row.ac,
                    row.ac_pass,
                    row.an_total_with_star,
                    row.an_non_star,
                    row.star_ac,
                    row.callable_subjects,
                    row.carrier_subjects,
                    row.hom_alt_subjects,
                ),
                (
                    expected.ac,
                    expected.ac_pass,
                    expected.an.an_total_with_star,
                    expected.an.an_non_star,
                    expected.an.star_ac,
                    expected.an.callable_subjects,
                    expected.carrier_subjects,
                    expected.hom_alt_subjects,
                ),
                "[{ctx}] summary mismatch for {q:?}"
            );
            let hwe = hwe_counts(oracle, universe, &q);
            assert_eq!(
                [row.hwe_hom_ref, row.hwe_het, row.hwe_hom_alt],
                hwe,
                "[{ctx}] Hardy-Weinberg counts for {q:?}"
            );
            assert_eq!(
                (row.hwe_mid_p, row.inbreeding_f),
                (
                    hwe_mid_p(hwe[0], hwe[1], hwe[2]),
                    inbreeding_coeff_f(hwe[0], hwe[1], hwe[2])
                )
            );
        }
    }
}

/// Every stored window summary that the engine still accepts equals an evaluation of the genotypes,
/// also if it adds the data of later subjects. Returns how often that happened, and how often there
/// were more alleles than `known_alleles` gives for the time of the summary.
pub fn assert_window_summaries(
    engine: &WarptileEngine,
    universe: &Universe,
    known_alleles: &BTreeMap<WindowId, usize>,
    ctx: &str,
) -> (usize, usize) {
    let (mut extended, mut with_new_alleles) = (0, 0);
    let windows: BTreeSet<WindowId> = universe.windows.iter().copied().collect();
    for window in windows {
        for class in [
            VariantClass::Snv,
            VariantClass::StructuralVariant,
            VariantClass::GraphSnarlAllele,
        ] {
            let stored = engine.window_summary(window, class).unwrap();
            for listed in [universe.listed_alleles(window), Vec::new()] {
                let rows = engine
                    .query_window_summary(window, &(0..u32::MAX), class, &listed)
                    .unwrap();
                let alleles: Vec<AlleleUid> = rows.iter().map(|r| r.allele_uid).collect();
                let digest = allele_list_digest(&alleles);
                let covering = stored.as_ref().filter(|s| s.covers(&digest));
                let summary = engine
                    .window_summary_of(window, class, &digest, || Ok(alleles.clone()))
                    .unwrap();
                if covering.is_some() {
                    assert_eq!(summary.as_ref(), covering, "[{ctx}] {window:?}");
                }
                let Some(summary) = summary else {
                    continue;
                };
                if stored.is_none() {
                    extended += 1;
                    let before = known_alleles.get(&window);
                    with_new_alleles +=
                        usize::from(before.is_some_and(|&count| alleles.len() > count));
                }
                assert!(summary.covers(&digest), "[{ctx}] alleles of {window:?}");
                let found: Vec<SiteCounts> = summary
                    .rows()
                    .iter()
                    .map(|&i| summary.distinct()[i as usize])
                    .collect();
                let expected: Vec<SiteCounts> =
                    rows.iter().map(RegionSiteSummary::site_counts).collect();
                assert_eq!(found, expected, "[{ctx}] {window:?} {class:?}");
            }
        }
    }
    (extended, with_new_alleles)
}

fn hwe_counts(oracle: &ReferenceOracle, universe: &Universe, q: &LocusQuery) -> [u64; 3] {
    let non_par_x = oracle.contig_kinds.get(&q.contig) == Some(&ContigPloidyKind::ChrX)
        && !oracle.par.is_x_par(q.pos_0based);
    let mut counts = [0; 3];
    for subject in &universe.subjects {
        let karyotype = oracle.subjects.get(subject).map(|s| s.karyotype);
        let known_not_female = !matches!(
            karyotype,
            None | Some(SexKaryotype::XX | SexKaryotype::Unknown)
        );
        if let Some(g) = oracle.genotype(*subject, q, None)
            && g.ploidy == 2
            && g.star == 0
            && !(non_par_x && known_not_female)
        {
            counts[usize::from(g.dosage)] += 1;
        }
    }
    counts
}

/// Scores and regressions equal a naive loop over subjects, for all modalities and for one.
pub fn assert_scores_and_associations(
    engine: &WarptileEngine,
    oracle: &ReferenceOracle,
    universe: &Universe,
    ctx: &str,
) {
    let known: Vec<_> = [CHR1, CHRX, CHRY]
        .into_iter()
        .flat_map(|c| {
            engine
                .query_region_summary(c, 0, 196_608, VariantClass::Snv)
                .unwrap()
        })
        .map(|row| row.allele_uid)
        .collect();
    for modality in [None, Some(ModalitySlot::SrsWgs)] {
        let subjects = engine.live_subjects(modality).unwrap();
        let mut columns = Vec::new();
        let mut weights = Vec::new();
        for (l, locus) in universe.loci.iter().enumerate() {
            for alt_idx in 0..2 {
                let q = query(locus, alt_idx);
                let genotypes: Vec<_> = universe
                    .subjects
                    .iter()
                    .map(|&s| (s, oracle.genotype(s, &q, modality)))
                    .collect();
                let weight = 0.25 * f64::from(u8::try_from(l).unwrap()) - 1.3 * f64::from(alt_idx);
                weights.push((locus.allele(alt_idx), weight));
                columns.push((q, weight, genotypes));
            }
        }
        for mean_imputation in [true, false] {
            let spec = BatchPrsTraitSpec {
                name: "t".to_owned(),
                weights: weights.clone(),
            };
            let out = engine
                .score_prs_batch_with(&[spec], modality, PrsOptions { mean_imputation })
                .unwrap();
            assert_eq!(out.subjects, subjects);
            for (subject, scores) in out.subjects.iter().zip(&out.scores) {
                let expected: f64 = columns
                    .iter()
                    .map(|(q, weight, genotypes)| {
                        weight * naive_dosage(oracle, *subject, q, genotypes, mean_imputation)
                    })
                    .sum();
                assert!(
                    (scores[0] - expected).abs() < TOL,
                    "[{ctx}] PRS {subject:?} {modality:?} impute={mean_imputation}: {} vs {expected}",
                    scores[0]
                );
            }
        }
        // Every third subject lacks the phenotype.
        let phenotype: Vec<Option<f64>> = (0..subjects.len())
            .map(|i| (i % 3 != 2).then(|| (f64::from(u8::try_from(i).unwrap()) * 1.7).sin()))
            .collect();
        let sites = engine
            .gwas_linear(
                std::slice::from_ref(&phenotype),
                GwasRegion::default(),
                modality,
            )
            .unwrap();
        for (q, _, genotypes) in &columns {
            let Some(site) = sites.iter().find(|s| Some(s.allele_uid) == q.allele) else {
                assert!(
                    modality.is_some()
                        || !known.contains(&q.allele.unwrap())
                        || subjects.is_empty(),
                    "[{ctx}] missing association row"
                );
                continue;
            };
            let used: Vec<(OracleGenotype, f64)> = subjects
                .iter()
                .zip(&phenotype)
                .filter_map(|(s, y)| {
                    let (_, g) = genotypes.iter().find(|(id, _)| id == s)?;
                    Some(((*g)?, (*y)?))
                })
                .filter(|(g, _)| g.ploidy > 0)
                .collect();
            let got = &site.traits[0];
            assert_eq!(
                (got.n, got.ac, got.an),
                (
                    used.len() as u64,
                    used.iter().map(|(g, _)| u64::from(g.dosage)).sum(),
                    used.iter().map(|(g, _)| u64::from(g.ploidy)).sum(),
                ),
                "[{ctx}] association counts {q:?} {modality:?}"
            );
            assert_slope(got.beta, got.se, &used, ctx);
        }
    }
}

fn naive_dosage(
    oracle: &ReferenceOracle,
    subject: GlobalSubjectId,
    q: &LocusQuery,
    genotypes: &[(GlobalSubjectId, Option<OracleGenotype>)],
    mean_imputation: bool,
) -> f64 {
    if let Some((_, Some(g))) = genotypes.iter().find(|(s, _)| *s == subject) {
        return f64::from(g.dosage);
    }
    let called = || genotypes.iter().filter_map(|(_, g)| *g);
    let an: u32 = called().map(|g| u32::from(g.ploidy)).sum();
    let ac: u32 = called().map(|g| u32::from(g.dosage)).sum();
    if !mean_imputation || an == 0 {
        return 0.0;
    }
    f64::from(oracle.expected_copies(subject, q.contig, q.pos_0based)) * f64::from(ac)
        / f64::from(an)
}

fn assert_slope(beta: Option<f64>, se: Option<f64>, used: &[(OracleGenotype, f64)], ctx: &str) {
    let n = f64::from(u32::try_from(used.len()).unwrap());
    let mean_x = used.iter().map(|(g, _)| f64::from(g.dosage)).sum::<f64>() / n;
    let mean_y = used.iter().map(|(_, y)| y).sum::<f64>() / n;
    let (mut sxx, mut sxy, mut syy) = (0.0, 0.0, 0.0);
    for (g, y) in used {
        let (dx, dy) = (f64::from(g.dosage) - mean_x, y - mean_y);
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    if used.len() < 3 || sxx < 1e-9 {
        assert_eq!((beta, se), (None, None), "[{ctx}] undefined slope");
        return;
    }
    let slope = sxy / sxx;
    let expected_se = ((syy - slope * sxy).max(0.0) / (n - 2.0) / sxx).sqrt();
    assert!((beta.unwrap() - slope).abs() < 1e-7, "[{ctx}] beta");
    assert!((se.unwrap() - expected_se).abs() < 1e-6, "[{ctx}] se");
}
