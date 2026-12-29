//! `WarptileEngine::loco_prediction` with little and with much memory.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use warptile_analytics::AnalyticsEngine;
use warptile_analytics::LocoOptions;
use warptile_catalog::{CallsetSubmission, CompactionOptions, EngineConfig, WarptileEngine};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallsetId, CapsuleVariantRecord, ContigId,
    CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocalSubjectId, LocusAnchor, MissingQuality,
    ModalitySlot, PartitionKind, PhaseInfo, SubjectStripeId,
};

const SITES: usize = 80;
const PEOPLE: usize = 150;

/// 40 sites on each of two chromosomes, two to a window.
fn record(site: usize, dosage: u16) -> CapsuleVariantRecord {
    let anchor = LocusAnchor::Linear {
        contig: ContigId(if site < SITES / 2 { 1 } else { 2 }),
        pos_0based: u32::try_from(site % (SITES / 2) * 30_000 + 100).unwrap(),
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

async fn store(sites: &[Vec<u16>]) -> WarptileEngine {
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
            .map(|(i, site)| record(i, site[s]))
            .collect();
        engine.ingest_callset(submission).await.unwrap();
    }
    let stripes = engine.known_stripes();
    engine
        .compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await
        .unwrap();
    engine
}

/// A number between 0 and 1 without a pattern.
fn noise(seed: usize) -> f64 {
    let seed = f64::from(u32::try_from(seed).unwrap());
    ((seed * 12.9898).sin() * 43_758.545).fract().abs()
}

#[tokio::test]
async fn memory_does_not_change_the_prediction() {
    let copy = |site: usize, seed: usize| u16::from(noise(seed) < 0.1 + 0.8 * noise(site));
    let dosage = |site: usize, person: usize| {
        let seed = (site * PEOPLE + person) * 2 + 1_000;
        copy(site, seed) + copy(site, seed + 1)
    };
    let of_site = |site| (0..PEOPLE).map(|person| dosage(site, person)).collect();
    let sites: Vec<Vec<u16>> = (0..SITES).map(of_site).collect();
    let engine = store(&sites).await;
    let traits: Vec<Vec<Option<f64>>> = (1..4)
        .map(|nth| {
            let value = |person: usize| {
                let own = sites.iter().step_by(nth * 5);
                let own: u16 = own.map(|site| site[person]).sum();
                Some(f64::from(own) + noise(person + nth * 7_000))
            };
            (0..PEOPLE).map(value).collect()
        })
        .collect();
    let predict = |memory: u64, max_sites| {
        let options = LocoOptions {
            max_sites,
            memory: Some(memory),
            ..LocoOptions::default()
        };
        engine.loco_prediction(&traits, None, &options, None, None)
    };
    for (max_sites, usable) in [(0, true), (1_000, true), (30, false)] {
        let much = predict(u64::MAX, max_sites).unwrap();
        assert_eq!(much.usable_sites.is_some(), usable);
        if max_sites == 30 {
            assert!((20..=30).contains(&much.sites), "{}", much.sites);
        } else {
            assert!(much.sites > 60, "{}", much.sites);
        }
        // The least memory that is enough. Genotypes are then read twice, and there is a file.
        let (mut too_little, mut enough) = (0, 1_u64 << 32);
        while too_little + 1 < enough {
            let middle = too_little.midpoint(enough);
            match predict(middle, max_sites) {
                Ok(_) => enough = middle,
                Err(error) => {
                    let error = error.to_string();
                    assert!(error.contains("GB of memory"), "{error}");
                    too_little = middle;
                }
            }
        }
        let little = predict(enough, max_sites).unwrap();
        assert_eq!(little.sites, much.sites);
        for nth in 0..traits.len() {
            assert!(much.explained[nth] > 0.0, "{:?}", much.explained);
            for contig in [1, 2, 3].map(ContigId) {
                assert_eq!(little.without(contig, nth), much.without(contig, nth));
            }
        }
    }
}

#[tokio::test]
async fn quantitative_prediction_scales_linearly_with_trait() {
    let copy = |site: usize, seed: usize| u16::from(noise(seed) < 0.15 + 0.7 * noise(site));
    let dosage = |site: usize, person: usize| {
        let seed = (site * PEOPLE + person) * 2 + 2_000;
        copy(site, seed) + copy(site, seed + 1)
    };
    let of_site = |site| (0..PEOPLE).map(|person| dosage(site, person)).collect();
    let sites: Vec<Vec<u16>> = (0..SITES).map(of_site).collect();
    let engine = store(&sites).await;
    // Leave out a subset of subjects to also exercise compact taking_part indexing.
    let raw: Vec<Option<f64>> = (0..PEOPLE)
        .map(|person| {
            if person % 11 == 3 {
                return None;
            }
            let genetic: u16 = sites.iter().step_by(4).map(|site| site[person]).sum();
            Some(f64::from(genetic) + 0.5 * noise(person + 9_000))
        })
        .collect();
    let factor = 100.0;
    let scaled: Vec<Option<f64>> = raw.iter().map(|y| y.map(|v| v * factor)).collect();
    let options = LocoOptions {
        max_sites: 0,
        ..LocoOptions::default()
    };
    let one = engine
        .loco_prediction(std::slice::from_ref(&raw), None, &options, None, None)
        .unwrap();
    let hundred = engine
        .loco_prediction(std::slice::from_ref(&scaled), None, &options, None, None)
        .unwrap();
    assert!((one.explained[0] - hundred.explained[0]).abs() < 1e-6);
    assert!(one.explained[0] > 0.1, "{:?}", one.explained);
    for contig in [1, 2, 3].map(ContigId) {
        let a = one.without(contig, 0);
        let b = hundred.without(contig, 0);
        assert_eq!(a.len(), PEOPLE);
        assert_eq!(b.len(), PEOPLE);
        for (s, (x1, x100)) in a.iter().zip(&b).enumerate() {
            assert_eq!(x1.is_some(), x100.is_some(), "mismatch at subject {s}");
            if let (Some(v1), Some(v100)) = (x1, x100) {
                assert!(
                    (v100 - factor * v1).abs() < 1e-3 * (factor * v1.abs()).max(1.0),
                    "contig {contig:?} subject {s}: {v100} vs {}",
                    factor * v1
                );
            } else {
                assert_eq!(s % 11, 3);
            }
        }
        let rem1 = one.remove_from(std::slice::from_ref(&raw), contig);
        let rem100 = hundred.remove_from(std::slice::from_ref(&scaled), contig);
        for (s, (r1, r100)) in rem1[0].iter().zip(&rem100[0]).enumerate() {
            assert_eq!(
                r1.is_some(),
                r100.is_some(),
                "remove_from mismatch at subject {s}"
            );
            if let (Some(v1), Some(v100)) = (r1, r100) {
                assert!(
                    (v100 - factor * v1).abs() < 1e-3 * (factor * v1.abs()).max(1.0),
                    "remove_from contig {contig:?} subject {s}: {v100} vs {}",
                    factor * v1
                );
            }
        }
    }
}
