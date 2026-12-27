//! `WarptileEngine::loco_prediction` with little and with much memory.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use warptile_catalog::{
    CallsetSubmission, CompactionOptions, EngineConfig, LocoOptions, WarptileEngine,
};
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
