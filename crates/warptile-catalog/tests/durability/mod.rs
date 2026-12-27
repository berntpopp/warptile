//! Shared fixtures of the durability tests: callsets that each carry one heterozygous SNV at the
//! same site, so the expected `AC` is the number of active callsets.
#![allow(dead_code)]

use std::path::Path as FsPath;

use warptile_catalog::facts::derive_callset_facts;
use warptile_catalog::{CallsetSubmission, EngineConfig, LocusQuery, WarptileEngine};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallsetId, CapsuleVariantRecord, ContigId,
    CoordSystemDigest, CoreError, GenotypeCall, GlobalSubjectId, LocalSubjectId, LocusAnchor,
    ModalitySlot, PartitionKind, PhaseInfo, SexKaryotype, SubjectStripeId, VariantClass,
};

pub const CHR1: ContigId = ContigId(1);
pub const POS: u32 = 10_000;

pub fn subj(stripe: u32, local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(stripe), LocalSubjectId(local))
}

fn anchor() -> LocusAnchor {
    LocusAnchor::Linear {
        contig: CHR1,
        pos_0based: POS,
        ref_len: 1,
    }
}

fn payload() -> AllelePayload {
    AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: b"C".to_vec(),
    }
}

pub fn snv() -> AlleleUid {
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-durability"),
        &anchor(),
        &payload(),
    )
}

pub fn capsule(id: u64) -> Vec<u8> {
    format!("capsule-of-callset-{id}-plaintext").into_bytes()
}

/// Callset `id` of `subject`: `0/1` at `CHR1:POS`.
pub fn sub(id: u64, subject: GlobalSubjectId) -> CallsetSubmission {
    let mut c = CallsetSubmission::new(
        CallsetId(id),
        subject,
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    c.capsule_bytes = capsule(id);
    c.records.push(CapsuleVariantRecord {
        missing: warptile_core::MissingQuality::empty(),
        allele_uid: snv(),
        anchor: anchor(),
        payload: payload(),
        flags: AlleleFlags::IS_SNV,
        partition: PartitionKind::GermlineDiploid,
        gt: GenotypeCall::diploid(Some(0), Some(1), false),
        phase: PhaseInfo::default(),
        filter: vec!["PASS".to_owned()],
        gq: 40,
        dp: 30,
        alt_depth: None,
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: Some(90.0),
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        ext_tags: Vec::new(),
    });
    c
}

pub fn cfg(durable_wal: bool) -> EngineConfig {
    EngineConfig {
        durable_wal,
        ..EngineConfig::default()
    }
}

pub async fn open(dir: &FsPath, durable_wal: bool) -> WarptileEngine {
    WarptileEngine::open_local(dir, cfg(durable_wal))
        .await
        .expect("open store")
}

/// Adds everybody in one bulk session.
pub async fn import(
    e: &mut WarptileEngine,
    callsets: &[CallsetSubmission],
) -> Result<(), CoreError> {
    let mut chunks = std::collections::BTreeMap::new();
    for sub in callsets {
        let stripe = sub.subject.stripe_id()?;
        for (window, fact) in derive_callset_facts(sub, 1)? {
            let facts: &mut Vec<_> = chunks.entry((stripe, window)).or_default();
            facts.push(fact);
        }
    }
    let meta = callsets
        .iter()
        .map(|s| (s.callset_id, s.subject, s.modality, s.partition, None));
    let meta: Vec<_> = meta.collect();
    let capsules = callsets
        .iter()
        .map(|s| (s.callset_id, s.subject, s.capsule_bytes.clone()));
    let done = e.ingest_bulk_window_stream(meta, SexKaryotype::XX, [chunks], capsules);
    done.await.map(|_| ())
}

pub fn ac(engine: &WarptileEngine) -> u64 {
    let query = LocusQuery::at(CHR1, POS, VariantClass::Snv).with_allele(snv());
    engine.query_locus_an(&query).expect("locus query").ac
}

pub async fn assert_capsule(engine: &WarptileEngine, id: u64) {
    let got = engine
        .read_callset_capsule(CallsetId(id))
        .await
        .unwrap_or_else(|e| panic!("capsule of callset {id}: {e}"));
    assert_eq!(got.as_ref(), capsule(id), "capsule of callset {id}");
}
