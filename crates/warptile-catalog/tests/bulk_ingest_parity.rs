//! Differential parity tests comparing [`WarptileEngine::ingest_bulk_and_compact`] against
//! sequential [`WarptileEngine::ingest_callset`] + [`WarptileEngine::compact_stripes_batch`]
//! across multi-stripe, multi-window (`64 kb` boundary crossing), multi-modality (`SrsWgs` +
//! `SrsWes`), spanning deletions (`*`), witnesses, encrypted (`ChaCha20EnvelopeCryptor`) +
//! unencrypted, and incremental bulk loads on top of an already-compacted + WAL-buffered store.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::too_many_lines
)]

use std::collections::BTreeSet;
use std::sync::Arc;

use object_store::ObjectStore;
use object_store::memory::InMemory;
use tempfile::TempDir;
use warptile_capsule::ChaCha20EnvelopeCryptor;
use warptile_catalog::{
    BlobPackManager, CallsetSubmission, CompactionOptions, EngineConfig, LocusQuery,
    PloidyInterval, WarptileEngine,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, BlobPackId, CallabilityBand, CallsetId,
    CapsuleVariantRecord, ContigId, CoordSystemDigest, CoreError, GenotypeCall, GlobalSubjectId,
    LocalSubjectId, LocusAnchor, LogMicroVaf, ModalitySlot, PackSlot, PartitionKind, PhaseInfo,
    PloidyException, ReferenceBlockInterval, SexKaryotype, SpanningDeletionInterval,
    SubjectStripeId, SubthresholdWitness, VariantClass,
};

const CHR1: ContigId = ContigId(1);
const WIN0_POS: u32 = 1_000;
const WIN0_BOUNDARY_POS: u32 = 65_530;
const WIN1_INSIDE_STAR_POS: u32 = 65_540;
const WIN1_POS: u32 = 70_000;
const WIN2_POS: u32 = 132_000;

fn subj(stripe: u32, local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(stripe), LocalSubjectId(local))
}

fn snv_uid(contig: ContigId, pos: u32, alt: &[u8]) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: alt.to_vec(),
    };
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-bulk-parity"),
        &anchor,
        &payload,
    )
}

fn del_uid(contig: ContigId, pos: u32, ref_len: u32) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based: pos,
        ref_len,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: vec![b'A'; ref_len as usize],
        alt_bases: b"A".to_vec(),
    };
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-bulk-parity"),
        &anchor,
        &payload,
    )
}

fn snv_rec(
    contig: ContigId,
    pos: u32,
    alt: &[u8],
    gt: GenotypeCall,
    gq: u8,
    part: PartitionKind,
) -> CapsuleVariantRecord {
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: alt.to_vec(),
    };
    CapsuleVariantRecord {
        allele_uid: snv_uid(contig, pos, alt),
        anchor,
        payload,
        flags: AlleleFlags::IS_SNV,
        partition: part,
        gt,
        phase: PhaseInfo::default(),
        filter: vec!["PASS".to_owned()],
        gq,
        dp: 30,
        alt_depth: None,
        somatic_vaf: (part == PartitionKind::SomaticDisjoint)
            .then_some(LogMicroVaf::from_fraction(0.05)),
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: Some(90.0),
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        missing: warptile_core::MissingQuality::empty(),
        ext_tags: Vec::new(),
    }
}

fn germline_rec(pos: u32, alt: &[u8], gt: GenotypeCall, gq: u8) -> CapsuleVariantRecord {
    snv_rec(CHR1, pos, alt, gt, gq, PartitionKind::GermlineDiploid)
}

fn make_sub(
    cid: CallsetId,
    subject: GlobalSubjectId,
    modality: ModalitySlot,
    idx: usize,
) -> CallsetSubmission {
    let mut sub = CallsetSubmission::new(cid, subject, modality, PartitionKind::GermlineDiploid);
    sub.header_template_sha256 = Some([u8::try_from((idx % 3) + 1).unwrap(); 32]);
    sub.capsule_bytes = format!(
        "WARP-BULK-cs={}-s={}-m={modality:?}-i={idx}",
        cid.0, subject.0
    )
    .into_bytes();

    // Multi-window ref blocks crossing both 64 kb (65_536) and 128 kb (131_072) boundaries.
    let band = if idx.is_multiple_of(5) {
        CallabilityBand::Band3HighPass
    } else {
        CallabilityBand::Band2Medium
    };
    sub.ref_blocks.push(ReferenceBlockInterval {
        contig: CHR1,
        start_0based: 500,
        end_0based_excl: 75_000,
        band,
        min_gq: 30,
        min_dp: 20,
        attrs: warptile_core::RefBlockAttrs::default(),
    });
    sub.ref_blocks.push(ReferenceBlockInterval {
        contig: CHR1,
        start_0based: 130_000,
        end_0based_excl: 135_000,
        band: CallabilityBand::Band3HighPass,
        min_gq: 30,
        min_dp: 20,
        attrs: warptile_core::RefBlockAttrs::default(),
    });

    let gt0 = match idx % 4 {
        0 => GenotypeCall::diploid(Some(0), Some(1), false),
        1 => GenotypeCall::diploid(Some(1), Some(1), true),
        _ => GenotypeCall::diploid(Some(0), Some(0), false),
    };
    sub.records.push(germline_rec(
        WIN0_POS,
        b"G",
        gt0,
        35 + u8::try_from(idx % 30).unwrap(),
    ));
    if idx.is_multiple_of(2) {
        sub.records.push(germline_rec(
            WIN1_POS,
            b"C",
            GenotypeCall::diploid(Some(0), Some(1), idx.is_multiple_of(4)),
            42,
        ));
    }
    if idx.is_multiple_of(3) {
        sub.records.push(germline_rec(
            WIN2_POS,
            b"T",
            GenotypeCall::diploid(Some(1), Some(1), false),
            50,
        ));
    }
    // Boundary-crossing spanning deletion (*) from 65_531..65_555 (crosses 65_536).
    if idx.is_multiple_of(6) {
        let origin_allele = del_uid(CHR1, WIN0_BOUNDARY_POS, 25);
        sub.spanning_deletions.push(SpanningDeletionInterval {
            contig: CHR1,
            start_0based: WIN0_BOUNDARY_POS + 1,
            end_0based_excl: WIN0_BOUNDARY_POS + 25,
            is_hom: idx.is_multiple_of(12),
            origin_allele,
            called_ploidy: None,
        });
    }
    if idx.is_multiple_of(7) {
        sub.witnesses.push(SubthresholdWitness {
            allele_uid: snv_uid(CHR1, WIN1_INSIDE_STAR_POS, b"T"),
            contig: CHR1,
            pos_0based: WIN1_INSIDE_STAR_POS,
            ad_alt: 3,
            dp: 40,
            vaf_bps: 750,
        });
    }
    if idx.is_multiple_of(11) {
        sub.ploidy_exceptions.push(PloidyInterval {
            contig: CHR1,
            start_0based: WIN2_POS,
            end_0based_excl: WIN2_POS + 100,
            exception: PloidyException::Haploid,
        });
    }
    sub
}

async fn assert_engines_identical(
    bulk: &WarptileEngine,
    seq: &WarptileEngine,
    active_callsets: &[CallsetId],
    stripes: &[SubjectStripeId],
) {
    assert_eq!(
        bulk.current_snapshot().counts,
        seq.current_snapshot().counts,
        "ManifestCounts mismatch"
    );
    assert_eq!(
        bulk.current_snapshot().header_templates,
        seq.current_snapshot().header_templates,
        "header_templates mismatch"
    );
    assert!(
        bulk.current_snapshot().wal_segments.is_empty(),
        "bulk engine must have zero persisted .wal segments"
    );

    for &stripe in stripes {
        assert_eq!(
            bulk.stripe_vector(stripe),
            seq.stripe_vector(stripe),
            "StripeMvccVector mismatch on stripe {}",
            stripe.0
        );
    }

    let queries = [
        LocusQuery::at(CHR1, WIN0_POS, VariantClass::Snv)
            .with_allele(snv_uid(CHR1, WIN0_POS, b"G")),
        LocusQuery::at(CHR1, WIN0_BOUNDARY_POS, VariantClass::SmallIndel),
        LocusQuery::at(CHR1, WIN1_INSIDE_STAR_POS, VariantClass::Snv),
        LocusQuery::at(CHR1, WIN1_POS, VariantClass::Snv)
            .with_allele(snv_uid(CHR1, WIN1_POS, b"C")),
        LocusQuery::at(CHR1, WIN2_POS, VariantClass::Snv)
            .with_allele(snv_uid(CHR1, WIN2_POS, b"T")),
    ];
    for q in &queries {
        let b_an = bulk.query_locus_an(q).unwrap();
        let s_an = seq.query_locus_an(q).unwrap();
        assert_eq!(
            b_an, s_an,
            "query_locus_an mismatch at pos {}",
            q.pos_0based
        );

        let b_car = bulk.query_carriers(q).unwrap();
        let s_car = seq.query_carriers(q).unwrap();
        assert_eq!(
            b_car, s_car,
            "query_carriers mismatch at pos {}",
            q.pos_0based
        );
    }

    let witness_uid = snv_uid(CHR1, WIN1_INSIDE_STAR_POS, b"T");
    assert_eq!(
        bulk.query_subthreshold_witnesses(CHR1, WIN1_INSIDE_STAR_POS, Some(witness_uid))
            .unwrap(),
        seq.query_subthreshold_witnesses(CHR1, WIN1_INSIDE_STAR_POS, Some(witness_uid))
            .unwrap(),
        "query_subthreshold_witnesses mismatch"
    );

    for &cid in active_callsets {
        let b_cap = bulk.read_callset_capsule(cid).await.unwrap();
        let s_cap = seq.read_callset_capsule(cid).await.unwrap();
        assert_eq!(b_cap, s_cap, "capsule mismatch for callset {}", cid.0);
    }
}

async fn ingest_sequential_and_compact(
    engine: &mut WarptileEngine,
    submissions: Vec<CallsetSubmission>,
    karyotype: SexKaryotype,
) {
    let mut touched = BTreeSet::new();
    for sub in submissions {
        let stripe = sub.subject.stripe_id().unwrap();
        touched.insert(stripe);
        if karyotype != SexKaryotype::Unknown {
            engine
                .register_subject_karyotype(sub.subject, karyotype)
                .unwrap();
        }
        engine.ingest_callset(sub).await.unwrap();
    }
    let stripes: Vec<SubjectStripeId> = touched.into_iter().collect();
    engine
        .compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await
        .unwrap();
}

fn test_cfg() -> EngineConfig {
    EngineConfig {
        durable_wal: false,
        ..EngineConfig::default()
    }
}

#[tokio::test]
async fn bulk_ingest_parity_unencrypted_multi_stripe_window_modality() {
    let mut bulk = WarptileEngine::init_in_memory(test_cfg()).await.unwrap();
    let mut seq = WarptileEngine::init_in_memory(test_cfg()).await.unwrap();

    // 141 callsets across 3 stripes (2 full 64-capsule packs + 13 trailing) and 2 modalities.
    let mut submissions = Vec::with_capacity(145);
    let mut callset_ids = Vec::with_capacity(145);
    let mut next_cid = 1_u64;
    for stripe_idx in 0_u32..3 {
        for local in 0_u16..35 {
            let subject = subj(stripe_idx, local);
            let cid = CallsetId(next_cid);
            next_cid += 1;
            let idx = submissions.len();
            submissions.push(make_sub(cid, subject, ModalitySlot::SrsWgs, idx));
            callset_ids.push(cid);

            if local % 3 == 0 {
                let wes_cid = CallsetId(next_cid);
                next_cid += 1;
                let wes_idx = submissions.len();
                submissions.push(make_sub(wes_cid, subject, ModalitySlot::SrsWes, wes_idx));
                callset_ids.push(wes_cid);
            }
        }
    }
    assert!(submissions.len() > 130);

    let report = bulk
        .ingest_bulk_and_compact(submissions.clone(), SexKaryotype::XX)
        .await
        .unwrap();
    assert_eq!(report.callset_count, submissions.len());
    assert_eq!(report.compacted_stripes, 3);
    assert!(
        report.total_records > 0 && report.total_ref_blocks > 0 && report.total_added_events > 0
    );
    assert_eq!(report.committed_seq, bulk.current_snapshot().seq.0);

    ingest_sequential_and_compact(&mut seq, submissions, SexKaryotype::XX).await;
    let stripes = [SubjectStripeId(0), SubjectStripeId(1), SubjectStripeId(2)];
    assert_engines_identical(&bulk, &seq, &callset_ids, &stripes).await;
}

#[tokio::test]
async fn bulk_ingest_parity_encrypted_chacha20_envelope() {
    let bulk_cryptor = Arc::new(ChaCha20EnvelopeCryptor::new());
    let seq_cryptor = Arc::new(ChaCha20EnvelopeCryptor::new());
    let mut bulk = WarptileEngine::init_in_memory(test_cfg())
        .await
        .unwrap()
        .with_cryptor(bulk_cryptor.clone());
    let mut seq = WarptileEngine::init_in_memory(test_cfg())
        .await
        .unwrap()
        .with_cryptor(seq_cryptor.clone());

    // 75 germline callsets (1 full pack + 11 trailing) across 2 stripes + 1 somatic callset.
    let mut submissions = Vec::with_capacity(76);
    let mut callset_ids = Vec::with_capacity(76);
    for i in 0_u16..75 {
        let subject = subj(u32::from(i % 2), i);
        bulk_cryptor.keyring().provision_subject(subject).unwrap();
        seq_cryptor.keyring().provision_subject(subject).unwrap();
        let cid = CallsetId(u64::from(i) + 100);
        let modality = if i % 2 == 0 {
            ModalitySlot::SrsWgs
        } else {
            ModalitySlot::SrsWes
        };
        submissions.push(make_sub(cid, subject, modality, usize::from(i)));
        callset_ids.push(cid);
    }
    let mut somatic = CallsetSubmission::new(
        CallsetId(999),
        subj(0, 0),
        ModalitySlot::SrsWgs,
        PartitionKind::SomaticDisjoint,
    );
    somatic.capsule_bytes = b"SOMATIC-ENCRYPTED-CAPSULE".to_vec();
    somatic.records.push(snv_rec(
        CHR1,
        WIN0_POS,
        b"G",
        GenotypeCall::diploid(Some(0), Some(1), false),
        45,
        PartitionKind::SomaticDisjoint,
    ));
    submissions.push(somatic);
    callset_ids.push(CallsetId(999));

    let report = bulk
        .ingest_bulk_and_compact(submissions.clone(), SexKaryotype::XY)
        .await
        .unwrap();
    assert_eq!(report.callset_count, 76);
    assert_eq!(report.compacted_stripes, 2);

    ingest_sequential_and_compact(&mut seq, submissions, SexKaryotype::XY).await;
    assert_engines_identical(
        &bulk,
        &seq,
        &callset_ids,
        &[SubjectStripeId(0), SubjectStripeId(1)],
    )
    .await;
}

#[tokio::test]
async fn bulk_ingest_parity_incremental_over_compacted_and_wal_with_disk_reopen() {
    let bulk_dir = TempDir::new().unwrap();
    let seq_dir = TempDir::new().unwrap();
    let mut bulk = WarptileEngine::open_local(bulk_dir.path(), test_cfg())
        .await
        .unwrap();
    let mut seq = WarptileEngine::open_local(seq_dir.path(), test_cfg())
        .await
        .unwrap();

    // Batch 1: 20 compacted callsets across stripes 0 and 1.
    let mut wave1 = Vec::new();
    let mut active_ids = Vec::new();
    for i in 0_u16..20 {
        let cid = CallsetId(u64::from(i) + 1);
        wave1.push(make_sub(
            cid,
            subj(u32::from(i % 2), i),
            ModalitySlot::SrsWgs,
            usize::from(i),
        ));
        active_ids.push(cid);
    }
    ingest_sequential_and_compact(&mut bulk, wave1.clone(), SexKaryotype::XX).await;
    ingest_sequential_and_compact(&mut seq, wave1, SexKaryotype::XX).await;

    // Leave 2 uncompacted callsets in MemWAL + open .blob pack AND delete 1 callset in stripe 0.
    for i in 20_u16..22 {
        let cid = CallsetId(u64::from(i) + 1);
        let sub = make_sub(cid, subj(0, i), ModalitySlot::SrsWgs, usize::from(i));
        bulk.ingest_callset(sub.clone()).await.unwrap();
        seq.ingest_callset(sub).await.unwrap();
        active_ids.push(cid);
    }
    bulk.delete_callset(CallsetId(1)).unwrap();
    seq.delete_callset(CallsetId(1)).unwrap();
    active_ids.retain(|id| *id != CallsetId(1));

    // Batch 2: 80 bulk callsets spanning stripes 0, 1, 2 plus SrsWes on existing batch-1 subjects.
    let mut wave2 = Vec::with_capacity(80);
    let mut next_cid = 100_u64;
    for local in 2_u16..12 {
        let cid = CallsetId(next_cid);
        next_cid += 1;
        wave2.push(make_sub(
            cid,
            subj(u32::from(local % 2), local),
            ModalitySlot::SrsWes,
            usize::from(local) + 50,
        ));
        active_ids.push(cid);
    }
    for i in 0_u16..70 {
        let cid = CallsetId(next_cid);
        next_cid += 1;
        wave2.push(make_sub(
            cid,
            subj(u32::from(i % 3), 100 + i),
            ModalitySlot::SrsWgs,
            usize::from(i) + 100,
        ));
        active_ids.push(cid);
    }

    let report = bulk
        .ingest_bulk_and_compact(wave2.clone(), SexKaryotype::XX)
        .await
        .unwrap();
    assert_eq!(report.callset_count, 80);
    assert_eq!(report.compacted_stripes, 3);

    ingest_sequential_and_compact(&mut seq, wave2, SexKaryotype::XX).await;
    let stripes = [SubjectStripeId(0), SubjectStripeId(1), SubjectStripeId(2)];
    assert_engines_identical(&bulk, &seq, &active_ids, &stripes).await;

    // Cold reopen from local disk must retain 100% parity with zero WAL replay.
    let reopened = WarptileEngine::open_local(bulk_dir.path(), test_cfg())
        .await
        .unwrap();
    assert_engines_identical(&reopened, &seq, &active_ids, &stripes).await;
}

#[tokio::test]
async fn bulk_ingest_validation_rejects_shredded_duplicates_and_active_slots() {
    let mut engine = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();

    let empty = engine
        .ingest_bulk_and_compact(Vec::new(), SexKaryotype::Unknown)
        .await
        .unwrap();
    assert_eq!(empty.callset_count, 0);

    let s1 = make_sub(CallsetId(1), subj(0, 1), ModalitySlot::SrsWgs, 0);
    let s1_dup = make_sub(CallsetId(1), subj(0, 2), ModalitySlot::SrsWgs, 1);
    assert!(matches!(
        engine
            .ingest_bulk_and_compact(vec![s1.clone(), s1_dup], SexKaryotype::XX)
            .await,
        Err(CoreError::Storage(_))
    ));

    let s1_same_slot = make_sub(CallsetId(2), subj(0, 1), ModalitySlot::SrsWgs, 2);
    assert!(matches!(
        engine
            .ingest_bulk_and_compact(vec![s1.clone(), s1_same_slot], SexKaryotype::XX)
            .await,
        Err(CoreError::Storage(_))
    ));

    engine.shred_subject(subj(0, 9)).unwrap();
    let shredded_sub = make_sub(CallsetId(9), subj(0, 9), ModalitySlot::SrsWgs, 3);
    assert!(matches!(
        engine
            .ingest_bulk_and_compact(vec![shredded_sub], SexKaryotype::XX)
            .await,
        Err(CoreError::CryptoShredded(_))
    ));

    engine
        .ingest_bulk_and_compact(vec![s1], SexKaryotype::XX)
        .await
        .unwrap();
    let existing_cid = make_sub(CallsetId(1), subj(0, 5), ModalitySlot::SrsWgs, 4);
    assert!(matches!(
        engine
            .ingest_bulk_and_compact(vec![existing_cid], SexKaryotype::XX)
            .await,
        Err(CoreError::Storage(_))
    ));
    let active_slot = make_sub(CallsetId(5), subj(0, 1), ModalitySlot::SrsWgs, 5);
    assert!(matches!(
        engine
            .ingest_bulk_and_compact(vec![active_slot], SexKaryotype::XX)
            .await,
        Err(CoreError::Storage(_))
    ));
}

#[tokio::test]
async fn blob_pack_manager_batch_preserves_deterministic_ids_and_locations() {
    let store: Arc<dyn ObjectStore> = Arc::new(InMemory::new());
    let mut mgr = BlobPackManager::new(store, "data");

    // Pre-seed 5 capsules in the open pack (Pack 0 slots 0..5).
    for i in 0_u64..5 {
        let (loc, sealed) = mgr
            .append_capsule(CallsetId(i), format!("pre-{i}").as_bytes())
            .await
            .unwrap();
        assert_eq!(
            (loc.pack, loc.slot),
            (BlobPackId(0), PackSlot(u8::try_from(i).unwrap()))
        );
        assert!(sealed.is_none());
    }

    // Batch append 130 capsules: 59 fill Pack 0, 64 fill Pack 1, 7 stay open in Pack 2.
    let items: Vec<(CallsetId, Vec<u8>)> = (5_u64..135)
        .map(|i| (CallsetId(i), format!("batch-{i}").into_bytes()))
        .collect();
    let (locs, sealed) = mgr.append_capsules_batch(items.clone()).await.unwrap();
    assert_eq!(
        (locs.len(), sealed.len(), mgr.open_capsule_count()),
        (130, 2, 7)
    );
    assert_eq!(
        (sealed[0].pack_id, sealed[0].slots.len()),
        (BlobPackId(0), 64)
    );
    assert_eq!(
        (sealed[1].pack_id, sealed[1].slots.len()),
        (BlobPackId(1), 64)
    );

    for (idx, loc) in locs.iter().enumerate() {
        let global_pos = idx + 5;
        assert_eq!(loc.pack, BlobPackId((global_pos / 64) as u64));
        assert_eq!(loc.slot, PackSlot((global_pos % 64) as u8));
    }

    let trailing = mgr.flush_open_pack().await.unwrap().unwrap();
    assert_eq!(
        (
            trailing.pack_id,
            trailing.slots.len(),
            mgr.open_capsule_count()
        ),
        (BlobPackId(2), 7, 0)
    );

    for (idx, (cid, expected_bytes)) in items.iter().enumerate() {
        let got = mgr.read_capsule(locs[idx]).await.unwrap();
        assert_eq!(got.as_ref(), expected_bytes.as_slice(), "cs={}", cid.0);
    }
}
