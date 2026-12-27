//! Integration tests for concurrent multi-writer CAS rebase without `PutMode::Overwrite` races,
//! durable WAL crash recovery before explicit `flush()`, bounded `MemWAL` L0 -> `.wtl`
//! backpressure compaction, and `EnvelopeCryptor` GDPR shred/scrub + `gc_unreferenced_objects()`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::too_many_lines
)]

#[path = "../../warptile-core/tests/support/pieces.rs"]
mod pieces;

use std::collections::VecDeque;
use std::sync::Arc;

use object_store::ObjectStoreExt as _;
use object_store::path::Path;
use tempfile::TempDir;
use warptile_capsule::ChaCha20EnvelopeCryptor;
use warptile_catalog::{
    CallsetStatus, CallsetSubmission, CompactionOptions, EngineConfig, LocusQuery, ModalityQcState,
    WarptileEngine,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, CoordSystemDigest, CoreError, EnvelopeCryptor, GenotypeCall, GlobalSubjectId,
    LocalSubjectId, LocusAnchor, ModalitySlot, PartitionKind, PhaseInfo, ReferenceBlockInterval,
    SexKaryotype, SnapshotSeq, SubjectStripeId, SuperTileId, VariantClass, WindowId,
};
use warptile_stripe::SuperTile;

const CHR1: ContigId = ContigId(1);

fn subj(stripe: u32, local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(stripe), LocalSubjectId(local))
}

fn snv_uid(c: ContigId, pos: u32, alt: &[u8]) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig: c,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: alt.to_vec(),
    };
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-mvcc"),
        &anchor,
        &payload,
    )
}

fn snv_rec(
    c: ContigId,
    pos: u32,
    alt: &[u8],
    gt: GenotypeCall,
    part: PartitionKind,
) -> CapsuleVariantRecord {
    let anchor = LocusAnchor::Linear {
        contig: c,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: alt.to_vec(),
    };
    CapsuleVariantRecord {
        allele_uid: snv_uid(c, pos, alt),
        anchor,
        payload,
        flags: AlleleFlags::IS_SNV,
        partition: part,
        gt,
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
        missing: warptile_core::MissingQuality::empty(),
        ext_tags: Vec::new(),
    }
}

async fn list_all_data_objects(store: &Arc<dyn object_store::ObjectStore>) -> Vec<String> {
    let mut keys = Vec::new();
    let mut queue = VecDeque::from([Path::from("data")]);
    while let Some(dir) = queue.pop_front() {
        let Ok(listing) = store.list_with_delimiter(Some(&dir)).await else {
            continue;
        };
        for sub in listing.common_prefixes {
            queue.push_back(sub);
        }
        for obj in listing.objects {
            keys.push(obj.location.as_ref().to_owned());
        }
    }
    keys.sort();
    keys
}

#[tokio::test]
async fn concurrent_two_engine_writers_disjoint_stripes_cas_rebase_and_same_stripe_conflict() {
    let dir = TempDir::new().unwrap();
    let cfg = EngineConfig {
        durable_wal: false,
        ..EngineConfig::default()
    };
    {
        let mut boot = WarptileEngine::open_local(dir.path(), cfg.clone())
            .await
            .unwrap();
        boot.flush().await.unwrap();
    }

    // Open two concurrent writers starting from the exact same base snapshot!
    let mut eng_a = WarptileEngine::open_local(dir.path(), cfg.clone())
        .await
        .unwrap();
    let mut eng_b = WarptileEngine::open_local(dir.path(), cfg.clone())
        .await
        .unwrap();
    assert_eq!(eng_a.current_snapshot().seq, eng_b.current_snapshot().seq);

    let pos = 10_000_u32;
    let allele = snv_uid(CHR1, pos, b"C");

    // Engine A mutates Stripe 0 (local pack_id = 0, SuperTile group 0 offset 0).
    let sa = subj(0, 11);
    eng_a
        .register_subject_karyotype(sa, SexKaryotype::XY)
        .unwrap();
    let mut sub_a = CallsetSubmission::new(
        CallsetId(101),
        sa,
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    sub_a.capsule_bytes = b"writer-A-capsule".to_vec();
    sub_a.records.push(snv_rec(
        CHR1,
        pos,
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    eng_a.ingest_callset(sub_a).await.unwrap();

    // Engine B mutates Stripe 1 (ALSO initially local pack_id = 0, SAME SuperTile group 0 offset 1!).
    let sb = subj(1, 22);
    eng_b
        .register_subject_karyotype(sb, SexKaryotype::XX)
        .unwrap();
    let mut sub_b = CallsetSubmission::new(
        CallsetId(202),
        sb,
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    sub_b.capsule_bytes = b"writer-B-capsule".to_vec();
    sub_b.records.push(snv_rec(
        CHR1,
        pos,
        b"C",
        GenotypeCall::diploid(Some(1), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    eng_b.ingest_callset(sub_b).await.unwrap();

    // Engine A commits first; Engine B hits CAS conflict, rebases Stripe 1 + rebinds its .blob pack!
    let snap_a = eng_a
        .compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
        .await
        .unwrap()
        .unwrap();
    assert_eq!(snap_a.generation, 1);
    let snap_b = eng_b
        .compact_stripe(SubjectStripeId(1), CompactionOptions { force: true })
        .await
        .unwrap()
        .unwrap();
    assert_eq!(snap_b.generation, 1);
    assert_eq!(
        eng_b.current_snapshot().seq,
        SnapshotSeq(eng_a.current_snapshot().seq.0 + 1)
    );

    // Reopen fresh reader and verify zero clobbered packs, tiles, karyotypes, or calls!
    let reader = WarptileEngine::open_local(dir.path(), cfg.clone())
        .await
        .unwrap();
    let q = LocusQuery::at(CHR1, pos, VariantClass::Snv).with_allele(allele);
    let res = reader.query_locus_an(&q).unwrap();
    assert_eq!((res.ac, res.an.callable_subjects), (3, 2));
    assert_eq!(reader.subject_karyotype(sa).unwrap(), SexKaryotype::XY);
    assert_eq!(reader.subject_karyotype(sb).unwrap(), SexKaryotype::XX);
    assert_eq!(
        reader
            .read_callset_capsule(CallsetId(101))
            .await
            .unwrap()
            .as_ref(),
        b"writer-A-capsule"
    );
    assert_eq!(
        reader
            .read_callset_capsule(CallsetId(202))
            .await
            .unwrap()
            .as_ref(),
        b"writer-B-capsule"
    );

    // True write-write conflict on the SAME stripe must fail with CasConflict WITHOUT losing pre-CAS WAL!
    let mut c1 = WarptileEngine::open_local(dir.path(), cfg.clone())
        .await
        .unwrap();
    let mut c2 = WarptileEngine::open_local(dir.path(), cfg).await.unwrap();
    let mut s_c1 = CallsetSubmission::new(
        CallsetId(301),
        subj(0, 30),
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    s_c1.records.push(snv_rec(
        CHR1,
        pos,
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    c1.ingest_callset(s_c1).await.unwrap();

    let mut s_c2 = CallsetSubmission::new(
        CallsetId(302),
        subj(0, 31),
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    s_c2.records.push(snv_rec(
        CHR1,
        pos,
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    c2.ingest_callset(s_c2).await.unwrap();

    c1.flush().await.unwrap();
    let err = c2.flush().await;
    assert!(matches!(err, Err(CoreError::CasConflict { .. })));
    assert!(!c2.memwal().is_empty());
}

#[tokio::test]
async fn durable_wal_crash_recovery_reopen_before_explicit_flush() {
    let dir = TempDir::new().unwrap();
    let pos = 22_222_u32;
    let allele = snv_uid(CHR1, pos, b"C");
    let s = subj(0, 5);

    {
        let mut eng = WarptileEngine::open_local(dir.path(), EngineConfig::default())
            .await
            .unwrap();
        eng.register_subject_karyotype(s, SexKaryotype::XY).unwrap();

        let mut v1 = CallsetSubmission::new(
            CallsetId(10),
            s,
            ModalitySlot::HiFiWgs,
            PartitionKind::GermlineDiploid,
        );
        v1.capsule_bytes = b"unflushed-v1".to_vec();
        v1.records.push(snv_rec(
            CHR1,
            pos,
            b"C",
            GenotypeCall::diploid(Some(0), Some(1), false),
            PartitionKind::GermlineDiploid,
        ));
        eng.ingest_callset(v1).await.unwrap();

        let mut v2 = CallsetSubmission::new(
            CallsetId(11),
            s,
            ModalitySlot::HiFiWgs,
            PartitionKind::GermlineDiploid,
        );
        v2.capsule_bytes = b"unflushed-v2-durable".to_vec();
        v2.records.push(snv_rec(
            CHR1,
            pos,
            b"C",
            GenotypeCall::diploid(Some(1), Some(1), false),
            PartitionKind::GermlineDiploid,
        ));
        eng.replace_callset(CallsetId(10), v2).await.unwrap();

        assert_eq!(eng.current_snapshot().seq, SnapshotSeq(0));
    }

    let re = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    let q = LocusQuery::at(CHR1, pos, VariantClass::Snv).with_allele(allele);
    let res = re.query_locus_an(&q).unwrap();
    assert_eq!(
        (res.ac, res.hom_alt_subjects, res.an.callable_subjects),
        (2, 1, 1)
    );
    assert_eq!(re.subject_karyotype(s).unwrap(), SexKaryotype::XY);
    assert_eq!(
        re.callset(CallsetId(10)).unwrap().status,
        CallsetStatus::Replaced { by: CallsetId(11) }
    );
    assert_eq!(
        re.read_callset_capsule(CallsetId(11))
            .await
            .unwrap()
            .as_ref(),
        b"unflushed-v2-durable"
    );
}

#[tokio::test]
async fn wal_backpressure_auto_triggers_l0_to_wtl_minor_compaction_and_evicts_ram() {
    let dir = TempDir::new().unwrap();
    let cfg = EngineConfig {
        max_shard_entries: 6,
        ..EngineConfig::default()
    };
    let mut eng = WarptileEngine::open_local(dir.path(), cfg).await.unwrap();
    let pos = 33_333_u32;
    let allele = snv_uid(CHR1, pos, b"G");

    for i in 0_u16..10 {
        let mut sub = CallsetSubmission::new(
            CallsetId(u64::from(i) + 1),
            subj(0, i),
            ModalitySlot::HiFiWgs,
            PartitionKind::GermlineDiploid,
        );
        sub.records.push(snv_rec(
            CHR1,
            pos,
            b"G",
            GenotypeCall::diploid(Some(0), Some(1), false),
            PartitionKind::GermlineDiploid,
        ));
        eng.ingest_callset(sub).await.unwrap();
    }

    assert!(
        eng.stripe_generation(SubjectStripeId(0)) >= 1,
        "L0 -> .wtl minor compaction must trigger automatically under WAL backpressure"
    );
    assert!(
        eng.memwal().max_shard_len() <= 6,
        "folded WAL shard entries must be evicted from RAM, got {}",
        eng.memwal().max_shard_len()
    );
    let q = LocusQuery::at(CHR1, pos, VariantClass::Snv).with_allele(allele);
    let res = eng.query_locus_an(&q).unwrap();
    assert_eq!((res.ac, res.an.callable_subjects), (10, 10));
}

#[tokio::test]
async fn envelope_cryptor_gdpr_shred_scrubs_wal_wtl_karyotypes_and_gc_cleans_blobs() {
    let dir = TempDir::new().unwrap();
    let cryptor = Arc::new(ChaCha20EnvelopeCryptor::new());
    let mut eng = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap()
        .with_cryptor(cryptor.clone());

    let victim = subj(0, 42);
    let keeper = subj(0, 99);
    cryptor.keyring().provision_subject(victim).unwrap();
    cryptor.keyring().provision_subject(keeper).unwrap();
    let pos = 44_444_u32;
    let victim_allele = snv_uid(CHR1, pos, b"C");
    let keeper_allele = snv_uid(CHR1, pos, b"G");

    eng.register_subject_karyotype(victim, SexKaryotype::XY)
        .unwrap();
    eng.register_subject_karyotype(keeper, SexKaryotype::XX)
        .unwrap();

    let secret_marker = b"PLAINTEXT_PATIENT_42_GENOMIC_CAPSULE_MARKER";
    let mut cv = CallsetSubmission::new(
        CallsetId(1),
        victim,
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    cv.capsule_bytes = secret_marker.to_vec();
    cv.records.push(snv_rec(
        CHR1,
        pos,
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    eng.ingest_callset(cv).await.unwrap();

    let mut ck = CallsetSubmission::new(
        CallsetId(2),
        keeper,
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    ck.capsule_bytes = b"keeper-capsule".to_vec();
    ck.records.push(snv_rec(
        CHR1,
        pos,
        b"G",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    eng.ingest_callset(ck).await.unwrap();

    assert_eq!(
        eng.read_callset_capsule(CallsetId(1))
            .await
            .unwrap()
            .as_ref(),
        secret_marker
    );

    eng.compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
        .await
        .unwrap();
    let (win, _) = WindowId::from_linear_pos(CHR1, pos);
    let tile_id = SuperTileId::from_window_and_stripe(win, SubjectStripeId(0));
    let old_wtl_key = eng.super_tile(tile_id).unwrap().stripes[&0]
        .object_key
        .clone();

    assert!(eng.shred_and_scrub_subject(victim).await.unwrap());
    assert!(cryptor.is_shredded(victim));
    assert_eq!(
        eng.subject_karyotype(victim).unwrap(),
        SexKaryotype::Unknown
    );
    assert_eq!(eng.subject_karyotype(keeper).unwrap(), SexKaryotype::XX);
    assert!(matches!(
        eng.read_callset_capsule(CallsetId(1)).await,
        Err(CoreError::CryptoShredded(s)) if s == victim
    ));
    assert_eq!(
        eng.read_callset_capsule(CallsetId(2))
            .await
            .unwrap()
            .as_ref(),
        b"keeper-capsule"
    );

    let all_keys = list_all_data_objects(eng.object_store()).await;
    let old_object = old_wtl_key.split('#').next().unwrap();
    assert!(all_keys.iter().all(|key| key != old_object));
    for key in &all_keys {
        let bytes = eng
            .object_store()
            .get(&Path::from(key.as_str()))
            .await
            .unwrap()
            .bytes()
            .await
            .unwrap();
        assert!(
            !bytes
                .windows(secret_marker.len())
                .any(|w| w == secret_marker),
            "plaintext capsule bytes leaked in {key}"
        );
        for (piece, bytes) in pieces::pieces_of(key, &bytes) {
            let extension = std::path::Path::new(&piece).extension();
            if extension.is_none_or(|e| e != "wtl") {
                continue;
            }
            let tile = SuperTile::decode_wire(&bytes).unwrap();
            assert!(
                tile.alleles().iter().all(|a| a.uid != victim_allele),
                "shredded victim allele leaked in {piece}"
            );
        }
    }
    let qv = LocusQuery::at(CHR1, pos, VariantClass::Snv).with_allele(victim_allele);
    let qk = LocusQuery::at(CHR1, pos, VariantClass::Snv).with_allele(keeper_allele);
    assert_eq!(eng.query_locus_an(&qv).unwrap().ac, 0);
    assert_eq!(eng.query_locus_an(&qk).unwrap().ac, 1);
}

#[tokio::test]
async fn header_dedup_delete_reingest_and_mappability_qc() {
    let mut eng = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    let pos = 500_u32;
    let (win, _) = WindowId::from_linear_pos(CHR1, pos);
    let s = subj(0, 3);
    let allele = snv_uid(CHR1, pos, b"C");

    let mut c1 = CallsetSubmission::new(
        CallsetId(1),
        s,
        ModalitySlot::TargetedAmplicon,
        PartitionKind::GermlineDiploid,
    );
    c1.header_template_sha256 = Some([0xBB; 32]);
    c1.records.push(snv_rec(
        CHR1,
        pos,
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    eng.ingest_callset(c1).await.unwrap();

    let mut qc = ModalityQcState::default();
    qc.resolution_pass.insert(pos);
    eng.set_modality_site_qc(win, ModalitySlot::TargetedAmplicon, qc.clone());
    let q = LocusQuery::at(CHR1, pos, VariantClass::Snv).with_allele(allele);
    assert_eq!(eng.query_locus_an(&q).unwrap().ac, 1);

    qc.mappability_fail.push((pos, pos + 1));
    eng.set_modality_site_qc(win, ModalitySlot::TargetedAmplicon, qc);
    assert_eq!(eng.query_locus_an(&q).unwrap().ac, 0);

    let mut qc_ok = ModalityQcState::default();
    qc_ok.resolution_pass.insert(pos);
    eng.set_modality_site_qc(win, ModalitySlot::TargetedAmplicon, qc_ok);

    eng.delete_callset(CallsetId(1)).unwrap();
    assert!(
        eng.stripe_vector(SubjectStripeId(0))
            .unwrap()
            .is_tombstoned(LocalSubjectId(3))
    );
    let mut c2 = CallsetSubmission::new(
        CallsetId(2),
        s,
        ModalitySlot::TargetedAmplicon,
        PartitionKind::GermlineDiploid,
    );
    c2.header_template_sha256 = Some([0xBB; 32]);
    c2.ref_blocks.push(ReferenceBlockInterval {
        contig: CHR1,
        start_0based: pos,
        end_0based_excl: pos + 1,
        band: CallabilityBand::Band3HighPass,
        min_dp: 20,
        min_gq: 30,
        attrs: warptile_core::RefBlockAttrs::default(),
    });
    eng.ingest_callset(c2).await.unwrap();
    assert!(
        !eng.stripe_vector(SubjectStripeId(0))
            .unwrap()
            .is_tombstoned(LocalSubjectId(3))
    );
    let r = eng.query_locus_an(&q).unwrap();
    assert_eq!((r.ac, r.an.callable_subjects), (0, 1));
    assert_eq!(
        eng.staged_snapshot()
            .header_templates
            .get(&[0xBB; 32])
            .unwrap()
            .ref_count,
        2
    );
}
