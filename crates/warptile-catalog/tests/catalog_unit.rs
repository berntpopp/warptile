//! Integration tests for `warptile-catalog`: CAS manifests, `.blob` pack rollover & `GetRange`,
//! inline/Puffin deletion vectors, durable `MemWAL` recovery, 5%-threshold single-stripe
//! compaction, and end-to-end `WarptileEngine` queries.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::too_many_lines
)]

use std::sync::Arc;

use bytes::Bytes;
use tempfile::TempDir;
use warptile_catalog::{
    AlleleConsequence, AllelePlane, BlobPackManager, CallsetStatus, CallsetSubmission, CasStrategy,
    CatalogKvStore, CompactionOptions, ConsequenceSet, EngineConfig, InMemoryCatalogKv, KvVersion,
    LocusQuery, LocusQueryResult, ManifestManager, ManifestSnapshot, ModalityQcState,
    ObjectStoreCatalogKv, QueryPolicy, ShardedMemWal, StripeMvccVector, WalRecord, WalShardKey,
    WarptileEngine,
};
use warptile_core::wire::MAGIC_PUFFIN_V1;
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, AssayScope, BlobPackId, CAPSULES_PER_BLOB_PACK,
    CallabilityBand, CallsetId, CapsuleVariantRecord, CatalogEpochId, ContigId, CoordSystemDigest,
    CoreError, FieldId, GenotypeCall, GlobalSubjectId, LocalSubjectId, LocusAnchor, LogMicroVaf,
    ModalitySlot, PackSlot, PartitionKind, PhaseInfo, ReferenceBlockInterval, SexKaryotype,
    SnapshotSeq, SpanningDeletionInterval, SubjectStripeId, SuperTileId, VariantClass, WindowId,
};

const GERM: PartitionKind = PartitionKind::GermlineDiploid;
const SOM: PartitionKind = PartitionKind::SomaticDisjoint;

fn uid(c: ContigId, pos: u32, r: &[u8], a: &[u8]) -> AlleleUid {
    let coord = CoordSystemDigest::from_descriptor("GRCh38-test");
    let anchor = LocusAnchor::Linear {
        contig: c,
        pos_0based: pos,
        ref_len: r.len() as u32,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: r.to_vec(),
        alt_bases: a.to_vec(),
    };
    AlleleUid::compute(coord, &anchor, &payload)
}

fn snv(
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
        allele_uid: uid(c, pos, b"A", alt),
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
        qual: Some(100.0),
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        ext_tags: Vec::new(),
    }
}

fn rblock(c: ContigId, s: u32, e: u32) -> ReferenceBlockInterval {
    ReferenceBlockInterval {
        contig: c,
        start_0based: s,
        end_0based_excl: e,
        band: CallabilityBand::Band3HighPass,
        min_dp: 25,
        min_gq: 35,
    }
}

fn subj(stripe: u32, local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(stripe), LocalSubjectId(local))
}

fn germ(id: u64, s: GlobalSubjectId, m: ModalitySlot, tag: &[u8]) -> CallsetSubmission {
    let mut sub = CallsetSubmission::new(CallsetId(id), s, m, GERM);
    sub.capsule_bytes = tag.to_vec();
    sub
}

fn flip(mut bytes: Vec<u8>, idx: usize) -> Vec<u8> {
    bytes[idx] ^= 0x55;
    bytes
}

fn assert_cas<T: std::fmt::Debug>(res: &Result<T, CoreError>, exp: u64, act: u64) {
    assert!(matches!(
        res,
        Err(CoreError::CasConflict { expected, actual }) if *expected == exp && *actual == act
    ));
}

fn query_snv(eng: &WarptileEngine, c: ContigId, p: u32, a: Option<AlleleUid>) -> LocusQueryResult {
    let mut q = LocusQuery::at(c, p, VariantClass::Snv);
    q.allele = a;
    eng.query_locus_an(&q).unwrap()
}

async fn check_kv_cas<K: CatalogKvStore>(kv: &K) {
    assert!(kv.get("manifest/head").await.unwrap().is_none());
    let b1 = Bytes::from_static(b"v1");
    let v1 = kv.put_if_not_exists("manifest/head", b1).await.unwrap();
    assert_eq!(v1.seq, 1);
    let dup = kv
        .put_if_not_exists("manifest/head", Bytes::from_static(b"dup"))
        .await;
    assert_cas(&dup, 0, 1);

    let v2 = kv
        .compare_and_swap("manifest/head", &v1, Bytes::from_static(b"v2"))
        .await
        .unwrap();
    assert_eq!(v2.seq, 2);
    let stale = kv
        .compare_and_swap("manifest/head", &v1, Bytes::from_static(b"old"))
        .await;
    assert_cas(&stale, 1, 2);
    let miss = kv
        .compare_and_swap(
            "manifest/miss",
            &KvVersion::from_seq(1),
            Bytes::from_static(b"x"),
        )
        .await;
    assert_cas(&miss, 1, 0);

    for (k, v) in [("manifest/b", "b"), ("manifest/a", "a"), ("other/z", "z")] {
        kv.put_if_not_exists(k, Bytes::from(v)).await.unwrap();
    }
    let listed = kv.list_prefix("manifest/").await.unwrap();
    assert_eq!(listed, vec!["manifest/a", "manifest/b", "manifest/head"]);
}

#[tokio::test]
async fn kv_and_manifest_cas_across_all_backends() {
    check_kv_cas(&InMemoryCatalogKv::new()).await;

    let obj_mem = ObjectStoreCatalogKv::in_memory();
    assert_eq!(obj_mem.strategy(), CasStrategy::ConditionalUpdate);
    check_kv_cas(&obj_mem).await;

    let dir = TempDir::new().unwrap();
    let obj_local = ObjectStoreCatalogKv::local(dir.path()).unwrap();
    assert_eq!(obj_local.strategy(), CasStrategy::VersionedCreate);
    check_kv_cas(&obj_local).await;

    let mgr = ManifestManager::new(obj_local, "cohort");
    let init = ManifestSnapshot::empty(CatalogEpochId(1), 1_700_000_000_000);
    let boot = mgr.bootstrap(init).await.unwrap();
    let mut s1 = boot.clone();
    s1.karyotypes.insert(subj(0, 1), SexKaryotype::XY);
    assert_eq!(
        mgr.commit(SnapshotSeq(0), s1).await.unwrap().seq,
        SnapshotSeq(1)
    );
    assert_cas(&mgr.commit(SnapshotSeq(0), boot).await, 0, 1);

    let c2 = mgr
        .commit_with_retry(4, |base| {
            let mut next = base.clone();
            next.karyotypes.insert(subj(0, 2), SexKaryotype::XX);
            Ok(next)
        })
        .await
        .unwrap();
    assert_eq!(c2.seq, SnapshotSeq(2));
    let snaps = mgr.list_snapshots().await.unwrap();
    assert_eq!(snaps, vec![SnapshotSeq(0), SnapshotSeq(1), SnapshotSeq(2)]);

    // Concurrent writers serialize cleanly through commit_with_retry.
    let shared = Arc::new(ManifestManager::new(
        ObjectStoreCatalogKv::in_memory(),
        "race",
    ));
    let empty = ManifestSnapshot::empty(CatalogEpochId(0), 0);
    shared.bootstrap(empty).await.unwrap();
    let mut tasks = Vec::new();
    for i in 0_u16..8 {
        let m = Arc::clone(&shared);
        tasks.push(tokio::spawn(async move {
            m.commit_with_retry(32, |base| {
                let mut next = base.clone();
                next.karyotypes.insert(subj(0, i), SexKaryotype::XX);
                Ok(next)
            })
            .await
            .unwrap();
        }));
    }
    for t in tasks {
        t.await.unwrap();
    }
    let latest = shared.load_latest().await.unwrap().unwrap();
    assert_eq!((latest.seq, latest.karyotypes.len()), (SnapshotSeq(8), 8));
}

#[tokio::test]
async fn blob_pack_64_rollover_and_single_capsule_get_range() {
    let mem = object_store::memory::InMemory::new();
    let store: Arc<dyn object_store::ObjectStore> = Arc::new(mem);
    let mut mgr = BlobPackManager::new(store, "data");
    let mut locs = Vec::new();

    for i in 0..u64::from(CAPSULES_PER_BLOB_PACK) {
        let data = format!("warp-capsule-{i:04}").into_bytes();
        let (loc, sealed) = mgr.append_capsule(CallsetId(100 + i), &data).await.unwrap();
        assert_eq!((loc.pack, loc.slot), (BlobPackId(0), PackSlot(i as u8)));
        assert_eq!(sealed.is_some(), i + 1 == u64::from(CAPSULES_PER_BLOB_PACK));
        locs.push((loc, data));
    }
    assert_eq!(mgr.open_capsule_count(), 0);

    let extra = b"rollover-pack-1".to_vec();
    let (loc65, s65) = mgr.append_capsule(CallsetId(200), &extra).await.unwrap();
    assert_eq!((loc65.pack, loc65.slot), (BlobPackId(1), PackSlot(0)));
    assert!(s65.is_none());
    let d1 = mgr.seal_open().await.unwrap().expect("pack 1 sealed");
    assert_eq!((d1.pack_id, d1.slots.len()), (BlobPackId(1), 1));

    for idx in [0_usize, 17, 63] {
        let (loc, exp) = &locs[idx];
        assert_eq!(
            mgr.read_capsule(*loc).await.unwrap().as_ref(),
            exp.as_slice()
        );
        let raw = mgr.read_capsule_uncached(loc.pack, loc.slot).await.unwrap();
        assert_eq!(raw.as_ref(), exp.as_slice());
    }
    let got65 = mgr
        .read_capsule_uncached(BlobPackId(1), PackSlot(0))
        .await
        .unwrap();
    assert_eq!(got65.as_ref(), extra.as_slice());
}

#[test]
fn deletion_vectors_inline_vs_puffin_and_threshold() {
    let mut small = StripeMvccVector::new(SubjectStripeId(7));
    for i in 0_u16..100 {
        small.activate(LocalSubjectId(i), ModalitySlot::HiFiWgs);
    }
    for i in 0_u16..4 {
        small.tombstone(LocalSubjectId(i));
    }
    assert!(!small.needs_compaction());
    small.tombstone(LocalSubjectId(4));
    assert!(small.needs_compaction());

    let enc_s = small.encode().unwrap();
    assert!(enc_s.is_inline());
    assert_eq!(StripeMvccVector::decode(enc_s.as_bytes()).unwrap(), small);
    let bad_s = flip(enc_s.as_bytes().to_vec(), 3);
    assert!(matches!(
        StripeMvccVector::decode(&bad_s),
        Err(CoreError::ChecksumMismatch { .. })
    ));

    let mut large = StripeMvccVector::new(SubjectStripeId(42));
    for i in (0_u16..20_000).step_by(3) {
        large.activate(LocalSubjectId(i), ModalitySlot::SrsWgs);
        if i % 9 == 0 {
            large.activate(LocalSubjectId(i), ModalitySlot::HiFiWgs);
        }
        if i % 15 == 0 {
            large.tombstone(LocalSubjectId(i));
        }
    }
    let enc_l = large.encode().unwrap();
    assert!(!enc_l.is_inline());
    let bytes = enc_l.as_bytes();
    assert!(bytes.starts_with(&MAGIC_PUFFIN_V1) && bytes.ends_with(&MAGIC_PUFFIN_V1));
    assert_eq!(StripeMvccVector::decode(bytes).unwrap(), large);
    let bad_l = flip(bytes.to_vec(), 12);
    assert!(matches!(
        StripeMvccVector::decode(&bad_l),
        Err(CoreError::ChecksumMismatch { .. })
    ));
}

#[tokio::test]
async fn memwal_durable_segment_recovery_and_snapshot_isolation() {
    let dir = TempDir::new().unwrap();
    let fs = object_store::local::LocalFileSystem::new_with_prefix(dir.path()).unwrap();
    let store: Arc<dyn object_store::ObjectStore> = Arc::new(fs);
    let win = WindowId {
        contig: ContigId(1),
        window_idx: 0,
    };
    let (s0, s1) = (SubjectStripeId(0), SubjectStripeId(1));

    let mut wal = ShardedMemWal::new(1);
    let l1 = wal.append(
        WalShardKey {
            window: win,
            stripe: s0,
        },
        WalRecord::TombstoneSubject {
            subject: subj(0, 5),
            shredded: false,
        },
    );
    let l2 = wal.append(
        WalShardKey {
            window: win,
            stripe: s1,
        },
        WalRecord::TombstoneSubject {
            subject: subj(1, 9),
            shredded: true,
        },
    );
    assert_eq!((l1, l2), (1, 2));
    assert_eq!(wal.view_at(l1).entries(win, s0).count(), 1);
    assert_eq!(wal.view_at(l1).entries(win, s1).count(), 0);

    let seg = wal
        .persist_pending(&store, "data", 0)
        .await
        .unwrap()
        .unwrap();
    assert_eq!(wal.pending().len(), 0);

    let rec_wal = ShardedMemWal::recover(&store, &[seg], |e| e.shard.stripe == s0)
        .await
        .unwrap();
    assert_eq!(rec_wal.view().entries(win, s0).count(), 0);
    assert_eq!(rec_wal.view().entries(win, s1).count(), 1);
    assert_eq!(rec_wal.last_lsn(), 2);
}

#[tokio::test]
async fn single_stripe_5pct_compaction_demotes_common_to_rare_and_isolates_siblings() {
    let dir = TempDir::new().unwrap();
    let mut eng = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    let (contig, pos) = (ContigId(1), 1_000_u32);
    let (win, _) = WindowId::from_linear_pos(contig, pos);
    let allele = uid(contig, pos, b"A", b"G");
    let het = GenotypeCall::diploid(Some(0), Some(1), false);
    let (s0, s1) = (SubjectStripeId(0), SubjectStripeId(1));

    // Stripe 0: 513 carriers (Common >= 512); sibling Stripe 1: 10 carriers (Rare).
    for (stripe, n, base_id) in [(0_u32, 513_u16, 1_u64), (1, 10, 10_000)] {
        for i in 0..n {
            let mut sub = germ(
                base_id + u64::from(i),
                subj(stripe, i),
                ModalitySlot::HiFiWgs,
                &[1],
            );
            sub.records.push(snv(contig, pos, b"G", het.clone(), GERM));
            eng.ingest_callset(sub).await.unwrap();
        }
    }

    let force = CompactionOptions { force: true };
    assert_eq!(
        eng.compact_stripe(s0, force)
            .await
            .unwrap()
            .unwrap()
            .generation,
        1
    );
    assert_eq!(
        eng.compact_stripe(s1, force)
            .await
            .unwrap()
            .unwrap()
            .generation,
        1
    );
    assert_eq!(
        eng.allele_plane(win, s0, &allele).unwrap().plane,
        AllelePlane::Common
    );
    assert_eq!(
        eng.allele_plane(win, s1, &allele).unwrap().plane,
        AllelePlane::Rare
    );

    let tile1 = SuperTileId::from_window_and_stripe(win, s1);
    let sib_key_before = eng.current_snapshot().super_tiles[&tile1].stripes[&s1.offset_in_group()]
        .object_key
        .clone();

    // 25 / 513 = 4.87% < 5% -> skipped.
    for i in 0_u16..25 {
        assert!(eng.shred_subject(subj(0, i)).unwrap());
    }
    let auto = CompactionOptions { force: false };
    assert!(eng.compact_stripe(s0, auto).await.unwrap().is_none());
    assert_eq!(eng.stripe_generation(s0), 1);

    // 33 / 513 = 6.43% >= 5% -> compacts ONLY stripe 0 and demotes Common (513) -> Rare (480)!
    for i in 25_u16..33 {
        assert!(eng.shred_subject(subj(0, i)).unwrap());
    }
    let pre = query_snv(&eng, contig, pos, Some(allele));
    assert_eq!((pre.ac, pre.an.callable_subjects), (490, 490));

    let done = eng.compact_eligible_stripes().await.unwrap();
    assert_eq!(done.len(), 1);
    let r = &done[0];
    assert_eq!(
        (r.stripe, r.generation, r.purged_subjects.len()),
        (s0, 2, 33)
    );
    assert_eq!(r.demoted.len(), 1);
    let d = &r.demoted[0];
    assert_eq!(
        (d.before.plane, d.before.k_stripe),
        (AllelePlane::Common, 513)
    );
    assert_eq!((d.after.plane, d.after.k_stripe), (AllelePlane::Rare, 480));

    // Sibling stripe 1 untouched; stripe 0 tombstones cleared.
    let v0 = eng.stripe_vector(s0).unwrap();
    assert_eq!((v0.tombstone_count(), v0.total_registered_slots), (0, 480));
    assert_eq!(eng.stripe_generation(s1), 1);
    let sib_key_after =
        &eng.current_snapshot().super_tiles[&tile1].stripes[&s1.offset_in_group()].object_key;
    assert_eq!(sib_key_after, &sib_key_before);
    assert_eq!(query_snv(&eng, contig, pos, Some(allele)), pre);

    drop(eng);
    let re = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    assert_eq!(query_snv(&re, contig, pos, Some(allele)), pre);
    let p0 = re.allele_plane(win, s0, &allele).unwrap();
    assert_eq!((p0.plane, p0.k_stripe), (AllelePlane::Rare, 480));
    let shredded = re.read_callset_capsule(CallsetId(1)).await;
    assert!(matches!(shredded, Err(CoreError::CryptoShredded(_))));
}

#[tokio::test]
async fn engine_end_to_end_cascade_ploidy_star_somatic_replace_delete_annotations() {
    let dir = TempDir::new().unwrap();
    let autosome = ContigId(1);
    let cfg = EngineConfig {
        policy: QueryPolicy {
            min_ref_band: CallabilityBand::Band2Medium,
            min_dp: 10,
        },
        ..EngineConfig::default()
    };
    let mut eng = WarptileEngine::open_local(dir.path(), cfg).await.unwrap();

    let (u1, u2, u3, u5) = (subj(0, 1), subj(0, 2), subj(0, 3), subj(0, 5));
    for u in [u1, u2, u3] {
        eng.register_subject_karyotype(u, SexKaryotype::XX);
    }

    let (p0, p1) = (65_530_u32, 65_538_u32);
    let (w0, _) = WindowId::from_linear_pos(autosome, p0);
    let (w1, _) = WindowId::from_linear_pos(autosome, p1);
    assert_ne!(w0, w1);
    let a0 = uid(autosome, p0, b"A", b"C");
    let a1 = uid(autosome, p1, b"A", b"T");
    let del = uid(autosome, p0, b"ACGTACGTACGT", b"A");
    let het = GenotypeCall::diploid(Some(0), Some(1), false);
    let hom = GenotypeCall::diploid(Some(1), Some(1), false);

    let scope = AssayScope::Intervals(vec![(autosome, 65_520, 65_535)]);
    eng.set_assay_scope(ModalitySlot::TargetedAmplicon, scope);

    // u1: HiFi het + witness at p1, SRS hom-ref (discordant pair).
    let mut c1 = germ(1, u1, ModalitySlot::HiFiWgs, b"u1-hifi");
    c1.records.push(snv(
        autosome,
        p0,
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), true),
        GERM,
    ));
    let mut wit = snv(autosome, p1, b"T", GenotypeCall::hom_ref(false), GERM);
    wit.alt_depth = Some(3);
    wit.dp = 50;
    c1.records.push(wit);
    eng.ingest_callset(c1).await.unwrap();

    let mut c2 = germ(2, u1, ModalitySlot::SrsWgs, b"u1-srs");
    c2.ref_blocks.push(rblock(autosome, 65_520, 65_550));
    eng.ingest_callset(c2).await.unwrap();

    // u2: SRS hom-alt at p0 + boundary-crossing het spanning deletion covering p1.
    let mut c3 = germ(3, u2, ModalitySlot::SrsWgs, b"u2-srs");
    c3.records.push(snv(autosome, p0, b"C", hom, GERM));
    c3.spanning_deletions.push(SpanningDeletionInterval {
        contig: autosome,
        start_0based: 65_531,
        end_0based_excl: 65_542,
        is_hom: false,
        origin_allele: del,
    });
    eng.ingest_callset(c3).await.unwrap();

    // u3: TargetedAmplicon; u5: Somatic tumor (isolated from germline AC/AN).
    let mut c4 = germ(4, u3, ModalitySlot::TargetedAmplicon, b"u3-amp");
    c4.records.push(snv(autosome, p0, b"C", het.clone(), GERM));
    eng.ingest_callset(c4).await.unwrap();

    let mut c5 = CallsetSubmission::new(CallsetId(5), u5, ModalitySlot::HiFiWgs, SOM);
    c5.capsule_bytes = b"u5-som".to_vec();
    let mut srec = snv(autosome, p0, b"C", het, SOM);
    srec.somatic_vaf = Some(LogMicroVaf::from_fraction(0.05));
    c5.records.push(srec);
    eng.ingest_callset(c5).await.unwrap();

    let r0 = query_snv(&eng, autosome, p0, Some(a0));
    assert_eq!(
        (
            r0.ac,
            r0.hom_alt_subjects,
            r0.an.an_non_star,
            r0.an.callable_subjects
        ),
        (3, 1, 4, 2)
    );
    assert_eq!((r0.somatic.len(), r0.somatic[0].subject), (1, u5));
    assert_eq!(
        (
            r0.concordance.compared_pairs,
            r0.concordance.concordant_pairs
        ),
        (1, 0)
    );
    assert_eq!(r0.concordance.discordant_subjects, vec![u1]);

    // Targeted resolution_pass brings u3 into AC/AN.
    let mut qc = ModalityQcState::default();
    qc.resolution_pass.insert(p0);
    eng.set_modality_site_qc(w0, ModalitySlot::TargetedAmplicon, qc);
    assert_eq!(query_snv(&eng, autosome, p0, Some(a0)).ac, 4);
    let q0 = LocusQuery::at(autosome, p0, VariantClass::Snv).with_allele(a0);
    assert_eq!(eng.query_carriers(&q0).unwrap().len(), 3);

    // Window 1: boundary-crossing spanning deletion yields star_ac=1 + witness rescue.
    let r1 = query_snv(&eng, autosome, p1, Some(a1));
    assert_eq!(
        (r1.an.star_ac, r1.an.an_non_star, r1.an.an_total_with_star),
        (1, 3, 4)
    );
    let wits = eng.query_subthreshold_witnesses(autosome, p1, Some(a1));
    assert_eq!(
        (wits.len(), wits[0].subject, wits[0].witness.ad_alt),
        (1, u1, 3)
    );

    // Replace v1 -> v2 (u1 HiFi 0/1 -> 1/1), then delete HiFi -> falls back to SRS.
    let mut c10 = germ(10, u1, ModalitySlot::HiFiWgs, b"u1-hifi-v2");
    c10.records.push(snv(
        autosome,
        p0,
        b"C",
        GenotypeCall::diploid(Some(1), Some(1), true),
        GERM,
    ));
    let rep = eng.replace_callset(CallsetId(1), c10).await.unwrap();
    assert!(rep.retracted_events > 0);
    let st = eng.callset(CallsetId(1)).unwrap().status;
    assert_eq!(st, CallsetStatus::Replaced { by: CallsetId(10) });
    assert_eq!(query_snv(&eng, autosome, p0, Some(a0)).ac, 5);

    eng.delete_callset(CallsetId(10)).unwrap();
    let s0 = SubjectStripeId(0);
    assert!(
        !eng.stripe_vector(s0)
            .unwrap()
            .is_tombstoned(LocalSubjectId(1))
    );
    assert_eq!(query_snv(&eng, autosome, p0, Some(a0)).ac, 3);

    // Detached column swap + annotation pushdown + flush & reopen persistence.
    let tile = SuperTileId::from_window_and_stripe(w0, s0);
    let v1 = eng
        .swap_detached_column(tile, FieldId::GQ, "GQ", b"gq-v1")
        .await
        .unwrap();
    let v2 = eng
        .swap_detached_column(tile, FieldId::GQ, "GQ", b"gq-v2")
        .await
        .unwrap();
    assert_eq!((v1.version, v2.version), (1, 2));
    let mis = ConsequenceSet::of(&[AlleleConsequence::Missense, AlleleConsequence::SpliceSite]);
    eng.set_allele_consequence(a0, mis).unwrap();
    eng.set_allele_consequence(a1, ConsequenceSet::of(&[AlleleConsequence::Synonymous]))
        .unwrap();

    let snap = eng.flush().await.unwrap();
    assert_eq!(eng.inspect_summary().committed_seq, Some(snap.seq));
    drop(eng);

    let re = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    assert_eq!(query_snv(&re, autosome, p0, Some(a0)).ac, 3);
    assert_eq!(
        re.read_detached_column(tile, FieldId::GQ)
            .await
            .unwrap()
            .as_ref(),
        b"gq-v2"
    );
    assert_eq!(
        re.read_callset_capsule(CallsetId(3))
            .await
            .unwrap()
            .as_ref(),
        b"u2-srs"
    );
    let hits =
        re.query_alleles_by_consequence(autosome, 65_000, 66_000, AlleleConsequence::Missense);
    assert_eq!(hits, vec![a0]);
}
