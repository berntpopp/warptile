//! Regression tests of the catalog durability review: crash recovery, writer fencing, garbage
//! collection, commit atomicity, and settings persistence.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use crate::durability;

use std::collections::BTreeMap;
use std::time::Duration;

use bytes::Bytes;
use durability::{ac, assert_capsule, capsule, cfg, open, snv, sub, subj};
use object_store::ObjectStoreExt as _;
use object_store::path::Path;
use tempfile::TempDir;
use warptile_catalog::kv::CatalogKvStore;
use warptile_catalog::{
    BulkCallsetMeta, BulkCapsulePayload, CallsetStatus, CompactionOptions, ConsequenceClass,
    ConsequenceSet, EngineConfig, Fact, InMemoryCatalogKv, KvValue, KvVersion, ManifestManager,
    ManifestSnapshot, ObjectStoreCatalogKv, PackLimits, QueryPolicy, WarptileEngine,
    derive_callset_facts,
};
use warptile_core::{
    AssayScope, CallabilityBand, CallsetId, CatalogEpochId, ContigId, ContigPloidyKind, CoreError,
    ModalitySlot, SexKaryotype, SnapshotSeq, SubjectStripeId, WindowId,
};

const FORCE: CompactionOptions = CompactionOptions { force: true };

fn is_fenced(err: &CoreError) -> bool {
    err.to_string().contains("another writer committed")
}

#[tokio::test]
async fn auto_sealed_pack_survives_crash() {
    for callsets in [64_u64, 65, 130] {
        let dir = TempDir::new().unwrap();
        let mut e = open(dir.path(), true).await;
        for i in 0..callsets {
            e.ingest_callset(sub(i, subj(0, i as u16))).await.unwrap();
        }
        drop(e);

        let mut e = open(dir.path(), true).await;
        for i in 0..callsets {
            assert_capsule(&e, i).await;
        }
        // The next ingest must not reuse a slot of the sealed pack.
        e.ingest_callset(sub(999, subj(0, 999))).await.unwrap();
        e.flush().await.unwrap();
        drop(e);
        let e = open(dir.path(), true).await;
        for i in (0..callsets).chain([999]) {
            assert_capsule(&e, i).await;
        }
        assert_eq!(ac(&e), callsets + 1);
    }
}

#[tokio::test]
async fn rebase_loads_the_other_writers_wal() {
    let dir = TempDir::new().unwrap();
    let mut a = open(dir.path(), false).await;
    let mut b = open(dir.path(), false).await;
    a.ingest_callset(sub(1, subj(0, 1))).await.unwrap();
    a.flush().await.unwrap();
    b.ingest_callset(sub(2, subj(1, 1))).await.unwrap();
    b.flush().await.unwrap();
    assert_eq!(ac(&b), 2, "B must see A's callset after rebasing onto it");
    b.compact_stripe(SubjectStripeId(0), FORCE).await.unwrap();
    assert_eq!(ac(&b), 2);
    assert_eq!(ac(&open(dir.path(), false).await), 2);
}

#[tokio::test]
async fn rebase_never_reuses_a_folded_lsn() {
    let dir = TempDir::new().unwrap();
    let mut a = open(dir.path(), false).await;
    let mut b = open(dir.path(), false).await;
    for i in 1..20_u64 {
        a.ingest_callset(sub(i, subj(0, i as u16))).await.unwrap();
    }
    a.compact_stripe(SubjectStripeId(0), FORCE).await.unwrap();
    b.ingest_callset(sub(100, subj(1, 1))).await.unwrap();
    b.flush().await.unwrap();
    assert_eq!(ac(&open(dir.path(), false).await), 20);
    b.ingest_callset(sub(101, subj(0, 500))).await.unwrap();
    b.flush().await.unwrap();
    assert_eq!(ac(&b), 21);
    assert_eq!(ac(&open(dir.path(), false).await), 21);
}

#[tokio::test]
async fn second_durable_writer_fences_the_first_and_loses_nothing() {
    let dir = TempDir::new().unwrap();
    drop(open(dir.path(), true).await);
    let mut a = open(dir.path(), true).await;
    let mut b = open(dir.path(), true).await;
    b.ingest_callset(sub(2, subj(1, 1))).await.unwrap();

    // A opened before B became the writer: it must refuse instead of overwriting B's LSNs.
    let err = a.ingest_callset(sub(10, subj(0, 10))).await.unwrap_err();
    assert!(is_fenced(&err), "{err}");
    assert!(a.callset(CallsetId(10)).is_none());
    assert!(is_fenced(&a.flush().await.unwrap_err()));

    // A reopened engine takes over; now B is fenced, and its acknowledged write is adopted.
    let mut a = open(dir.path(), true).await;
    for i in 10..15_u64 {
        a.ingest_callset(sub(i, subj(0, i as u16))).await.unwrap();
    }
    let err = b.ingest_callset(sub(3, subj(1, 3))).await.unwrap_err();
    assert!(is_fenced(&err), "{err}");
    a.flush().await.unwrap();
    a.gc_unreferenced_objects().await.unwrap();
    drop((a, b));

    let r = open(dir.path(), true).await;
    assert_eq!(ac(&r), 6);
    assert_capsule(&r, 2).await;
    assert!(r.callset(CallsetId(3)).is_none());
}

/// An engine whose bulk imports store each window in an object of its own, and at once.
async fn uploading_each_window(dir: &std::path::Path) -> WarptileEngine {
    let config = EngineConfig {
        pack_limits: PackLimits {
            object_bytes: 1,
            ..PackLimits::default()
        },
        ..cfg(false)
    };
    WarptileEngine::open_local(dir, config).await.unwrap()
}

#[tokio::test]
async fn gc_spares_another_writers_bulk_load_in_progress() {
    let dir = TempDir::new().unwrap();
    let a = open(dir.path(), false).await;
    let mut b = uploading_each_window(dir.path()).await;
    let s = sub(2, subj(1, 1));
    let mut chunk: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>> = BTreeMap::new();
    for (w, f) in derive_callset_facts(&s, 0).unwrap() {
        chunk.entry((SubjectStripeId(1), w)).or_default().push(f);
    }
    let payload = BulkCapsulePayload::from((s.callset_id, s.subject, capsule(2)));
    let meta = BulkCallsetMeta::from(&s);

    let mut session = b
        .begin_bulk_window_ingest([meta.clone()], SexKaryotype::XX)
        .unwrap();
    session
        .compact_and_upload_window_chunk(&mut b, chunk.clone())
        .await
        .unwrap();
    assert_eq!(a.gc_unreferenced_objects().await.unwrap(), 0);
    session
        .finish_with_capsules(&mut b, [payload.clone()])
        .await
        .unwrap();
    assert_eq!(ac(&open(dir.path(), false).await), 1);

    // Even a collector without any grace period cannot make a commit reference deleted objects.
    let dir = TempDir::new().unwrap();
    let mut b = uploading_each_window(dir.path()).await;
    let config = EngineConfig {
        gc_grace: Duration::ZERO,
        ..cfg(false)
    };
    let a = WarptileEngine::open_local(dir.path(), config)
        .await
        .unwrap();
    let mut session = b
        .begin_bulk_window_ingest([meta], SexKaryotype::XX)
        .unwrap();
    session
        .compact_and_upload_window_chunk(&mut b, chunk)
        .await
        .unwrap();
    assert!(a.gc_unreferenced_objects().await.unwrap() > 0);
    let err = session
        .finish_with_capsules(&mut b, [payload])
        .await
        .unwrap_err();
    assert!(err.to_string().contains("disappeared"), "{err}");
    let r = open(dir.path(), false).await;
    assert!(r.callset(CallsetId(2)).is_none());
    assert_eq!(ac(&r), 0);
}

#[tokio::test]
async fn failed_rebase_keeps_the_original_pack() {
    let dir = TempDir::new().unwrap();
    let mut a = open(dir.path(), false).await;
    let mut b = open(dir.path(), false).await;
    // Both annotate the same window, which is a real conflict found after pack 0 was rebound.
    for e in [&mut a, &mut b] {
        e.set_allele_consequence(
            snv(),
            ConsequenceSet::of(&[ConsequenceClass::LossOfFunction]),
        )
        .unwrap();
    }
    for i in 0..64_u64 {
        a.ingest_callset(sub(i, subj(0, i as u16))).await.unwrap();
        b.ingest_callset(sub(1000 + i, subj(1, i as u16)))
            .await
            .unwrap();
    }
    a.flush().await.unwrap();
    let err = b.flush().await.unwrap_err();
    assert!(matches!(err, CoreError::CasConflict { .. }), "{err}");
    for i in 0..64_u64 {
        assert_capsule(&b, 1000 + i).await;
    }
}

#[tokio::test]
async fn rebase_rebinds_colliding_packs_and_keeps_appending() {
    let dir = TempDir::new().unwrap();
    let mut a = open(dir.path(), false).await;
    let mut b = open(dir.path(), false).await;
    for i in 0..70_u64 {
        a.ingest_callset(sub(i, subj(0, i as u16))).await.unwrap();
        b.ingest_callset(sub(1000 + i, subj(1, i as u16)))
            .await
            .unwrap();
    }
    a.flush().await.unwrap();
    b.flush().await.unwrap();
    b.ingest_callset(sub(2000, subj(1, 2000))).await.unwrap();
    b.flush().await.unwrap();
    let r = open(dir.path(), false).await;
    for i in (0..70).chain(1000..1070).chain([2000]) {
        assert_capsule(&b, i).await;
        assert_capsule(&r, i).await;
    }
    assert_eq!((ac(&b), ac(&r)), (141, 141));
}

/// KV whose head pointer can never be updated.
#[derive(Debug)]
struct FailHead(InMemoryCatalogKv);

impl CatalogKvStore for FailHead {
    async fn get(&self, k: &str) -> Result<Option<KvValue>, CoreError> {
        self.0.get(k).await
    }
    async fn exists(&self, k: &str) -> Result<bool, CoreError> {
        self.0.exists(k).await
    }
    async fn put_if_not_exists(&self, k: &str, v: Bytes) -> Result<KvVersion, CoreError> {
        self.0.put_if_not_exists(k, v).await
    }
    async fn compare_and_swap(
        &self,
        k: &str,
        _: &KvVersion,
        _: Bytes,
    ) -> Result<KvVersion, CoreError> {
        self.0.get(k).await?;
        Err(CoreError::Storage("429 rate limited".to_owned()))
    }
    async fn list_prefix(&self, p: &str) -> Result<Vec<String>, CoreError> {
        self.0.list_prefix(p).await
    }
}

#[tokio::test]
async fn commit_succeeds_when_only_the_head_pointer_fails() {
    let m = ManifestManager::new(FailHead(InMemoryCatalogKv::new()), "");
    let s = m
        .bootstrap(ManifestSnapshot::empty(CatalogEpochId(0), 1))
        .await
        .unwrap();
    let next = m.commit(SnapshotSeq(0), s).await.unwrap();
    assert_eq!(next.seq, SnapshotSeq(1));
    assert_eq!(m.latest_seq().await.unwrap(), Some(SnapshotSeq(1)));
}

#[tokio::test]
async fn rebase_merges_settings_and_rejects_contradictions() {
    let policy = QueryPolicy {
        min_ref_band: CallabilityBand::Band3HighPass,
        min_dp: 7,
    };
    let dir = TempDir::new().unwrap();
    let mut a = open(dir.path(), false).await;
    let mut b = open(dir.path(), false).await;
    a.set_contig_ploidy_kind(ContigId(24), ContigPloidyKind::ChrY);
    a.ingest_callset(sub(1, subj(0, 1))).await.unwrap();
    a.flush().await.unwrap();
    b.set_contig_ploidy_kind(ContigId(23), ContigPloidyKind::ChrX);
    b.set_query_policy(policy);
    b.ingest_callset(sub(2, subj(1, 1))).await.unwrap();
    b.flush().await.unwrap();
    let snap = open(dir.path(), false).await.current_snapshot();
    assert_eq!(
        snap.contig_kinds,
        BTreeMap::from([
            (ContigId(23), ContigPloidyKind::ChrX),
            (ContigId(24), ContigPloidyKind::ChrY)
        ])
    );
    assert_eq!(snap.policy, policy);

    a = open(dir.path(), false).await;
    a.set_contig_ploidy_kind(ContigId(25), ContigPloidyKind::ChrX);
    a.flush().await.unwrap();
    b.set_contig_ploidy_kind(ContigId(25), ContigPloidyKind::ChrY);
    let err = b.flush().await.unwrap_err();
    assert!(matches!(err, CoreError::CasConflict { .. }), "{err}");
}

#[tokio::test]
async fn settings_survive_a_crash_after_a_durable_ingest() {
    let policy = QueryPolicy {
        min_ref_band: CallabilityBand::Band3HighPass,
        min_dp: 9,
    };
    let dir = TempDir::new().unwrap();
    let mut e = open(dir.path(), true).await;
    e.set_contig_ploidy_kind(ContigId(23), ContigPloidyKind::ChrX);
    e.set_assay_scope(ModalitySlot::HiFiWgs, AssayScope::FullGenome);
    e.set_query_policy(policy);
    e.ingest_callset(sub(1, subj(0, 1))).await.unwrap();
    drop(e);
    let r = open(dir.path(), true).await;
    let snap = r.staged_snapshot();
    assert!(r.callset(CallsetId(1)).is_some());
    assert_eq!(
        snap.contig_kinds.get(&ContigId(23)),
        Some(&ContigPloidyKind::ChrX)
    );
    assert_eq!(
        snap.assay_scopes.get(&ModalitySlot::HiFiWgs),
        Some(&AssayScope::FullGenome)
    );
    assert_eq!(snap.policy, policy);
}

#[tokio::test]
async fn kv_key_is_never_created_twice_after_pruning() {
    let dir = TempDir::new().unwrap();
    let kv = ObjectStoreCatalogKv::local(dir.path()).unwrap();
    let mut v = kv
        .put_if_not_exists("k", Bytes::from_static(b"1"))
        .await
        .unwrap();
    for _ in 0..4 {
        v = kv
            .compare_and_swap("k", &v, Bytes::from_static(b"2"))
            .await
            .unwrap();
    }
    assert!(kv.exists("k").await.unwrap());
    let again = kv.put_if_not_exists("k", Bytes::from_static(b"3")).await;
    assert!(matches!(
        again,
        Err(CoreError::CasConflict { actual: 5, .. })
    ));

    // Stores written by earlier releases have already lost version 1.
    let first = Path::from("catalog/kvv")
        .join("k")
        .join(format!("v{:020}", 1));
    if kv.store().head(&first).await.is_ok() {
        kv.store().delete(&first).await.unwrap();
    }
    assert!(kv.exists("k").await.unwrap());
    assert!(
        kv.put_if_not_exists("k", Bytes::from_static(b"3"))
            .await
            .is_err()
    );
    assert_eq!(kv.get("k").await.unwrap().unwrap().value.as_ref(), b"2");
}

#[tokio::test]
async fn failed_bulk_commit_registers_nothing() {
    let dir = TempDir::new().unwrap();
    let mut e = open(dir.path(), true).await;
    let (catalog, hidden) = (dir.path().join("catalog"), dir.path().join("hidden"));
    std::fs::rename(&catalog, &hidden).unwrap();
    std::fs::write(&catalog, b"").unwrap();
    let batch = || vec![sub(1, subj(0, 1))];
    assert!(
        e.ingest_bulk_and_compact(batch(), SexKaryotype::XX)
            .await
            .is_err()
    );
    assert!(e.callset(CallsetId(1)).is_none());
    assert_eq!(ac(&e), 0);
    std::fs::remove_file(&catalog).unwrap();
    std::fs::rename(&hidden, &catalog).unwrap();

    e.flush().await.unwrap();
    assert!(open(dir.path(), true).await.callset(CallsetId(1)).is_none());
    let mut e = open(dir.path(), true).await;
    e.ingest_bulk_and_compact(batch(), SexKaryotype::XX)
        .await
        .unwrap();
    let r = open(dir.path(), true).await;
    assert_eq!(
        r.callset(CallsetId(1)).unwrap().status,
        CallsetStatus::Active
    );
    assert_eq!(ac(&r), 1);
    assert_capsule(&r, 1).await;
}

#[tokio::test]
async fn open_bulk_session_blocks_other_mutations() {
    let dir = TempDir::new().unwrap();
    let mut e = open(dir.path(), true).await;
    e.ingest_callset(sub(5, subj(0, 5))).await.unwrap();
    let s = sub(2, subj(0, 2));
    let session = e
        .begin_bulk_window_ingest([BulkCallsetMeta::from(&s)], SexKaryotype::XX)
        .unwrap();
    let err = e.ingest_callset(sub(1, subj(0, 1))).await.unwrap_err();
    assert!(err.to_string().contains("bulk ingest session"), "{err}");
    assert!(e.delete_callset(CallsetId(5)).is_err());
    assert!(e.shred_subject(subj(0, 5)).is_err());
    assert!(e.compact_stripe(SubjectStripeId(0), FORCE).await.is_err());
    // Settings do not touch genotypes, and the CLI registers contigs while it streams.
    e.set_contig_ploidy_kind(ContigId(23), ContigPloidyKind::ChrX);
    drop(session);
    e.ingest_callset(sub(1, subj(0, 1))).await.unwrap();
    assert_eq!(ac(&e), 2);
}

#[tokio::test]
async fn open_existing_never_creates_a_store() {
    let dir = TempDir::new().unwrap();
    let missing = dir.path().join("typo");
    let uri = missing.to_str().unwrap();
    let err = WarptileEngine::open_existing(uri, cfg(true)).await;
    assert!(matches!(err, Err(CoreError::NotFound(_))));
    assert!(!missing.exists());

    let parsed = warptile_catalog::store_uri::StoreUri::parse(uri).unwrap();
    let err = WarptileEngine::open_readonly_uri(&parsed, cfg(true)).await;
    assert!(matches!(err, Err(CoreError::NotFound(_))));
    assert!(!missing.exists());

    let empty = dir.path().join("empty");
    std::fs::create_dir(&empty).unwrap();
    let err = WarptileEngine::open_existing(empty.to_str().unwrap(), cfg(true)).await;
    assert!(matches!(err, Err(CoreError::NotFound(_))));
    assert_eq!(std::fs::read_dir(&empty).unwrap().count(), 0);

    let mut e = open(&missing, true).await;
    e.ingest_callset(sub(1, subj(0, 1))).await.unwrap();
    drop(e);
    let r = WarptileEngine::open_existing(uri, cfg(true)).await.unwrap();
    assert_eq!(ac(&r), 1);
}

#[tokio::test]
async fn folded_wal_segments_are_deleted_after_flush() {
    let dir = TempDir::new().unwrap();
    let mut e = open(dir.path(), true).await;
    for i in 0..10_u64 {
        e.ingest_callset(sub(i, subj(0, i as u16))).await.unwrap();
    }
    let wal = dir.path().join("data/wal");
    assert_eq!(std::fs::read_dir(&wal).unwrap().count(), 10);
    e.compact_stripe(SubjectStripeId(0), FORCE).await.unwrap();
    assert_eq!(e.current_snapshot().wal_segments, []);
    // Folded segments stay on disk for concurrent readers until explicit/graceful cleanup.
    assert_eq!(std::fs::read_dir(&wal).unwrap().count(), 10);
    assert!(e.clean_up_superseded().await.unwrap() >= 10);
    assert!(!wal.exists() || std::fs::read_dir(&wal).unwrap().count() == 0);
    assert_eq!(ac(&open(dir.path(), true).await), 10);
}

/// The pages of a commit have the karyotypes. The log does not repeat them for every later command.
#[tokio::test]
async fn committed_karyotypes_are_not_logged_as_well() {
    for (durable, with_callset) in [(false, false), (false, true), (true, false), (true, true)] {
        let dir = TempDir::new().unwrap();
        let mut e = open(dir.path(), durable).await;
        let people = |n: u16| (0..n).map(|i| subj(u32::from(i % 2), i));
        for subject in people(500) {
            e.register_subject_karyotype(subject, SexKaryotype::XY)
                .unwrap();
        }
        e.flush().await.unwrap();
        assert_eq!(e.current_snapshot().wal_segments, []);
        for subject in people(9) {
            e.register_subject_karyotype(subject, SexKaryotype::XX)
                .unwrap();
        }
        if with_callset {
            // With durable logs this writes a segment first, which has the karyotypes too.
            e.ingest_callset(sub(1, subj(0, 0))).await.unwrap();
        }
        e.flush().await.unwrap();
        assert_eq!(e.current_snapshot().wal_segments.is_empty(), !with_callset);
        drop(e);
        let e = open(dir.path(), durable).await;
        for (subject, n) in people(500).zip(0..) {
            let expected = if n < 9 {
                SexKaryotype::XX
            } else {
                SexKaryotype::XY
            };
            assert_eq!(e.subject_karyotype(subject).unwrap(), expected);
        }
        assert_eq!(ac(&e), u64::from(with_callset));
    }
}
