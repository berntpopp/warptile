use std::sync::Arc;
use std::sync::atomic::{AtomicU32, Ordering};

use bytes::Bytes;
use object_store::ObjectStoreExt as _;
use object_store::memory::InMemory;
use object_store::path::Path as ObjPath;
use warptile_core::{CatalogEpochId, SubjectStripeId};

use super::{commit_batch, commit_batch_with_manifest, random_blob_pack_id, stage_shard};
use crate::{CasStrategy, ManifestManager, ManifestSnapshot, ObjectStoreCatalogKv};

#[tokio::test]
async fn parallel_disjoint_shards_commit_atomically_and_reject_overlap() {
    let store: Arc<dyn object_store::ObjectStore> = Arc::new(InMemory::new());
    let p0 = random_blob_pack_id().unwrap();
    let p1 = random_blob_pack_id().unwrap();
    assert_ne!(p0, p1);

    let (r0, r1) = tokio::join!(
        stage_shard(
            &store,
            "wave2_batch",
            "worker_0",
            vec![SubjectStripeId(0), SubjectStripeId(1)],
            vec![p0],
            vec![(
                format!("data/packs/p_{}.blob", p0.0),
                Bytes::from_static(b"pack0")
            )],
            128,
        ),
        stage_shard(
            &store,
            "wave2_batch",
            "worker_1",
            vec![SubjectStripeId(2), SubjectStripeId(3)],
            vec![p1],
            vec![(
                format!("data/packs/p_{}.blob", p1.0),
                Bytes::from_static(b"pack1")
            )],
            256,
        )
    );
    assert!(r0.unwrap().verify_checksum());
    assert!(r1.unwrap().verify_checksum());

    // Missing expected shard is rejected!
    assert!(
        commit_batch(&store, "wave2_batch", &["worker_0", "worker_1", "worker_2"])
            .await
            .is_err()
    );

    let committed = commit_batch(&store, "wave2_batch", &["worker_0", "worker_1"])
        .await
        .unwrap();
    assert_eq!(committed.shard_count, 2);
    assert_eq!(committed.total_stripes, 4);
    assert_eq!(committed.total_callsets, 384);
    assert_eq!(committed.total_objects, 2);

    // Second commit of the same batch is rejected by atomic PutMode::Create CAS.
    assert!(
        commit_batch(&store, "wave2_batch", &["worker_0", "worker_1"])
            .await
            .is_err()
    );

    // Late-arriving shard after commit is rejected!
    assert!(
        stage_shard(
            &store,
            "wave2_batch",
            "worker_late",
            vec![SubjectStripeId(9)],
            vec![random_blob_pack_id().unwrap()],
            vec![],
            1,
        )
        .await
        .is_err()
    );

    // Overlapping stripe batch is rejected cleanly.
    let _ = stage_shard(
        &store,
        "overlap_batch",
        "w_a",
        vec![SubjectStripeId(0)],
        vec![random_blob_pack_id().unwrap()],
        vec![],
        1,
    )
    .await
    .unwrap();
    let _ = stage_shard(
        &store,
        "overlap_batch",
        "w_b",
        vec![SubjectStripeId(0)],
        vec![random_blob_pack_id().unwrap()],
        vec![],
        1,
    )
    .await
    .unwrap();
    assert!(
        commit_batch(&store, "overlap_batch", &["w_a", "w_b"])
            .await
            .is_err()
    );
}

#[tokio::test]
async fn commit_batch_with_manifest_is_idempotent_across_crash_and_concurrent_coordinators() {
    let store: Arc<dyn object_store::ObjectStore> = Arc::new(InMemory::new());
    let kv = ObjectStoreCatalogKv::new(store.clone(), "", CasStrategy::ConditionalUpdate);
    let mgr = ManifestManager::new(kv, "");
    let _ = mgr
        .bootstrap(ManifestSnapshot::empty(CatalogEpochId(0), 1))
        .await
        .unwrap();

    // 1. Stage & commit batch b1, then simulate a crash right before COMMITTED.json was written
    //    by deleting COMMITTED.json, committing an interleaved unrelated batch b2, and retrying b1!
    let _ = stage_shard(
        &store,
        "b1",
        "w0",
        vec![SubjectStripeId(0)],
        vec![random_blob_pack_id().unwrap()],
        vec![],
        10,
    )
    .await
    .unwrap();
    let (r1, seq1) = commit_batch_with_manifest(&store, &mgr, "b1", &["w0"], |snap, rec| {
        snap.counts.active_callsets += rec.total_callsets;
        Ok(())
    })
    .await
    .unwrap();
    assert_eq!(r1.manifest_seq, Some(seq1.0));
    assert_eq!(
        mgr.load_latest()
            .await
            .unwrap()
            .unwrap()
            .counts
            .active_callsets,
        10
    );

    // Simulate crash between manifest CAS and marker write!
    store
        .delete(&ObjPath::from("stage/b1/COMMITTED.json"))
        .await
        .unwrap();

    // Interleaved unrelated batch b2 commits on top of seq1 -> seq2.
    let _ = stage_shard(
        &store,
        "b2",
        "w0",
        vec![SubjectStripeId(1)],
        vec![random_blob_pack_id().unwrap()],
        vec![],
        20,
    )
    .await
    .unwrap();
    let (_, seq2) = commit_batch_with_manifest(&store, &mgr, "b2", &["w0"], |snap, rec| {
        snap.counts.active_callsets += rec.total_callsets;
        Ok(())
    })
    .await
    .unwrap();
    assert_eq!(seq2.0, seq1.0 + 1);
    assert_eq!(
        mgr.load_latest()
            .await
            .unwrap()
            .unwrap()
            .counts
            .active_callsets,
        30
    );

    // Retrying b1 MUST detect its committed snapshot (seq1), skip apply_to_snapshot, restore
    // COMMITTED.json, and leave active_callsets at 30 (NOT 40!).
    let apply_calls = AtomicU32::new(0);
    let (r1_retry, seq1_retry) =
        commit_batch_with_manifest(&store, &mgr, "b1", &["w0"], |snap, rec| {
            apply_calls.fetch_add(1, Ordering::SeqCst);
            snap.counts.active_callsets += rec.total_callsets;
            Ok(())
        })
        .await
        .unwrap();
    assert_eq!(apply_calls.load(Ordering::SeqCst), 0);
    assert_eq!(seq1_retry, seq1);
    assert_eq!(r1_retry.manifest_seq, Some(seq1.0));
    assert!(
        store
            .head(&ObjPath::from("stage/b1/COMMITTED.json"))
            .await
            .is_ok()
    );
    assert_eq!(
        mgr.load_latest()
            .await
            .unwrap()
            .unwrap()
            .counts
            .active_callsets,
        30
    );

    // 2. Two concurrent coordinators racing on the SAME batch b3 must apply it STRICTLY ONCE!
    let _ = stage_shard(
        &store,
        "b3",
        "w0",
        vec![SubjectStripeId(2)],
        vec![random_blob_pack_id().unwrap()],
        vec![],
        7,
    )
    .await
    .unwrap();
    let (res_a, res_b) = tokio::join!(
        commit_batch_with_manifest(&store, &mgr, "b3", &["w0"], |snap, rec| {
            snap.counts.active_callsets += rec.total_callsets;
            Ok(())
        }),
        commit_batch_with_manifest(&store, &mgr, "b3", &["w0"], |snap, rec| {
            snap.counts.active_callsets += rec.total_callsets;
            Ok(())
        })
    );
    assert!(res_a.is_ok() || res_b.is_ok());
    assert_eq!(
        mgr.load_latest()
            .await
            .unwrap()
            .unwrap()
            .counts
            .active_callsets,
        37
    );

    // 3. Forced racing-coordinator interleaving: Coordinator A begins on b4, records ATTEMPT.json
    //    at floor_seq, Coordinator B commits b4 to the manifest WITHOUT writing COMMITTED.json,
    //    and then Coordinator A finishes — A MUST see B's commit and NOT double-apply!
    let _ = stage_shard(
        &store,
        "b4",
        "w0",
        vec![SubjectStripeId(3)],
        vec![random_blob_pack_id().unwrap()],
        vec![],
        5,
    )
    .await
    .unwrap();
    let floor_before_b4 = mgr.load_latest().await.unwrap().unwrap();
    let mut b_snap = floor_before_b4.clone();
    b_snap.counts.active_callsets += 5;
    b_snap.writer_id = "warptile-batch:b4".to_owned();
    let b_committed = mgr.commit(floor_before_b4.seq, b_snap).await.unwrap();
    let attempt_json = format!(
        r#"{{"batch_id":"b4","floor_seq":{}}}"#,
        floor_before_b4.seq.0
    );
    let _ = store
        .put(
            &ObjPath::from("stage/b4/ATTEMPT.json"),
            object_store::PutPayload::from_bytes(Bytes::from(attempt_json)),
        )
        .await
        .unwrap();
    let a_apply_ct = AtomicU32::new(0);
    let (a_rec, a_seq) = commit_batch_with_manifest(&store, &mgr, "b4", &["w0"], |snap, rec| {
        a_apply_ct.fetch_add(1, Ordering::SeqCst);
        snap.counts.active_callsets += rec.total_callsets;
        Ok(())
    })
    .await
    .unwrap();
    assert_eq!(a_apply_ct.load(Ordering::SeqCst), 0);
    assert_eq!(a_seq, b_committed.seq);
    assert_eq!(a_rec.manifest_seq, Some(b_committed.seq.0));
    assert_eq!(
        mgr.load_latest()
            .await
            .unwrap()
            .unwrap()
            .counts
            .active_callsets,
        42
    );

    // 4. Retired-snapshot fail-closed: if b5's committed snapshot is retired before COMMITTED.json
    //    was written, retrying b5 MUST return Err instead of silently double-applying!
    let _ = stage_shard(
        &store,
        "b5",
        "w0",
        vec![SubjectStripeId(4)],
        vec![random_blob_pack_id().unwrap()],
        vec![],
        9,
    )
    .await
    .unwrap();
    let (_, b5_seq) = commit_batch_with_manifest(&store, &mgr, "b5", &["w0"], |snap, rec| {
        snap.counts.active_callsets += rec.total_callsets;
        Ok(())
    })
    .await
    .unwrap();
    store
        .delete(&ObjPath::from("stage/b5/COMMITTED.json"))
        .await
        .unwrap();
    let mut after_b5 = mgr.load_latest().await.unwrap().unwrap();
    after_b5.writer_id = "other-writer".to_owned();
    let _ = mgr.commit(b5_seq, after_b5).await.unwrap();
    mgr.retire(b5_seq).await.unwrap();

    let b5_apply_ct = AtomicU32::new(0);
    let retired_res = commit_batch_with_manifest(&store, &mgr, "b5", &["w0"], |snap, rec| {
        b5_apply_ct.fetch_add(1, Ordering::SeqCst);
        snap.counts.active_callsets += rec.total_callsets;
        Ok(())
    })
    .await;
    assert!(
        retired_res.is_err(),
        "retry must fail closed when a snapshot in (floor_seq+1)..=base.seq is retired"
    );
    assert_eq!(b5_apply_ct.load(Ordering::SeqCst), 0);
    assert_eq!(
        mgr.load_latest()
            .await
            .unwrap()
            .unwrap()
            .counts
            .active_callsets,
        51
    );

    // 5. V9 2-level directory compatibility: pointer changes made by apply_to_snapshot MUST be
    //    synced into the V9 directory shards (never silently dropped by ManifestSnapshot::encode).
    let v9_store: Arc<dyn object_store::ObjectStore> = Arc::new(InMemory::new());
    let v9_kv = ObjectStoreCatalogKv::new(v9_store.clone(), "", CasStrategy::ConditionalUpdate);
    let v9_mgr = ManifestManager::new(v9_kv, "catalog");
    let mut v9_boot = ManifestSnapshot::empty(CatalogEpochId(1), 1_700_000_000_000);
    let v9_dir = crate::manifest_directory::PagedCatalogDirectory::from_flat_pointers(
        &v9_mgr,
        &v9_boot.partitions,
    )
    .await
    .unwrap();
    v9_boot.directory = Some(Box::new(v9_dir.into_root()));
    v9_mgr.bootstrap(v9_boot).await.unwrap();

    let pack_id = random_blob_pack_id().unwrap();
    let _ = stage_shard(
        &v9_store,
        "v9b1",
        "w0",
        vec![SubjectStripeId(0)],
        vec![pack_id],
        vec![],
        3,
    )
    .await
    .unwrap();
    let (_, v9_seq) = commit_batch_with_manifest(&v9_store, &v9_mgr, "v9b1", &["w0"], |s, rec| {
        s.counts.active_callsets += rec.total_callsets;
        s.partitions
            .pack
            .insert(pack_id.0, "packs/v9-test.kv".to_owned());
        Ok(())
    })
    .await
    .unwrap();
    let loaded_v9 = v9_mgr.load(v9_seq).await.unwrap();
    assert!(loaded_v9.directory.is_some());
    assert!(loaded_v9.partitions.pack.is_empty());
    let resolved_v9 = crate::engine_recover::resolve_snapshot_pointers(&v9_mgr, &loaded_v9)
        .await
        .unwrap();
    assert_eq!(
        resolved_v9.pack.get(&pack_id.0).map(String::as_str),
        Some("packs/v9-test.kv")
    );
}
