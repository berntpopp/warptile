//! Deleting outdated files while other engines have the store open.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use crate::durability;

use std::path::Path;
use std::time::Duration;

use durability::{ac, cfg, open, sub, subj};
use warptile_catalog::{
    CleanupScope, CompactionOptions, EngineConfig, ManifestManager, ObjectStoreCatalogKv,
    WarptileEngine,
};
use warptile_core::{CallsetId, CoreError, SnapshotSeq, SubjectStripeId};

const ALL: CleanupScope = CleanupScope {
    exclusive: true,
    dry_run: false,
};
const WITH_READERS: CleanupScope = CleanupScope {
    exclusive: false,
    dry_run: false,
};

fn files_below(root: &Path) -> usize {
    let entries = std::fs::read_dir(root).unwrap().map(|e| e.unwrap());
    entries
        .map(|e| {
            if e.file_type().unwrap().is_dir() {
                files_below(&e.path())
            } else {
                1
            }
        })
        .sum()
}

/// Directories below `root` without anything in them.
fn empty_directories(root: &Path) -> usize {
    let entries: Vec<_> = std::fs::read_dir(root)
        .unwrap()
        .map(|e| e.unwrap().path())
        .collect();
    let below: usize = entries
        .iter()
        .filter(|p| p.is_dir())
        .map(|p| empty_directories(p))
        .sum();
    below + usize::from(entries.is_empty())
}

async fn compact(engine: &mut WarptileEngine) {
    let force = CompactionOptions { force: true };
    engine
        .compact_stripe(SubjectStripeId(0), force)
        .await
        .unwrap()
        .unwrap();
}

/// A store with three callsets and `generations` compactions.
async fn store_with(root: &Path, generations: usize) -> WarptileEngine {
    let mut engine = open(root, true).await;
    for id in 0..3 {
        let callset = sub(id, subj(0, id as u16));
        engine.ingest_callset(callset).await.unwrap();
    }
    for _ in 0..generations {
        compact(&mut engine).await;
    }
    engine
}

#[tokio::test]
async fn a_cleaned_store_is_as_small_as_a_new_one() {
    let (old, new) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
    drop(store_with(new.path(), 1).await);
    let reference = open(new.path(), true).await;
    reference.clean_up(ALL).await.unwrap();

    drop(store_with(old.path(), 20).await);
    let engine = open(old.path(), true).await;
    let planned = engine
        .clean_up(CleanupScope {
            dry_run: true,
            ..ALL
        })
        .await
        .unwrap();
    let bloated = files_below(old.path());
    let head = old.path().join("catalog/kvv/k6d616e6966657374/k68656164");
    assert_eq!(
        planned.live.files + planned.total().files,
        bloated as u64 - files_below(&head) as u64,
        "every file but the head pointer is counted"
    );
    assert_eq!(engine.clean_up(ALL).await.unwrap(), planned);
    for kind in ["tiles", "pages", "snapshots"] {
        assert!(planned.removed[kind].files >= 19, "{kind}: {planned:?}");
    }
    let snapshots = old.path().join("catalog/kvv/k6d616e6966657374");
    let of_new = new.path().join("catalog/kvv/k6d616e6966657374");
    assert_eq!(
        files_below(old.path()) - files_below(&snapshots),
        files_below(new.path()) - files_below(&of_new)
    );
    assert_eq!(empty_directories(old.path()), 0);
    assert_eq!(ac(&open(old.path(), true).await), 3);
}

#[tokio::test]
async fn own_files_go_without_a_listing() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = store_with(dir.path(), 5).await;
    assert!(engine.clean_up_superseded().await.unwrap() > 0);
    let left = engine.clean_up(ALL).await.unwrap();
    assert_eq!(left.total().files, 0, "{left:?}");
    compact(&mut engine).await;
    engine.clean_up_superseded().await.unwrap();
    assert_eq!(ac(&open(dir.path(), true).await), 3);
}

/// What a reader opened stays for a day, and goes afterwards.
#[tokio::test]
async fn readers_keep_the_files_of_their_snapshot() {
    let dir = tempfile::tempdir().unwrap();
    let mut writer = store_with(dir.path(), 1).await;
    let reader = open(dir.path(), true).await;
    writer.delete_callset(CallsetId(0)).unwrap();
    compact(&mut writer).await;

    let report = writer.clean_up(WITH_READERS).await.unwrap();
    assert_eq!(report.total().files, 0, "{report:?}");
    assert!(report.waiting.files > 0);
    // The reader loads tiles on its first query only.
    assert_eq!((ac(&reader), ac(&writer)), (3, 2));

    let late = open(dir.path(), true).await;
    compact(&mut writer).await;
    drop(writer);
    tokio::time::sleep(Duration::from_millis(20)).await;
    let config = EngineConfig {
        gc_grace: Duration::from_millis(1),
        ..cfg(true)
    };
    let cleaner = WarptileEngine::open_local(dir.path(), config)
        .await
        .unwrap();
    let report = cleaner.clean_up(WITH_READERS).await.unwrap();
    assert_eq!(report.waiting.files, 0, "{report:?}");
    // It cannot answer any more, and says so instead of counting what is left.
    let query = warptile_catalog::LocusQuery::at(
        durability::CHR1,
        durability::POS,
        warptile_core::VariantClass::Snv,
    );
    let error = late.query_locus_an(&query).unwrap_err().to_string();
    assert!(error.contains("cleaned up the store"), "{error}");
    assert_eq!(ac(&cleaner), 2);
}

/// A writer that was fenced off must notice it although the snapshots after its own were cleaned.
#[tokio::test]
async fn an_old_writer_stays_fenced_off() {
    let dir = tempfile::tempdir().unwrap();
    let mut old = store_with(dir.path(), 0).await;
    let mut new = open(dir.path(), true).await;
    let callset = |id: u64| sub(id, subj(0, id as u16));
    new.ingest_callset(callset(10)).await.unwrap();
    for _ in 0..3 {
        compact(&mut new).await;
    }
    new.clean_up(ALL).await.unwrap();
    let error = old.ingest_callset(callset(11)).await.unwrap_err();
    assert!(error.to_string().contains("fenced off"), "{error}");
    assert_eq!(ac(&open(dir.path(), true).await), 4);

    let kv = ObjectStoreCatalogKv::local_existing(dir.path()).unwrap();
    let manifests = ManifestManager::new(kv, "");
    let error = manifests.load(SnapshotSeq(0)).await.unwrap_err();
    assert!(matches!(error, CoreError::NotFound(_)), "{error}");
    let latest = manifests.latest_seq().await.unwrap().unwrap();
    assert_eq!(manifests.load(latest).await.unwrap().seq, latest);
}

/// An older state that comes back gets catalog pages of its own, since the former ones may go.
#[tokio::test]
async fn pages_of_outdated_snapshots_are_not_used_again() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = open(dir.path(), true).await;
    let (first, second) = (sub(1, subj(0, 1)), sub(2, subj(0, 1)));
    engine.ingest_callset(first.clone()).await.unwrap();
    engine.keep_callset(&second).await.unwrap();
    engine.flush().await.unwrap();
    let page = |e: &WarptileEngine| {
        e.current_snapshot()
            .partitions
            .callsets
            .values()
            .next()
            .cloned()
    };
    let before = page(&engine).unwrap();
    for callset in [&second, &first] {
        engine.use_callset(callset).await.unwrap();
        engine.flush().await.unwrap();
    }
    let after = page(&engine).unwrap();
    assert_ne!(before, after);
    assert_eq!(before[..60], after[..60]);
    engine.clean_up_superseded().await.unwrap();
    assert_eq!(ac(&open(dir.path(), true).await), 1);
}

#[tokio::test]
async fn gc_honors_gc_grace_for_superseded_and_old_generation_objects() {
    let dir = tempfile::tempdir().unwrap();
    let mut writer = store_with(dir.path(), 1).await;
    let reader = open(dir.path(), true).await;
    writer.delete_callset(CallsetId(0)).unwrap();
    compact(&mut writer).await;

    // Default 24h grace must spare superseded and old-generation objects for live readers.
    assert_eq!(writer.gc_unreferenced_objects().await.unwrap(), 0);
    assert_eq!((ac(&reader), ac(&writer)), (3, 2));

    // Zero grace deletes them immediately.
    let zero_cfg = EngineConfig {
        gc_grace: Duration::ZERO,
        ..cfg(true)
    };
    let cleaner = WarptileEngine::open_local(dir.path(), zero_cfg)
        .await
        .unwrap();
    assert!(cleaner.gc_unreferenced_objects().await.unwrap() > 0);
}

#[tokio::test]
async fn gc_protects_recently_superseded_old_tiles_by_snapshot_time() {
    let dir = tempfile::tempdir().unwrap();
    let mut writer = store_with(dir.path(), 1).await;

    // Backdate every existing tile file to 48 hours ago (older than the 24h default gc_grace).
    let old_time = std::time::SystemTime::now()
        .checked_sub(Duration::from_hours(48))
        .unwrap();
    let mut stack = vec![dir.path().join("data/tiles")];
    let mut backdated = 0usize;
    while let Some(path) = stack.pop() {
        for entry in std::fs::read_dir(&path).unwrap() {
            let entry = entry.unwrap();
            if entry.file_type().unwrap().is_dir() {
                stack.push(entry.path());
            } else {
                let file = std::fs::OpenOptions::new()
                    .write(true)
                    .open(entry.path())
                    .unwrap();
                file.set_modified(old_time).unwrap();
                backdated += 1;
            }
        }
    }
    assert!(backdated > 0, "expected at least one tile file to backdate");

    // Reader opens the snapshot referencing the 48-hour-old tile, then writer replaces it now.
    let reader = open(dir.path(), true).await;
    writer.delete_callset(CallsetId(0)).unwrap();
    compact(&mut writer).await;

    // Grace period must protect the replaced tile based on replacement snapshot time, not file mtime.
    assert_eq!(writer.gc_unreferenced_objects().await.unwrap(), 0);
    assert_eq!((ac(&reader), ac(&writer)), (3, 2));

    let zero_cfg = EngineConfig {
        gc_grace: Duration::ZERO,
        ..cfg(true)
    };
    let cleaner = WarptileEngine::open_local(dir.path(), zero_cfg)
        .await
        .unwrap();
    assert!(cleaner.gc_unreferenced_objects().await.unwrap() > 0);
}

#[tokio::test]
async fn commit_defers_folded_wal_deletion_until_cleanup() {
    let dir = tempfile::tempdir().unwrap();
    let mut writer = store_with(dir.path(), 0).await;
    let wal_dir = dir.path().join("data/wal");
    let before = files_below(&wal_dir);
    assert!(before > 0, "durable_wal ingest must create WAL segments");

    // Compacting folds the WAL segments, but commit must not delete them eagerly.
    compact(&mut writer).await;
    assert_eq!(files_below(&wal_dir), before);

    // Explicit exclusive cleanup removes the superseded folded segments.
    assert!(writer.clean_up_superseded().await.unwrap() > 0);
    assert!(!wal_dir.exists() || files_below(&wal_dir) == 0);
}

#[tokio::test]
async fn non_exclusive_cleanup_preserves_empty_directories() {
    let dir = tempfile::tempdir().unwrap();
    let writer = store_with(dir.path(), 1).await;
    let empty_dir = dir.path().join("data/tiles/empty_sub");
    std::fs::create_dir_all(&empty_dir).unwrap();

    writer.clean_up(WITH_READERS).await.unwrap();
    assert!(
        empty_dir.exists(),
        "non-exclusive cleanup must not remove empty directories"
    );

    writer.clean_up(ALL).await.unwrap();
    assert!(
        !empty_dir.exists(),
        "exclusive cleanup should remove empty directories"
    );
}
