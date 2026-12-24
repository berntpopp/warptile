//! On-disk compatibility and size: a store written by release `d524428` (manifest and WAL
//! version 1) must open with everything it acknowledged, and WAL segments must stay compact.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

mod durability;

use std::collections::BTreeMap;
use std::path::Path as FsPath;

use durability::{ac, assert_capsule, open, sub, subj};
use tempfile::TempDir;
use warptile_catalog::memwal::decode_segment;
use warptile_catalog::{CompactionOptions, MAGIC_WAL_V2};
use warptile_core::{ContigId, ContigPloidyKind, SexKaryotype, SubjectStripeId};

/// Files of a store on which `d524428` ran, with durable WAL: karyotype of subject `(0, 2)` and
/// contig 23 set, callsets 0-2 ingested, flush, compaction of stripe 0, callsets 3-69 ingested,
/// crash. Pack 1 was sealed by callset 66 without a trace in the WAL. Zstd of JSON `{path: bytes}`.
const STORE_D524428: &[u8] = include_bytes!("fixtures/store_d524428.json.zst");

fn unpack(dir: &FsPath) {
    let json = zstd::stream::decode_all(STORE_D524428).unwrap();
    let files: BTreeMap<String, Vec<u8>> = serde_json::from_slice(&json).unwrap();
    for (key, bytes) in files {
        let path = dir.join(key);
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(path, bytes).unwrap();
    }
}

#[tokio::test]
async fn version_1_store_opens_with_every_acknowledged_write() {
    let dir = TempDir::new().unwrap();
    unpack(dir.path());
    let mut e = open(dir.path(), true).await;
    for pass in 0..3 {
        assert_eq!(ac(&e), 70 + pass);
        for id in 0..70 {
            assert_capsule(&e, id).await;
        }
        assert_eq!(e.subject_karyotype(subj(0, 2)), SexKaryotype::XX);
        assert_eq!(
            e.staged_snapshot().contig_kinds.get(&ContigId(23)),
            Some(&ContigPloidyKind::ChrX)
        );
        // Write on, once on the replayed tail and once on the upgraded, compacted store.
        let next = 100 + pass;
        e.ingest_callset(sub(next, subj(1, u16::try_from(next).unwrap())))
            .await
            .unwrap();
        assert_capsule(&e, next).await;
        if pass == 1 {
            for stripe in [0, 1] {
                e.compact_stripe(SubjectStripeId(stripe), CompactionOptions { force: true })
                    .await
                    .unwrap();
            }
        }
        drop(e);
        e = open(dir.path(), true).await;
    }
}

#[tokio::test]
async fn wal_segment_stores_capsules_as_bytes() {
    let dir = TempDir::new().unwrap();
    let mut e = open(dir.path(), true).await;
    let mut callset = sub(1, subj(0, 1));
    let mut rng = fastrand::Rng::with_seed(7);
    callset.capsule_bytes = std::iter::repeat_with(|| rng.u8(..))
        .take(100_000)
        .collect();
    let capsule = callset.capsule_bytes.clone();
    e.ingest_callset(callset).await.unwrap();
    let segment = std::fs::read_dir(dir.path().join("data/wal"))
        .unwrap()
        .next()
        .unwrap()
        .unwrap();
    let raw = std::fs::read(segment.path()).unwrap();
    assert!(raw.starts_with(&MAGIC_WAL_V2));
    // The rest of the entry takes about 1 kB; a capsule written as JSON would take over 300 kB.
    assert!(raw.len() < 110_000, "{} bytes for 100 kB", raw.len());
    assert_eq!(decode_segment(&raw).unwrap().0, 0, "first segment");
    drop(e);
    let e = open(dir.path(), true).await;
    let got = e
        .read_callset_capsule(warptile_core::CallsetId(1))
        .await
        .unwrap();
    assert_eq!(got.as_ref(), capsule);
}
