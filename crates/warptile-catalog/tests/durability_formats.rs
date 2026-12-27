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

fn files_below(dir: &FsPath, out: &mut Vec<std::path::PathBuf>) {
    for entry in std::fs::read_dir(dir).unwrap() {
        let path = entry.unwrap().path();
        if path.is_dir() {
            files_below(&path, out);
        } else {
            out.push(path);
        }
    }
}

/// Magic bytes of the newest manifest and of every WAL segment.
fn magics(dir: &FsPath) -> (Vec<u8>, Vec<Vec<u8>>) {
    let mut paths = Vec::new();
    files_below(dir, &mut paths);
    paths.sort();
    let heads = paths.iter().filter_map(|p| {
        let raw = std::fs::read(p).unwrap();
        // The catalog stores a header of its own before the manifest.
        let magics = raw.get(..64.min(raw.len()))?.windows(8);
        magics
            .filter(|w| w.starts_with(b"WMNF") || w.starts_with(b"WWAL"))
            .map(<[u8]>::to_vec)
            .next()
    });
    let (manifests, rest): (Vec<_>, Vec<_>) = heads.partition(|m| m.starts_with(b"WMNF"));
    let wal = rest.into_iter().filter(|m| m.starts_with(b"WWAL"));
    (manifests.last().cloned().unwrap_or_default(), wal.collect())
}

/// The index of the subjects makes a manifest version 5, and packed tiles version 7. A log segment gets a version that older
/// releases refuse only if they would misread it.
#[tokio::test]
async fn stores_with_kept_callsets_have_their_own_version() {
    let dir = TempDir::new().unwrap();
    let mut e = open(dir.path(), true).await;
    e.ingest_callset(sub(1, subj(0, 1))).await.unwrap();
    e.flush().await.unwrap();
    let (manifest, wal) = magics(dir.path());
    assert_eq!(manifest, b"WMNF\x05\0\0\0");
    assert_eq!(wal, [b"WWAL\x02\0\0\0"]);

    e.keep_callset(&sub(2, subj(0, 1))).await.unwrap();
    e.flush().await.unwrap();
    let (manifest, wal) = magics(dir.path());
    assert_eq!(manifest, b"WMNF\x05\0\0\0");
    assert!(wal.contains(&b"WWAL\x03\0\0\0".to_vec()));
    assert_eq!(e.inspect_summary().set_aside_callsets, 1);

    // Without such a callset and with a folded log, the segments are back at version 2.
    e.purge_callset(warptile_core::CallsetId(2)).await.unwrap();
    let (manifest, wal) = magics(dir.path());
    assert_eq!(manifest, b"WMNF\x07\0\0\0");
    assert!(wal.iter().all(|m| m == b"WWAL\x02\0\0\0"), "{wal:?}");
    assert_eq!(ac(&open(dir.path(), true).await), 1);
}
