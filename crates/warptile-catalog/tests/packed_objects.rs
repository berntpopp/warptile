//! Objects that hold the tiles of many windows: how many there are, that small changes leave them
//! alone, and when and how they are replaced.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

mod durability;
#[path = "durability/erasure.rs"]
mod erasure;

use std::collections::BTreeMap;
use std::ops::Range;
use std::path::Path;

use durability::{CHR1, cfg, import, sub, subj};
use erasure::pieces;
use tempfile::TempDir;
use warptile_catalog::{
    CallsetSubmission, CompactionOptions, LocusQuery, PackLimits, WarptileEngine, WindowSummary,
};
use warptile_core::{
    AllelePayload, AlleleUid, CallsetId, CoordSystemDigest, LocusAnchor, StorageProfile,
    SubjectStripeId, VariantClass, WindowId,
};

/// More than one page of tiles has.
const WINDOWS: u32 = 300;
const WINDOW_BP: u32 = 1 << 16;

fn site(window: u32) -> (LocusAnchor, AlleleUid) {
    let anchor = LocusAnchor::Linear {
        contig: CHR1,
        pos_0based: window * WINDOW_BP + 77,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: b"C".to_vec(),
    };
    let genome = CoordSystemDigest::from_descriptor("GRCh38-durability");
    let uid = AlleleUid::compute(genome, &anchor, &payload);
    (anchor, uid)
}

/// Callset `id` of person `id` of stripe 0: `0/1` once in each of `windows`.
fn wide(id: u64, windows: Range<u32>) -> CallsetSubmission {
    let mut out = sub(id, subj(0, id as u16));
    let record = out.records[0].clone();
    let records = windows.map(|window| {
        let mut record = record.clone();
        (record.anchor, record.allele_uid) = site(window);
        record
    });
    out.records = records.collect();
    out
}

async fn open(dir: &Path, limits: PackLimits) -> WarptileEngine {
    let mut config = cfg(true);
    config.pack_limits = limits;
    config.storage_profile = StorageProfile::ClinicalDual;
    WarptileEngine::open_local(dir, config).await.unwrap()
}

async fn refresh(e: &mut WarptileEngine) -> u64 {
    let listed = |window: WindowId| vec![site(window.window_idx).1];
    e.refresh_window_summaries(&listed).await.unwrap()
}

/// The number of carriers in each window.
fn carriers(e: &WarptileEngine) -> Vec<u64> {
    let ac = |window: u32| {
        let (_, uid) = site(window);
        let query = LocusQuery::at(CHR1, window * WINDOW_BP + 77, VariantClass::Snv);
        e.query_locus_an(&query.with_allele(uid)).unwrap().ac
    };
    (0..WINDOWS).map(ac).collect()
}

fn summaries(e: &WarptileEngine) -> Vec<Option<WindowSummary>> {
    let summary = |window_idx| {
        let window = WindowId {
            contig: CHR1,
            window_idx,
        };
        e.window_summary(window, VariantClass::Snv).unwrap()
    };
    (0..WINDOWS).map(summary).collect()
}

fn files(dir: &Path, below: &str) -> Vec<(String, u64)> {
    let mut out = Vec::new();
    let mut dirs = vec![dir.join(below)];
    while let Some(next) = dirs.pop() {
        for entry in std::fs::read_dir(next).into_iter().flatten() {
            let entry = entry.unwrap();
            if entry.path().is_dir() {
                dirs.push(entry.path());
            } else {
                let path = entry.path().strip_prefix(dir).unwrap().to_owned();
                out.push((path.display().to_string(), entry.metadata().unwrap().len()));
            }
        }
    }
    out.sort();
    out
}

/// Bytes of each packed object that the catalog refers to.
fn used(e: &WarptileEngine) -> BTreeMap<String, u64> {
    let mut out = BTreeMap::new();
    let mut add = |key: &str| {
        let (object, range) = key.split_once('#').expect("a piece");
        let length: u64 = range.split('-').nth(1).unwrap().parse().unwrap();
        *out.entry(object.to_owned()).or_default() += length;
    };
    for tile in e
        .partitions()
        .super_tiles
        .values()
        .flat_map(|t| t.stripes.values())
    {
        add(&tile.object_key);
        tile.aux_column_key.iter().for_each(|key| add(key));
        for part in &tile.parts {
            add(&part.object_key);
            part.aux_column_key.iter().for_each(|key| add(key));
        }
        tile.window_summary.iter().for_each(|s| add(&s.object_key));
    }
    out
}

/// Asserts that `below` holds nothing but data that is in use.
fn assert_no_gaps(e: &WarptileEngine, dir: &Path) {
    let found = files(dir, "data").into_iter();
    let packed = found.filter(|(name, _)| {
        let extension = Path::new(name).extension().and_then(|e| e.to_str());
        matches!(extension, Some("wtls" | "wsums"))
    });
    assert_eq!(packed.collect::<BTreeMap<_, _>>(), used(e));
}

#[tokio::test]
async fn an_import_writes_a_few_objects_and_pages() {
    let dir = TempDir::new().unwrap();
    let mut e = open(dir.path(), PackLimits::default()).await;
    import(&mut e, &[wide(1, 0..WINDOWS)]).await.unwrap();
    assert_eq!(refresh(&mut e).await, u64::from(WINDOWS));
    let all = files(dir.path(), "");
    assert!(all.len() < 60, "{}: {all:#?}", all.len());
    let tiles = files(dir.path(), "data/tiles");
    assert_eq!(tiles.len(), 1, "{tiles:?}");
    assert_eq!(files(dir.path(), "data/summaries").len(), 1);
    assert_eq!(
        pieces::count_with_suffix(dir.path(), ".wtl"),
        WINDOWS as usize
    );
    let expected = vec![1; WINDOWS as usize];
    assert_eq!(carriers(&e), expected);
    drop(e);
    let e = open(dir.path(), PackLimits::default()).await;
    assert_eq!(carriers(&e), expected);
    let of_loci = e.tile_cache().store_requests();
    assert!(summaries(&e).iter().all(Option::is_some));
    let of_pass = e.tile_cache().store_requests() - of_loci;
    assert!(of_pass < 10, "{of_pass} requests for the summaries");
    assert_no_gaps(&e, dir.path());
}

#[tokio::test]
async fn objects_that_are_mostly_unused_are_replaced() {
    let dir = TempDir::new().unwrap();
    let mut e = open(dir.path(), PackLimits::default()).await;
    import(&mut e, &[wide(1, 0..WINDOWS)]).await.unwrap();
    refresh(&mut e).await;
    let first = files(dir.path(), "data/tiles");

    // A change of a few windows leaves the large object alone.
    import(&mut e, &[wide(2, 10..12)]).await.unwrap();
    refresh(&mut e).await;
    assert_eq!(e.repack().await.unwrap(), 0);
    e.clean_up_superseded().await.unwrap();
    let tiles = files(dir.path(), "data/tiles");
    assert_eq!(tiles.len(), 2, "{tiles:?}");
    let small = tiles.iter().find(|t| !first.contains(t)).unwrap();
    assert!(small.1 * 50 < first[0].1, "{tiles:?}");

    // With a change of most windows, the rest moves.
    import(&mut e, &[wide(3, 0..200)]).await.unwrap();
    refresh(&mut e).await;
    let before = (carriers(&e), summaries(&e));
    assert_eq!(before.0[..13], [2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 2]);
    assert!(before.1.iter().all(Option::is_some));
    let copied = e.repack().await.unwrap();
    assert!(copied > 0 && copied < first[0].1 / 2, "{copied} {first:?}");
    assert_eq!(e.repack().await.unwrap(), 0);
    for reopen in [false, true] {
        if reopen {
            drop(e);
            e = open(dir.path(), PackLimits::default()).await;
        }
        assert_eq!((carriers(&e), summaries(&e)), before);
        assert_eq!(refresh(&mut e).await, 0, "summaries are still valid");
        e.clean_up_superseded().await.unwrap();
        assert!(!files(dir.path(), "data/tiles").contains(&first[0]));
    }
}

#[tokio::test]
async fn many_small_objects_become_one() {
    let dir = TempDir::new().unwrap();
    let limits = PackLimits {
        min_used_percent: 0,
        max_small: 5,
        ..PackLimits::default()
    };
    let mut e = open(dir.path(), limits).await;
    for id in 0..5 {
        let first = id as u32 * 20;
        import(&mut e, &[wide(id, first..first + 20)])
            .await
            .unwrap();
        assert_eq!(e.repack().await.unwrap(), 0);
    }
    import(&mut e, &[wide(5, 100..120)]).await.unwrap();
    let before = carriers(&e);
    assert!(e.repack().await.unwrap() > 0);
    e.clean_up_superseded().await.unwrap();
    assert_eq!(files(dir.path(), "data/tiles").len(), 1);
    assert_eq!(carriers(&e), before);
    assert_no_gaps(&e, dir.path());
}

/// An erasure must also remove what earlier changes left in objects that are still in use.
#[tokio::test]
async fn an_erasure_leaves_nothing_between_the_tiles_of_others() {
    for reopen in [false, true] {
        let dir = TempDir::new().unwrap();
        let mut e = open(dir.path(), PackLimits::default()).await;
        let people = [wide(1, 0..WINDOWS), wide(2, 0..3)];
        import(&mut e, &people).await.unwrap();
        import(&mut e, &[wide(3, 1..40)]).await.unwrap();
        refresh(&mut e).await;
        // Person 2 is in no current tile any more, but in the first object.
        e.delete_callset(CallsetId(2)).unwrap();
        let force = CompactionOptions { force: true };
        e.compact_stripe(SubjectStripeId(0), force).await.unwrap();
        if reopen {
            drop(e);
            e = open(dir.path(), PackLimits::default()).await;
        }
        e.shred_and_scrub_subject(subj(0, 2)).await.unwrap();
        assert_no_gaps(&e, dir.path());
        let all: Vec<_> = files(dir.path(), "")
            .into_iter()
            .map(|(name, _)| {
                let bytes = std::fs::read(dir.path().join(&name)).unwrap();
                (name, bytes)
            })
            .collect();
        erasure::assert_erased(&all, subj(0, 2), 2, "XXY");
        let mut expected = vec![1; WINDOWS as usize];
        expected[1..40].fill(2);
        assert_eq!(carriers(&e), expected);
    }
}

/// Both engines change windows of the same page of the catalog.
#[tokio::test]
async fn engines_that_change_other_windows_keep_the_changes_of_both() {
    let dir = TempDir::new().unwrap();
    let mut a = open(dir.path(), PackLimits::default()).await;
    import(&mut a, &[wide(1, 0..WINDOWS)]).await.unwrap();
    let mut b = open(dir.path(), PackLimits::default()).await;
    import(&mut a, &[wide(2, 0..100)]).await.unwrap();
    let changed = import(&mut b, &[wide(3, 150..200)]).await;
    if changed.is_err() {
        b = open(dir.path(), PackLimits::default()).await;
        import(&mut b, &[wide(3, 150..200)]).await.unwrap();
    }
    let mut expected = vec![1; WINDOWS as usize];
    expected[..100].fill(2);
    expected[150..200].fill(2);
    assert_eq!(carriers(&b), expected);
    let c = open(dir.path(), PackLimits::default()).await;
    assert_eq!(carriers(&c), expected);
}

/// The summary of a window is kept by the tile of one stripe, and is dropped when another changes.
#[tokio::test]
async fn a_commit_upon_that_of_another_engine_drops_outdated_summaries() {
    let of_stripe = |stripe: u32, id: u64, windows: Range<u32>| {
        let mut out = wide(id, windows);
        out.subject = subj(stripe, id as u16);
        out
    };
    // Only engines without a log commit upon each other.
    let open = |dir: &Path| {
        let dir = dir.to_owned();
        async move { WarptileEngine::open_local(&dir, cfg(false)).await.unwrap() }
    };
    let dir = TempDir::new().unwrap();
    let mut a = open(dir.path()).await;
    let people = [of_stripe(0, 1, 0..20), of_stripe(1, 2, 0..20)];
    import(&mut a, &people).await.unwrap();
    assert_eq!(refresh(&mut a).await, 20);
    let mut b = open(dir.path()).await;
    import(&mut a, &[of_stripe(2, 3, 15..20)]).await.unwrap();
    import(&mut b, &[of_stripe(1, 4, 0..5)]).await.unwrap();

    let c = open(dir.path()).await;
    let mut expected = [2; 20];
    expected[..5].fill(3);
    expected[15..].fill(3);
    assert_eq!(carriers(&c)[..20], expected);
    for (engine, name) in [(&b, "b"), (&c, "c")] {
        let tiles = engine.partitions().super_tiles.iter();
        let summarized: Vec<u32> = tiles
            .filter(|(_, tile)| tile.stripes.values().any(|t| t.window_summary.is_some()))
            .map(|(id, _)| id.window.window_idx)
            .collect();
        assert_eq!(summarized, (5..15).collect::<Vec<_>>(), "{name}");
    }
}
