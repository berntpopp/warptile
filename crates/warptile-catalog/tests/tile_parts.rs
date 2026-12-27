//! Tiles divided into parts by imports: where they appear, that nothing of an erased person stays in
//! any of them, and which releases can read the store.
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

use std::path::Path;

use durability::{ac, assert_capsule, cfg, import, sub, subj};
use erasure::pieces;
use tempfile::TempDir;
use warptile_catalog::tile_parts::TilePartLimits;
use warptile_catalog::{CompactionOptions, WarptileEngine};
use warptile_core::{CallsetId, StorageProfile, SubjectStripeId};

const FORCE: CompactionOptions = CompactionOptions { force: true };
/// Imports of 8, 2 and 1 people, who become a part each.
const BATCHES: [std::ops::Range<u16>; 3] = [0..8, 8..10, 10..11];

async fn open(dir: &Path, profile: StorageProfile) -> WarptileEngine {
    let mut config = cfg(true);
    config.storage_profile = profile;
    config.tile_part_limits = TilePartLimits {
        min_bytes: 0,
        max_parts: 3,
        growth: 2,
    };
    WarptileEngine::open_local(dir, config).await.unwrap()
}

async fn add(e: &mut WarptileEngine, people: std::ops::Range<u16>) {
    let people: Vec<_> = people.map(|n| sub(u64::from(n), subj(0, n))).collect();
    import(e, &people).await.unwrap();
}

fn divided(e: &WarptileEngine) -> u64 {
    e.current_snapshot().counts.divided_tiles
}

/// Every object of the store as `(key, bytes)`.
fn objects(dir: &Path) -> Vec<(String, Vec<u8>)> {
    let mut out = Vec::new();
    let mut dirs = vec![dir.to_owned()];
    while let Some(next) = dirs.pop() {
        for entry in std::fs::read_dir(next).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                dirs.push(path);
            } else {
                out.push((path.display().to_string(), std::fs::read(&path).unwrap()));
            }
        }
    }
    out
}

fn tiles(dir: &Path) -> usize {
    pieces::count_with_suffix(dir, ".wtl")
}

fn has(dir: &Path, text: &[u8]) -> bool {
    let mut objects = objects(dir).into_iter();
    objects.any(|(_, bytes)| bytes.windows(text.len()).any(|w| w == text))
}

#[tokio::test]
async fn an_erased_person_is_in_no_part() {
    for profile in [StorageProfile::ClinicalDual, StorageProfile::BiobankDual] {
        for victim in [3_u16, 9, 10] {
            for reopen in [false, true] {
                let at = format!("{profile:?} {victim} {reopen}");
                let dir = TempDir::new().unwrap();
                let mut e = open(dir.path(), profile).await;
                for batch in BATCHES {
                    add(&mut e, batch).await;
                }
                assert_eq!((divided(&e), ac(&e)), (1, 11), "{at}");
                e.clean_up_superseded().await.unwrap();
                assert_eq!(tiles(dir.path()), 3, "{at}");
                if reopen {
                    drop(e);
                    e = open(dir.path(), profile).await;
                    assert_eq!((divided(&e), ac(&e)), (1, 11), "{at}");
                }
                e.shred_and_scrub_subject(subj(0, victim)).await.unwrap();
                assert_eq!((divided(&e), ac(&e)), (0, 10), "{at}");
                let id = u64::from(victim);
                erasure::assert_erased(&objects(dir.path()), subj(0, victim), id, "XXY");
                assert_eq!(tiles(dir.path()), 1, "{at}");
                for other in (0..11).filter(|&n| n != id) {
                    assert_capsule(&e, other).await;
                }
            }
        }
    }
}

/// A person who is known already may be in any part, so that all become one tile.
#[tokio::test]
async fn only_new_people_get_a_part() {
    let dir = TempDir::new().unwrap();
    let mut e = open(dir.path(), StorageProfile::ClinicalDual).await;
    add(&mut e, 0..8).await;
    add(&mut e, 8..10).await;
    assert_eq!(divided(&e), 1);
    e.delete_callset(CallsetId(1)).unwrap();
    e.flush().await.unwrap();
    // Two people, one of whom had data before.
    let again = [sub(20, subj(0, 1)), sub(21, subj(0, 21))];
    import(&mut e, &again).await.unwrap();
    assert_eq!((divided(&e), ac(&e)), (0, 11));

    add(&mut e, 30..31).await;
    assert_eq!((divided(&e), ac(&e)), (1, 12));
    // Of data in the log nobody knows whose it is without reading it.
    e.ingest_callset(sub(40, subj(0, 40))).await.unwrap();
    add(&mut e, 41..42).await;
    assert_eq!((divided(&e), ac(&e)), (0, 14));
}

/// The log is folded after each person, who is new until person 3 comes again.
#[tokio::test]
async fn new_people_of_the_log_get_a_part() {
    let mut stores = Vec::new();
    for max_parts in [1, 3] {
        let dir = TempDir::new().unwrap();
        let mut e = open(dir.path(), StorageProfile::ClinicalDual).await;
        add(&mut e, 0..8).await;
        drop(e);
        let mut config = cfg(true);
        config.storage_profile = StorageProfile::ClinicalDual;
        config.max_wal_bytes = 1;
        config.tile_part_limits = TilePartLimits {
            min_bytes: 0,
            max_parts,
            growth: 2,
        };
        let mut e = WarptileEngine::open_local(dir.path(), config)
            .await
            .unwrap();
        let mut seen = Vec::new();
        for n in 8..14 {
            e.ingest_callset(sub(u64::from(n), subj(0, n)))
                .await
                .unwrap();
            seen.push((divided(&e), ac(&e)));
        }
        e.flush().await.unwrap();
        stores.push((dir, e, seen));
    }
    let divided_after = |store: usize| stores[store].2.iter().map(|s| s.0).collect::<Vec<_>>();
    assert_eq!(divided_after(0), [0; 6]);
    assert_eq!(divided_after(1), [1; 6]);
    assert_eq!(ac(&stores[0].1), ac(&stores[1].1));

    let (_dir, e, _) = &mut stores[1];
    e.ingest_callset(sub(50, subj(0, 50))).await.unwrap();
    // Person 50 is new, but person 3 is not.
    e.delete_callset(CallsetId(3)).unwrap();
    e.ingest_callset(sub(51, subj(0, 3))).await.unwrap();
    assert_eq!((divided(e), ac(e)), (0, 15));
    e.ingest_callset(sub(52, subj(0, 52))).await.unwrap();
    assert_eq!((divided(e), ac(e)), (1, 16));
    e.compact_stripe(SubjectStripeId(0), FORCE).await.unwrap();
    assert_eq!((divided(e), ac(e)), (0, 16));
}

/// Releases that would read the first part only refuse the store.
#[tokio::test]
async fn older_releases_refuse_a_store_with_parts() {
    let dir = TempDir::new().unwrap();
    let mut e = open(dir.path(), StorageProfile::LocusGt).await;
    let manifest = |e: &WarptileEngine| {
        let bytes = e.current_snapshot().encode().unwrap();
        let counts_them = String::from_utf8_lossy(&bytes).contains("divided");
        (bytes[..8].to_vec(), counts_them)
    };
    let packed = b"WMNF\x08\0\0\0".to_vec();
    add(&mut e, 0..8).await;
    assert_eq!(manifest(&e), (packed.clone(), false));
    add(&mut e, 8..10).await;
    assert_eq!(manifest(&e), (packed.clone(), true));
    assert!(has(dir.path(), &packed));
    let stripe = SubjectStripeId(0);
    e.compact_stripe(stripe, FORCE).await.unwrap();
    assert_eq!((divided(&e), ac(&e)), (0, 10));
    assert_eq!(manifest(&e), (packed, false));
}
