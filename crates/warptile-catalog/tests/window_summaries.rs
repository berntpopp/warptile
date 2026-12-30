//! When a stored window summary is used, when it is not, and that erasure removes it. Equality with
//! the genotypes after random operations is checked by `differential_oracle.rs`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use crate::durability;

use std::path::Path as FsPath;

use durability::{CHR1, open, sub, subj};
use tempfile::TempDir;
use warptile_catalog::{CompactionOptions, ModalityQcState, QueryPolicy, WarptileEngine};
use warptile_core::{
    AssayScope, CallsetId, ContigPloidyKind, CoreError, ModalitySlot, SexKaryotype,
    SubjectStripeId, VariantClass, WindowId,
};

const FORCE: CompactionOptions = CompactionOptions { force: true };

/// The window holding the data of [`sub`].
fn window(e: &WarptileEngine) -> WindowId {
    e.region_windows(CHR1, &(0..u32::MAX))[0]
}

fn is_used(e: &WarptileEngine) -> bool {
    e.window_summary(window(e), VariantClass::Snv)
        .unwrap()
        .is_some()
}

async fn refresh(e: &mut WarptileEngine) -> u64 {
    e.refresh_window_summaries(&|_| Vec::new()).await.unwrap()
}

/// Four callsets in stripes 0 and 1, compacted and summarized.
async fn summarized(dir: &FsPath) -> WarptileEngine {
    let mut e = open(dir, true).await;
    for id in 0..4_u64 {
        let subject = subj((id % 2) as u32, id as u16);
        e.ingest_callset(sub(id, subject)).await.unwrap();
    }
    assert_eq!(refresh(&mut e).await, 0, "nothing is compacted yet");
    for stripe in [0, 1] {
        e.compact_stripe(SubjectStripeId(stripe), FORCE)
            .await
            .unwrap();
    }
    assert!(!is_used(&e));
    assert!(refresh(&mut e).await > 0);
    assert!(is_used(&e));
    e
}

fn summary_files(dir: &FsPath) -> Vec<std::path::PathBuf> {
    let mut out = Vec::new();
    let mut dirs = vec![dir.join("data/summaries")];
    while let Some(next) = dirs.pop() {
        for entry in std::fs::read_dir(next).into_iter().flatten() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                dirs.push(path);
            } else {
                out.push(path);
            }
        }
    }
    out
}

#[tokio::test]
async fn summaries_survive_reopening_and_unrelated_subjects() {
    let dir = TempDir::new().unwrap();
    let e = summarized(dir.path()).await;
    let w = window(&e);
    drop(e);
    let mut e = open(dir.path(), true).await;
    assert!(is_used(&e));
    // A subject registered later has no data in this window, so its counts stand.
    let mut empty = sub(9, subj(0, 9));
    empty.records.clear();
    e.ingest_callset(empty).await.unwrap();
    assert!(e.window_summary(w, VariantClass::Snv).unwrap().is_some());
}

/// Each change alone, made to a fresh copy, must stop the summary from being used.
#[tokio::test]
async fn every_input_change_outdates_the_summary() {
    type Change = fn(&mut WarptileEngine, WindowId);
    let changes: [(&str, Change); 6] = [
        ("policy", |e, _| {
            e.set_query_override(Some(QueryPolicy::from_min_gq(30).unwrap()));
        }),
        ("scope", |e, _| {
            for m in ModalitySlot::ALL {
                e.set_assay_scope(m, AssayScope::Empty);
            }
        }),
        ("site qc", |e, w| {
            for m in ModalitySlot::ALL {
                let qc = ModalityQcState {
                    mappability_fail: vec![(0, u32::MAX)],
                    ..ModalityQcState::default()
                };
                e.set_modality_site_qc(w, m, qc);
            }
        }),
        ("contig kind", |e, _| {
            e.set_contig_ploidy_kind(CHR1, ContigPloidyKind::ChrX);
        }),
        ("deleted callset", |e, _| {
            e.delete_callset(CallsetId(1)).unwrap();
        }),
        ("shredded subject", |e, _| {
            assert!(e.shred_subject(subj(1, 1)).unwrap());
        }),
    ];
    for (name, change) in changes {
        let dir = TempDir::new().unwrap();
        let mut e = summarized(dir.path()).await;
        let w = window(&e);
        change(&mut e, w);
        assert!(!is_used(&e), "{name}");
    }

    // Replaced and added callsets, before and after compaction.
    let dir = TempDir::new().unwrap();
    let mut e = summarized(dir.path()).await;
    let mut without_calls = sub(10, subj(0, 0));
    without_calls.records.clear();
    e.replace_callset(CallsetId(0), without_calls)
        .await
        .unwrap();
    assert!(!is_used(&e));
    e.compact_stripe(SubjectStripeId(0), FORCE).await.unwrap();
    assert!(!is_used(&e));
    refresh(&mut e).await;
    assert!(is_used(&e));
    e.ingest_callset(sub(11, subj(1, 11))).await.unwrap();
    assert!(!is_used(&e));
}

/// A person added without compaction stays out of the summary, and does not hinder a removal.
#[tokio::test]
async fn a_removal_beside_uncompacted_people_changes_the_summary() {
    let dir = TempDir::new().unwrap();
    let mut e = summarized(dir.path()).await;
    let w = window(&e);
    e.ingest_callset(sub(11, subj(1, 11))).await.unwrap();
    e.delete_callset(CallsetId(1)).unwrap();
    assert!(refresh(&mut e).await > 0);
    assert_eq!(e.window_summaries_changed(), 1);
    let rows = e
        .query_window_summary(w, &(0..u32::MAX), VariantClass::Snv, &[])
        .unwrap();
    let alleles: Vec<_> = rows.iter().map(|row| row.allele_uid).collect();
    let digest = warptile_catalog::allele_list_digest(&alleles);
    let summary = e
        .window_summary_of(w, VariantClass::Snv, &digest, || Ok(alleles))
        .unwrap()
        .expect("the changed summary applies");
    let found = summary
        .rows()
        .iter()
        .map(|&row| summary.distinct()[row as usize]);
    let expected = rows
        .iter()
        .map(warptile_catalog::RegionSiteSummary::site_counts);
    assert!(found.eq(expected));
}

/// Removed and replaced callsets leave records in the log. Summaries written then count them.
#[tokio::test]
async fn summaries_apply_again_after_a_removal_without_compaction() {
    let dir = TempDir::new().unwrap();
    let mut e = summarized(dir.path()).await;
    let w = window(&e);
    let rows = |e: &WarptileEngine| {
        let all = e.query_window_summary(w, &(0..u32::MAX), VariantClass::Snv, &[]);
        all.unwrap()
            .iter()
            .map(warptile_catalog::RegionSiteSummary::site_counts)
            .collect::<Vec<_>>()
    };
    let stored = |e: &WarptileEngine| {
        let summary = e.window_summary(w, VariantClass::Snv).unwrap().unwrap();
        let of = |row: &u32| summary.distinct()[*row as usize];
        summary.rows().iter().map(of).collect::<Vec<_>>()
    };
    let before = stored(&e);
    e.delete_callset(CallsetId(1)).unwrap();
    e.flush().await.unwrap();
    assert!(!is_used(&e));
    assert!(refresh(&mut e).await > 0);
    assert_eq!(stored(&e), rows(&e));
    assert_ne!(stored(&e), before);
    assert_eq!(e.window_summaries_changed(), 1, "not counted again");
    assert_eq!(refresh(&mut e).await, 0, "still current");

    let mut without_calls = sub(10, subj(0, 0));
    without_calls.records.clear();
    e.replace_callset(CallsetId(0), without_calls)
        .await
        .unwrap();
    e.flush().await.unwrap();
    assert!(!is_used(&e));
    assert!(refresh(&mut e).await > 0);
    assert_eq!(stored(&e), rows(&e));
    let counted = stored(&e);

    drop(e);
    let mut e = open(dir.path(), true).await;
    assert_eq!(stored(&e), counted);
    // Compaction folds the records into the tiles, which changes no count.
    for stripe in [0, 1] {
        let stripe = SubjectStripeId(stripe);
        e.compact_stripe(stripe, FORCE).await.unwrap();
    }
    assert!(!is_used(&e));
    refresh(&mut e).await;
    assert_eq!(stored(&e), counted);
}

/// Karyotypes matter on sex chromosomes only.
#[tokio::test]
async fn karyotypes_outdate_sex_chromosome_summaries_only() {
    for (kind, used) in [
        (ContigPloidyKind::Autosome, true),
        (ContigPloidyKind::ChrX, false),
    ] {
        let dir = TempDir::new().unwrap();
        let mut e = summarized(dir.path()).await;
        e.set_contig_ploidy_kind(CHR1, kind);
        refresh(&mut e).await;
        assert!(is_used(&e));
        e.register_subject_karyotype(subj(0, 0), SexKaryotype::XY)
            .unwrap();
        assert_eq!(is_used(&e), used, "{kind:?}");
    }
}

#[tokio::test]
async fn shredding_deletes_summaries_that_count_the_subject() {
    // The summary is referenced by stripe 0; subject 1 lives in stripe 1.
    for victim in [subj(0, 0), subj(1, 1)] {
        let dir = TempDir::new().unwrap();
        let mut e = summarized(dir.path()).await;
        assert_ne!(summary_files(dir.path()), Vec::<std::path::PathBuf>::new());
        e.shred_and_scrub_subject(victim).await.unwrap();
        assert_eq!(summary_files(dir.path()), Vec::<std::path::PathBuf>::new());
        assert!(!is_used(&e));
        assert!(refresh(&mut e).await > 0);
        assert!(is_used(&e));
    }
}

#[tokio::test]
async fn outdated_summaries_are_garbage_and_damaged_ones_are_errors() {
    let dir = TempDir::new().unwrap();
    let mut e = summarized(dir.path()).await;
    let old = summary_files(dir.path());
    e.compact_stripe(SubjectStripeId(1), FORCE).await.unwrap();
    refresh(&mut e).await;
    let gc_zero = warptile_catalog::EngineConfig {
        gc_grace: std::time::Duration::ZERO,
        ..durability::cfg(true)
    };
    let cleaner = WarptileEngine::open_local(dir.path(), gc_zero)
        .await
        .unwrap();
    cleaner.gc_unreferenced_objects().await.unwrap();
    drop(cleaner);
    let new = summary_files(dir.path());
    assert_eq!(new.len(), old.len());
    assert!(old.iter().all(|f| !new.contains(f)));
    // Unchanged summaries are not written again.
    assert_eq!(
        e.refresh_window_summaries(&|_| Vec::new()).await.unwrap(),
        0
    );
    assert_eq!(summary_files(dir.path()), new);

    let mut bytes = std::fs::read(&new[0]).unwrap();
    let middle = bytes.len() / 2;
    bytes[middle] ^= 1;
    std::fs::write(&new[0], bytes).unwrap();
    assert!(matches!(
        e.window_summary(window(&e), VariantClass::Snv),
        Err(CoreError::ChecksumMismatch { .. })
    ));
    // The next pass over the summaries writes damaged and missing ones again.
    assert_eq!(refresh(&mut e).await, 1);
    assert!(is_used(&e));
    std::fs::remove_file(&summary_files(dir.path())[0]).unwrap();
    e.gc_unreferenced_objects().await.unwrap();
    for file in summary_files(dir.path()) {
        std::fs::remove_file(file).unwrap();
    }
    let mut e = open(dir.path(), true).await;
    assert!(e.window_summary(window(&e), VariantClass::Snv).is_err());
    assert_eq!(refresh(&mut e).await, 1);
    assert!(is_used(&e));
}
