//! GDPR shred completeness: after a shred, no object of the store may contain the subject's data.
//! See `durability/erasure.rs` for how objects are decoded and searched.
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

use std::path::Path as FsPath;
use std::sync::Arc;

use durability::{CHR1, ac, assert_capsule, cfg, open, sub, subj};
use tempfile::TempDir;
use warptile_capsule::ChaCha20EnvelopeCryptor;
use warptile_catalog::{BlobPackReader, CallsetStatus, CompactionOptions, WarptileEngine};
use warptile_core::{
    CallsetId, CoreError, EnvelopeCryptor, FieldId, GlobalSubjectId, PackSlot, SexKaryotype,
    SubjectStripeId, SuperTileId, WindowId,
};
use warptile_stripe::{ColumnValue, DetachedColumn, DetachedColumnKind, cell_offset};

/// Every object of the store at `dir` as `(key, bytes)`.
fn objects(dir: &FsPath) -> Vec<(String, Vec<u8>)> {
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

fn assert_erased(dir: &FsPath, subject: GlobalSubjectId, id: u64, karyotype: &str) {
    erasure::assert_erased(&objects(dir), subject, id, karyotype);
}

async fn assert_others_intact(e: &WarptileEngine, others: &[u64]) {
    assert_eq!(ac(e), others.len() as u64);
    for &id in others {
        assert_capsule(e, id).await;
    }
}

/// 20 callsets (enough for a shared pack dictionary) in two stripes; callset 7 is the victim.
async fn populate(e: &mut WarptileEngine) -> (GlobalSubjectId, Vec<u64>) {
    let victim = subj(0, 777);
    e.register_subject_karyotype(victim, SexKaryotype::XXY)
        .unwrap();
    for id in 0..20_u64 {
        let s = if id == 7 {
            victim
        } else {
            subj((id % 2) as u32, id as u16)
        };
        e.ingest_callset(sub(id, s)).await.unwrap();
    }
    (victim, (0..20).filter(|&i| i != 7).collect())
}

#[tokio::test]
async fn shred_erases_every_copy() {
    // Shred with everything in: 0 = the WAL and open pack, 1 = multi-stripe flush segments and a
    // sealed pack, 2 = compacted tiles as well.
    for durable in [true, false] {
        for depth in 0..3 {
            let dir = TempDir::new().unwrap();
            let mut e = open(dir.path(), durable).await;
            let (victim, others) = populate(&mut e).await;
            if depth >= 1 {
                e.flush().await.unwrap();
            }
            if depth == 2 {
                e.compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
                    .await
                    .unwrap();
            }
            let report = e.shred_and_scrub_subject_detailed(victim).await.unwrap();
            assert!(report.newly_shredded);
            assert_erased(dir.path(), victim, 7, "XXY");
            assert_others_intact(&e, &others).await;

            // Later commits must not bring anything back.
            e.ingest_callset(sub(50, subj(0, 50))).await.unwrap();
            e.flush().await.unwrap();
            assert_erased(dir.path(), victim, 7, "XXY");
            drop(e);
            let mut r = open(dir.path(), durable).await;
            let mut expected = others.clone();
            expected.push(50);
            assert_others_intact(&r, &expected).await;
            assert_eq!(
                r.callset(CallsetId(7)).unwrap().status,
                CallsetStatus::Shredded
            );
            assert!(matches!(
                r.ingest_callset(sub(51, victim)).await,
                Err(CoreError::CryptoShredded(_))
            ));
            assert!(matches!(
                r.register_subject_karyotype(victim, SexKaryotype::XY),
                Err(CoreError::CryptoShredded(_))
            ));
            assert_eq!(r.subject_karyotype(victim).unwrap(), SexKaryotype::Unknown);
        }
    }
}

#[tokio::test]
async fn shred_erases_a_crashed_writers_leftovers() {
    let dir = TempDir::new().unwrap();
    let mut e = open(dir.path(), true).await;
    let (victim, others) = populate(&mut e).await;
    drop(e);
    // Reopen after the crash: the registrations are still only in the unreferenced WAL tail.
    let mut e = open(dir.path(), true).await;
    e.shred_and_scrub_subject(victim).await.unwrap();
    assert_erased(dir.path(), victim, 7, "XXY");
    drop(e);
    assert_others_intact(&open(dir.path(), true).await, &others).await;
}

#[tokio::test]
async fn shred_erases_encrypted_capsules_too() {
    let dir = TempDir::new().unwrap();
    let cryptor = Arc::new(ChaCha20EnvelopeCryptor::new());
    let subjects = [subj(0, 1), subj(1, 2)];
    cryptor.provision_subjects_batch(&subjects).unwrap();
    let mut e = open(dir.path(), true).await.with_cryptor(cryptor);
    e.ingest_callset(sub(1, subjects[0])).await.unwrap();
    e.ingest_callset(sub(2, subjects[1])).await.unwrap();
    e.flush().await.unwrap();
    e.shred_and_scrub_subject(subjects[0]).await.unwrap();
    let packs = std::fs::read_dir(dir.path().join("data/packs")).unwrap();
    for pack in packs {
        let raw = std::fs::read(pack.unwrap().path()).unwrap();
        let reader = BlobPackReader::open(&raw).unwrap();
        assert_eq!(reader.read_capsule(PackSlot(0)).unwrap(), b"");
    }
    assert_capsule(&e, 2).await;
}

#[tokio::test]
async fn shred_scrubs_typed_columns_and_refuses_opaque_ones() {
    let dir = TempDir::new().unwrap();
    let mut e = WarptileEngine::open_local(dir.path(), cfg(true))
        .await
        .unwrap();
    let (victim, _) = populate(&mut e).await;
    let window = WindowId {
        contig: CHR1,
        window_idx: 0,
    };
    let tile = SuperTileId::from_window_and_stripe(window, SubjectStripeId(0));
    let cell = |local| cell_offset(0, warptile_core::LocalSubjectId(local)).unwrap();
    let column = DetachedColumn::from_cells(
        FieldId::GQ,
        DetachedColumnKind::Gq,
        1,
        window,
        SubjectStripeId(0),
        &[
            (cell(4), ColumnValue::U8(40)),
            (cell(777), ColumnValue::U8(77)),
        ],
    )
    .unwrap()
    .encode()
    .unwrap();
    e.swap_detached_column(tile, FieldId::GQ, "GQ", &column)
        .await
        .unwrap();
    e.swap_detached_column(tile, FieldId::DP, "DP", b"opaque")
        .await
        .unwrap();
    let err = e.shred_and_scrub_subject(victim).await.unwrap_err();
    assert!(err.to_string().contains("opaque"), "{err}");
    assert_eq!(
        e.callset(CallsetId(7)).unwrap().status,
        CallsetStatus::Active,
        "a refused shred changes nothing"
    );

    e.swap_detached_column(tile, FieldId::DP, "DP", &column)
        .await
        .unwrap();
    e.shred_and_scrub_subject(victim).await.unwrap();
    for field in [FieldId::GQ, FieldId::DP] {
        let col = e.decode_detached_column(tile, field).await.unwrap();
        assert_eq!(col.get(cell(4)), Some(ColumnValue::U8(40)));
        assert_eq!(col.get(cell(777)), None);
    }
    let columns = objects(&dir.path().join("data/columns"));
    assert_eq!(columns.len(), 2, "superseded column versions are deleted");
}
