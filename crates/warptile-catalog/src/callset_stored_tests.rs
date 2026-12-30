#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeSet;

use object_store::ObjectStoreExt as _;
use warptile_core::{ModalitySlot, PartitionKind};

use super::*;
use crate::callset_page::CS_BUCKET_SHIFT;
use crate::callset_table::CallsetTable;
use crate::manifest::{CallsetDescriptor, ManifestManager, ManifestSnapshot};
use crate::model::CallsetStatus;
use crate::partitions::{CatalogPartitions, DirtyPartitions};

type Manifests = ManifestManager<ObjectStoreCatalogKv>;

fn callset(rng: &mut fastrand::Rng, id: u64) -> CallsetDescriptor {
    let status = [
        CallsetStatus::Active,
        CallsetStatus::Active,
        CallsetStatus::Kept,
        CallsetStatus::Deleted,
        CallsetStatus::Replaced {
            by: CallsetId(id + 1),
        },
    ];
    CallsetDescriptor {
        callset_id: CallsetId(id),
        // Of four stripes; several callsets of a subject are frequent.
        subject: GlobalSubjectId((rng.u64(0..4) << 16) + rng.u64(0..30)),
        modality: ModalitySlot::SrsWgs,
        partition: PartitionKind::GermlineDiploid,
        location: None,
        status: *rng.choice(&status).unwrap(),
        header_template_sha256: None,
        ingest_rules: rng.u16(0..2),
        domain: warptile_core::CallsetDomain::All,
    }
}

fn empty() -> ManifestSnapshot {
    ManifestSnapshot::empty(warptile_core::CatalogEpochId(0), 0)
}

/// Commits `parts`, and gives the snapshot.
async fn write(
    manifests: &Manifests,
    before: &ManifestSnapshot,
    parts: &CatalogPartitions,
    dirty: &DirtyPartitions,
) -> ManifestSnapshot {
    let pages = parts.write_dirty_to_kv(manifests, &before.partitions, dirty);
    ManifestSnapshot {
        partitions: pages.await.unwrap(),
        counts: parts.counts(),
        ..before.clone()
    }
}

fn same(some: &CallsetTable, all: &CallsetTable, ids: &[u64]) {
    for id in ids {
        assert_eq!(some.get(&CallsetId(*id)), all.get(&CallsetId(*id)));
    }
    for subject in (0..4).flat_map(|stripe| (0..31).map(move |n| (stripe << 16) + n)) {
        let subject = GlobalSubjectId(subject);
        assert_eq!(some.of_subject(subject), all.of_subject(subject));
    }
    assert_eq!(some.last_id(), all.last_id());
}

fn unread(table: &CallsetTable) -> usize {
    let is_unread = |range: &_| matches!(range, crate::CallsetRange::Unread(..));
    table.ranges().filter(is_unread).count()
}

/// Random changes of a table that reads pages when it needs them give what they give one that has
/// all of them, in any order of questions and commits.
#[tokio::test]
async fn pages_on_demand_give_the_answers_of_all_pages() {
    for seed in 0..60 {
        let mut rng = fastrand::Rng::with_seed(seed);
        let manifests = Manifests::new(ObjectStoreCatalogKv::in_memory(), "store");
        let store = Arc::clone(manifests.kv().store());
        let mut snapshot = empty();
        let ids: Vec<u64> = (0..40)
            .map(|_| (rng.u64(0..6) << CS_BUCKET_SHIFT) + rng.u64(0..12))
            .collect();
        for round in 0..12 {
            let pages = StoredPages::new(&store, manifests.kv());
            let load = CatalogPartitions::load_on_demand(&manifests, &snapshot, &pages);
            let mut some = load.await.unwrap();
            let mut all = CatalogPartitions::load(&manifests, &snapshot.partitions)
                .await
                .unwrap();
            assert!(some.callsets.stored_pages().is_some());
            assert_eq!(unread(&some.callsets), snapshot.partitions.callsets.len());
            assert_eq!(some.counts(), all.counts(), "seed {seed} round {round}");
            let base = some.clone();
            // One table for several commits, as in an engine.
            for _ in 0..rng.u8(1..4) {
                let (mut dirty, mut dirty_all) = Default::default();
                for _ in 0..rng.u8(1..5) {
                    let id = *rng.choice(&ids).unwrap();
                    if rng.u8(0..3) == 0 {
                        let subject = GlobalSubjectId((rng.u64(0..4) << 16) + rng.u64(0..30));
                        let found = some.callsets_of(subject);
                        assert_eq!(found, all.callsets_of(subject));
                    }
                    let mut desc = callset(&mut rng, id);
                    if let Some(known) = some.callsets.get(&CallsetId(id))
                        && rng.bool()
                    {
                        desc.subject = known.subject;
                    }
                    some.upsert_callset(desc.clone(), &mut dirty);
                    all.upsert_callset(desc, &mut dirty_all);
                    assert_eq!(some.counts(), all.counts(), "seed {seed} round {round}");
                }
                let next = write(&manifests, &snapshot, &some, &dirty).await;
                some.callsets.adopt_index(&next.partitions.subjects);
                let same_pages = write(&manifests, &snapshot, &all, &dirty_all).await;
                let contents = |s: &ManifestSnapshot| {
                    let keys = s.partitions.callsets.values();
                    let keys = keys.chain(s.partitions.subjects.values());
                    let hash = |key: &String| key.split(['.', '-']).next().unwrap().to_owned();
                    keys.map(hash).collect::<BTreeSet<String>>()
                };
                assert_eq!(contents(&next), contents(&same_pages));
                snapshot = next;
            }
            if rng.bool() {
                same(&some.callsets, &all.callsets, &ids);
            }
            assert_eq!(
                some.callsets.changed_since(&base.callsets),
                all.callsets.changed_since(&base.callsets),
            );
            assert_eq!(some.callsets, all.callsets);
            assert!(some.callsets.iter().eq(all.callsets.iter()));
            some.callsets.ensure_read().unwrap();
        }
    }
}

#[tokio::test]
async fn one_person_needs_one_page() {
    let manifests = Manifests::new(ObjectStoreCatalogKv::in_memory(), "store");
    let mut rng = fastrand::Rng::with_seed(1);
    let (mut parts, mut dirty) = (CatalogPartitions::default(), DirtyPartitions::default());
    for n in 0..8 {
        let mut desc = callset(&mut rng, n << CS_BUCKET_SHIFT);
        desc.subject = GlobalSubjectId((n << 16) + 7);
        desc.status = CallsetStatus::Active;
        desc.ingest_rules = crate::manifest::INGEST_RULES_VERSION;
        parts.upsert_callset(desc, &mut dirty);
    }
    let snapshot = empty();
    let snapshot = write(&manifests, &snapshot, &parts, &dirty).await;
    assert_eq!(snapshot.partitions.subjects.len(), 8);

    let store = Arc::clone(manifests.kv().store());
    let pages = StoredPages::new(&store, manifests.kv());
    let load = CatalogPartitions::load_on_demand(&manifests, &snapshot, &pages);
    let mut some = load.await.unwrap();
    let subject = GlobalSubjectId((3 << 16) + 7);
    let id = CallsetId(3 << CS_BUCKET_SHIFT);
    assert_eq!(some.callsets_of(subject).as_slice(), [id]);
    assert_eq!(unread(&some.callsets), 8);
    let mut desc = some.callsets.get(&id).unwrap();
    desc.status = CallsetStatus::Deleted;
    let mut dirty = DirtyPartitions::default();
    some.upsert_callset(desc, &mut dirty);
    let next = write(&manifests, &snapshot, &some, &dirty).await;
    assert_eq!(unread(&some.callsets), 7);
    assert_eq!(next.partitions.subjects, snapshot.partitions.subjects);
    let changed = next.partitions.callsets.iter();
    let changed = changed.filter(|(id, key)| snapshot.partitions.callsets.get(id) != Some(*key));
    assert_eq!(changed.count(), 1);

    // A page that is gone is not taken for an empty one.
    for (gone, ask) in [
        (&next.partitions.callsets[&5], 5_u64),
        (&next.partitions.subjects[&5], 5),
    ] {
        let pages = StoredPages::new(&store, manifests.kv());
        let load = CatalogPartitions::load_on_demand(&manifests, &next, &pages);
        let some = load.await.unwrap();
        let object = manifests.kv().first_object(gone);
        let content = store.get(&object).await.unwrap().bytes().await.unwrap();
        store.delete(&object).await.unwrap();
        some.callsets.ensure_read().unwrap();
        let found = some.callsets_of(GlobalSubjectId((ask << 16) + 7));
        let found = found.iter().filter_map(|id| some.callsets.get(id)).count();
        assert_eq!(found, 0);
        let refused = some.callsets.ensure_read().unwrap_err().to_string();
        assert!(refused.contains(gone.as_str()), "{refused}");
        store.put(&object, content.into()).await.unwrap();
    }
}

#[test]
fn a_damaged_or_foreign_index_page_is_refused() {
    let run = |subject, callset, len| SubjectRun {
        subject,
        callset,
        len,
    };
    let first = 3 << 16;
    let runs = [
        run(first, 9, 70),
        run(first, 200, 1),
        run(first + 65_535, 5, 1),
    ];
    let page = crate::compact_pages::encode_subjects(3, &runs).unwrap();
    assert_eq!(decode_subjects(3, &page).unwrap().runs(), runs);
    let find = |n| {
        let page = decode_subjects(3, &page).unwrap();
        page.find(GlobalSubjectId(first + n)).collect::<Vec<_>>()
    };
    assert_eq!(find(0), [CallsetId(9), CallsetId(200)]);
    assert_eq!(find(69), [CallsetId(78)]);
    assert_eq!(find(70), []);
    assert_eq!(find(65_535), [CallsetId(5)]);
    assert!(decode_subjects(2, &page).is_err());
    assert!(CallsetPage::decode(3, &page).is_err());
    let beyond = crate::compact_pages::encode_subjects(3, &[run(first + 65_535, 5, 2)]).unwrap();
    assert!(decode_subjects(3, &beyond).is_err());
    let mut damaged = page;
    damaged[20] ^= 1;
    assert!(decode_subjects(3, &damaged).is_err());
}
