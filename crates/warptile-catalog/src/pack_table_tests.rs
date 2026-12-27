#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use object_store::ObjectStoreExt as _;
use warptile_core::{ByteLen, ByteOffset, CallsetId, CatalogEpochId};

use super::*;
use crate::blob_pack::BlobSlotEntry;
use crate::kv_object_store::ObjectStoreCatalogKv;
use crate::manifest::{ManifestManager, ManifestSnapshot};
use crate::partitions::{CatalogPartitions, DirtyPartitions};

type Manifests = ManifestManager<ObjectStoreCatalogKv>;

fn pack(id: u64, version: u32) -> BlobPackDescriptor {
    BlobPackDescriptor {
        pack_id: BlobPackId(id),
        object_key: format!("data/packs/{id:020}_{version}.blob"),
        byte_len: 9,
        slots: vec![BlobSlotEntry {
            callset_id: CallsetId(id),
            offset: ByteOffset(1_560),
            length: ByteLen(9),
            crc32: version,
        }],
    }
}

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

async fn on_demand(manifests: &Manifests, snapshot: &ManifestSnapshot) -> CatalogPartitions {
    let pages = StoredPages::new(manifests.kv().store(), manifests.kv());
    let load = CatalogPartitions::load_on_demand(manifests, snapshot, &pages);
    load.await.unwrap()
}

fn read(table: &PackTable) -> usize {
    let is_read = |page: &&u64| table.page_in_memory(**page).is_some();
    table.pages.keys().filter(is_read).count()
}

/// Random changes of a table that reads pages when it needs them give what they give one that has
/// all of them, in any order of questions and commits.
#[tokio::test]
async fn pages_on_demand_give_the_answers_of_all_pages() {
    for seed in 0..60 {
        let mut rng = fastrand::Rng::with_seed(seed);
        let manifests = Manifests::new(ObjectStoreCatalogKv::in_memory(), "store");
        let mut snapshot = ManifestSnapshot::empty(CatalogEpochId(0), 0);
        let ids: Vec<u64> = (0..40)
            .map(|_| (rng.u64(0..6) << PACK_BUCKET_SHIFT) + rng.u64(0..12))
            .collect();
        for round in 0..12 {
            let mut some = on_demand(&manifests, &snapshot).await;
            let load = CatalogPartitions::load(&manifests, &snapshot.partitions);
            let mut all = load.await.unwrap();
            assert_eq!(read(&some.blob_packs), 0);
            assert_eq!(some.counts(), all.counts(), "seed {seed} round {round}");
            let (base, base_all) = (some.blob_packs.clone(), all.blob_packs.clone());
            for _ in 0..rng.u8(1..4) {
                let mut dirty = DirtyPartitions::default();
                let mut dirty_all = dirty.clone();
                for _ in 0..rng.u8(1..5) {
                    let id = *rng.choice(&ids).unwrap();
                    if rng.u8(0..4) == 0 {
                        // As a change that is undone, which takes back only what is new.
                        if base_all.get(BlobPackId(id)).is_none() {
                            some.blob_packs.remove(BlobPackId(id));
                            all.blob_packs.remove(BlobPackId(id));
                            for dirty in [&mut dirty, &mut dirty_all] {
                                dirty.pack_buckets.insert(id >> PACK_BUCKET_SHIFT);
                            }
                        }
                    } else {
                        let new = pack(id, rng.u32(0..3));
                        some.insert_pack(new.clone(), &mut dirty);
                        all.insert_pack(new, &mut dirty_all);
                    }
                    assert_eq!(some.counts(), all.counts(), "seed {seed} round {round}");
                }
                snapshot = write(&manifests, &snapshot, &some, &dirty).await;
                let reference = write(&manifests, &snapshot, &all, &dirty_all).await;
                assert_eq!(snapshot, reference);
            }
            if rng.bool() {
                assert_eq!(some.blob_packs.next_id(), all.blob_packs.next_id());
            }
            for id in &ids {
                let id = BlobPackId(*id);
                assert_eq!(some.blob_packs.get(id), all.blob_packs.get(id));
            }
            let since = |table: &PackTable, base: &PackTable| {
                table.changed_since(base).cloned().collect::<Vec<_>>()
            };
            let changed = since(&some.blob_packs, &base);
            assert_eq!(changed, since(&all.blob_packs, &base_all));
            let expected = ids.iter().collect::<BTreeSet<_>>().into_iter();
            let expected = expected.filter_map(|id| all.blob_packs.get(BlobPackId(*id)));
            let expected = expected.filter(|pack| base_all.get(pack.pack_id) != Some(*pack));
            assert!(expected.eq(changed.iter()));
            let pages = (0..6).collect();
            assert_eq!(
                base.objects_missing_in(&some.blob_packs, &pages),
                base_all.objects_missing_in(&all.blob_packs, &pages),
            );
            assert_eq!(some.blob_packs, all.blob_packs);
            some.ensure_read().unwrap();
        }
    }
}

#[tokio::test]
async fn a_new_pack_needs_the_last_page_and_a_missing_page_is_noticed() {
    let manifests = Manifests::new(ObjectStoreCatalogKv::in_memory(), "store");
    let (mut parts, mut dirty) = (CatalogPartitions::default(), DirtyPartitions::default());
    for id in 0..1_100 {
        parts.insert_pack(pack(id, 0), &mut dirty);
    }
    let empty = ManifestSnapshot::empty(CatalogEpochId(0), 0);
    let snapshot = write(&manifests, &empty, &parts, &dirty).await;
    assert_eq!(snapshot.partitions.pack.len(), 5);

    let mut some = on_demand(&manifests, &snapshot).await;
    let base = some.blob_packs.clone();
    assert_eq!(some.blob_packs.len(), 1_100);
    assert_eq!(read(&base), 0);
    assert_eq!(some.blob_packs.next_id(), 1_100);
    let mut dirty = DirtyPartitions::default();
    some.insert_pack(pack(1_100, 0), &mut dirty);
    assert_eq!(some.blob_packs.changed_since(&base).count(), 1);
    let next = write(&manifests, &snapshot, &some, &dirty).await;
    assert_eq!(next.counts.sealed_packs, 1_101);
    assert_eq!((read(&base), read(&some.blob_packs)), (1, 1));
    let pages = next.partitions.pack.iter();
    let changed = pages.filter(|(page, key)| snapshot.partitions.pack.get(page) != Some(*key));
    assert_eq!(changed.count(), 1);

    // Page 2 is gone, or has the content of another one.
    let object = |page| {
        manifests
            .kv()
            .first_object(&snapshot.partitions.pack[&page])
    };
    let store = manifests.kv().store();
    let other = store.get(&object(1)).await.unwrap().bytes().await.unwrap();
    for replacement in [None, Some(other)] {
        store.delete(&object(2)).await.unwrap();
        if let Some(other) = replacement {
            store.put(&object(2), other.into()).await.unwrap();
        }
        let some = on_demand(&manifests, &snapshot).await;
        assert!(some.blob_packs.get(BlobPackId(1_099)).is_some());
        some.ensure_read().unwrap();
        assert!(some.blob_packs.get(BlobPackId(600)).is_none());
        let refused = some.ensure_read().unwrap_err().to_string();
        assert!(refused.contains("pack/b00000002"), "{refused}");
    }
}
