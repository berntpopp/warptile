//! Karyotypes read from the store on demand, compared with a map.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use object_store::ObjectStoreExt as _;
use warptile_core::CatalogEpochId;

use super::*;
use crate::frame::{MAGIC_KV_PARTITION_V1, encode_json_frame};
use crate::kv::CatalogKvStore as _;
use crate::kv_object_store::ObjectStoreCatalogKv;
use crate::manifest::{ManifestManager, ManifestSnapshot, StripeVectorRecord, VectorRef};
use crate::partitions::{CatalogPartitions, DirtyPartitions};

type Manifests = ManifestManager<ObjectStoreCatalogKv>;

const KINDS: [SexKaryotype; 3] = [SexKaryotype::XX, SexKaryotype::XY, SexKaryotype::Unknown];

type Model = BTreeMap<(u32, u16), SexKaryotype>;

async fn open(manifests: &Manifests, snapshot: &ManifestSnapshot) -> CatalogPartitions {
    let pages = StoredPages::new(manifests.kv().store(), manifests.kv());
    let pointers = &snapshot.partitions;
    let load = CatalogPartitions::load_for_reading(manifests, pointers, pages, false);
    load.await.unwrap()
}

fn read(table: &KaryotypeTable) -> usize {
    let is_read = |slot: &&Slot| match slot {
        Slot::Loaded(_) => false,
        Slot::Stored(page) => page.block.get().is_some(),
    };
    table.stripes.values().filter(is_read).count()
}

fn assert_same(table: &KaryotypeTable, model: &Model, about: &str) {
    for stripe in 0..5 {
        let block = table.get(SubjectStripeId(stripe)).unwrap();
        for local in 0..4 {
            let found = block.map_or(SexKaryotype::Unknown, |b| b.get(LocalSubjectId(local)));
            let known = model.get(&(stripe, local));
            assert_eq!(
                found,
                known.copied().unwrap_or(SexKaryotype::Unknown),
                "{about}"
            );
        }
    }
}

#[tokio::test]
async fn pages_on_demand_give_what_was_set() {
    for seed in 0..60 {
        let mut rng = fastrand::Rng::with_seed(seed);
        let manifests = Manifests::new(ObjectStoreCatalogKv::in_memory(), "store");
        let mut snapshot = ManifestSnapshot::empty(CatalogEpochId(0), 0);
        let mut model = Model::new();
        for round in 0..8 {
            let about = format!("seed {seed} round {round}");
            let mut parts = open(&manifests, &snapshot).await;
            assert_eq!(read(&parts.karyotypes), 0);
            let (base, before) = (parts.karyotypes.clone(), model.clone());
            let mut dirty = DirtyPartitions::default();
            for _ in 0..rng.u8(1..5) {
                let (stripe, local) = (rng.u32(0..5), rng.u16(0..4));
                let kind = *rng.choice(&KINDS).unwrap();
                let place = SubjectStripeId(stripe);
                parts.karyotypes.set(place, LocalSubjectId(local), kind);
                dirty.subj_stripes.insert(place);
                if kind == SexKaryotype::Unknown {
                    model.remove(&(stripe, local));
                } else {
                    model.insert((stripe, local), kind);
                }
            }
            assert!(read(&parts.karyotypes) <= dirty.subj_stripes.len());
            let changed = parts.karyotypes.changed_since(&base);
            let of = |model: &Model, stripe: u32| -> Vec<_> {
                let all = model.range((stripe, 0)..=(stripe, u16::MAX));
                all.map(|(k, v)| (*k, *v)).collect()
            };
            for stripe in (0..5).filter(|s| of(&model, *s) != of(&before, *s)) {
                assert!(changed.contains(&SubjectStripeId(stripe)), "{about}");
            }
            assert_same(&base, &before, &about);
            let write = parts.write_dirty_to_kv(&manifests, &snapshot.partitions, &dirty);
            snapshot.partitions = write.await.unwrap();
            assert_same(&parts.karyotypes, &model, &about);
            let again = open(&manifests, &snapshot).await.karyotypes;
            assert!(again == parts.karyotypes, "{about}");
            assert_same(&again, &model, &about);
        }
    }
}

#[tokio::test]
async fn a_missing_page_is_an_error() {
    let manifests = Manifests::new(ObjectStoreCatalogKv::in_memory(), "store");
    let (mut parts, mut dirty) = (CatalogPartitions::default(), DirtyPartitions::default());
    for stripe in [0, 1].map(SubjectStripeId) {
        parts
            .karyotypes
            .set(stripe, LocalSubjectId(7), SexKaryotype::XY);
        dirty.subj_stripes.insert(stripe);
    }
    let mut snapshot = ManifestSnapshot::empty(CatalogEpochId(0), 0);
    let write = parts.write_dirty_to_kv(&manifests, &snapshot.partitions, &dirty);
    snapshot.partitions = write.await.unwrap();
    let object = manifests
        .kv()
        .first_object(&snapshot.partitions.subj[&SubjectStripeId(1)]);
    manifests.kv().store().delete(&object).await.unwrap();
    let table = open(&manifests, &snapshot).await.karyotypes;
    assert!(table.get(SubjectStripeId(0)).unwrap().is_some());
    assert!(table.get(SubjectStripeId(1)).is_err());
    assert!(table.ensure_read().is_err());
}

/// Up to version 7 of the manifest, each stripe had a page for its vector.
#[tokio::test]
async fn vectors_of_older_releases_move_to_shared_pages() {
    let manifests = Manifests::new(ObjectStoreCatalogKv::in_memory(), "store");
    let mut parts = CatalogPartitions::default();
    let mut snapshot = ManifestSnapshot::empty(CatalogEpochId(0), 0);
    for stripe in [0, 255, 256, 70_000].map(SubjectStripeId) {
        let record = StripeVectorRecord {
            stripe,
            generation: u64::from(stripe.0) + 1,
            folded_lsn: 3,
            vector: VectorRef::Inline {
                bytes: vec![1, 2, 3],
            },
        };
        let page = encode_json_frame(MAGIC_KV_PARTITION_V1, &record).unwrap();
        let key = format!("vec/s{:010}", stripe.0);
        manifests
            .kv()
            .put_if_not_exists(&key, page.into())
            .await
            .unwrap();
        snapshot.partitions.vec.insert(stripe, key);
        parts.stripe_vectors.insert(stripe, record);
    }
    let old = open(&manifests, &snapshot).await;
    assert_eq!(old.stripe_vectors, parts.stripe_vectors);
    // Any commit moves them all.
    let dirty = DirtyPartitions::default();
    let write = old.write_dirty_to_kv(&manifests, &snapshot.partitions, &dirty);
    snapshot.partitions = write.await.unwrap();
    assert!(snapshot.partitions.vec.is_empty());
    let groups: Vec<u32> = snapshot.partitions.vectors.keys().copied().collect();
    assert_eq!(groups, [0, 1, 273]);
    let new = open(&manifests, &snapshot).await;
    assert_eq!(new.stripe_vectors, parts.stripe_vectors);
}
