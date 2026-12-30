#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use object_store::path::Path;
use object_store::{ObjectStore, ObjectStoreExt as _};
use std::time::Duration;
use warptile_core::{CallsetId, GlobalSubjectId, ModalitySlot, PartitionKind};

use super::*;
use crate::blob_pack::{BlobPackBuilder, BlobPackDescriptor, CapsuleLocation};
use crate::engine::EngineConfig;
use crate::engine_cleanup::CleanupScope;
use crate::engine_gc::list_all;
use crate::kv_object_store::ObjectStoreCatalogKv;
use crate::manifest::{CallsetDescriptor, INGEST_RULES_VERSION};
use crate::model::CallsetStatus;
use crate::partitions::PACK_BUCKET_SHIFT;

const PER_PAGE: u64 = 1 << PACK_BUCKET_SHIFT;
const ALL: CleanupScope = CleanupScope {
    exclusive: true,
    dry_run: false,
};

fn kv(store: &Arc<dyn ObjectStore>) -> ObjectStoreCatalogKv {
    let strategy = crate::kv::CasStrategy::VersionedCreate;
    ObjectStoreCatalogKv::new(Arc::clone(store), "catalog", strategy)
}

async fn open(store: &Arc<dyn ObjectStore>, on_demand: bool) -> WarptileEngine {
    let config = EngineConfig {
        callsets_on_demand: on_demand,
        durable_wal: false,
        ..EngineConfig::default()
    };
    let engine = WarptileEngine::open_with(Arc::clone(store), kv(store), config);
    engine.await.unwrap()
}

/// Uploads a pack with the capsule of the callset `id`.
async fn upload(store: &Arc<dyn ObjectStore>, id: u64, version: u32) -> BlobPackDescriptor {
    let mut builder = BlobPackBuilder::new(BlobPackId(id));
    builder
        .append_capsule(CallsetId(id), format!("{id} {version}").as_bytes())
        .unwrap();
    let key = format!("data/packs/{id:020}_{version:032}.blob");
    let sealed = builder.finish(key.clone()).unwrap();
    let object = Path::from(key.as_str());
    store.put(&object, sealed.bytes.into()).await.unwrap();
    sealed.descriptor
}

/// Registers `pack` and the callset in it, which commits with the next `flush`.
fn register(engine: &mut WarptileEngine, pack: BlobPackDescriptor) {
    let id = pack.pack_id;
    let callset = CallsetDescriptor {
        callset_id: CallsetId(id.0),
        subject: GlobalSubjectId(id.0),
        modality: ModalitySlot::SrsWgs,
        partition: PartitionKind::GermlineDiploid,
        location: Some(CapsuleLocation {
            pack: id,
            slot: warptile_core::PackSlot(0),
        }),
        status: CallsetStatus::Active,
        header_template_sha256: None,
        ingest_rules: INGEST_RULES_VERSION,
        domain: warptile_core::CallsetDomain::All,
    };
    let dirty = &mut engine.dirty_partitions;
    engine.partitions.upsert_callset(callset, dirty);
    engine.partitions.insert_pack(pack, dirty);
}

async fn packs_in(store: &Arc<dyn ObjectStore>) -> BTreeSet<String> {
    let listed = list_all(store, &Path::from("data/packs")).await.unwrap();
    listed.iter().map(|m| m.location.to_string()).collect()
}

/// A store with `packs` packs.
async fn filled(packs: u64) -> (Arc<dyn ObjectStore>, BTreeMap<u64, String>) {
    let store: Arc<dyn ObjectStore> = Arc::new(object_store::memory::InMemory::new());
    let mut engine = open(&store, false).await;
    let mut wanted = BTreeMap::new();
    for id in 0..packs {
        let pack = upload(&store, id, 0).await;
        wanted.insert(id, pack.object_key.clone());
        register(&mut engine, pack);
    }
    engine.flush().await.unwrap();
    (store, wanted)
}

fn read(engine: &WarptileEngine) -> Vec<u64> {
    let packs = &engine.committed_partitions.blob_packs;
    let pages = engine.committed.partitions.pack.keys().copied();
    pages
        .filter(|page| packs.page_in_memory(*page).is_some())
        .collect()
}

/// Random changes, abandoned uploads and collections by engines that know all pages and by ones that
/// do not: afterwards the store has exactly the packs that its callsets need.
#[tokio::test]
async fn collections_keep_exactly_the_packs_in_use() {
    for seed in 0..12 {
        let mut rng = fastrand::Rng::with_seed(seed);
        let (store, mut wanted) = filled(PER_PAGE * 2 + 30).await;
        let mut version = 1;
        for round in 0..10 {
            let mut engine = open(&store, rng.u8(0..4) > 0).await;
            for _ in 0..rng.u8(1..4) {
                version += 1;
                let next = u64::try_from(wanted.len()).unwrap();
                let id = if rng.bool() { next } else { rng.u64(0..next) };
                let pack = upload(&store, id, version).await;
                // Otherwise the command was interrupted.
                if rng.u8(0..3) > 0 {
                    wanted.insert(id, pack.object_key.clone());
                    register(&mut engine, pack);
                }
            }
            engine.flush().await.unwrap();
            if rng.bool() {
                engine = open(&store, rng.bool()).await;
            }
            let at = format!("seed {seed} round {round}");
            let needed: BTreeSet<String> = wanted.values().cloned().collect();
            match rng.u8(0..4) {
                0 => {
                    engine.collect_garbage(Duration::ZERO).await.unwrap();
                    engine.purge_catalog_history().await.unwrap();
                    assert_eq!(packs_in(&store).await, needed, "{at}");
                }
                1 => {
                    engine.clean_up(ALL).await.unwrap();
                    assert_eq!(packs_in(&store).await, needed, "{at}");
                }
                2 => {
                    engine.clean_up_superseded().await.unwrap();
                    assert!(packs_in(&store).await.is_superset(&needed), "{at}");
                }
                _ => {
                    // All that is not needed is young.
                    let before = packs_in(&store).await;
                    let scope = CleanupScope {
                        exclusive: false,
                        ..ALL
                    };
                    engine.clean_up(scope).await.unwrap();
                    assert_eq!(packs_in(&store).await, before, "{at}");
                }
            }
        }
    }
}

#[tokio::test]
async fn a_change_reads_only_its_pages_of_packs() {
    let (store, mut wanted) = filled(PER_PAGE * 4 + 5).await;
    let mut engine = open(&store, true).await;
    assert_eq!(read(&engine), [0; 0]);
    let old = wanted[&(PER_PAGE + 9)].clone();
    let pack = upload(&store, PER_PAGE + 9, 1).await;
    wanted.insert(PER_PAGE + 9, pack.object_key.clone());
    let before = engine.committed.partitions.pack.clone();
    register(&mut engine, pack);
    engine.flush().await.unwrap();
    assert_eq!(read(&engine), [1]);
    let after = &engine.committed.partitions.pack;
    let changed = after.iter().filter(|(page, key)| before[*page] != **key);
    assert_eq!(changed.map(|(page, _)| *page).collect::<Vec<_>>(), [1]);
    assert!(engine.writer.superseded.contains(&old));

    let gone = kv(&store).first_object(&after[&2]);
    let orphan = upload(&store, PER_PAGE * 4 + 5, 0).await.object_key;
    let mut engine = open(&store, true).await;
    engine.collect_garbage(Duration::ZERO).await.unwrap();
    assert_eq!(read(&engine), [0; 0]);
    let left = packs_in(&store).await;
    assert_eq!(left, wanted.values().cloned().collect());
    assert!(!left.contains(&orphan) && !left.contains(&old));

    // Without one of the pages, everybody who needs it stops, and removes nothing.
    let page = store.get(&gone).await.unwrap().bytes().await.unwrap();
    store.delete(&gone).await.unwrap();
    let orphans = [
        upload(&store, 3, 7).await,
        upload(&store, PER_PAGE * 2, 7).await,
    ];
    let all = packs_in(&store).await;
    for _ in 0..2 {
        engine.collect_garbage(Duration::ZERO).await.unwrap_err();
        engine.clean_up(ALL).await.unwrap_err();
        assert_eq!(packs_in(&store).await, all);
    }
    register(&mut engine, orphans[1].clone());
    let refused = engine.flush().await.unwrap_err().to_string();
    assert!(refused.contains("pack/b00000002"), "{refused}");
    let snapshot = engine.committed.seq;
    store.put(&gone, page.into()).await.unwrap();
    let engine = open(&store, true).await;
    assert_eq!(engine.committed.seq, snapshot);
    engine.collect_garbage(Duration::ZERO).await.unwrap();
    assert_eq!(packs_in(&store).await, left);
}

/// If ids are missing, one object for each id proves nothing.
#[tokio::test]
async fn an_abandoned_pack_in_a_gap_is_found() {
    let (store, wanted) = filled(PER_PAGE - 1).await;
    let mut engine = open(&store, false).await;
    let pack = upload(&store, PER_PAGE + 1, 0).await;
    register(&mut engine, pack);
    engine.flush().await.unwrap();
    let before = packs_in(&store).await;
    assert_eq!(before.len(), wanted.len() + 1);
    upload(&store, PER_PAGE - 1, 0).await;
    let engine = open(&store, true).await;
    engine.collect_garbage(Duration::ZERO).await.unwrap();
    assert_eq!(packs_in(&store).await, before);
}

/// An erasure must find the bytes of a person even if the store is damaged.
#[tokio::test]
async fn an_abandoned_pack_with_the_id_of_a_lost_one_is_found() {
    let (store, mut wanted) = filled(PER_PAGE + 3).await;
    let lost = Path::from(wanted.remove(&7).unwrap());
    store.delete(&lost).await.unwrap();
    upload(&store, 7, 1).await;
    let engine = open(&store, true).await;
    engine.collect_garbage(Duration::ZERO).await.unwrap();
    assert_eq!(packs_in(&store).await, wanted.into_values().collect());
}

#[test]
fn a_pack_is_known_by_the_name_of_its_object() {
    let id = |path| pack_of(path).map(|id| id.0);
    assert_eq!(id("data/packs/00000000000000000300_ab12.blob"), Some(300));
    assert_eq!(id("data/packs/00000000000000000300_ab12.blob#1"), Some(300));
    assert_eq!(id("data/packs/00000000000000000300.blob"), Some(300));
    assert_eq!(id("data/packs/ab.blob"), None);
    assert_eq!(id("data/packs/99999999999999999999_ab.blob"), None);
}
