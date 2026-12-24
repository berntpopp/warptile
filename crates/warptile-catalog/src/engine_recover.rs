//! Startup MVCC vector loading and pre-`flush()` durable `.wal` crash-tail replay.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use bytes::Bytes;
use object_store::ObjectStore;
use object_store::ObjectStoreExt as _;
use object_store::path::Path;
use tokio::task::JoinSet;
use warptile_core::{
    AlleleUid, CallsetId, ConsequenceSet, CoreError, LocalSubjectId, ModalitySlot, PartitionKind,
    SubjectStripeId, WindowId,
};

use crate::blob_pack::BlobPackManager;
use crate::compactor::StripeCompactor;
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::{DATA_PREFIX, EngineConfig, WarptileEngine};
use crate::facts::SlotKind;
use crate::frame::store_err;
use crate::kv::ObjectStoreCatalogKv;
use crate::manifest::{
    CallsetDescriptor, ColumnVersionRef, DetachedColumnDescriptor, HeaderTemplateEntry,
    ManifestManager, ManifestSnapshot, VectorRef,
};
use crate::memwal::{RetireReason, ShardedMemWal, WINDOW_GLOBAL_STRIPE, WalEntry, WalRecord};
use crate::model::CallsetStatus;
use crate::partitions::{CatalogPartitions, DirtyPartitions};
use crate::store_uri::StoreUri;
use crate::tile_cache::LruSuperTileCache;

/// Maximum concurrent Puffin MVCC vector fetches during catalog open.
const MAX_CONCURRENT_VECTOR_FETCHES: usize = 16;

pub(crate) async fn load_vectors(
    store: &Arc<dyn ObjectStore>,
    partitions: &CatalogPartitions,
) -> Result<BTreeMap<SubjectStripeId, StripeMvccVector>, CoreError> {
    let mut out = BTreeMap::new();
    let mut puffin_keys: Vec<(SubjectStripeId, String)> = Vec::new();
    for (&stripe, record) in &partitions.stripe_vectors {
        match &record.vector {
            VectorRef::Inline { bytes } => {
                out.insert(stripe, StripeMvccVector::decode(bytes)?);
            }
            VectorRef::Puffin { object_key, .. } => {
                puffin_keys.push((stripe, object_key.clone()));
            }
        }
    }
    let mut pending = puffin_keys.into_iter();
    let mut join_set: JoinSet<Result<(SubjectStripeId, StripeMvccVector), CoreError>> =
        JoinSet::new();
    loop {
        while join_set.len() < MAX_CONCURRENT_VECTOR_FETCHES {
            let Some((stripe, key)) = pending.next() else {
                break;
            };
            let store_cloned = Arc::clone(store);
            join_set.spawn(async move {
                let raw = fetch(&store_cloned, &key).await?;
                let vector = StripeMvccVector::decode(&raw)?;
                Ok((stripe, vector))
            });
        }
        let Some(joined) = join_set.join_next().await else {
            break;
        };
        let (stripe, vector) =
            joined.map_err(|e| CoreError::Storage(format!("vector fetch task failed: {e}")))??;
        out.insert(stripe, vector);
    }
    Ok(out)
}

pub(crate) async fn fetch(store: &Arc<dyn ObjectStore>, key: &str) -> Result<Bytes, CoreError> {
    let result = store
        .get(&Path::from(key))
        .await
        .map_err(|e| store_err(&e))?;
    result.bytes().await.map_err(|e| store_err(&e))
}

impl WarptileEngine {
    /// Opens an existing catalog in read-only fast-query mode without bootstrapping, skipping
    /// `cs/` and `pack/` KV partitions via [`CatalogPartitions::load_query_minimal`], skipping
    /// `wal/` crash-tail `LIST` discovery, and avoiding double-cloning partition maps.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if the catalog manifest has not been initialized, or
    /// storage/decoding errors.
    pub async fn open_readonly(
        store: Arc<dyn ObjectStore>,
        kv: ObjectStoreCatalogKv,
        config: EngineConfig,
    ) -> Result<Self, CoreError> {
        let manifests = ManifestManager::new(kv, "");
        let snapshot = manifests
            .load_latest()
            .await?
            .ok_or_else(|| CoreError::NotFound("catalog manifest not initialized".to_owned()))?;

        let partitions =
            CatalogPartitions::load_query_minimal(&manifests, &snapshot.partitions).await?;
        let vectors = load_vectors(&store, &partitions).await?;
        let mut wal = if snapshot.wal_segments.is_empty() {
            ShardedMemWal::new(snapshot.last_lsn.saturating_add(1))
        } else {
            let is_folded = |e: &WalEntry| {
                if e.shard.stripe == WINDOW_GLOBAL_STRIPE {
                    e.lsn <= snapshot.window_global_folded_lsn
                } else {
                    e.lsn <= partitions.folded_lsn(e.shard.stripe)
                }
            };
            ShardedMemWal::recover(&store, &snapshot.wal_segments, is_folded).await?
        };
        wal.ensure_next_lsn(snapshot.last_lsn.saturating_add(1));

        let packs =
            BlobPackManager::with_descriptors(store.clone(), DATA_PREFIX, std::iter::empty());
        let tile_cache = Arc::new(LruSuperTileCache::new(
            store.clone(),
            config.tile_cache_capacity,
        ));
        let staged = snapshot.clone();
        Ok(Self {
            store,
            manifests,
            packs,
            compactor: StripeCompactor::new(),
            cryptor: None,
            committed: Arc::new(snapshot),
            committed_partitions: CatalogPartitions::default(),
            staged,
            partitions,
            dirty_partitions: DirtyPartitions::default(),
            vectors,
            dirty_vectors: BTreeSet::new(),
            staged_annotations: BTreeMap::new(),
            tile_cache,
            wal,
            config,
            query_override: None,
        })
    }

    /// Opens an existing catalog in read-only fast-query mode from a parsed [`StoreUri`].
    ///
    /// # Errors
    /// Returns object-store initialization, [`CoreError::NotFound`], or decoding errors.
    pub async fn open_readonly_uri(
        uri: &StoreUri,
        config: EngineConfig,
    ) -> Result<Self, CoreError> {
        let (store, kv) = uri.build_store_and_kv()?;
        Self::open_readonly(store, kv, config).await
    }

    /// Number of cold `.wtl.col` auxiliary sidecar `GET` requests executed since open.
    #[must_use]
    pub fn cold_aux_fetches(&self) -> u64 {
        self.tile_cache.cold_aux_fetches()
    }
}

#[expect(
    clippy::too_many_arguments,
    clippy::too_many_lines,
    reason = "pre-flush durable WAL crash recovery replay across catalog subsystems"
)]
pub(crate) fn replay_tail_entries(
    entries: &[WalEntry],
    staged: &mut ManifestSnapshot,
    partitions: &mut CatalogPartitions,
    dirty_partitions: &mut DirtyPartitions,
    vectors: &mut BTreeMap<SubjectStripeId, StripeMvccVector>,
    dirty_vectors: &mut BTreeSet<SubjectStripeId>,
    staged_annotations: &mut BTreeMap<WindowId, BTreeMap<AlleleUid, ConsequenceSet>>,
    packs: &mut BlobPackManager,
    wal: &mut ShardedMemWal,
) -> Result<(), CoreError> {
    let mut wal_to_restore = Vec::new();
    for entry in entries {
        if entry.lsn <= staged.last_lsn {
            continue;
        }
        match &entry.record {
            WalRecord::RegisterCallset(reg) => {
                if let Some(old_id) = reg.replaces
                    && let Some(mut old_desc) = partitions.callsets.get(&old_id).cloned()
                {
                    old_desc.status = CallsetStatus::Replaced { by: reg.callset_id };
                    partitions.upsert_callset(old_desc, dirty_partitions);
                }
                if let Some(sha) = reg.header_template_sha256 {
                    staged
                        .header_templates
                        .entry(sha)
                        .and_modify(|e| e.ref_count = e.ref_count.saturating_add(1))
                        .or_insert(HeaderTemplateEntry {
                            first_callset: reg.callset_id,
                            ref_count: 1,
                        });
                }
                if let (Some(loc), Some(cap_bytes)) = (reg.location, &reg.unsealed_capsule) {
                    packs.restore_open_capsule(loc, reg.callset_id, cap_bytes)?;
                }
                partitions.upsert_callset(
                    CallsetDescriptor {
                        callset_id: reg.callset_id,
                        subject: reg.subject,
                        modality: reg.modality,
                        partition: reg.partition,
                        location: reg.location,
                        status: CallsetStatus::Active,
                        header_template_sha256: reg.header_template_sha256,
                    },
                    dirty_partitions,
                );
                let stripe = reg.subject.stripe_id()?;
                let local = reg.subject.local_id();
                let vec = vectors
                    .entry(stripe)
                    .or_insert_with(|| StripeMvccVector::new(stripe));
                vec.untombstone(local);
                if reg.partition == PartitionKind::GermlineDiploid {
                    vec.activate(local, reg.modality);
                } else {
                    vec.register_subject(local);
                }
                dirty_vectors.insert(stripe);
            }
            WalRecord::SetKaryotype { subject, karyotype } => {
                partitions.set_karyotype(*subject, *karyotype, dirty_partitions);
            }
            WalRecord::RetireCallset { callset_id, reason } => {
                if let Some(desc) = partitions.callsets.get(callset_id).cloned()
                    && *reason == RetireReason::Deleted
                {
                    let mut updated = desc.clone();
                    updated.status = CallsetStatus::Deleted;
                    partitions.upsert_callset(updated, dirty_partitions);
                    if let Ok(stripe) = desc.subject.stripe_id()
                        && let Some(vec) = vectors.get_mut(&stripe)
                    {
                        if SlotKind::of(desc.partition) == SlotKind::Germline {
                            vec.deactivate(desc.subject.local_id(), desc.modality);
                        }
                        dirty_vectors.insert(stripe);
                    }
                }
            }
            WalRecord::TombstoneSubject { subject, shredded } => {
                let stripe = subject.stripe_id()?;
                let local: LocalSubjectId = subject.local_id();
                if *shredded {
                    staged.shredded_subjects.insert(*subject);
                    partitions.scrub_karyotype(*subject, dirty_partitions);
                    let cids: Vec<CallsetId> = partitions.callsets_of(*subject).to_vec();
                    for cid in cids {
                        if let Some(mut d) = partitions.callsets.get(&cid).cloned() {
                            d.status = CallsetStatus::Shredded;
                            partitions.upsert_callset(d, dirty_partitions);
                        }
                    }
                }
                if let Some(vec) = vectors.get_mut(&stripe) {
                    if *shredded {
                        for m in ModalitySlot::ALL {
                            vec.deactivate(local, m);
                        }
                    }
                    vec.tombstone(local);
                    dirty_vectors.insert(stripe);
                }
            }
            WalRecord::FieldSwap {
                super_tile,
                field,
                name,
                object_key,
                version,
                byte_len,
                raw_passthrough,
            } => {
                let entry =
                    staged
                        .columns
                        .entry(*field)
                        .or_insert_with(|| DetachedColumnDescriptor {
                            field: *field,
                            name: name.clone(),
                            versions: BTreeMap::new(),
                        });
                if !name.is_empty() {
                    name.clone_into(&mut entry.name);
                }
                entry.versions.insert(
                    *super_tile,
                    ColumnVersionRef {
                        object_key: object_key.clone(),
                        version: *version,
                        byte_len: *byte_len,
                        raw_passthrough: *raw_passthrough,
                    },
                );
            }
            WalRecord::AlleleAnnotation {
                window,
                allele_uid,
                consequences,
            } => {
                staged_annotations
                    .entry(*window)
                    .or_default()
                    .insert(*allele_uid, *consequences);
            }
            WalRecord::CapsuleDelta { .. } | WalRecord::PloidyDelta { .. } => {}
        }
        wal_to_restore.push(entry.clone());
    }
    if !wal_to_restore.is_empty() {
        wal.restore(wal_to_restore);
    }
    Ok(())
}
