//! Opening an existing catalog: snapshot, MVCC vectors, referenced `.wal` segments, and the
//! acknowledged crash tail. Replay of individual records lives in [`crate::engine_replay`].

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use bytes::Bytes;
use object_store::ObjectStore;
use object_store::ObjectStoreExt as _;
use object_store::path::Path;
use tokio::task::JoinSet;
use warptile_core::{CoreError, SubjectStripeId};

use crate::blob_pack::BlobPackManager;
use crate::callset_stored::StoredPages;
use crate::compactor::StripeCompactor;
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::{DATA_PREFIX, EngineConfig, WarptileEngine};
use crate::engine_replay::OpenedState;
use crate::engine_writer::WriterState;
use crate::frame::store_err;
use crate::kv::ObjectStoreCatalogKv;
use crate::manifest::{ManifestManager, ManifestSnapshot, VectorRef};
use crate::memwal::WalSegmentRef;
use crate::memwal::{ShardedMemWal, WINDOW_GLOBAL_STRIPE, WalEntry};
use crate::memwal_segment::fetch_segments;
use crate::partitions::{CatalogPartitions, DirtyPartitions};
use crate::store_uri::StoreUri;
use crate::tile_cache::LruSuperTileCache;

mod window;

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

/// Loads the referenced WAL segments of `snapshot`, split into entries whose catalog changes the
/// snapshot already includes (and that no compaction folded) and entries still to be replayed.
async fn load_referenced_wal(
    store: &Arc<dyn ObjectStore>,
    snapshot: &ManifestSnapshot,
    partitions: &CatalogPartitions,
) -> Result<(Vec<WalEntry>, Vec<WalEntry>), CoreError> {
    let loaded = fetch_segments(store, &snapshot.wal_segments).await?;
    let (applied, unapplied): (Vec<_>, Vec<_>) = loaded
        .into_iter()
        .flatten()
        .partition(|e| e.lsn <= snapshot.last_lsn);
    let live = applied
        .into_iter()
        .filter(|e| {
            let folded = if e.shard.stripe == WINDOW_GLOBAL_STRIPE {
                snapshot.window_global_folded_lsn
            } else {
                partitions.folded_lsn(e.shard.stripe)
            };
            e.lsn > folded
        })
        .collect();
    Ok((live, unapplied))
}

/// Segments acknowledged since `snapshot`, which must have an open writer.
async fn unreferenced_tail(
    store: &Arc<dyn ObjectStore>,
    snapshot: &ManifestSnapshot,
) -> Result<Vec<(WalSegmentRef, Vec<WalEntry>)>, CoreError> {
    let known: BTreeSet<String> = snapshot
        .wal_segments
        .iter()
        .map(|s| s.object_key.clone())
        .collect();
    ShardedMemWal::discover_tail(
        store,
        DATA_PREFIX,
        snapshot.last_lsn,
        snapshot.wal_floor_epoch,
        &known,
    )
    .await
}

fn wal_after(snapshot: &ManifestSnapshot, live: Vec<WalEntry>) -> ShardedMemWal {
    let mut wal = ShardedMemWal::new(1);
    wal.restore(live);
    wal.ensure_next_lsn(snapshot.last_lsn.saturating_add(1));
    wal
}

/// Attempts at opening while other processes keep replacing the snapshot being read.
const OPEN_ATTEMPTS: u32 = 5;

impl WarptileEngine {
    /// Opens the latest snapshot. A concurrent commit may delete objects of the snapshot being
    /// read; in that case the newer snapshot is opened instead.
    pub(crate) async fn open_latest(
        store: Arc<dyn ObjectStore>,
        manifests: ManifestManager<ObjectStoreCatalogKv>,
        writer: WriterState,
        config: EngineConfig,
    ) -> Result<Self, CoreError> {
        let on_demand = config.callsets_on_demand;
        let mut attempt = 1;
        loop {
            let snapshot = load_existing(&manifests).await?;
            let seq = snapshot.seq;
            match Box::pin(Self::load_state(&store, &manifests, snapshot, on_demand)).await {
                Ok(state) => {
                    return Ok(Self::from_state(store, manifests, writer, config, state));
                }
                // An unreferenced WAL segment was listed and then deleted by the engine that had
                // already folded it. That may leave no newer snapshot, so just look again.
                Err(CoreError::NotFound(_)) if attempt < OPEN_ATTEMPTS => attempt += 1,
                Err(_) if attempt < OPEN_ATTEMPTS && manifests.has_successor(seq).await? => {
                    attempt += 1;
                }
                Err(e) => return Err(e),
            }
        }
    }

    async fn load_state(
        store: &Arc<dyn ObjectStore>,
        manifests: &ManifestManager<ObjectStoreCatalogKv>,
        snapshot: ManifestSnapshot,
        on_demand: bool,
    ) -> Result<OpenedState, CoreError> {
        let partitions = if on_demand {
            let pages = StoredPages::new(store, manifests.kv());
            Box::pin(CatalogPartitions::load_on_demand(
                manifests, &snapshot, &pages,
            ))
            .await?
        } else {
            Box::pin(CatalogPartitions::load(manifests, &snapshot.partitions)).await?
        };
        let vectors = load_vectors(store, &partitions).await?;
        let (live, mut unapplied) = load_referenced_wal(store, &snapshot, &partitions).await?;
        let mut state = OpenedState {
            wal: wal_after(&snapshot, live),
            packs: BlobPackManager::with_descriptors(
                store.clone(),
                DATA_PREFIX,
                partitions.blob_packs.values().cloned(),
            ),
            staged: snapshot.clone(),
            committed_partitions: partitions.clone(),
            partitions,
            dirty_partitions: DirtyPartitions::default(),
            vectors,
            dirty_vectors: BTreeSet::new(),
            staged_annotations: BTreeMap::new(),
            committed: snapshot,
        };

        // Segments acknowledged since the snapshot. Without an open writer there are none.
        if state.committed.wal_open {
            let tail = unreferenced_tail(store, &state.committed).await?;
            for (seg, entries) in tail {
                state.staged.next_wal_segment = state
                    .staged
                    .next_wal_segment
                    .max(seg.segment_id.saturating_add(1));
                state.staged.wal_segments.push(seg);
                unapplied.extend(
                    entries
                        .into_iter()
                        .filter(|e| e.lsn > state.committed.last_lsn),
                );
            }
        }
        unapplied.sort_by_key(|e| e.lsn);
        state.find_unlogged_packs(&unapplied).await?;
        state.replay(unapplied)?;
        Ok(state)
    }

    fn from_state(
        store: Arc<dyn ObjectStore>,
        manifests: ManifestManager<ObjectStoreCatalogKv>,
        writer: WriterState,
        config: EngineConfig,
        state: OpenedState,
    ) -> Self {
        let mut wal = state.wal;
        wal.writer_epoch = state.committed.writer_epoch;
        let tile_cache = LruSuperTileCache::new(store.clone(), config.tile_cache_capacity)
            .with_max_bytes(config.tile_cache_max_bytes)
            .with_local_root(manifests.kv().local_root_of(&store));
        Self {
            query_override: None,
            store,
            manifests,
            packs: state.packs,
            compactor: StripeCompactor::new(),
            cryptor: None,
            committed: Arc::new(state.committed),
            committed_partitions: state.committed_partitions,
            staged: state.staged,
            partitions: state.partitions,
            dirty_partitions: state.dirty_partitions,
            vectors: state.vectors,
            dirty_vectors: state.dirty_vectors,
            staged_annotations: state.staged_annotations,
            tile_cache: Arc::new(tile_cache),
            wal,
            config,
            writer,
            redactions: None,
            added_people: Box::default(),
            guard: None,
            held: None,
        }
    }

    /// Opens an existing catalog in read-only fast-query mode without bootstrapping, skipping
    /// `cs/` and `pack/` KV partitions via [`CatalogPartitions::load_query_minimal`] and avoiding
    /// double-cloning partition maps. While a writer is active, or after one was interrupted, the
    /// acknowledged changes that no snapshot holds yet are replayed as in a normal open.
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
        let mut attempt = 1;
        loop {
            let snapshot = load_existing(&manifests).await?;
            let seq = snapshot.seq;
            match Self::load_query_state(&store, &manifests, snapshot).await {
                Ok(state) => {
                    let writer = WriterState::new()?;
                    return Ok(Self::from_state(store, manifests, writer, config, state));
                }
                Err(CoreError::NotFound(_)) if attempt < OPEN_ATTEMPTS => attempt += 1,
                Err(_) if attempt < OPEN_ATTEMPTS && manifests.has_successor(seq).await? => {
                    attempt += 1;
                }
                Err(e) => return Err(e),
            }
        }
    }

    async fn load_query_state(
        store: &Arc<dyn ObjectStore>,
        manifests: &ManifestManager<ObjectStoreCatalogKv>,
        snapshot: ManifestSnapshot,
    ) -> Result<OpenedState, CoreError> {
        if snapshot.wal_open && !unreferenced_tail(store, &snapshot).await?.is_empty() {
            return Box::pin(Self::load_state(store, manifests, snapshot, false)).await;
        }
        let partitions = Box::pin(CatalogPartitions::load_query_minimal(
            manifests,
            &snapshot.partitions,
        ))
        .await?;
        let vectors = load_vectors(store, &partitions).await?;
        let (live, unapplied) = load_referenced_wal(store, &snapshot, &partitions).await?;
        if !unapplied.is_empty() {
            return Box::pin(Self::load_state(store, manifests, snapshot, false)).await;
        }
        Ok(OpenedState {
            wal: wal_after(&snapshot, live),
            packs: BlobPackManager::with_descriptors(
                store.clone(),
                DATA_PREFIX,
                std::iter::empty(),
            ),
            staged: snapshot.clone(),
            committed: snapshot,
            committed_partitions: CatalogPartitions::default(),
            partitions,
            dirty_partitions: DirtyPartitions::default(),
            vectors,
            dirty_vectors: BTreeSet::new(),
            staged_annotations: BTreeMap::new(),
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
        let (store, kv) = uri.build_existing()?;
        Self::open_readonly(store, kv, config).await
    }

    /// Number of cold `.wtl.col` auxiliary sidecar `GET` requests executed since open.
    #[must_use]
    pub fn cold_aux_fetches(&self) -> u64 {
        self.tile_cache.cold_aux_fetches()
    }
}

async fn load_existing(
    manifests: &ManifestManager<ObjectStoreCatalogKv>,
) -> Result<ManifestSnapshot, CoreError> {
    manifests
        .load_latest()
        .await?
        .ok_or_else(|| CoreError::NotFound("catalog manifest not initialized".to_owned()))
}
