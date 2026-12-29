//! Million-sample V9 region-scoped lazy shard hydration (`WMDR` + `WALP`/`WCSP`, `#29`).
//!
//! Avoids hydrating flat `PartitionPointers` (callsets, packs, untouched windows, untouched
//! contigs) on hot read paths (`warptile an`, `beacon-v2`, `export --region`) so opening 1M+
//! sample stores takes `< 10 ms` and `< 50 MB` RAM.

use std::collections::{BTreeMap, BTreeSet};
use std::ops::RangeInclusive;
use std::sync::Arc;

use croaring::Bitmap;
use object_store::ObjectStore;
use warptile_core::{CoreError, ModalitySlot, WindowId};

use crate::blob_pack::BlobPackManager;
use crate::callset_stored::StoredPages;
use crate::compactor::StripeCompactor;
use crate::engine::{DATA_PREFIX, EngineConfig, WarptileEngine, load_vectors};
use crate::engine_writer::WriterState;
use crate::kv::ObjectStoreCatalogKv;
use crate::manifest::{ManifestManager, ManifestSnapshot};
use crate::manifest_directory::{DirectoryIoStats, PagedCatalogDirectory};
use crate::memwal::ShardedMemWal;
use crate::partitions::{CatalogPartitions, DirtyPartitions};
use crate::store_uri::StoreUri;
use crate::tile_cache::LruSuperTileCache;

/// Attempts when concurrent commits supersede a snapshot mid-open.
const LAZY_OPEN_ATTEMPTS: u32 = 5;

/// Telemetry returned alongside a V9 region-scoped lazy open.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct LazyOpenStats {
    /// `true` when hydrated directly from the V9 2-level `WMDR` directory (zero flat load).
    pub used_v9_directory: bool,
    /// L1 directory shard I/O counters observed during open.
    pub dir_io: DirectoryIoStats,
}

impl WarptileEngine {
    /// Opens an existing store in read-only mode, hydrating ONLY the tile & annotation L2 pages
    /// overlapping `windows` directly through the V9 2-level `WMDR` directory (`#29`).
    ///
    /// - Never reads `callset_shards`, `subject_shards`, `pack_shards`, or untouched contig
    ///   annotation shards.
    /// - Falls back seamlessly to [`Self::open_readonly_windows`] / [`Self::open_readonly_uri`]
    ///   for legacy v0.2–v0.4 stores or stores with active/uncompacted WAL segments.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if the store is uninitialized, or storage/codec errors.
    pub async fn open_lazy_windows(
        uri: &StoreUri,
        config: EngineConfig,
        windows: Vec<RangeInclusive<WindowId>>,
    ) -> Result<(Self, LazyOpenStats), CoreError> {
        let (store, kv) = uri.build_existing()?;
        Self::open_lazy_windows_with(store, kv, config, windows).await
    }

    /// Like [`Self::open_lazy_windows`], over pre-built `store` and `kv` handles.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if the store is uninitialized, or storage/codec errors.
    pub async fn open_lazy_windows_with(
        store: Arc<dyn ObjectStore>,
        kv: ObjectStoreCatalogKv,
        config: EngineConfig,
        windows: Vec<RangeInclusive<WindowId>>,
    ) -> Result<(Self, LazyOpenStats), CoreError> {
        let manifests = ManifestManager::new(kv.clone(), "");
        let mut attempt = 1_u32;
        loop {
            let snapshot = manifests.load_latest().await?.ok_or_else(|| {
                CoreError::NotFound("catalog manifest not initialized".to_owned())
            })?;
            let seq = snapshot.seq;
            if is_quiescent_v9(&store, &snapshot).await? {
                match Self::hydrate_v9_windows(&store, &manifests, snapshot, &config, &windows)
                    .await
                {
                    Ok(res) => return Ok(res),
                    Err(CoreError::NotFound(_)) if attempt < LAZY_OPEN_ATTEMPTS => attempt += 1,
                    Err(_)
                        if attempt < LAZY_OPEN_ATTEMPTS && manifests.has_successor(seq).await? =>
                    {
                        attempt += 1;
                    }
                    Err(e) => return Err(e),
                }
            } else {
                // Legacy flat manifest or active WAL: fall back cleanly.
                let engine = match windows.as_slice() {
                    [only] => {
                        Self::open_readonly_windows_with(store, kv, config, only.clone()).await?
                    }
                    _ => Self::open_readonly(store, kv, config).await?,
                };
                return Ok((engine, LazyOpenStats::default()));
            }
        }
    }

    /// Hydrates a single `window` from an already-opened `lazy_directory: true` V9 engine into a
    /// lightweight region-scoped [`WarptileEngine`] without touching any other window or any
    /// callset/pack shards (used by lazy V9 Beacon v2 servers, `#29`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or KV/decoding errors.
    pub async fn hydrate_single_window(&self, window: WindowId) -> Result<Self, CoreError> {
        let snapshot = (*self.committed).clone();
        let (engine, _) = Self::hydrate_v9_windows(
            &self.store,
            &self.manifests,
            snapshot,
            &self.config,
            &[window..=window],
        )
        .await?;
        Ok(engine)
    }

    /// Counts distinct active subjects on a `lazy_directory: true` V9 engine by reading ONLY the
    /// `Vectors` L1/L2 pages (`0` tile, callset, pack, or annotation shard reads).
    ///
    /// # Errors
    /// Returns KV or vector decoding errors.
    pub async fn count_active_subjects_lazy(&self) -> Result<u64, CoreError> {
        let Some(dir_root) = self.committed.directory.as_deref() else {
            return Ok(0);
        };
        let mut dir = PagedCatalogDirectory::new(dir_root.clone());
        let ptrs = dir.to_vector_pointers_only(&self.manifests).await?;
        let pages = StoredPages::new(&self.store, self.manifests.kv());
        let parts =
            CatalogPartitions::load_for_reading(&self.manifests, &ptrs, pages, false).await?;
        let vectors = load_vectors(&self.store, &parts).await?;
        let mut total = 0_u64;
        for vec in vectors.values() {
            let mut union = Bitmap::new();
            for slot in ModalitySlot::ALL {
                union.or_inplace(&vec.effective_active(slot));
            }
            total = total.saturating_add(union.cardinality());
        }
        Ok(total)
    }

    async fn hydrate_v9_windows(
        store: &Arc<dyn ObjectStore>,
        manifests: &ManifestManager<ObjectStoreCatalogKv>,
        mut snapshot: ManifestSnapshot,
        config: &EngineConfig,
        windows: &[RangeInclusive<WindowId>],
    ) -> Result<(Self, LazyOpenStats), CoreError> {
        let dir_root = snapshot
            .directory
            .as_deref()
            .cloned()
            .ok_or_else(|| CoreError::Codec("missing V9 directory root".to_owned()))?;
        let mut dir = PagedCatalogDirectory::new(dir_root);
        let scoped_ptrs = dir.to_window_scoped_pointers(manifests, windows).await?;
        let dir_io = dir.stats();
        snapshot.partitions = scoped_ptrs;
        let pages = StoredPages::new(store, manifests.kv());
        let mut partitions =
            CatalogPartitions::load_for_reading(manifests, &snapshot.partitions, pages, false)
                .await?;
        let in_scope = |w: &WindowId| windows.iter().any(|r| r.contains(w));
        partitions.super_tiles.retain(|id, _| in_scope(&id.window));
        partitions.annotations.retain(|w, _| in_scope(w));
        let vectors = load_vectors(store, &partitions).await?;

        let mut wal = ShardedMemWal::new(1);
        wal.ensure_next_lsn(snapshot.last_lsn.saturating_add(1));
        wal.writer_epoch = snapshot.writer_epoch;
        let tile_cache = LruSuperTileCache::new(Arc::clone(store), config.tile_cache_capacity)
            .with_max_bytes(config.tile_cache_max_bytes)
            .with_local_root(manifests.kv().local_root_of(store));

        let engine = Self {
            store: Arc::clone(store),
            manifests: manifests.clone(),
            packs: BlobPackManager::new(Arc::clone(store), DATA_PREFIX),
            compactor: StripeCompactor::new(),
            cryptor: None,
            committed: Arc::new(snapshot.clone()),
            committed_partitions: CatalogPartitions::default(),
            staged: snapshot,
            partitions,
            dirty_partitions: DirtyPartitions::default(),
            vectors,
            dirty_vectors: BTreeSet::new(),
            staged_annotations: BTreeMap::new(),
            staged_meta: Box::default(),
            tile_cache: Arc::new(tile_cache),
            wal,
            config: config.clone(),
            query_override: None,
            call_filter: None,
            writer: WriterState::new()?,
            redactions: None,
            added_people: Box::default(),
            deactivated: Box::default(),
            counted_tiles: Box::default(),
            guard: None,
            held: None,
            lazy_readonly: false,
        };
        Ok((
            engine,
            LazyOpenStats {
                used_v9_directory: true,
                dir_io,
            },
        ))
    }

    async fn open_readonly_windows_with(
        store: Arc<dyn ObjectStore>,
        kv: ObjectStoreCatalogKv,
        config: EngineConfig,
        windows: RangeInclusive<WindowId>,
    ) -> Result<Self, CoreError> {
        let mut engine = Self::open_readonly(store, kv, config).await?;
        engine
            .partitions
            .super_tiles
            .retain(|id, _| windows.contains(&id.window));
        engine
            .partitions
            .annotations
            .retain(|w, _| windows.contains(w));
        Ok(engine)
    }
}

/// Returns `true` when `snapshot` has a V9 2-level directory and no pending WAL tail to replay.
async fn is_quiescent_v9(
    store: &Arc<dyn ObjectStore>,
    snapshot: &ManifestSnapshot,
) -> Result<bool, CoreError> {
    if snapshot.directory.is_none() || !snapshot.wal_segments.is_empty() {
        return Ok(false);
    }
    if !snapshot.wal_open {
        return Ok(true);
    }
    let known: BTreeSet<String> = snapshot
        .wal_segments
        .iter()
        .map(|s| s.object_key.clone())
        .collect();
    let tail = ShardedMemWal::discover_tail(
        store,
        DATA_PREFIX,
        snapshot.last_lsn,
        snapshot.wal_floor_epoch,
        &known,
    )
    .await?;
    Ok(tail.is_empty())
}
