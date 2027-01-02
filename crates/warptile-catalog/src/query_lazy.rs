//! Million-sample V9 region-scoped lazy shard hydration (`WMDR` + `WALP`/`WCSP`, `#29`).
//!
//! Avoids hydrating flat `PartitionPointers` (callsets, packs, untouched windows, untouched
//! contigs) on hot read paths (`warptile an`, `beacon-v2`, `export --regions`) so opening 1M+
//! sample stores takes `< 10 ms` and `< 50 MB` RAM.

use std::collections::{BTreeMap, BTreeSet};
use std::ops::RangeInclusive;
use std::sync::Arc;

use object_store::ObjectStore;
use warptile_codec::RoaringBitmap;
use warptile_core::duo::ConsentMask;
use warptile_core::{CoreError, ModalitySlot, SnapshotSeq, SubjectStripeId, WindowId};

use crate::blob_pack::BlobPackManager;
use crate::callset_stored::StoredPages;
use crate::commit_guard::{CommitGuard, Guarded};
use crate::compactor::StripeCompactor;
use crate::deletion_vectors::StripeMvccVector;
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

/// Commit guard attached to every window-scoped lazy engine so accidental mutations/flushes fail
/// closed without blocking read-only `QueryContext` evaluations on the hydrated windows (`M13`).
#[derive(Debug)]
struct ReadOnlyWindowGuard;

impl CommitGuard for ReadOnlyWindowGuard {
    fn before_commit(&self, _seq: u64) -> Guarded<'_> {
        Box::pin(async {
            Err(CoreError::Storage(
                "window-scoped lazy WarptileEngine is read-only; reopen full engine before \
                 mutating or flushing"
                    .to_owned(),
            ))
        })
    }

    fn before_log(&self) -> Guarded<'_> {
        Box::pin(async {
            Err(CoreError::Storage(
                "window-scoped lazy WarptileEngine is read-only; WAL writes are forbidden"
                    .to_owned(),
            ))
        })
    }
}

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
    /// - Marks the returned engine read-only (mutations and `flush()` fail closed).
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
                match Self::hydrate_v9_windows(
                    &store, &manifests, snapshot, &config, &windows, None, None,
                )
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
                let mut engine = match windows.as_slice() {
                    [only] => {
                        Self::open_readonly_windows_with(store, kv, config, only.clone()).await?
                    }
                    _ => Self::open_readonly(store, kv, config).await?,
                };
                mark_window_engine_readonly(&mut engine);
                return Ok((engine, LazyOpenStats::default()));
            }
        }
    }

    /// Checks the latest committed manifest sequence in KV without hydrating partitions (`H6`).
    ///
    /// # Errors
    /// Returns KV errors.
    pub async fn latest_manifest_seq(&self) -> Result<Option<SnapshotSeq>, CoreError> {
        self.manifests.latest_seq().await
    }

    /// Reopens a fresh read-only root engine, lazy or not, with the same storage, KV, config, and
    /// cryptor (`H6`).
    ///
    /// Used by long-running services (e.g., Beacon v2) to reload cleanly after commits,
    /// GDPR erasures, or page cleanups supersede the previous snapshot.
    ///
    /// # Errors
    /// Returns storage, KV, or decoding errors.
    pub async fn reopen_lazy_root(&self) -> Result<Self, CoreError> {
        let mut fresh = Self::open_readonly(
            Arc::clone(&self.store),
            self.manifests.kv().clone(),
            self.config.clone(),
        )
        .await?;
        if let Some(cryptor) = &self.cryptor {
            fresh.set_cryptor(Some(Arc::clone(cryptor)));
        }
        Ok(fresh)
    }

    /// Loads only the subject state vectors (`Vectors` L1/L2 pages, `0` tile/callset/pack reads)
    /// once per manifest snapshot so cached lazy window engines share them (`M2`).
    ///
    /// # Errors
    /// Returns KV or vector decoding errors.
    pub async fn load_vectors_lazy(
        &self,
    ) -> Result<BTreeMap<SubjectStripeId, StripeMvccVector>, CoreError> {
        let Some(dir_root) = self.committed.directory.as_deref() else {
            return Ok(self.vectors.clone());
        };
        let mut dir = PagedCatalogDirectory::new(dir_root.clone());
        let ptrs = dir.to_vector_pointers_only(&self.manifests).await?;
        let pages = StoredPages::new(&self.store, self.manifests.kv());
        let parts =
            CatalogPartitions::load_for_reading(&self.manifests, &ptrs, pages, false).await?;
        load_vectors(&self.store, &parts).await
    }

    /// Hydrates a single `window` from an already-opened `lazy_directory: true` V9 engine into a
    /// lightweight read-only [`WarptileEngine`] without touching any other window or any
    /// callset/pack shards (`#29`). Shares `self`'s tile cache so total cache memory stays bounded.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or KV/decoding errors.
    pub async fn hydrate_single_window(&self, window: WindowId) -> Result<Self, CoreError> {
        self.hydrate_single_window_shared(window, None).await
    }

    /// Like [`Self::hydrate_single_window`], reusing preloaded `shared_vectors` and `self`'s
    /// single [`LruSuperTileCache`] across all cached windows (`M2`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or KV/decoding errors.
    pub async fn hydrate_single_window_shared(
        &self,
        window: WindowId,
        shared_vectors: Option<&BTreeMap<SubjectStripeId, StripeMvccVector>>,
    ) -> Result<Self, CoreError> {
        let snapshot = (*self.committed).clone();
        let (mut engine, _) = Self::hydrate_v9_windows(
            &self.store,
            &self.manifests,
            snapshot,
            &self.config,
            &[window..=window],
            Some(Arc::clone(&self.tile_cache)),
            shared_vectors,
        )
        .await?;
        if let Some(cryptor) = &self.cryptor {
            engine.set_cryptor(Some(Arc::clone(cryptor)));
        }
        Ok(engine)
    }

    /// Counts distinct active subjects on a `lazy_directory: true` V9 engine by reading ONLY the
    /// `Vectors` L1/L2 pages (`0` tile, callset, pack, or annotation shard reads).
    ///
    /// # Errors
    /// Returns KV or vector decoding errors.
    pub async fn count_active_subjects_lazy(&self) -> Result<u64, CoreError> {
        let vectors = self.load_vectors_lazy().await?;
        Ok(count_active_in_vectors(&vectors, None))
    }

    /// Resolves germline carriers of `query` strictly within `allowed_stripes` (skipping all
    /// untouched stripes BEFORE any `.wtl` tile decode, `M5`), returning `(carriers, tiles_loaded)`.
    ///
    /// # Errors
    /// Propagates [`crate::QueryContext::carriers`] errors.
    pub fn query_carriers_in_stripes(
        &self,
        query: &crate::model::LocusQuery,
        allowed_stripes: Option<&BTreeSet<SubjectStripeId>>,
    ) -> Result<(Vec<crate::model::CarrierCall>, u64), CoreError> {
        let (window, _) = WindowId::from_linear_pos(query.contig, query.pos_0based);
        let Some(allowed) = allowed_stripes else {
            let ctx = self.query_context();
            let touched = ctx
                .stripes_in_window(window)
                .into_iter()
                .filter(|&st| self.partitions.tile_stripe_ref(window, st).is_some())
                .count();
            let carriers = ctx.carriers(query)?;
            return Ok((carriers, u64::try_from(touched).unwrap_or(u64::MAX)));
        };
        let filtered_vectors: BTreeMap<SubjectStripeId, StripeMvccVector> = self
            .vectors
            .iter()
            .filter(|(st, _)| allowed.contains(st))
            .map(|(&st, v)| (st, v.clone()))
            .collect();
        if filtered_vectors.is_empty() {
            return Ok((Vec::new(), 0));
        }
        let mut ctx = self.query_context();
        ctx.vectors = &filtered_vectors;
        let touched = filtered_vectors
            .keys()
            .filter(|&&st| self.partitions.tile_stripe_ref(window, st).is_some())
            .count();
        let carriers = ctx.carriers(query)?;
        Ok((carriers, u64::try_from(touched).unwrap_or(u64::MAX)))
    }

    #[allow(clippy::too_many_arguments)]
    async fn hydrate_v9_windows(
        store: &Arc<dyn ObjectStore>,
        manifests: &ManifestManager<ObjectStoreCatalogKv>,
        mut snapshot: ManifestSnapshot,
        config: &EngineConfig,
        windows: &[RangeInclusive<WindowId>],
        shared_tile_cache: Option<Arc<LruSuperTileCache>>,
        shared_vectors: Option<&BTreeMap<SubjectStripeId, StripeMvccVector>>,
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
        let vectors = match shared_vectors {
            Some(preloaded) => preloaded.clone(),
            None => load_vectors(store, &partitions).await?,
        };

        let mut wal = ShardedMemWal::new(1);
        wal.ensure_next_lsn(snapshot.last_lsn.saturating_add(1));
        wal.writer_epoch = snapshot.writer_epoch;
        let tile_cache = shared_tile_cache.unwrap_or_else(|| {
            Arc::new(
                LruSuperTileCache::new(Arc::clone(store), config.tile_cache_capacity)
                    .with_max_bytes(config.tile_cache_max_bytes)
                    .with_local_root(manifests.kv().local_root_of(store)),
            )
        });

        let mut writer = WriterState::new()?;
        writer.lost = true;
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
            tile_cache,
            wal,
            config: config.clone(),
            query_override: None,
            call_filter: None,
            assume_hom_ref: None,
            writer,
            redactions: None,
            added_people: Box::default(),
            deactivated: Box::default(),
            counted_tiles: Box::default(),
            guard: Some(Arc::new(ReadOnlyWindowGuard)),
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
        mark_window_engine_readonly(&mut engine);
        Ok(engine)
    }
}

fn mark_window_engine_readonly(engine: &mut WarptileEngine) {
    engine.writer.lost = true;
    engine.guard = Some(Arc::new(ReadOnlyWindowGuard));
}

/// Counts distinct active subjects across all modality slots from preloaded state vectors, only
/// those in `permitted` if given.
pub(crate) fn count_active_in_vectors(
    vectors: &BTreeMap<SubjectStripeId, StripeMvccVector>,
    permitted: Option<&ConsentMask>,
) -> u64 {
    let mut total = 0_u64;
    for (stripe, vec) in vectors {
        let mut union = RoaringBitmap::new();
        for slot in ModalitySlot::ALL {
            union.or_inplace(&vec.effective_active(slot));
        }
        total = total.saturating_add(match permitted {
            None => union.cardinality(),
            Some(mask) => {
                let locals = mask.by_stripe.get(stripe).into_iter().flatten();
                let active = locals.filter(|l| union.contains(u32::from(l.0))).count();
                u64::try_from(active).unwrap_or(u64::MAX)
            }
        });
    }
    total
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
