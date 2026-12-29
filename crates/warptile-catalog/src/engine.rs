//! [`WarptileEngine`]: unified MVCC catalog facade (construction, lazy open, crash recovery,
//! `EnvelopeCryptor` integration, and queries).

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path as FsPath;
use std::sync::Arc;
use std::time::Duration;

use bytes::Bytes;
use object_store::ObjectStore;
use object_store::memory::InMemory;
use smallvec::SmallVec;
use warptile_core::wire::{MAGIC_WARP_V1, MAGIC_WARPENC_V1};
use warptile_core::{
    AlleleUid, CallsetId, CatalogEpochId, ConsequenceClass, ConsequenceSet, ContigId,
    ContigPloidyKind, CoreError, EnvelopeCryptor, GlobalSubjectId, ParIntervals, SexKaryotype,
    StorageProfile, SubjectStripeId, SuperTileId, WindowId,
};
use warptile_stripe::{AlleleAnnotationTable, TileView};

use crate::blob_pack::BlobPackManager;
use crate::call_filter::CallFilter;
use crate::compactor::StripeCompactor;
use crate::deletion_vectors::StripeMvccVector;
use crate::engine_batch::DEFAULT_MANY_CHANGES;
use crate::engine_gc::DEFAULT_GC_GRACE;
pub(crate) use crate::engine_recover::load_vectors;
use crate::engine_shred::Redactions;
use crate::engine_writer::WriterState;
use crate::kv::{CasStrategy, ObjectStoreCatalogKv};
use crate::manifest::{
    CallsetDescriptor, ManifestManager, ManifestSnapshot, QueryPolicy, SuperTileDescriptor,
    VectorRef,
};
use crate::manifest_manager::now_epoch_ms;
use crate::memwal::ShardedMemWal;
use crate::model::{
    CallsetStatus, CarrierCall, EngineSummary, LocusQuery, LocusQueryResult, PlaneEntry, WitnessHit,
};
use crate::packed::PackLimits;
pub(crate) use crate::packed::read_stored as fetch;
use crate::partitions::{CatalogPartitions, DirtyPartitions};
use crate::query::{QueryContext, ScanSubjects};
use crate::query_eval::AssumeHomRef;
use crate::tile_cache::{
    DEFAULT_TILE_CACHE_CAPACITY, DEFAULT_TILE_CACHE_MAX_BYTES, LruSuperTileCache,
};
use crate::tile_codec::lookup_allele_plane_in_view;
use crate::tile_parts::TilePartLimits;
use crate::window_handover::CountedTiles;
use crate::window_summary_add::AddedPeople;
use crate::window_summary_change::DeactivatedPeople;

/// Object-store prefix for catalog data objects (packs, WAL, `.wtl` tiles, vectors, columns, annotations).
pub(crate) const DATA_PREFIX: &str = "data";

/// Default in-memory WAL byte ceiling (`64 MiB`) before automatic L0 -> `.wtl` minor compaction.
pub const DEFAULT_MAX_WAL_BYTES: u64 = 64 * 1024 * 1024;
/// Default per-shard WAL entry ceiling (`65,536`) before automatic L0 -> `.wtl` minor compaction.
pub const DEFAULT_MAX_SHARD_ENTRIES: usize = 65_536;

/// Engine configuration (applied when bootstrapping or opening a catalog).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EngineConfig {
    /// Coordinate/catalog epoch.
    pub epoch: CatalogEpochId,
    /// Pseudoautosomal regions.
    pub par: ParIntervals,
    /// Contig ploidy kinds.
    pub contig_kinds: BTreeMap<ContigId, ContigPloidyKind>,
    /// Query policy.
    pub policy: QueryPolicy,
    /// Storage fidelity and axis-retention profile persisted on bootstrap.
    pub storage_profile: StorageProfile,
    /// Manifest commit retries on CAS conflict.
    pub commit_retries: u32,
    /// Persist a durable `MAGIC_WAL_V1` `.wal` segment before returning [`crate::model::IngestReceipt`].
    pub durable_wal: bool,
    /// Maximum buffered `ShardedMemWal` byte footprint before automatic L0 -> `.wtl` minor compaction.
    pub max_wal_bytes: u64,
    /// Maximum entries in any `(WindowId, SubjectStripeId)` shard before automatic L0 -> `.wtl` compaction.
    pub max_shard_entries: usize,
    /// Maximum number of `.wtl` `TileView` instances cached in RAM.
    pub tile_cache_capacity: usize,
    /// Maximum total size of the cached `.wtl` tiles, and separately of their decoded sidecars.
    pub tile_cache_max_bytes: usize,
    /// Minimum age before garbage collection deletes an unreferenced object that this engine did
    /// not itself supersede. Must exceed the duration of the longest concurrent bulk load.
    pub gc_grace: Duration,
    /// Number of changes from which on [`WarptileEngine::change_callsets`] applies a batch in one
    /// compaction, because that costs less than a pass over the tiles for each.
    pub many_changes: usize,
    /// When bulk imports add a part to a tile instead of writing it again.
    pub tile_part_limits: TilePartLimits,
    /// How much data is packed into one object.
    pub pack_limits: PackLimits,
    /// Read catalog pages of callsets only when somebody asks for a callset in them. For a writer
    /// that concerns few people. A page that cannot be read fails the next commit, not the call that
    /// needs it, see [`CallsetTable::ensure_read`](crate::CallsetTable::ensure_read).
    pub callsets_on_demand: bool,
    /// When opening a V9 catalog with a 2-level [`crate::ManifestDirectoryRoot`], keep L1/L2
    /// directory shards unloaded on open (`O(1)` cold open, zero L1/L2 GETs) so callers resolve
    /// pages lazily through [`WarptileEngine::open_paged_directory`] and unified metadata APIs.
    pub lazy_directory: bool,
}

impl Default for EngineConfig {
    fn default() -> Self {
        Self {
            epoch: CatalogEpochId(0),
            par: ParIntervals::grch38(),
            contig_kinds: BTreeMap::new(),
            policy: QueryPolicy::default(),
            storage_profile: StorageProfile::ClinicalDual,
            commit_retries: 8,
            durable_wal: true,
            max_wal_bytes: DEFAULT_MAX_WAL_BYTES,
            max_shard_entries: DEFAULT_MAX_SHARD_ENTRIES,
            tile_cache_capacity: DEFAULT_TILE_CACHE_CAPACITY,
            tile_cache_max_bytes: DEFAULT_TILE_CACHE_MAX_BYTES,
            gc_grace: DEFAULT_GC_GRACE,
            many_changes: DEFAULT_MANY_CHANGES,
            tile_part_limits: TilePartLimits::default(),
            pack_limits: PackLimits::default(),
            callsets_on_demand: false,
            lazy_directory: false,
        }
    }
}

/// Unified MVCC engine over an `object_store` backend.
pub struct WarptileEngine {
    pub(crate) store: Arc<dyn ObjectStore>,
    pub(crate) manifests: ManifestManager<ObjectStoreCatalogKv>,
    pub(crate) packs: BlobPackManager,
    pub(crate) compactor: StripeCompactor,
    pub(crate) cryptor: Option<Arc<dyn EnvelopeCryptor>>,
    pub(crate) committed: Arc<ManifestSnapshot>,
    pub(crate) committed_partitions: CatalogPartitions,
    pub(crate) staged: ManifestSnapshot,
    pub(crate) partitions: CatalogPartitions,
    pub(crate) dirty_partitions: DirtyPartitions,
    pub(crate) vectors: BTreeMap<SubjectStripeId, StripeMvccVector>,
    pub(crate) dirty_vectors: BTreeSet<SubjectStripeId>,
    pub(crate) staged_annotations: BTreeMap<WindowId, BTreeMap<AlleleUid, ConsequenceSet>>,
    pub(crate) staged_meta: Box<crate::meta_catalog::StagedCatalogMeta>,
    pub(crate) tile_cache: Arc<LruSuperTileCache>,
    pub(crate) wal: ShardedMemWal,
    pub(crate) config: EngineConfig,
    /// Policy used by queries instead of the stored one; never persisted.
    pub(crate) query_override: Option<QueryPolicy>,
    /// Optional opt-in policy treating `Band0Uncallable` as hom-ref (`0/0`), never persisted.
    pub(crate) assume_hom_ref: Option<Arc<AssumeHomRef>>,
    pub(crate) call_filter: Option<Box<CallFilter>>,
    pub(crate) writer: WriterState,
    pub(crate) redactions: Option<Box<Redactions>>,
    /// What the last bulk import added, until its window summaries are written.
    pub(crate) added_people: Box<AddedPeople>,
    pub(crate) deactivated: Box<DeactivatedPeople>,
    pub(crate) counted_tiles: Box<CountedTiles>,
    /// Asked before others can see a change.
    pub(crate) guard: Option<Arc<dyn crate::CommitGuard>>,
    /// Dropped together with the engine; see [`WarptileEngine::hold`].
    pub(crate) held: Option<Box<dyn std::any::Any + Send + Sync>>,
    /// `true` when opened via `EngineConfig::lazy_directory` without hydrating full partitions;
    /// mutations and flushes are refused fail-closed to prevent overwriting unloaded pages.
    pub(crate) lazy_readonly: bool,
}

impl std::fmt::Debug for WarptileEngine {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("WarptileEngine")
            .field("committed_seq", &self.committed.seq)
            .field("has_cryptor", &self.cryptor.is_some())
            .field("cached_tiles", &self.tile_cache.cached_tile_count())
            .finish_non_exhaustive()
    }
}

impl WarptileEngine {
    /// Creates a fresh engine over `object_store::memory::InMemory`.
    ///
    /// # Errors
    /// Returns storage errors from bootstrapping.
    pub async fn init_in_memory(config: EngineConfig) -> Result<Self, CoreError> {
        let store: Arc<dyn ObjectStore> = Arc::new(InMemory::new());
        let kv =
            ObjectStoreCatalogKv::new(store.clone(), "catalog", CasStrategy::ConditionalUpdate);
        Self::open_with(store, kv, config).await
    }

    /// Opens (or bootstraps) a catalog rooted at a local directory.
    ///
    /// # Errors
    /// Returns storage, decoding, or recovery errors.
    pub async fn open_local(dir: &FsPath, config: EngineConfig) -> Result<Self, CoreError> {
        let kv = ObjectStoreCatalogKv::local(dir)?;
        let store = kv.store().clone();
        Self::open_with(store, kv, config).await
    }

    /// Opens (or bootstraps) a catalog from a store URI (local directory, `file://...`, or
    /// `gs://bucket[/prefix]`).
    ///
    /// # Errors
    /// Returns URI parsing, object-store initialization, decoding, or recovery errors.
    pub async fn open_uri(uri: &str, config: EngineConfig) -> Result<Self, CoreError> {
        let parsed = crate::store_uri::StoreUri::parse(uri)?;
        let (store, kv) = parsed.build_store_and_kv()?;
        Self::open_with(store, kv, config).await
    }

    /// Opens (or bootstraps) a catalog over `store`, using `kv` for manifest commits.
    ///
    /// `.wtl` Super-Tiles and `.wtl.ann` annotation tables are **never** eagerly downloaded here;
    /// they are lazy-loaded through [`LruSuperTileCache`] on demand.
    ///
    /// # Errors
    /// Returns storage, decoding, or recovery errors.
    pub async fn open_with(
        store: Arc<dyn ObjectStore>,
        kv: ObjectStoreCatalogKv,
        config: EngineConfig,
    ) -> Result<Self, CoreError> {
        let manifests = ManifestManager::new(kv, "");
        let mut writer = WriterState::new()?;
        if manifests.load_latest().await?.is_none() {
            let mut initial = ManifestSnapshot::empty(config.epoch, now_epoch_ms());
            initial.par = config.par.clone();
            initial.contig_kinds = config.contig_kinds.clone();
            initial.policy = config.policy;
            initial.storage_profile = config.storage_profile;
            writer.stamp_bootstrap(&mut initial, config.durable_wal);
            match manifests.bootstrap(initial).await {
                Ok(_) => writer.mark_bootstrapped(config.durable_wal),
                Err(CoreError::CasConflict { .. }) => {}
                Err(e) => return Err(e),
            }
        }
        Box::pin(Self::open_latest(store, manifests, writer, config)).await
    }

    /// Opens an existing catalog, never creating one.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if the location holds no catalog, and otherwise the errors
    /// of [`Self::open_with`].
    pub async fn open_existing_with(
        store: Arc<dyn ObjectStore>,
        kv: ObjectStoreCatalogKv,
        config: EngineConfig,
    ) -> Result<Self, CoreError> {
        let manifests = ManifestManager::new(kv, "");
        Box::pin(Self::open_latest(
            store,
            manifests,
            WriterState::new()?,
            config,
        ))
        .await
    }

    /// Opens an existing catalog from a store URI. Unlike [`Self::open_uri`], a mistyped path is
    /// reported as [`CoreError::NotFound`] and nothing is created.
    ///
    /// # Errors
    /// Returns URI parsing errors and the errors of [`Self::open_existing_with`].
    pub async fn open_existing(uri: &str, config: EngineConfig) -> Result<Self, CoreError> {
        let (store, kv) = crate::store_uri::StoreUri::parse(uri)?.build_existing()?;
        Self::open_existing_with(store, kv, config).await
    }

    /// Attaches an [`EnvelopeCryptor`] (`ChaCha20EnvelopeCryptor` or `FileEnvelopeKeyring`).
    #[must_use]
    pub fn with_cryptor(mut self, cryptor: Arc<dyn EnvelopeCryptor>) -> Self {
        self.cryptor = Some(cryptor);
        self
    }

    /// Replaces or clears the attached [`EnvelopeCryptor`].
    pub fn set_cryptor(&mut self, cryptor: Option<Arc<dyn EnvelopeCryptor>>) {
        self.cryptor = cryptor;
    }

    /// Returns `true` when this engine was opened in `lazy_directory` read-only mode (zero L1/L2
    /// shard hydration on open).
    #[must_use]
    pub const fn is_lazy_readonly(&self) -> bool {
        self.lazy_readonly
    }

    /// Refuses mutations/commits on a `lazy_directory` engine whose full partition tables were
    /// intentionally not hydrated on open.
    pub(crate) fn ensure_writable(&self) -> Result<(), CoreError> {
        if self.lazy_readonly {
            return Err(CoreError::Storage(
                "engine opened with lazy_directory is read-only; reopen with \
                 lazy_directory: false before mutating or flushing"
                    .to_owned(),
            ));
        }
        Ok(())
    }

    /// Borrows the attached [`EnvelopeCryptor`], if any.
    #[must_use]
    pub const fn cryptor(&self) -> Option<&Arc<dyn EnvelopeCryptor>> {
        self.cryptor.as_ref()
    }

    /// Last committed compact manifest snapshot.
    #[must_use]
    pub fn current_snapshot(&self) -> Arc<ManifestSnapshot> {
        Arc::clone(&self.committed)
    }

    /// Staged (uncommitted, read-your-writes) compact root manifest.
    #[must_use]
    pub const fn staged_snapshot(&self) -> &ManifestSnapshot {
        &self.staged
    }

    /// Materialized partitioned catalog state (`cs/`, `subj/`, `pack/`, `tile/`, `vec/`, `ann/`).
    #[must_use]
    pub const fn partitions(&self) -> &CatalogPartitions {
        &self.partitions
    }

    /// Last committed partitioned catalog state.
    #[must_use]
    pub const fn committed_partitions(&self) -> &CatalogPartitions {
        &self.committed_partitions
    }

    /// Underlying object store.
    #[must_use]
    pub const fn object_store(&self) -> &Arc<dyn ObjectStore> {
        &self.store
    }

    /// Manifest manager.
    #[must_use]
    pub const fn manifest_manager(&self) -> &ManifestManager<ObjectStoreCatalogKv> {
        &self.manifests
    }

    /// Compacted `.wtl` Super-Tile descriptor for `id`, if present.
    #[must_use]
    pub fn super_tile(&self, id: SuperTileId) -> Option<&SuperTileDescriptor> {
        self.partitions.super_tiles.get(&id).map(Arc::as_ref)
    }

    /// Persisted [`VectorRef`] (`Inline` or `Puffin`) of `stripe` in the `vec/` partition.
    #[must_use]
    pub fn stripe_vector_ref(&self, stripe: SubjectStripeId) -> Option<&VectorRef> {
        self.partitions
            .stripe_vectors
            .get(&stripe)
            .map(|r| &r.vector)
    }

    /// In-memory [`StripeMvccVector`] of `stripe`.
    #[must_use]
    pub fn stripe_vector(&self, stripe: SubjectStripeId) -> Option<&StripeMvccVector> {
        self.vectors.get(&stripe)
    }

    /// All stripes currently holding an MVCC vector, in ascending order.
    #[must_use]
    pub fn known_stripes(&self) -> Vec<SubjectStripeId> {
        self.vectors.keys().copied().collect()
    }

    /// Compaction generation of `stripe`.
    #[must_use]
    pub fn stripe_generation(&self, stripe: SubjectStripeId) -> u64 {
        self.partitions.generation(stripe)
    }

    /// Registered sex karyotype of `subject` (`Unknown` if unset or GDPR-scrubbed).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the page with it cannot be read.
    pub fn subject_karyotype(&self, subject: GlobalSubjectId) -> Result<SexKaryotype, CoreError> {
        self.partitions.karyotype(subject)
    }

    /// Number of `.wtl` Super-Tiles currently resident in the bounded lazy LRU cache.
    #[must_use]
    pub fn cached_tile_count(&self) -> usize {
        self.tile_cache.cached_tile_count()
    }

    /// Number of cold `.wtl` object-store `GET` requests executed since open.
    #[must_use]
    pub fn cold_tile_fetches(&self) -> u64 {
        self.tile_cache.cold_tile_fetches()
    }

    /// Partial `GetRange` telemetry counters `(range_requests, range_bytes_fetched)` since open.
    #[must_use]
    pub fn range_fetch_stats(&self) -> (u64, u64) {
        self.tile_cache.range_fetch_stats()
    }

    /// Borrows the bounded lazy LRU `.wtl` Super-Tile and partial-range metadata cache.
    #[must_use]
    pub fn tile_cache(&self) -> &LruSuperTileCache {
        &self.tile_cache
    }

    /// Lazily opens and returns the zero-copy `.wtl` [`TileView`] of compacted `(window, stripe)`.
    ///
    /// # Errors
    /// Returns object-store or `.wtl` verification errors.
    pub fn load_super_tile_view(
        &self,
        window: WindowId,
        stripe: SubjectStripeId,
    ) -> Result<Option<TileView>, CoreError> {
        let Some(sref) = self.partitions.tile_stripe_ref(window, stripe) else {
            return Ok(None);
        };
        Ok(Some(self.tile_cache.get_or_load_tile(sref)?.view))
    }

    /// Lazily opens and returns the persisted `.wtl.ann` [`AlleleAnnotationTable`] of `window`.
    ///
    /// # Errors
    /// Returns object-store or `.wtl.ann` verification errors.
    pub fn load_window_annotation_table(
        &self,
        window: WindowId,
    ) -> Result<Option<Arc<AlleleAnnotationTable>>, CoreError> {
        let Some(aref) = self.partitions.annotations.get(&window) else {
            return Ok(None);
        };
        Ok(Some(self.tile_cache.get_or_load_annotation(aref)?))
    }

    /// Plane assignment (`Common` vs `Rare` and `k_stripe`) of `allele` in compacted `(window, stripe)` `.wtl`.
    #[must_use]
    pub fn allele_plane(
        &self,
        window: WindowId,
        stripe: SubjectStripeId,
        allele: &AlleleUid,
    ) -> Option<PlaneEntry> {
        let sref = self.partitions.tile_stripe_ref(window, stripe)?;
        let cached = self.tile_cache.get_or_load_tile(sref).ok()?;
        lookup_allele_plane_in_view(stripe, &cached.view, allele)
            .ok()
            .flatten()
    }

    /// Keeps `guard` until the engine is dropped, for example a lock on the store.
    pub fn hold(&mut self, guard: Box<dyn std::any::Any + Send + Sync>) {
        self.held = Some(guard);
    }

    /// Registered callset descriptor.
    #[must_use]
    pub fn callset(&self, callset: CallsetId) -> Option<CallsetDescriptor> {
        self.partitions.callsets.get(&callset)
    }

    /// Iterates all registered callsets in ascending `CallsetId` order.
    pub fn callsets(&self) -> impl Iterator<Item = (CallsetId, CallsetDescriptor)> {
        self.partitions.callsets.iter()
    }

    /// Callsets registered for `subject` , ascending.
    #[must_use]
    pub fn callsets_for_subject(&self, subject: GlobalSubjectId) -> SmallVec<[CallsetId; 8]> {
        self.partitions.callsets_of(subject)
    }

    /// Buffered `MemWAL`.
    #[must_use]
    pub const fn memwal(&self) -> &ShardedMemWal {
        &self.wal
    }

    /// Active storage fidelity and axis-retention profile of this catalog.
    #[must_use]
    pub const fn storage_profile(&self) -> StorageProfile {
        self.staged.storage_profile
    }

    /// Reads the immutable capsule bytes of `callset` from its `.blob` pack, enforcing GDPR
    /// crypto-shredding and transparently opening `WARPENC1`-sealed raw payloads when an
    /// [`EnvelopeCryptor`] is attached.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`], [`CoreError::CryptoShredded`], [`CoreError::DecryptionFailed`],
    /// [`CoreError::Codec`] (when ingested in locus-only mode without an Axis 1 capsule), or
    /// storage errors.
    pub async fn read_callset_capsule(&self, callset: CallsetId) -> Result<Bytes, CoreError> {
        let desc = self.partitions.callsets.get(&callset);
        self.read_capsule_in(&self.packs, callset, desc.as_ref())
            .await
    }

    pub(crate) async fn read_capsule_in(
        &self,
        packs: &BlobPackManager,
        callset: CallsetId,
        desc: Option<&CallsetDescriptor>,
    ) -> Result<Bytes, CoreError> {
        let desc = desc.ok_or_else(|| CoreError::NotFound(format!("callset {}", callset.0)))?;
        if desc.status == CallsetStatus::Shredded
            || self.staged.shredded_subjects.contains(&desc.subject)
        {
            return Err(CoreError::CryptoShredded(desc.subject));
        }
        if let Some(cryptor) = &self.cryptor
            && cryptor.is_shredded(desc.subject)
        {
            return Err(CoreError::CryptoShredded(desc.subject));
        }
        let Some(location) = desc.location else {
            return Err(CoreError::Codec(format!(
                "callset {} was ingested in locus-only mode without an Axis 1 .warp capsule; single-callset reconstruction is unavailable",
                callset.0
            )));
        };
        let raw = packs.read_callset_capsule(location, callset).await?;
        if raw.starts_with(&MAGIC_WARPENC_V1)
            && !raw.starts_with(&MAGIC_WARP_V1)
            && let Some(cryptor) = &self.cryptor
        {
            let plain = cryptor.decrypt_with_aad(desc.subject, &raw, &callset.0.to_le_bytes())?;
            return Ok(Bytes::from(plain));
        }
        Ok(raw)
    }

    /// Sets or clears the opt-in [`AssumeHomRef`] callability override on this handle (`#70`).
    /// Nothing is persisted.
    pub fn set_assume_hom_ref(&mut self, mode: Option<AssumeHomRef>) {
        self.assume_hom_ref = mode.map(Arc::new);
    }

    /// Returns the active [`AssumeHomRef`] override on this handle, if any.
    #[must_use]
    pub fn assume_hom_ref(&self) -> Option<&AssumeHomRef> {
        self.assume_hom_ref.as_deref()
    }

    /// Returns a borrowed [`QueryContext`] over the current staged catalog state.
    #[must_use]
    pub fn query_context(&self) -> QueryContext<'_> {
        QueryContext {
            manifest: &self.staged,
            policy: self.query_override.unwrap_or(self.staged.policy),
            partitions: &self.partitions,
            vectors: &self.vectors,
            tile_cache: &self.tile_cache,
            staged_annotations: &self.staged_annotations,
            wal: self.wal.view(),
            scanned: ScanSubjects::All,
            call_filter: self.call_filter.as_deref(),
            assume_hom_ref: self.assume_hom_ref.as_deref(),
            lazy_readonly: self.lazy_readonly,
        }
    }

    /// Exact `AC`/`AN` aggregation at a locus.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidAllele`] if the allele is not anchored at the locus.
    pub fn query_locus_an(&self, query: &LocusQuery) -> Result<LocusQueryResult, CoreError> {
        self.query_context().locus_an(query)
    }

    /// Germline carriers resolved by the cascade.
    ///
    /// # Errors
    /// Same as [`WarptileEngine::query_locus_an`].
    pub fn query_carriers(&self, query: &LocusQuery) -> Result<Vec<CarrierCall>, CoreError> {
        self.query_context().carriers(query)
    }

    /// Live sub-threshold witnesses at `(contig, pos)`, respecting `AssayScope` and `site_passes`.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn query_subthreshold_witnesses(
        &self,
        contig: ContigId,
        pos_0based: u32,
        allele: Option<AlleleUid>,
    ) -> Result<Vec<WitnessHit>, CoreError> {
        self.query_context().witnesses(contig, pos_0based, allele)
    }

    /// Alleles annotated with `consequence` whose anchor lies in `[start, end)` on `contig`.
    ///
    /// # Errors
    /// Returns annotation table storage or decoding errors.
    pub fn query_alleles_by_consequence(
        &self,
        contig: ContigId,
        start_0based: u32,
        end_0based_excl: u32,
        consequence: ConsequenceClass,
    ) -> Result<Vec<AlleleUid>, CoreError> {
        self.query_context().alleles_by_consequence(
            contig,
            start_0based,
            end_0based_excl,
            consequence,
        )
    }

    /// Engine inventory summary.
    #[must_use]
    pub fn inspect_summary(&self) -> EngineSummary {
        let count = |n: usize| u64::try_from(n).unwrap_or(u64::MAX);
        let pcounts = self.partitions.counts();
        EngineSummary {
            committed_seq: Some(self.committed.seq),
            active_callsets: pcounts.active_callsets,
            total_callsets: pcounts.total_callsets,
            set_aside_callsets: self.partitions.callsets.stored_aside(),
            sealed_packs: self.packs.descriptors().len(),
            open_pack_capsules: count(self.packs.open_capsule_count()),
            wal_entries: count(self.wal.len()),
            pending_wal_entries: count(self.wal.pending().len()),
            wal_segments: count(self.staged.wal_segments.len()),
            stripes: count(self.vectors.len()),
            super_tiles: pcounts.super_tiles,
            tombstoned_subjects: self
                .vectors
                .values()
                .map(StripeMvccVector::tombstone_count)
                .sum(),
            shredded_subjects: count(self.staged.shredded_subjects.len()),
        }
    }
}
