//! [`WarptileEngine`]: unified MVCC catalog facade (construction, recovery, flush, queries).

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path as FsPath;
use std::sync::Arc;

use bytes::Bytes;
use object_store::memory::InMemory;
use object_store::path::Path;
use object_store::{ObjectStore, ObjectStoreExt as _, PutPayload};
use warptile_core::{
    AlleleUid, CallsetId, CatalogEpochId, ContigId, ContigPloidyKind, CoreError, ParIntervals,
    SubjectStripeId, WindowId,
};

use crate::blob_pack::BlobPackManager;
use crate::compactor::StripeCompactor;
use crate::deletion_vectors::{EncodedVector, StripeMvccVector};
use crate::frame::{len_u64, store_err};
use crate::kv::{CasStrategy, ObjectStoreCatalogKv};
use crate::manifest::{
    CallsetDescriptor, ManifestManager, ManifestSnapshot, QueryPolicy, VectorRef,
};
use crate::manifest_manager::now_epoch_ms;
use crate::memwal::{ShardedMemWal, WINDOW_GLOBAL_STRIPE, WalEntry};
use crate::model::{
    AlleleConsequence, CallsetStatus, CarrierCall, EngineSummary, LocusQuery, LocusQueryResult,
    WitnessHit,
};
use crate::query::QueryContext;
use crate::stripe_state::{PlaneEntry, WindowStripeState};

/// Object-store prefix for catalog data objects (packs, WAL, stripe states, vectors, columns).
pub(crate) const DATA_PREFIX: &str = "data";

/// Engine configuration (applied when bootstrapping a new catalog).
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
    /// Manifest commit retries on CAS conflict.
    pub commit_retries: u32,
}

impl Default for EngineConfig {
    fn default() -> Self {
        Self {
            epoch: CatalogEpochId(0),
            par: ParIntervals::grch38(),
            contig_kinds: BTreeMap::new(),
            policy: QueryPolicy::default(),
            commit_retries: 8,
        }
    }
}

/// Unified MVCC engine over an `object_store` backend.
#[derive(Debug)]
pub struct WarptileEngine {
    pub(crate) store: Arc<dyn ObjectStore>,
    pub(crate) manifests: ManifestManager<ObjectStoreCatalogKv>,
    pub(crate) packs: BlobPackManager,
    pub(crate) compactor: StripeCompactor,
    pub(crate) committed: Arc<ManifestSnapshot>,
    pub(crate) staged: ManifestSnapshot,
    pub(crate) vectors: BTreeMap<SubjectStripeId, StripeMvccVector>,
    pub(crate) dirty_vectors: BTreeSet<SubjectStripeId>,
    pub(crate) states: BTreeMap<(WindowId, SubjectStripeId), WindowStripeState>,
    pub(crate) wal: ShardedMemWal,
    pub(crate) commit_retries: u32,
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

    /// Opens (or bootstraps) a catalog over `store`, using `kv` for manifest commits.
    ///
    /// # Errors
    /// Returns storage, decoding, or recovery errors.
    pub async fn open_with(
        store: Arc<dyn ObjectStore>,
        kv: ObjectStoreCatalogKv,
        config: EngineConfig,
    ) -> Result<Self, CoreError> {
        let manifests = ManifestManager::new(kv, "");
        let snapshot = if let Some(s) = manifests.load_latest().await? {
            s
        } else {
            let mut initial = ManifestSnapshot::empty(config.epoch, now_epoch_ms());
            initial.par = config.par.clone();
            initial.contig_kinds = config.contig_kinds.clone();
            initial.policy = config.policy;
            match manifests.bootstrap(initial).await {
                Ok(s) => s,
                Err(CoreError::CasConflict { .. }) => manifests
                    .load_latest()
                    .await?
                    .ok_or_else(|| CoreError::NotFound("manifest after bootstrap".to_owned()))?,
                Err(e) => return Err(e),
            }
        };
        let vectors = load_vectors(&store, &snapshot).await?;
        let states = load_states(&store, &snapshot).await?;
        let folded = snapshot.folded_lsn.clone();
        let mut wal = ShardedMemWal::recover(&store, &snapshot.wal_segments, |e: &WalEntry| {
            folded.get(&e.shard.stripe).is_some_and(|f| e.lsn <= *f)
        })
        .await?;
        wal.ensure_next_lsn(snapshot.last_lsn.saturating_add(1));
        let packs = BlobPackManager::with_descriptors(
            store.clone(),
            DATA_PREFIX,
            snapshot.blob_packs.values().cloned(),
        );
        Ok(Self {
            store,
            manifests,
            packs,
            compactor: StripeCompactor::new(),
            committed: Arc::new(snapshot.clone()),
            staged: snapshot,
            vectors,
            dirty_vectors: BTreeSet::new(),
            states,
            wal,
            commit_retries: config.commit_retries,
        })
    }

    /// Last committed manifest snapshot.
    #[must_use]
    pub fn current_snapshot(&self) -> Arc<ManifestSnapshot> {
        Arc::clone(&self.committed)
    }

    /// Staged (uncommitted, read-your-writes) manifest state.
    #[must_use]
    pub const fn staged_snapshot(&self) -> &ManifestSnapshot {
        &self.staged
    }

    /// Underlying object store.
    #[must_use]
    pub fn object_store(&self) -> &Arc<dyn ObjectStore> {
        &self.store
    }

    /// Manifest manager.
    #[must_use]
    pub const fn manifest_manager(&self) -> &ManifestManager<ObjectStoreCatalogKv> {
        &self.manifests
    }

    /// Stripe MVCC vector of `stripe`.
    #[must_use]
    pub fn stripe_vector(&self, stripe: SubjectStripeId) -> Option<&StripeMvccVector> {
        self.vectors.get(&stripe)
    }

    /// Compaction generation of `stripe`.
    #[must_use]
    pub fn stripe_generation(&self, stripe: SubjectStripeId) -> u64 {
        self.staged.generation(stripe)
    }

    /// Compacted state of `(window, stripe)`.
    #[must_use]
    pub fn stripe_state(
        &self,
        window: WindowId,
        stripe: SubjectStripeId,
    ) -> Option<&WindowStripeState> {
        self.states.get(&(window, stripe))
    }

    /// Plane assignment of `allele` in compacted `(window, stripe)` state.
    #[must_use]
    pub fn allele_plane(
        &self,
        window: WindowId,
        stripe: SubjectStripeId,
        allele: &AlleleUid,
    ) -> Option<PlaneEntry> {
        self.states
            .get(&(window, stripe))?
            .planes
            .get(allele)
            .copied()
    }

    /// Registered callset descriptor.
    #[must_use]
    pub fn callset(&self, callset: CallsetId) -> Option<&CallsetDescriptor> {
        self.staged.callsets.get(&callset)
    }

    /// Buffered `MemWAL`.
    #[must_use]
    pub const fn memwal(&self) -> &ShardedMemWal {
        &self.wal
    }

    /// Reads the immutable capsule bytes of `callset` from its `.blob` pack.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`], [`CoreError::CryptoShredded`], or storage errors.
    pub async fn read_callset_capsule(&self, callset: CallsetId) -> Result<Bytes, CoreError> {
        let desc = self
            .staged
            .callsets
            .get(&callset)
            .ok_or_else(|| CoreError::NotFound(format!("callset {}", callset.0)))?;
        if desc.status == CallsetStatus::Shredded {
            return Err(CoreError::CryptoShredded(desc.subject));
        }
        self.packs.read_capsule(desc.location).await
    }

    pub(crate) fn query_context(&self) -> QueryContext<'_> {
        QueryContext {
            manifest: &self.staged,
            vectors: &self.vectors,
            states: &self.states,
            wal: self.wal.view(),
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

    /// Live sub-threshold witnesses at `(contig, pos)`.
    #[must_use]
    pub fn query_subthreshold_witnesses(
        &self,
        contig: ContigId,
        pos_0based: u32,
        allele: Option<AlleleUid>,
    ) -> Vec<WitnessHit> {
        self.query_context().witnesses(contig, pos_0based, allele)
    }

    /// Alleles annotated with `consequence` whose anchor lies in `[start, end)` on `contig`.
    #[must_use]
    pub fn query_alleles_by_consequence(
        &self,
        contig: ContigId,
        start_0based: u32,
        end_0based_excl: u32,
        consequence: AlleleConsequence,
    ) -> Vec<AlleleUid> {
        self.staged
            .annotations
            .iter()
            .filter(|(w, _)| {
                w.contig == contig
                    && w.start_pos_0based() < u64::from(end_0based_excl)
                    && w.end_pos_0based() > u64::from(start_0based)
            })
            .flat_map(|(_, table)| table.entries.iter())
            .filter(|(allele, set)| {
                set.contains(consequence)
                    && crate::facts::allele_linear_locus(allele).is_some_and(|(c, p, _)| {
                        c == contig && p >= start_0based && p < end_0based_excl
                    })
            })
            .map(|(allele, _)| *allele)
            .collect()
    }

    /// Engine inventory summary.
    #[must_use]
    pub fn inspect_summary(&self) -> EngineSummary {
        let count = |n: usize| u64::try_from(n).unwrap_or(u64::MAX);
        EngineSummary {
            committed_seq: Some(self.committed.seq),
            active_callsets: count(
                self.staged
                    .callsets
                    .values()
                    .filter(|c| c.status == CallsetStatus::Active)
                    .count(),
            ),
            total_callsets: count(self.staged.callsets.len()),
            sealed_packs: count(self.packs.descriptors().len()),
            open_pack_capsules: count(self.packs.open_capsule_count()),
            wal_entries: count(self.wal.len()),
            pending_wal_entries: count(self.wal.pending().len()),
            wal_segments: count(self.staged.wal_segments.len()),
            stripes: count(self.vectors.len()),
            super_tiles: count(self.staged.super_tiles.len()),
            tombstoned_subjects: self
                .vectors
                .values()
                .map(StripeMvccVector::tombstone_count)
                .sum(),
            shredded_subjects: count(self.staged.shredded_subjects.len()),
        }
    }

    /// Seals the open pack, persists pending `MemWAL` entries and dirty vectors, folds
    /// window-global entries, garbage-collects folded segments, and commits a new snapshot.
    ///
    /// # Errors
    /// Returns storage errors or [`CoreError::CasConflict`] if another writer committed.
    pub async fn flush(&mut self) -> Result<Arc<ManifestSnapshot>, CoreError> {
        if let Some(sealed) = self.packs.seal_open().await? {
            self.staged.blob_packs.insert(sealed.pack_id, sealed);
        }
        let segment_id = self.staged.next_wal_segment;
        if let Some(seg) = self
            .wal
            .persist_pending(&self.store, DATA_PREFIX, segment_id)
            .await?
        {
            self.staged.wal_segments.push(seg);
            self.staged.next_wal_segment = segment_id.saturating_add(1);
        }
        self.wal.drain_stripe(WINDOW_GLOBAL_STRIPE);
        self.staged
            .folded_lsn
            .insert(WINDOW_GLOBAL_STRIPE, self.wal.last_lsn());
        self.staged.last_lsn = self.wal.last_lsn();
        self.persist_dirty_vectors().await?;
        let obsolete = self.collect_obsolete_segments();
        let committed = self.commit_staged().await?;
        for key in obsolete {
            // Best effort: unreferenced segments are inert if deletion fails.
            let _ = self.store.delete(&Path::from(key.as_str())).await;
        }
        Ok(committed)
    }

    async fn commit_staged(&mut self) -> Result<Arc<ManifestSnapshot>, CoreError> {
        let expected = self.committed.seq;
        let staged = self.staged.clone();
        let committed = self
            .manifests
            .commit_with_retry(self.commit_retries, |base| {
                if base.seq == expected {
                    Ok(staged.clone())
                } else {
                    Err(CoreError::CasConflict {
                        expected: expected.0,
                        actual: base.seq.0,
                    })
                }
            })
            .await?;
        self.committed = Arc::new(committed.clone());
        self.staged = committed;
        Ok(Arc::clone(&self.committed))
    }

    async fn persist_dirty_vectors(&mut self) -> Result<(), CoreError> {
        let next_seq = self.committed.seq.0.saturating_add(1);
        let dirty: Vec<SubjectStripeId> = self.dirty_vectors.iter().copied().collect();
        for stripe in dirty {
            let Some(vector) = self.vectors.get(&stripe) else {
                self.dirty_vectors.remove(&stripe);
                continue;
            };
            let reference = match vector.encode()? {
                EncodedVector::Inline(bytes) => VectorRef::Inline { bytes },
                EncodedVector::Puffin(bytes) => {
                    let object_key = format!(
                        "{DATA_PREFIX}/vectors/{:010}/s{next_seq:020}.puffin",
                        stripe.0
                    );
                    let byte_len = len_u64(bytes.len(), "puffin vector length")?;
                    self.store
                        .put(&Path::from(object_key.as_str()), PutPayload::from(bytes))
                        .await
                        .map_err(|e| store_err(&e))?;
                    VectorRef::Puffin {
                        object_key,
                        byte_len,
                    }
                }
            };
            self.staged.stripe_vectors.insert(stripe, reference);
            self.dirty_vectors.remove(&stripe);
        }
        Ok(())
    }

    fn collect_obsolete_segments(&mut self) -> Vec<String> {
        let folded = &self.staged.folded_lsn;
        let (obsolete, live): (Vec<_>, Vec<_>) = std::mem::take(&mut self.staged.wal_segments)
            .into_iter()
            .partition(|seg| {
                seg.stripes
                    .iter()
                    .all(|s| folded.get(s).is_some_and(|f| *f >= seg.last_lsn))
            });
        self.staged.wal_segments = live;
        obsolete.into_iter().map(|s| s.object_key).collect()
    }
}

async fn load_vectors(
    store: &Arc<dyn ObjectStore>,
    snapshot: &ManifestSnapshot,
) -> Result<BTreeMap<SubjectStripeId, StripeMvccVector>, CoreError> {
    let mut out = BTreeMap::new();
    for (stripe, reference) in &snapshot.stripe_vectors {
        let vector = match reference {
            VectorRef::Inline { bytes } => StripeMvccVector::decode(bytes)?,
            VectorRef::Puffin { object_key, .. } => {
                let raw = fetch(store, object_key).await?;
                StripeMvccVector::decode(&raw)?
            }
        };
        out.insert(*stripe, vector);
    }
    Ok(out)
}

async fn load_states(
    store: &Arc<dyn ObjectStore>,
    snapshot: &ManifestSnapshot,
) -> Result<BTreeMap<(WindowId, SubjectStripeId), WindowStripeState>, CoreError> {
    let mut out = BTreeMap::new();
    for (id, tile) in &snapshot.super_tiles {
        for state_ref in tile.stripes.values() {
            let raw = fetch(store, &state_ref.object_key).await?;
            let state = WindowStripeState::decode(&raw)?;
            if state.window != id.window || state.stripe != state_ref.stripe {
                return Err(CoreError::Codec(format!(
                    "stripe state {} does not match its Super-Tile descriptor",
                    state_ref.object_key
                )));
            }
            out.insert((state.window, state.stripe), state);
        }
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
