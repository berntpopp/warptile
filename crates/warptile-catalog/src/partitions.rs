//! Hierarchical KV partition state (`cs/`, `subj/`, `pack/`, `tile/`, `vec/`, `ann/`),
//! and content-addressed copy-on-write persistence over [`crate::kv::CatalogKvStore`].

#[path = "partitions_io.rs"]
pub(crate) mod partitions_io;

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use smallvec::SmallVec;
use warptile_core::{
    CallsetId, CoreError, GlobalSubjectId, SexKaryotype, SubjectStripeId, SuperTileId, WindowId,
};

use crate::blob_pack::BlobPackDescriptor;
pub use crate::callset_page::CS_BUCKET_SHIFT;
use crate::callset_page::STRIPE_SHIFT;
use crate::callset_table::CallsetTable;
use crate::karyotype_block::KaryotypeBlock;
use crate::karyotype_table::KaryotypeTable;
use crate::manifest::{
    AnnotationTableRef, CallsetDescriptor, INGEST_RULES_VERSION, ManifestCounts, StripeStateRef,
    StripeVectorRecord, SuperTileDescriptor, WindowSummaryRef,
};
use crate::pack_table::{PackTable, bucket_of};
use crate::tile_pages::WindowPageId;

/// Bucket shift for `pack/` `.blob` pack partition pages (`256` packs per bucket).
pub const PACK_BUCKET_SHIFT: u32 = 8;

/// Materialized in-memory state of the six partitioned KV namespaces .
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CatalogPartitions {
    /// Callset registry (`cs/`).
    pub callsets: CallsetTable,
    /// Per-stripe non-`Unknown` subject sex karyotypes (`subj/`).
    pub karyotypes: KaryotypeTable,
    /// Sealed `.blob` pack descriptors (`pack/`).
    pub blob_packs: PackTable,
    /// Compacted `.wtl` Super-Tile descriptors (`tile/`). They take most of the memory of a catalog, so
    /// a clone shares them and a change copies those that it concerns.
    pub super_tiles: BTreeMap<SuperTileId, Arc<SuperTileDescriptor>>,
    /// Per-stripe MVCC vector, compaction generation, and folded LSN records (`vec/`).
    pub stripe_vectors: BTreeMap<SubjectStripeId, StripeVectorRecord>,
    /// Co-partitioned `.wtl.ann` window annotation references (`ann/`).
    pub annotations: BTreeMap<WindowId, AnnotationTableRef>,
}

fn super_tiles_of(window: WindowId) -> std::ops::RangeInclusive<SuperTileId> {
    let id = |stripe_group| SuperTileId {
        window,
        stripe_group,
    };
    id(0)..=id(u32::MAX)
}

fn no_tiles(id: SuperTileId) -> Arc<SuperTileDescriptor> {
    Arc::new(SuperTileDescriptor {
        id,
        stripes: BTreeMap::new(),
    })
}

/// Tracks which KV partition buckets/keys were mutated since the last committed snapshot.
#[derive(Debug, Clone, Default)]
pub struct DirtyPartitions {
    /// Dirty `cs/` buckets (`callset_id >> 16`).
    pub cs_buckets: BTreeSet<u64>,
    /// Stripes of subjects whose callsets changed other than in their description, see
    /// [`CallsetTable`].
    pub index_stripes: BTreeSet<u64>,
    /// Dirty `subj/` stripes.
    pub subj_stripes: BTreeSet<SubjectStripeId>,
    /// Dirty `pack/` buckets (`pack_id >> 8`).
    pub pack_buckets: BTreeSet<u64>,
    /// Dirty `tile/` Super-Tiles.
    pub tiles: BTreeSet<SuperTileId>,
    /// Pages of `tile/` with a dirty tile or summary.
    pub tile_pages: BTreeSet<WindowPageId>,
    /// Dirty `vec/` stripes.
    pub vec_stripes: BTreeSet<SubjectStripeId>,
    /// Dirty `ann/` windows.
    pub ann_windows: BTreeSet<WindowId>,
    /// Subject stripes logically mutated since the base snapshot (used for CAS conflict rebase).
    pub touched_stripes: BTreeSet<SubjectStripeId>,
    /// Windows that lost their summary, which any stripe may have kept.
    pub cleared_summaries: BTreeSet<WindowId>,
}

impl DirtyPartitions {
    /// Clears all dirty markers (invoked ONLY after CAS commit succeeds).
    pub fn clear(&mut self) {
        *self = Self::default();
    }
}

impl CatalogPartitions {
    /// Computes compact [`ManifestCounts`] from the current state.
    #[must_use]
    pub fn counts(&self) -> ManifestCounts {
        let count = |n: usize| u64::try_from(n).unwrap_or(u64::MAX);
        let callsets = self.callsets.totals();
        let tiles = self.super_tiles.values().flat_map(|t| t.stripes.values());
        let divided = tiles.filter(|t| !t.parts.is_empty()).count();
        ManifestCounts {
            active_callsets: callsets.active,
            total_callsets: callsets.total,
            sealed_packs: self.blob_packs.len(),
            stripes: count(self.stripe_vectors.len()),
            super_tiles: count(self.super_tiles.len()),
            annotated_windows: count(self.annotations.len()),
            oldest_ingest_rules: callsets.oldest.unwrap_or(INGEST_RULES_VERSION),
            kept_callsets: callsets.kept,
            divided_tiles: count(divided),
        }
    }

    /// Inserts or updates a callset.
    pub fn upsert_callset(&mut self, desc: CallsetDescriptor, dirty: &mut DirtyPartitions) {
        dirty
            .cs_buckets
            .insert(desc.callset_id.0 >> CS_BUCKET_SHIFT);
        if let Ok(stripe) = desc.subject.stripe_id() {
            dirty.touched_stripes.insert(stripe);
        }
        let known = self.callsets.get(&desc.callset_id).map(|c| c.subject);
        if known != Some(desc.subject) {
            let subjects = known.into_iter().chain([desc.subject]);
            let stripes = subjects.map(|subject| subject.0 >> STRIPE_SHIFT);
            dirty.index_stripes.extend(stripes);
        }
        self.callsets.insert(desc);
    }

    /// Forgets a callset registration that was never committed or acknowledged.
    pub(crate) fn remove_callset(&mut self, id: CallsetId) {
        self.callsets.remove(&id);
    }

    /// Callsets registered for `subject`, ascending.
    #[must_use]
    pub fn callsets_of(&self, subject: GlobalSubjectId) -> SmallVec<[CallsetId; 8]> {
        self.callsets.of_subject(subject)
    }

    /// Sets `subject`'s karyotype in its `subj/` stripe block.
    pub fn set_karyotype(
        &mut self,
        subject: GlobalSubjectId,
        karyotype: SexKaryotype,
        dirty: &mut DirtyPartitions,
    ) {
        let Ok(stripe) = subject.stripe_id() else {
            return;
        };
        let local = subject.local_id();
        self.karyotypes.set(stripe, local, karyotype);
        dirty.subj_stripes.insert(stripe);
        dirty.touched_stripes.insert(stripe);
    }

    /// Scrubs `subject`'s karyotype entry from `subj/` on GDPR crypto-shredding.
    pub fn scrub_karyotype(&mut self, subject: GlobalSubjectId, dirty: &mut DirtyPartitions) {
        self.set_karyotype(subject, SexKaryotype::Unknown, dirty);
    }

    /// Looks up `subject`'s karyotype (`Unknown` if unset or scrubbed).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the page with it cannot be read.
    pub fn karyotype(&self, subject: GlobalSubjectId) -> Result<SexKaryotype, CoreError> {
        let Ok(stripe) = subject.stripe_id() else {
            return Ok(SexKaryotype::Unknown);
        };
        let block = self.karyotypes.get(stripe)?;
        Ok(block.map_or(SexKaryotype::Unknown, |b| b.get(subject.local_id())))
    }

    /// Non-`Unknown` karyotype assignments in `stripe`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the page with them cannot be read.
    pub fn stripe_karyotypes(
        &self,
        stripe: SubjectStripeId,
    ) -> Result<Option<&KaryotypeBlock>, CoreError> {
        self.karyotypes.get(stripe)
    }

    /// Fails if a page that is read on demand could not be read when it was needed. Answers since then
    /// may lack callsets or packs.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] then.
    pub fn ensure_read(&self) -> Result<(), CoreError> {
        self.karyotypes.ensure_read()?;
        self.callsets.ensure_read()?;
        self.blob_packs.ensure_read()
    }

    /// Registers a sealed `.blob` pack descriptor in `pack/`.
    pub fn insert_pack(&mut self, desc: BlobPackDescriptor, dirty: &mut DirtyPartitions) {
        dirty.pack_buckets.insert(bucket_of(desc.pack_id));
        self.blob_packs.insert(desc);
    }

    /// Compaction generation of `stripe` (`0` if never compacted).
    #[must_use]
    pub fn generation(&self, stripe: SubjectStripeId) -> u64 {
        self.stripe_vectors.get(&stripe).map_or(0, |r| r.generation)
    }

    /// Folded `MemWAL` LSN of `stripe` (`0` if never compacted).
    #[must_use]
    pub fn folded_lsn(&self, stripe: SubjectStripeId) -> u64 {
        self.stripe_vectors.get(&stripe).map_or(0, |r| r.folded_lsn)
    }

    /// Tiles of every stripe in `window`, ascending by stripe.
    pub(crate) fn tiles_of_window(
        &self,
        window: WindowId,
    ) -> impl Iterator<Item = &StripeStateRef> {
        self.super_tiles
            .range(super_tiles_of(window))
            .flat_map(|(_, tile)| tile.stripes.values())
    }

    /// Stored summary of `window`, which may be outdated.
    pub(crate) fn window_summary(&self, window: WindowId) -> Option<&WindowSummaryRef> {
        self.tiles_of_window(window)
            .find_map(|tile| tile.window_summary.as_ref())
    }

    /// Replaces the summary of a compacted `window`.
    pub(crate) fn set_window_summary(
        &mut self,
        window: WindowId,
        summary: WindowSummaryRef,
        dirty: &mut DirtyPartitions,
    ) {
        self.clear_window_summary(window, dirty);
        let mut tiles = self.super_tiles.range_mut(super_tiles_of(window));
        let first = tiles.find(|(_, tile)| !tile.stripes.is_empty());
        let first = first
            .and_then(|(&id, tile)| Some((id, Arc::make_mut(tile).stripes.values_mut().next()?)));
        if let Some((id, tile)) = first {
            tile.window_summary = Some(summary);
            let page = WindowPageId::of_tile(window, tile.stripe);
            dirty.tile_pages.insert(page);
            dirty.tiles.insert(id);
            dirty.touched_stripes.insert(tile.stripe);
        }
    }

    /// Drops the summary of `window`, whose data is changing.
    pub(crate) fn clear_window_summary(&mut self, window: WindowId, dirty: &mut DirtyPartitions) {
        dirty.cleared_summaries.insert(window);
        for (&id, tile) in self.super_tiles.range_mut(super_tiles_of(window)) {
            if tile.stripes.values().all(|t| t.window_summary.is_none()) {
                continue;
            }
            for sref in Arc::make_mut(tile).stripes.values_mut() {
                if sref.window_summary.take().is_some() {
                    let page = WindowPageId::of_tile(window, sref.stripe);
                    dirty.tile_pages.insert(page);
                    dirty.tiles.insert(id);
                }
            }
        }
    }

    /// Compacted `.wtl` [`StripeStateRef`] of `(window, stripe)`, if any.
    #[must_use]
    pub fn tile_stripe_ref(
        &self,
        window: WindowId,
        stripe: SubjectStripeId,
    ) -> Option<&StripeStateRef> {
        let tile_id = SuperTileId::from_window_and_stripe(window, stripe);
        self.super_tiles
            .get(&tile_id)?
            .stripes
            .get(&stripe.offset_in_group())
    }

    /// Stripes having a compacted `.wtl` state in `window` via $O(\log T + k)$ `BTree` range query.
    #[must_use]
    pub fn compacted_stripes_in_window(&self, window: WindowId) -> BTreeSet<SubjectStripeId> {
        self.tiles_of_window(window).map(|r| r.stripe).collect()
    }

    /// Windows having a compacted `.wtl` state for `stripe`.
    #[must_use]
    pub fn compacted_windows_of_stripe(&self, stripe: SubjectStripeId) -> BTreeSet<WindowId> {
        let grp = stripe.stripe_group();
        let off = stripe.offset_in_group();
        self.super_tiles
            .iter()
            .filter(|(id, desc)| id.stripe_group == grp && desc.stripes.contains_key(&off))
            .map(|(id, _)| id.window)
            .collect()
    }

    /// Installs or removes a `.wtl` [`StripeStateRef`] for `(window, stripe)`.
    pub fn set_tile_stripe(
        &mut self,
        window: WindowId,
        stripe: SubjectStripeId,
        state_ref: Option<StripeStateRef>,
        dirty: &mut DirtyPartitions,
    ) {
        let tile_id = SuperTileId::from_window_and_stripe(window, stripe);
        let off = stripe.offset_in_group();
        match state_ref {
            Some(r) => {
                let tile = self
                    .super_tiles
                    .entry(tile_id)
                    .or_insert_with(|| no_tiles(tile_id));
                Arc::make_mut(tile).stripes.insert(off, r);
            }
            None => {
                if let Some(tile) = self.super_tiles.get_mut(&tile_id) {
                    let tile = Arc::make_mut(tile);
                    tile.stripes.remove(&off);
                    if tile.stripes.is_empty() {
                        self.super_tiles.remove(&tile_id);
                    }
                }
            }
        }
        dirty.tiles.insert(tile_id);
        let page = WindowPageId::of_tile(window, stripe);
        dirty.tile_pages.insert(page);
        dirty.touched_stripes.insert(stripe);
    }
}
