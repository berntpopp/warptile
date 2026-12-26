//! Hierarchical KV partition state (`cs/`, `subj/`, `pack/`, `tile/`, `vec/`, `ann/`),
//! `subject -> SmallVec<[CallsetId; 8]>` secondary index, and content-addressed copy-on-write
//! persistence over [`crate::kv::CatalogKvStore`].

#[path = "partitions_io.rs"]
mod partitions_io;

use std::collections::{BTreeMap, BTreeSet};

use smallvec::SmallVec;
use warptile_core::{
    BlobPackId, CallsetId, GlobalSubjectId, LocalSubjectId, SexKaryotype, SubjectStripeId,
    SuperTileId, WindowId,
};

use crate::blob_pack::BlobPackDescriptor;
use crate::manifest::{
    AnnotationTableRef, CallsetDescriptor, INGEST_RULES_VERSION, ManifestCounts, StripeStateRef,
    StripeVectorRecord, SuperTileDescriptor, WindowSummaryRef,
};
use crate::model::CallsetStatus;

/// Bucket shift for `cs/` callset partition pages (`1,024` callsets per bucket).
pub const CS_BUCKET_SHIFT: u32 = 10;
/// Bucket shift for `pack/` `.blob` pack partition pages (`256` packs per bucket).
pub const PACK_BUCKET_SHIFT: u32 = 8;

/// Materialized in-memory state of the six partitioned KV namespaces plus secondary indexes.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CatalogPartitions {
    /// Callset registry (`cs/`).
    pub callsets: BTreeMap<CallsetId, CallsetDescriptor>,
    /// Secondary index: `subject -> SmallVec<[CallsetId; 8]>` (stack-inline up to 8 callsets).
    pub subject_callsets: BTreeMap<GlobalSubjectId, SmallVec<[CallsetId; 8]>>,
    /// Per-stripe non-`Unknown` subject sex karyotypes (`subj/`).
    pub karyotypes: BTreeMap<SubjectStripeId, BTreeMap<LocalSubjectId, SexKaryotype>>,
    /// Sealed `.blob` pack descriptors (`pack/`).
    pub blob_packs: BTreeMap<BlobPackId, BlobPackDescriptor>,
    /// Compacted `.wtl` Super-Tile descriptors (`tile/`).
    pub super_tiles: BTreeMap<SuperTileId, SuperTileDescriptor>,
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

/// Tracks which KV partition buckets/keys were mutated since the last committed snapshot.
#[derive(Debug, Clone, Default)]
pub struct DirtyPartitions {
    /// Dirty `cs/` buckets (`callset_id >> 10`).
    pub cs_buckets: BTreeSet<u64>,
    /// Dirty `subj/` stripes.
    pub subj_stripes: BTreeSet<SubjectStripeId>,
    /// Dirty `pack/` buckets (`pack_id >> 8`).
    pub pack_buckets: BTreeSet<u64>,
    /// Dirty `tile/` Super-Tiles.
    pub tiles: BTreeSet<SuperTileId>,
    /// Dirty `vec/` stripes.
    pub vec_stripes: BTreeSet<SubjectStripeId>,
    /// Dirty `ann/` windows.
    pub ann_windows: BTreeSet<WindowId>,
    /// Subject stripes logically mutated since the base snapshot (used for CAS conflict rebase).
    pub touched_stripes: BTreeSet<SubjectStripeId>,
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
        ManifestCounts {
            active_callsets: count(
                self.callsets
                    .values()
                    .filter(|c| c.status == CallsetStatus::Active)
                    .count(),
            ),
            total_callsets: count(self.callsets.len()),
            sealed_packs: count(self.blob_packs.len()),
            stripes: count(self.stripe_vectors.len()),
            super_tiles: count(self.super_tiles.len()),
            annotated_windows: count(self.annotations.len()),
            oldest_ingest_rules: self
                .callsets
                .values()
                .filter(|c| c.status == CallsetStatus::Active)
                .map(|c| c.ingest_rules)
                .min()
                .unwrap_or(INGEST_RULES_VERSION),
            kept_callsets: count(
                self.callsets
                    .values()
                    .filter(|c| c.status == CallsetStatus::Kept)
                    .count(),
            ),
        }
    }

    /// Inserts or updates a callset and maintains `subject_callsets`.
    pub fn upsert_callset(&mut self, desc: CallsetDescriptor, dirty: &mut DirtyPartitions) {
        let id = desc.callset_id;
        let subject = desc.subject;
        self.callsets.insert(id, desc);
        let list = self.subject_callsets.entry(subject).or_default();
        if !list.contains(&id) {
            list.push(id);
        }
        dirty.cs_buckets.insert(id.0 >> CS_BUCKET_SHIFT);
        if let Ok(stripe) = subject.stripe_id() {
            dirty.touched_stripes.insert(stripe);
        }
    }

    /// Forgets a callset registration that was never committed or acknowledged.
    pub(crate) fn remove_callset(&mut self, id: CallsetId) {
        if let Some(desc) = self.callsets.remove(&id)
            && let Some(list) = self.subject_callsets.get_mut(&desc.subject)
        {
            list.retain(|c| *c != id);
            if list.is_empty() {
                self.subject_callsets.remove(&desc.subject);
            }
        }
    }

    /// Callsets registered for `subject` in $O(\log N)$ via the `SmallVec<[CallsetId; 8]>` index.
    #[must_use]
    pub fn callsets_of(&self, subject: GlobalSubjectId) -> &[CallsetId] {
        self.subject_callsets
            .get(&subject)
            .map_or(&[], SmallVec::as_slice)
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
        if karyotype == SexKaryotype::Unknown {
            if let Some(block) = self.karyotypes.get_mut(&stripe) {
                block.remove(&local);
                if block.is_empty() {
                    self.karyotypes.remove(&stripe);
                }
            }
        } else {
            self.karyotypes
                .entry(stripe)
                .or_default()
                .insert(local, karyotype);
        }
        dirty.subj_stripes.insert(stripe);
        dirty.touched_stripes.insert(stripe);
    }

    /// Scrubs `subject`'s karyotype entry from `subj/` on GDPR crypto-shredding.
    pub fn scrub_karyotype(&mut self, subject: GlobalSubjectId, dirty: &mut DirtyPartitions) {
        self.set_karyotype(subject, SexKaryotype::Unknown, dirty);
    }

    /// Looks up `subject`'s karyotype (`Unknown` if unset or scrubbed).
    #[must_use]
    pub fn karyotype(&self, subject: GlobalSubjectId) -> SexKaryotype {
        let Ok(stripe) = subject.stripe_id() else {
            return SexKaryotype::Unknown;
        };
        self.karyotypes
            .get(&stripe)
            .and_then(|b| b.get(&subject.local_id()).copied())
            .unwrap_or(SexKaryotype::Unknown)
    }

    /// Non-`Unknown` karyotype assignments in `stripe`.
    #[must_use]
    pub fn stripe_karyotypes(
        &self,
        stripe: SubjectStripeId,
    ) -> Option<&BTreeMap<LocalSubjectId, SexKaryotype>> {
        self.karyotypes.get(&stripe)
    }

    /// Registers a sealed `.blob` pack descriptor in `pack/`.
    pub fn insert_pack(&mut self, desc: BlobPackDescriptor, dirty: &mut DirtyPartitions) {
        let id = desc.pack_id;
        self.blob_packs.insert(id, desc);
        dirty.pack_buckets.insert(id.0 >> PACK_BUCKET_SHIFT);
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
        let first = self
            .super_tiles
            .range_mut(super_tiles_of(window))
            .find_map(|(&id, tile)| Some((id, tile.stripes.values_mut().next()?)));
        if let Some((id, tile)) = first {
            tile.window_summary = Some(summary);
            dirty.tiles.insert(id);
            dirty.touched_stripes.insert(tile.stripe);
        }
    }

    /// Drops the summary of `window`, whose data is changing.
    pub(crate) fn clear_window_summary(&mut self, window: WindowId, dirty: &mut DirtyPartitions) {
        for (&id, tile) in self.super_tiles.range_mut(super_tiles_of(window)) {
            for sref in tile.stripes.values_mut() {
                if sref.window_summary.take().is_some() {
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
                    .or_insert_with(|| SuperTileDescriptor {
                        id: tile_id,
                        stripes: BTreeMap::new(),
                    });
                tile.stripes.insert(off, r);
            }
            None => {
                if let Some(tile) = self.super_tiles.get_mut(&tile_id) {
                    tile.stripes.remove(&off);
                    if tile.stripes.is_empty() {
                        self.super_tiles.remove(&tile_id);
                    }
                }
            }
        }
        dirty.tiles.insert(tile_id);
        dirty.touched_stripes.insert(stripe);
    }

    /// Rebuilds the `subject_callsets` secondary index from `callsets`.
    pub fn rebuild_subject_index(&mut self) {
        self.subject_callsets.clear();
        for (&id, desc) in &self.callsets {
            let list = self.subject_callsets.entry(desc.subject).or_default();
            if !list.contains(&id) {
                list.push(id);
            }
        }
    }
}
