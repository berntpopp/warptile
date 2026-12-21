//! Hierarchical KV partition state (`cs/`, `subj/`, `pack/`, `tile/`, `vec/`, `ann/`),
//! `subject -> SmallVec<[CallsetId; 8]>` secondary index, and content-addressed copy-on-write
//! persistence over [`crate::kv::CatalogKvStore`].

use std::collections::{BTreeMap, BTreeSet};

use bytes::Bytes;
use serde::Serialize;
use serde::de::DeserializeOwned;
use smallvec::SmallVec;
use warptile_core::{
    BlobPackId, CallsetId, CoreError, GlobalSubjectId, LocalSubjectId, SexKaryotype,
    SubjectStripeId, SuperTileId, WindowId,
};

use crate::blob_pack::BlobPackDescriptor;
use crate::frame::{
    MAGIC_KV_PARTITION_V1, decode_json_frame, encode_json_frame, map_as_vec, sha256_hex,
};
use crate::kv::CatalogKvStore;
use crate::manifest::{
    AnnotationTableRef, CallsetDescriptor, ManifestCounts, ManifestManager, PartitionPointers,
    StripeStateRef, StripeVectorRecord, SuperTileDescriptor,
};
use crate::model::CallsetStatus;

/// Bucket shift for `cs/` callset partition pages (`1,024` callsets per bucket).
pub const CS_BUCKET_SHIFT: u32 = 10;
/// Bucket shift for `pack/` `.blob` pack partition pages (`256` packs per bucket).
pub const PACK_BUCKET_SHIFT: u32 = 8;

#[derive(Serialize, Deserialize)]
struct CsBucketPayload {
    #[serde(with = "map_as_vec")]
    entries: BTreeMap<CallsetId, CallsetDescriptor>,
}

#[derive(Serialize, Deserialize)]
struct SubjStripePayload {
    #[serde(with = "map_as_vec")]
    entries: BTreeMap<LocalSubjectId, SexKaryotype>,
}

#[derive(Serialize, Deserialize)]
struct PackBucketPayload {
    #[serde(with = "map_as_vec")]
    entries: BTreeMap<BlobPackId, BlobPackDescriptor>,
}

use serde::Deserialize;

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
        let lo = SuperTileId {
            window,
            stripe_group: 0,
        };
        let hi = SuperTileId {
            window,
            stripe_group: u32::MAX,
        };
        let mut out = BTreeSet::new();
        for (_, desc) in self.super_tiles.range(lo..=hi) {
            for r in desc.stripes.values() {
                out.insert(r.stripe);
            }
        }
        out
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

    /// Loads all six partition namespaces referenced by `ptrs` from `manifests.kv()`.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] on missing partition keys or frame/codec errors.
    pub async fn load<K: CatalogKvStore>(
        manifests: &ManifestManager<K>,
        ptrs: &PartitionPointers,
    ) -> Result<Self, CoreError> {
        let mut out = Self::default();
        for key in ptrs.cs.values() {
            let p: CsBucketPayload = read_kv_record(manifests.kv(), key).await?;
            out.callsets.extend(p.entries);
        }
        out.rebuild_subject_index();
        for (&stripe, key) in &ptrs.subj {
            let p: SubjStripePayload = read_kv_record(manifests.kv(), key).await?;
            if !p.entries.is_empty() {
                out.karyotypes.insert(stripe, p.entries);
            }
        }
        for key in ptrs.pack.values() {
            let p: PackBucketPayload = read_kv_record(manifests.kv(), key).await?;
            out.blob_packs.extend(p.entries);
        }
        for (&tile_id, key) in &ptrs.tile {
            let desc: SuperTileDescriptor = read_kv_record(manifests.kv(), key).await?;
            out.super_tiles.insert(tile_id, desc);
        }
        for (&stripe, key) in &ptrs.vec {
            let rec: StripeVectorRecord = read_kv_record(manifests.kv(), key).await?;
            out.stripe_vectors.insert(stripe, rec);
        }
        for (&window, key) in &ptrs.ann {
            let rec: AnnotationTableRef = read_kv_record(manifests.kv(), key).await?;
            out.annotations.insert(window, rec);
        }
        Ok(out)
    }

    /// Persists all dirty partition pages as immutable content-addressed KV records (`PutMode::Create`)
    /// and returns updated [`PartitionPointers`].
    ///
    /// # Errors
    /// Returns encoding or KV storage errors.
    #[expect(
        clippy::too_many_lines,
        reason = "uniform write pass across the 6 partition namespaces"
    )]
    pub async fn write_dirty_to_kv<K: CatalogKvStore>(
        &self,
        manifests: &ManifestManager<K>,
        base_ptrs: &PartitionPointers,
        dirty: &DirtyPartitions,
    ) -> Result<PartitionPointers, CoreError> {
        let mut ptrs = base_ptrs.clone();

        for &bucket in &dirty.cs_buckets {
            let lo = CallsetId(bucket << CS_BUCKET_SHIFT);
            let hi = CallsetId(
                bucket
                    .checked_add(1)
                    .and_then(|b| b.checked_shl(CS_BUCKET_SHIFT))
                    .map_or(u64::MAX, |v| v.saturating_sub(1)),
            );
            let entries: BTreeMap<CallsetId, CallsetDescriptor> = self
                .callsets
                .range(lo..=hi)
                .map(|(k, v)| (*k, v.clone()))
                .collect();
            if entries.is_empty() {
                ptrs.cs.remove(&bucket);
            } else {
                let key = write_kv_record(
                    manifests,
                    &format!("cs/b{bucket:08}"),
                    &CsBucketPayload { entries },
                )
                .await?;
                ptrs.cs.insert(bucket, key);
            }
        }

        for &stripe in &dirty.subj_stripes {
            match self.karyotypes.get(&stripe) {
                Some(entries) if !entries.is_empty() => {
                    let key = write_kv_record(
                        manifests,
                        &format!("subj/s{:010}", stripe.0),
                        &SubjStripePayload {
                            entries: entries.clone(),
                        },
                    )
                    .await?;
                    ptrs.subj.insert(stripe, key);
                }
                _ => {
                    ptrs.subj.remove(&stripe);
                }
            }
        }

        for &bucket in &dirty.pack_buckets {
            let lo = BlobPackId(bucket << PACK_BUCKET_SHIFT);
            let hi = BlobPackId(
                bucket
                    .checked_add(1)
                    .and_then(|b| b.checked_shl(PACK_BUCKET_SHIFT))
                    .map_or(u64::MAX, |v| v.saturating_sub(1)),
            );
            let entries: BTreeMap<BlobPackId, BlobPackDescriptor> = self
                .blob_packs
                .range(lo..=hi)
                .map(|(k, v)| (*k, v.clone()))
                .collect();
            if entries.is_empty() {
                ptrs.pack.remove(&bucket);
            } else {
                let key = write_kv_record(
                    manifests,
                    &format!("pack/b{bucket:08}"),
                    &PackBucketPayload { entries },
                )
                .await?;
                ptrs.pack.insert(bucket, key);
            }
        }

        for &tile_id in &dirty.tiles {
            match self.super_tiles.get(&tile_id) {
                Some(desc) if !desc.stripes.is_empty() => {
                    let ns = format!(
                        "tile/c{:05}_w{:010}_g{:010}",
                        tile_id.window.contig.0, tile_id.window.window_idx, tile_id.stripe_group
                    );
                    let key = write_kv_record(manifests, &ns, desc).await?;
                    ptrs.tile.insert(tile_id, key);
                }
                _ => {
                    ptrs.tile.remove(&tile_id);
                }
            }
        }

        for &stripe in &dirty.vec_stripes {
            match self.stripe_vectors.get(&stripe) {
                Some(rec) => {
                    let key =
                        write_kv_record(manifests, &format!("vec/s{:010}", stripe.0), rec).await?;
                    ptrs.vec.insert(stripe, key);
                }
                None => {
                    ptrs.vec.remove(&stripe);
                }
            }
        }

        for &window in &dirty.ann_windows {
            match self.annotations.get(&window) {
                Some(rec) => {
                    let ns = format!("ann/c{:05}_w{:010}", window.contig.0, window.window_idx);
                    let key = write_kv_record(manifests, &ns, rec).await?;
                    ptrs.ann.insert(window, key);
                }
                None => {
                    ptrs.ann.remove(&window);
                }
            }
        }

        Ok(ptrs)
    }
}

async fn write_kv_record<K: CatalogKvStore, T: Serialize>(
    manifests: &ManifestManager<K>,
    namespace: &str,
    value: &T,
) -> Result<String, CoreError> {
    let framed = encode_json_frame(MAGIC_KV_PARTITION_V1, value)?;
    let hash = sha256_hex(&framed);
    let key = manifests.prefixed_key(&format!("{namespace}/{hash}.kvp"));
    match manifests
        .kv()
        .put_if_not_exists(&key, Bytes::from(framed))
        .await
    {
        Ok(_) | Err(CoreError::CasConflict { .. }) => Ok(key),
        Err(e) => Err(e),
    }
}

async fn read_kv_record<K: CatalogKvStore, T: DeserializeOwned>(
    kv: &K,
    key: &str,
) -> Result<T, CoreError> {
    let raw = kv
        .get(key)
        .await?
        .ok_or_else(|| CoreError::NotFound(format!("catalog KV partition {key}")))?;
    decode_json_frame(MAGIC_KV_PARTITION_V1, &raw.value)
}
