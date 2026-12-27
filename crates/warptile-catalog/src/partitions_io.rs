//! Bounded-concurrent KV partition loading and copy-on-write persistence for
//! [`CatalogPartitions`].

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use bytes::Bytes;
use rayon::prelude::*;
use serde::Deserialize;
use serde::de::DeserializeOwned;
use warptile_core::{
    BlobPackId, CallsetId, CoreError, LocalSubjectId, SexKaryotype, SubjectStripeId, SuperTileId,
    WindowId,
};

use crate::blob_pack::BlobPackDescriptor;
use crate::callset_page::{CallsetPage, Totals};
use crate::callset_stored::StoredPages;
use crate::callset_table::CallsetTable;
use crate::compact_pages::{
    MAGIC_KV_PARTITION_V2, decode_karyotypes, decode_packs, encode_callsets, encode_karyotypes,
    encode_packs, encode_subjects,
};
use crate::frame::{
    MAGIC_KV_PARTITION_V1, MAX_CONCURRENT_IO, decode_json_frame, encode_json_frame,
    fresh_object_uid, map_as_vec, run_bounded, sha256_hex,
};
use crate::karyotype_block::KaryotypeBlock;
use crate::kv::CatalogKvStore;
use crate::manifest::{
    AnnotationTableRef, CallsetDescriptor, ManifestManager, ManifestSnapshot, PartitionPointers,
    StripeVectorRecord, SuperTileDescriptor,
};
use crate::partitions::{CatalogPartitions, DirtyPartitions, PACK_BUCKET_SHIFT};

/// Page with 1,024 callsets, as written up to version 3 of the manifest.
#[derive(Deserialize)]
struct CsBucketPayload {
    #[serde(with = "map_as_vec")]
    entries: BTreeMap<CallsetId, CallsetDescriptor>,
}

/// Karyotypes as written before pages were compact.
#[derive(Deserialize)]
struct SubjStripePayload {
    #[serde(with = "map_as_vec")]
    entries: BTreeMap<LocalSubjectId, SexKaryotype>,
}

/// Packs as written before pages were compact.
#[derive(Deserialize)]
struct PackBucketPayload {
    #[serde(with = "map_as_vec")]
    entries: BTreeMap<BlobPackId, BlobPackDescriptor>,
}

/// Pages read before they are decoded together.
const PAGES_AT_ONCE: usize = 4_096;

#[derive(Clone, Copy)]
enum KvLoadJob<'a> {
    Cs(&'a str),
    Callsets(u64, &'a str),
    Pack(&'a str),
    Subj(SubjectStripeId, &'a str),
    Tile(SuperTileId, &'a str),
    Vec(SubjectStripeId, &'a str),
    Ann(WindowId, &'a str),
}

impl<'a> KvLoadJob<'a> {
    const fn key(self) -> &'a str {
        match self {
            Self::Cs(key)
            | Self::Callsets(_, key)
            | Self::Pack(key)
            | Self::Subj(_, key)
            | Self::Tile(_, key)
            | Self::Vec(_, key)
            | Self::Ann(_, key) => key,
        }
    }

    fn decode(self, raw: &[u8]) -> Result<KvLoadedRecord, CoreError> {
        Ok(match self {
            Self::Cs(_) => KvLoadedRecord::Cs(decode_page(raw)?),
            Self::Callsets(page, _) => {
                CoreError::reject_newer(MAGIC_KV_PARTITION_V2, raw)?;
                KvLoadedRecord::Callsets(page, CallsetPage::decode(page, raw)?)
            }
            Self::Pack(_) => KvLoadedRecord::Pack(decode_pack_page(raw)?),
            Self::Subj(stripe, _) => KvLoadedRecord::Subj(stripe, decode_subject_page(raw)?),
            Self::Tile(tile, _) => KvLoadedRecord::Tile(tile, decode_page(raw)?),
            Self::Vec(stripe, _) => KvLoadedRecord::Vec(stripe, decode_page(raw)?),
            Self::Ann(window, _) => KvLoadedRecord::Ann(window, decode_page(raw)?),
        })
    }
}

enum KvLoadedRecord {
    Cs(CsBucketPayload),
    Callsets(u64, CallsetPage),
    Pack(Vec<BlobPackDescriptor>),
    Subj(SubjectStripeId, KaryotypeBlock),
    Tile(SuperTileId, SuperTileDescriptor),
    Vec(SubjectStripeId, StripeVectorRecord),
    Ann(WindowId, AnnotationTableRef),
}

fn load_jobs(ptrs: &PartitionPointers, include_cs_and_pack: bool) -> Vec<KvLoadJob<'_>> {
    let mut jobs: Vec<KvLoadJob<'_>> = Vec::with_capacity(
        ptrs.subj
            .len()
            .saturating_add(ptrs.tile.len())
            .saturating_add(ptrs.vec.len())
            .saturating_add(ptrs.ann.len())
            .saturating_add(if include_cs_and_pack {
                let callsets = ptrs.cs.len().saturating_add(ptrs.callsets.len());
                callsets.saturating_add(ptrs.pack.len())
            } else {
                0
            }),
    );
    if include_cs_and_pack {
        for key in ptrs.cs.values() {
            jobs.push(KvLoadJob::Cs(key.as_str()));
        }
        for (&page, key) in &ptrs.callsets {
            jobs.push(KvLoadJob::Callsets(page, key.as_str()));
        }
        for key in ptrs.pack.values() {
            jobs.push(KvLoadJob::Pack(key.as_str()));
        }
    }
    for (&stripe, key) in &ptrs.subj {
        jobs.push(KvLoadJob::Subj(stripe, key.as_str()));
    }
    for (&tile_id, key) in &ptrs.tile {
        jobs.push(KvLoadJob::Tile(tile_id, key.as_str()));
    }
    for (&stripe, key) in &ptrs.vec {
        jobs.push(KvLoadJob::Vec(stripe, key.as_str()));
    }
    for (&window, key) in &ptrs.ann {
        jobs.push(KvLoadJob::Ann(window, key.as_str()));
    }
    jobs
}

fn decode_pack_page(raw: &[u8]) -> Result<Vec<BlobPackDescriptor>, CoreError> {
    if raw.starts_with(&MAGIC_KV_PARTITION_V1) {
        let p: PackBucketPayload = decode_json_frame(MAGIC_KV_PARTITION_V1, raw)?;
        return Ok(p.entries.into_values().collect());
    }
    CoreError::reject_newer(MAGIC_KV_PARTITION_V2, raw)?;
    decode_packs(raw)
}

fn decode_subject_page(raw: &[u8]) -> Result<KaryotypeBlock, CoreError> {
    if raw.starts_with(&MAGIC_KV_PARTITION_V1) {
        let p: SubjStripePayload = decode_json_frame(MAGIC_KV_PARTITION_V1, raw)?;
        return Ok(p.entries.into_iter().collect());
    }
    CoreError::reject_newer(MAGIC_KV_PARTITION_V2, raw)?;
    decode_karyotypes(raw)
}

impl CatalogPartitions {
    /// Loads all six partition namespaces referenced by `ptrs` from `manifests.kv()` concurrently
    /// (bounded to 16 in-flight fetches).
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] on missing partition keys or frame/codec errors.
    pub async fn load<K: CatalogKvStore>(
        manifests: &ManifestManager<K>,
        ptrs: &PartitionPointers,
    ) -> Result<Self, CoreError> {
        Self::load_with_scope(manifests, ptrs, true).await
    }

    /// Like [`Self::load`] of the pages of `snapshot`, but callsets are read when they are needed,
    /// if the store has an index of the subjects.
    pub(crate) async fn load_on_demand<K: CatalogKvStore>(
        manifests: &ManifestManager<K>,
        snapshot: &ManifestSnapshot,
        pages: &Arc<StoredPages>,
    ) -> Result<Self, CoreError> {
        let mut ptrs = snapshot.partitions.clone();
        let is_indexed = ptrs.callsets.is_empty() || !ptrs.subjects.is_empty();
        if !(ptrs.cs.is_empty() && is_indexed) {
            return Self::load(manifests, &ptrs).await;
        }
        let callsets = std::mem::take(&mut ptrs.callsets);
        let counts = &snapshot.counts;
        let totals = Totals {
            total: counts.total_callsets,
            active: counts.active_callsets,
            kept: counts.kept_callsets,
            oldest: (counts.active_callsets > 0).then_some(counts.oldest_ingest_rules),
        };
        let mut out = Self::load(manifests, &ptrs).await?;
        out.callsets =
            CallsetTable::on_demand(Arc::clone(pages), &callsets, &ptrs.subjects, totals);
        Ok(out)
    }

    /// Concurrently loads only the query-essential partition namespaces (`subj/`, `tile/`, `vec/`,
    /// `ann/`), skipping `cs/` and `pack/` completely for fast read-only opens.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] on missing partition keys or frame/codec errors.
    pub async fn load_query_minimal<K: CatalogKvStore>(
        manifests: &ManifestManager<K>,
        ptrs: &PartitionPointers,
    ) -> Result<Self, CoreError> {
        Self::load_with_scope(manifests, ptrs, false).await
    }

    async fn load_with_scope<K: CatalogKvStore>(
        manifests: &ManifestManager<K>,
        ptrs: &PartitionPointers,
        include_cs_and_pack: bool,
    ) -> Result<Self, CoreError> {
        let jobs = load_jobs(ptrs, include_cs_and_pack);
        let kv = manifests.kv();
        let mut out = Self::default();
        for group in jobs.chunks(PAGES_AT_ONCE) {
            let raw = run_bounded(group, MAX_CONCURRENT_IO, |&job| async move {
                Ok((job, read_kv_page(kv, job.key()).await?))
            })
            .await?;
            let loaded: Vec<KvLoadedRecord> = raw
                .into_par_iter()
                .map(|(job, raw)| job.decode(&raw))
                .collect::<Result<_, _>>()?;
            for item in loaded {
                out.insert_loaded(item);
            }
        }
        Ok(out)
    }

    fn insert_loaded(&mut self, item: KvLoadedRecord) {
        match item {
            KvLoadedRecord::Cs(p) => {
                for desc in p.entries.into_values() {
                    self.callsets.insert(desc);
                }
            }
            KvLoadedRecord::Callsets(id, page) => self.callsets.add_page(id, page),
            KvLoadedRecord::Pack(packs) => {
                let packs = packs.into_iter().map(|p| (p.pack_id, p));
                self.blob_packs.extend(packs);
            }
            KvLoadedRecord::Subj(stripe, p) => {
                if !p.is_empty() {
                    self.karyotypes.insert(stripe, Arc::new(p));
                }
            }
            KvLoadedRecord::Tile(tile_id, desc) => {
                self.super_tiles.insert(tile_id, desc);
            }
            KvLoadedRecord::Vec(stripe, rec) => {
                self.stripe_vectors.insert(stripe, rec);
            }
            KvLoadedRecord::Ann(window, rec) => {
                self.annotations.insert(window, rec);
            }
        }
    }

    /// Persists all dirty partition pages as immutable content-addressed KV records (`PutMode::Create`,
    /// bounded to 16 in flight) and returns updated [`PartitionPointers`].
    ///
    /// # Errors
    /// Returns encoding or KV storage errors.
    pub async fn write_dirty_to_kv<K: CatalogKvStore>(
        &self,
        manifests: &ManifestManager<K>,
        base_ptrs: &PartitionPointers,
        dirty: &DirtyPartitions,
    ) -> Result<PartitionPointers, CoreError> {
        let mut jobs: Vec<PageId> = Vec::new();
        // The old pages divide the callsets differently, so all of them are replaced at once.
        let callsets: BTreeSet<u64> = if base_ptrs.cs.is_empty() {
            dirty.cs_buckets.clone()
        } else {
            self.callsets.page_ids().collect()
        };
        jobs.extend(callsets.into_iter().map(PageId::Callsets));
        // Without a page there is no index yet. All callsets are in memory then.
        let stripes: BTreeSet<u64> = if base_ptrs.subjects.is_empty() {
            self.callsets.loaded_stripes().collect()
        } else {
            dirty.index_stripes.clone()
        };
        jobs.extend(stripes.into_iter().map(PageId::Subjects));
        jobs.extend(dirty.subj_stripes.iter().copied().map(PageId::Subj));
        jobs.extend(dirty.pack_buckets.iter().copied().map(PageId::Pack));
        jobs.extend(dirty.tiles.iter().copied().map(PageId::Tile));
        jobs.extend(dirty.vec_stripes.iter().copied().map(PageId::Vec));
        jobs.extend(dirty.ann_windows.iter().copied().map(PageId::Ann));

        let written = run_bounded(jobs, MAX_CONCURRENT_IO, |page| async move {
            let key = match self.encode_page(page)? {
                Some((namespace, framed)) => {
                    let base = page.pointer(base_ptrs);
                    Some(write_kv_page(manifests, base, &namespace, framed).await?)
                }
                None => None,
            };
            Ok((page, key))
        })
        .await?;

        let mut ptrs = base_ptrs.clone();
        ptrs.cs.clear();
        for (page, key) in written {
            match page {
                PageId::Callsets(p) => set_pointer(&mut ptrs.callsets, p, key),
                PageId::Subjects(s) => set_pointer(&mut ptrs.subjects, s, key),
                PageId::Subj(s) => set_pointer(&mut ptrs.subj, s, key),
                PageId::Pack(b) => set_pointer(&mut ptrs.pack, b, key),
                PageId::Tile(t) => set_pointer(&mut ptrs.tile, t, key),
                PageId::Vec(s) => set_pointer(&mut ptrs.vec, s, key),
                PageId::Ann(w) => set_pointer(&mut ptrs.ann, w, key),
            }
        }
        Ok(ptrs)
    }

    /// Encodes the current content of `page` as `(namespace, frame)`, or `None` if it is empty.
    fn encode_page(&self, page: PageId) -> Result<Option<(String, Vec<u8>)>, CoreError> {
        let frame = |ns: String, framed: Result<Vec<u8>, CoreError>| framed.map(|f| Some((ns, f)));
        match page {
            PageId::Callsets(id) => match self.callsets.page(id) {
                Some(page) => frame(format!("cs/p{id:08}"), encode_callsets(id, page)),
                None => Ok(None),
            },
            PageId::Subjects(stripe) => {
                let runs = self.callsets.subjects_of(stripe);
                if runs.is_empty() {
                    return Ok(None);
                }
                frame(format!("cs/i{stripe:010}"), encode_subjects(stripe, &runs))
            }
            PageId::Pack(bucket) => {
                let (lo, hi) = bucket_bounds(bucket, PACK_BUCKET_SHIFT);
                let packs = self.blob_packs.range(BlobPackId(lo)..=BlobPackId(hi));
                let packs: Vec<&BlobPackDescriptor> = packs.map(|(_, pack)| pack).collect();
                if packs.is_empty() {
                    return Ok(None);
                }
                frame(format!("pack/b{bucket:08}"), encode_packs(&packs))
            }
            PageId::Subj(stripe) => match self.karyotypes.get(&stripe) {
                Some(known) if !known.is_empty() => {
                    frame(format!("subj/s{:010}", stripe.0), encode_karyotypes(known))
                }
                _ => Ok(None),
            },
            PageId::Tile(id) => match self.super_tiles.get(&id) {
                Some(desc) if !desc.stripes.is_empty() => frame(
                    format!(
                        "tile/c{:05}_w{:010}_g{:010}",
                        id.window.contig.0, id.window.window_idx, id.stripe_group
                    ),
                    encode_json_frame(MAGIC_KV_PARTITION_V1, desc),
                ),
                _ => Ok(None),
            },
            PageId::Vec(stripe) => match self.stripe_vectors.get(&stripe) {
                Some(rec) => frame(
                    format!("vec/s{:010}", stripe.0),
                    encode_json_frame(MAGIC_KV_PARTITION_V1, rec),
                ),
                None => Ok(None),
            },
            PageId::Ann(window) => match self.annotations.get(&window) {
                Some(rec) => frame(
                    format!("ann/c{:05}_w{:010}", window.contig.0, window.window_idx),
                    encode_json_frame(MAGIC_KV_PARTITION_V1, rec),
                ),
                None => Ok(None),
            },
        }
    }
}

/// One dirty catalog page.
#[derive(Debug, Clone, Copy)]
enum PageId {
    Callsets(u64),
    Subjects(u64),
    Subj(SubjectStripeId),
    Pack(u64),
    Tile(SuperTileId),
    Vec(SubjectStripeId),
    Ann(WindowId),
}

impl PageId {
    /// Key of the page in `ptrs`.
    fn pointer(self, ptrs: &PartitionPointers) -> Option<&String> {
        match self {
            Self::Callsets(p) => ptrs.callsets.get(&p),
            Self::Subjects(s) => ptrs.subjects.get(&s),
            Self::Subj(s) => ptrs.subj.get(&s),
            Self::Pack(b) => ptrs.pack.get(&b),
            Self::Tile(t) => ptrs.tile.get(&t),
            Self::Vec(s) => ptrs.vec.get(&s),
            Self::Ann(w) => ptrs.ann.get(&w),
        }
    }
}

/// Inclusive id range covered by page `bucket`.
fn bucket_bounds(bucket: u64, shift: u32) -> (u64, u64) {
    let hi = bucket
        .checked_add(1)
        .and_then(|b| b.checked_mul(1_u64 << shift))
        .map_or(u64::MAX, |v| v.saturating_sub(1));
    (bucket << shift, hi)
}

fn set_pointer<P: Ord>(map: &mut BTreeMap<P, String>, page: P, key: Option<String>) {
    match key {
        Some(key) => {
            map.insert(page, key);
        }
        None => {
            map.remove(&page);
        }
    }
}

/// Writes a page unless `base`, the key that the snapshot below has for it, has this content.
///
/// An older snapshot may have had an equal page. That one may be deleted at any moment, so it is not
/// used again: the new page then gets a key of its own.
async fn write_kv_page<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    base: Option<&String>,
    namespace: &str,
    framed: Vec<u8>,
) -> Result<String, CoreError> {
    let hash = sha256_hex(&framed);
    let key = manifests.prefixed_key(&format!("{namespace}/{hash}.kvp"));
    if let Some(same) = base.filter(|base| base.contains(&hash)) {
        return Ok(same.clone());
    }
    let framed = Bytes::from(framed);
    let kv = manifests.kv();
    match kv.put_if_not_exists(&key, framed.clone()).await {
        Ok(_) => Ok(key),
        Err(CoreError::CasConflict { .. }) => {
            let uid = fresh_object_uid()?;
            let key = manifests.prefixed_key(&format!("{namespace}/{hash}-{uid}.kvp"));
            kv.put_if_not_exists(&key, framed).await.map(|_| key)
        }
        Err(e) => Err(e),
    }
}

async fn read_kv_page<K: CatalogKvStore>(kv: &K, key: &str) -> Result<Bytes, CoreError> {
    let page = kv.get(key).await?;
    let page = page.ok_or_else(|| CoreError::NotFound(format!("catalog KV partition {key}")))?;
    Ok(page.value)
}

fn decode_page<T: DeserializeOwned>(raw: &[u8]) -> Result<T, CoreError> {
    decode_json_frame(MAGIC_KV_PARTITION_V1, raw)
}
