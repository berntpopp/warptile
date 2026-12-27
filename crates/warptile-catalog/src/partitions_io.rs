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
    MAGIC_KV_PARTITION_V1, MAX_CONCURRENT_IO, decode_json_frame, fresh_object_uid, map_as_vec,
    run_bounded, sha256_hex,
};
use crate::karyotype_block::KaryotypeBlock;
use crate::karyotype_table::KaryotypeTable;
use crate::kv::CatalogKvStore;
use crate::manifest::{
    AnnotationTableRef, CallsetDescriptor, ManifestManager, ManifestSnapshot, PartitionPointers,
    StripeStateRef, StripeVectorRecord, SuperTileDescriptor,
};
use crate::pack_table::{PackPage, PackTable, bucket_of};
use crate::partitions::{CatalogPartitions, DirtyPartitions};
use crate::tile_pages::{
    WindowPageId, decode_annotations, decode_tiles, encode_annotations, encode_tiles,
};
use crate::vector_pages::{decode_vectors, encode_vectors, stripes_of};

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
    Pack(u64, &'a str),
    Subj(SubjectStripeId, &'a str),
    Tile(SuperTileId, &'a str),
    Vec(SubjectStripeId, &'a str),
    Vectors(u32, &'a str),
    Ann(WindowId, &'a str),
    Tiles(WindowPageId, &'a str),
    Annotations(WindowPageId, &'a str),
}

impl<'a> KvLoadJob<'a> {
    const fn key(self) -> &'a str {
        match self {
            Self::Cs(key)
            | Self::Callsets(_, key)
            | Self::Pack(_, key)
            | Self::Subj(_, key)
            | Self::Tile(_, key)
            | Self::Vec(_, key)
            | Self::Vectors(_, key)
            | Self::Ann(_, key)
            | Self::Tiles(_, key)
            | Self::Annotations(_, key) => key,
        }
    }

    fn decode(self, raw: &[u8]) -> Result<KvLoadedRecord, CoreError> {
        Ok(match self {
            Self::Cs(_) => KvLoadedRecord::Cs(decode_page(raw)?),
            Self::Callsets(page, _) => {
                CoreError::reject_newer(MAGIC_KV_PARTITION_V2, raw)?;
                KvLoadedRecord::Callsets(page, CallsetPage::decode(page, raw)?)
            }
            Self::Pack(bucket, _) => KvLoadedRecord::Pack(bucket, decode_pack_page(bucket, raw)?),
            Self::Subj(stripe, _) => KvLoadedRecord::Subj(stripe, decode_subject_page(raw)?),
            Self::Tile(tile, _) => KvLoadedRecord::Tile(tile, decode_page(raw)?),
            Self::Vec(stripe, _) => KvLoadedRecord::Vec(stripe, decode_page(raw)?),
            Self::Vectors(group, _) => {
                CoreError::reject_newer(MAGIC_KV_PARTITION_V2, raw)?;
                KvLoadedRecord::Vectors(decode_vectors(group, raw)?)
            }
            Self::Ann(window, _) => KvLoadedRecord::Ann(window, decode_page(raw)?),
            Self::Tiles(page, _) => KvLoadedRecord::Tiles(decode_tiles(page, raw)?),
            Self::Annotations(page, _) => {
                KvLoadedRecord::Annotations(decode_annotations(page, raw)?)
            }
        })
    }
}

enum KvLoadedRecord {
    Cs(CsBucketPayload),
    Callsets(u64, CallsetPage),
    Pack(u64, PackPage),
    Subj(SubjectStripeId, KaryotypeBlock),
    Tile(SuperTileId, SuperTileDescriptor),
    Vec(SubjectStripeId, StripeVectorRecord),
    Vectors(Vec<StripeVectorRecord>),
    Ann(WindowId, AnnotationTableRef),
    Tiles(Vec<(WindowId, StripeStateRef)>),
    Annotations(Vec<AnnotationTableRef>),
}

fn load_jobs(ptrs: &PartitionPointers, include_cs_and_pack: bool) -> Vec<KvLoadJob<'_>> {
    let mut jobs: Vec<KvLoadJob<'_>> = Vec::new();
    if include_cs_and_pack {
        for key in ptrs.cs.values() {
            jobs.push(KvLoadJob::Cs(key.as_str()));
        }
        for (&page, key) in &ptrs.callsets {
            jobs.push(KvLoadJob::Callsets(page, key.as_str()));
        }
        for (&bucket, key) in &ptrs.pack {
            jobs.push(KvLoadJob::Pack(bucket, key.as_str()));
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
    let pages = ptrs.vectors.iter();
    jobs.extend(pages.map(|(&group, key)| KvLoadJob::Vectors(group, key)));
    for (&window, key) in &ptrs.ann {
        jobs.push(KvLoadJob::Ann(window, key.as_str()));
    }
    let pages = ptrs.tiles.iter();
    jobs.extend(pages.map(|(&page, key)| KvLoadJob::Tiles(page, key)));
    let pages = ptrs.annotations.iter();
    jobs.extend(pages.map(|(&page, key)| KvLoadJob::Annotations(page, key)));
    jobs
}

fn decode_pack_page(bucket: u64, raw: &[u8]) -> Result<PackPage, CoreError> {
    let packs = if raw.starts_with(&MAGIC_KV_PARTITION_V1) {
        let p: PackBucketPayload = decode_json_frame(MAGIC_KV_PARTITION_V1, raw)?;
        p.entries
    } else {
        CoreError::reject_newer(MAGIC_KV_PARTITION_V2, raw)?;
        let packs = decode_packs(raw)?.into_iter();
        packs.map(|pack| (pack.pack_id, pack)).collect()
    };
    if packs.keys().any(|id| bucket_of(*id) != bucket) {
        return Err(CoreError::Codec(format!(
            "catalog page {bucket} of the packs has packs of another page"
        )));
    }
    Ok(packs)
}

/// Reads the page `bucket` of the packs, without keeping it.
pub(crate) async fn read_pack_page<K: CatalogKvStore>(
    kv: &K,
    bucket: u64,
    key: &str,
) -> Result<PackPage, CoreError> {
    decode_pack_page(bucket, &read_kv_page(kv, key).await?)
}

pub(crate) fn decode_subject_page(raw: &[u8]) -> Result<KaryotypeBlock, CoreError> {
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

    /// Like [`Self::load`] of the pages of `snapshot`, but callsets and packs are read when they are needed,
    /// if the store has an index of the subjects.
    pub(crate) async fn load_on_demand<K: CatalogKvStore>(
        manifests: &ManifestManager<K>,
        snapshot: &ManifestSnapshot,
        pages: &Arc<StoredPages>,
    ) -> Result<Self, CoreError> {
        let mut ptrs = snapshot.partitions.clone();
        let karyotypes = std::mem::take(&mut ptrs.subj);
        let karyotypes = KaryotypeTable::on_demand(Arc::clone(pages), karyotypes);
        let is_indexed = ptrs.callsets.is_empty() || !ptrs.subjects.is_empty();
        if !(ptrs.cs.is_empty() && is_indexed) {
            let all = Self::load(manifests, &ptrs).await?;
            return Ok(Self { karyotypes, ..all });
        }
        let callsets = std::mem::take(&mut ptrs.callsets);
        let counts = &snapshot.counts;
        let totals = Totals {
            total: counts.total_callsets,
            active: counts.active_callsets,
            kept: counts.kept_callsets,
            oldest: (counts.active_callsets > 0).then_some(counts.oldest_ingest_rules),
        };
        let packs = std::mem::take(&mut ptrs.pack);
        let mut out = Self::load(manifests, &ptrs).await?;
        out.karyotypes = karyotypes;
        out.callsets =
            CallsetTable::on_demand(Arc::clone(pages), &callsets, &ptrs.subjects, totals);
        out.blob_packs = PackTable::on_demand(
            Arc::clone(pages),
            decode_pack_page,
            &packs,
            counts.sealed_packs,
        );
        Ok(out)
    }

    /// Loads all pages of `ptrs` except those of karyotypes, which are read when they are needed, and
    /// unless `with_callsets`, those of callsets and packs.
    pub(crate) async fn load_for_reading<K: CatalogKvStore>(
        manifests: &ManifestManager<K>,
        ptrs: &PartitionPointers,
        pages: Arc<StoredPages>,
        with_callsets: bool,
    ) -> Result<Self, CoreError> {
        let mut ptrs = ptrs.clone();
        let karyotypes = KaryotypeTable::on_demand(pages, std::mem::take(&mut ptrs.subj));
        let all = Self::load_with_scope(manifests, &ptrs, with_callsets).await?;
        Ok(Self { karyotypes, ..all })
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
            KvLoadedRecord::Pack(bucket, packs) => self.blob_packs.add_page(bucket, packs),
            KvLoadedRecord::Subj(stripe, p) => {
                self.karyotypes.insert(stripe, Arc::new(p));
            }
            KvLoadedRecord::Tile(tile_id, desc) => {
                self.super_tiles.insert(tile_id, Arc::new(desc));
            }
            KvLoadedRecord::Vec(stripe, rec) => {
                self.stripe_vectors.insert(stripe, rec);
            }
            KvLoadedRecord::Vectors(records) => {
                let records = records.into_iter().map(|rec| (rec.stripe, rec));
                self.stripe_vectors.extend(records);
            }
            KvLoadedRecord::Ann(window, rec) => {
                self.annotations.insert(window, rec);
            }
            KvLoadedRecord::Tiles(tiles) => {
                for (window, tile) in tiles {
                    self.insert_tile(window, tile);
                }
            }
            KvLoadedRecord::Annotations(tables) => {
                let tables = tables.into_iter().map(|table| (table.window, table));
                self.annotations.extend(tables);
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
        let tiles: BTreeSet<WindowPageId> = if base_ptrs.tile.is_empty() {
            dirty.tile_pages.clone()
        } else {
            self.tile_pages().collect()
        };
        jobs.extend(tiles.into_iter().map(PageId::Tiles));
        let vectors: BTreeSet<u32> = if base_ptrs.vec.is_empty() {
            let dirty = dirty.vec_stripes.iter();
            dirty.map(|stripe| stripe.stripe_group()).collect()
        } else {
            let all = self.stripe_vectors.keys();
            all.map(|stripe| stripe.stripe_group()).collect()
        };
        jobs.extend(vectors.into_iter().map(PageId::Vectors));
        let annotated = dirty.ann_windows.iter().copied();
        let annotated: BTreeSet<WindowPageId> = if base_ptrs.ann.is_empty() {
            annotated.map(WindowPageId::of_annotation).collect()
        } else {
            let all = self.annotations.keys().copied().chain(annotated);
            all.map(WindowPageId::of_annotation).collect()
        };
        jobs.extend(annotated.into_iter().map(PageId::Annotations));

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
        ptrs.tile.clear();
        ptrs.vec.clear();
        ptrs.ann.clear();
        for (page, key) in written {
            match page {
                PageId::Callsets(p) => set_pointer(&mut ptrs.callsets, p, key),
                PageId::Subjects(s) => set_pointer(&mut ptrs.subjects, s, key),
                PageId::Subj(s) => set_pointer(&mut ptrs.subj, s, key),
                PageId::Pack(b) => set_pointer(&mut ptrs.pack, b, key),
                PageId::Tiles(p) => set_pointer(&mut ptrs.tiles, p, key),
                PageId::Vectors(g) => set_pointer(&mut ptrs.vectors, g, key),
                PageId::Annotations(p) => set_pointer(&mut ptrs.annotations, p, key),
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
                let packs = self.blob_packs.page(bucket).into_iter().flatten();
                let packs: Vec<&BlobPackDescriptor> = packs.map(|(_, pack)| pack).collect();
                if packs.is_empty() {
                    return Ok(None);
                }
                frame(format!("pack/b{bucket:08}"), encode_packs(&packs))
            }
            PageId::Subj(stripe) => match self.karyotypes.get(stripe)? {
                Some(known) => frame(format!("subj/s{:010}", stripe.0), encode_karyotypes(known)),
                None => Ok(None),
            },
            PageId::Tiles(id) => {
                let tiles = self.tiles_of_page(id);
                if tiles.is_empty() {
                    return Ok(None);
                }
                let namespace = format!(
                    "tile/p{:05}_{:08}_{:08}",
                    id.contig.0, id.windows, id.stripes
                );
                frame(namespace, encode_tiles(&tiles))
            }
            PageId::Vectors(group) => {
                let (first, last) = stripes_of(group).into_inner();
                let stripes = SubjectStripeId(first)..=SubjectStripeId(last);
                let records = self.stripe_vectors.range(stripes);
                let records: Vec<&StripeVectorRecord> = records.map(|(_, rec)| rec).collect();
                if records.is_empty() {
                    return Ok(None);
                }
                frame(format!("vec/g{group:08}"), encode_vectors(group, &records))
            }
            PageId::Annotations(id) => {
                let (first, last) = id.windows();
                let tables = self.annotations.range(first..=last);
                let tables: Vec<&AnnotationTableRef> = tables.map(|(_, table)| table).collect();
                if tables.is_empty() {
                    return Ok(None);
                }
                let namespace = format!("ann/p{:05}_{:08}", id.contig.0, id.windows);
                frame(namespace, encode_annotations(&tables))
            }
        }
    }

    fn tile_pages(&self) -> impl Iterator<Item = WindowPageId> {
        let tiles = self.super_tiles.iter();
        tiles.flat_map(|(id, tile)| {
            let stripes = tile.stripes.values().map(|t| t.stripe);
            stripes.map(|stripe| WindowPageId::of_tile(id.window, stripe))
        })
    }

    /// The tiles of a page, ascending by window and stripe.
    fn tiles_of_page(&self, page: WindowPageId) -> Vec<(WindowId, &StripeStateRef)> {
        let stripe_group = page.stripe_group();
        let (first, last) = page.windows();
        let id = |window| SuperTileId {
            window,
            stripe_group,
        };
        let tiles = self.super_tiles.range(id(first)..=id(last));
        let tiles = tiles.filter(|(id, _)| id.stripe_group == stripe_group);
        tiles
            .flat_map(|(id, tile)| tile.stripes.values().map(|t| (id.window, t)))
            .filter(|(_, tile)| page.has_stripe(tile.stripe))
            .collect()
    }

    /// Adds a tile that was read from the catalog.
    fn insert_tile(&mut self, window: WindowId, tile: StripeStateRef) {
        let id = SuperTileId::from_window_and_stripe(window, tile.stripe);
        let of_window = self.super_tiles.entry(id);
        let of_window = of_window.or_insert_with(|| super::no_tiles(id));
        Arc::make_mut(of_window)
            .stripes
            .insert(tile.stripe.offset_in_group(), tile);
    }
}

/// One dirty catalog page.
#[derive(Debug, Clone, Copy)]
enum PageId {
    Callsets(u64),
    Subjects(u64),
    Subj(SubjectStripeId),
    Pack(u64),
    Tiles(WindowPageId),
    Vectors(u32),
    Annotations(WindowPageId),
}

impl PageId {
    /// Key of the page in `ptrs`.
    fn pointer(self, ptrs: &PartitionPointers) -> Option<&String> {
        match self {
            Self::Callsets(p) => ptrs.callsets.get(&p),
            Self::Subjects(s) => ptrs.subjects.get(&s),
            Self::Subj(s) => ptrs.subj.get(&s),
            Self::Pack(b) => ptrs.pack.get(&b),
            Self::Tiles(p) => ptrs.tiles.get(&p),
            Self::Vectors(g) => ptrs.vectors.get(&g),
            Self::Annotations(p) => ptrs.annotations.get(&p),
        }
    }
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
