//! Bounded-concurrent KV partition loading and copy-on-write persistence for
//! [`CatalogPartitions`].

use std::collections::BTreeMap;
use std::future::Future;
use std::pin::Pin;
use std::task::Poll;

use bytes::Bytes;
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};
use warptile_core::{
    BlobPackId, CallsetId, CoreError, LocalSubjectId, SexKaryotype, SubjectStripeId, SuperTileId,
    WindowId,
};

use crate::blob_pack::BlobPackDescriptor;
use crate::frame::{
    MAGIC_KV_PARTITION_V1, decode_json_frame, encode_json_frame, map_as_vec, sha256_hex,
};
use crate::kv::CatalogKvStore;
use crate::manifest::{
    AnnotationTableRef, CallsetDescriptor, ManifestManager, PartitionPointers, StripeVectorRecord,
    SuperTileDescriptor,
};
use crate::partitions::{CS_BUCKET_SHIFT, CatalogPartitions, DirtyPartitions, PACK_BUCKET_SHIFT};

/// Maximum concurrent KV partition page fetches during catalog open.
const MAX_CONCURRENT_KV_FETCHES: usize = 16;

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

enum KvLoadJob<'a> {
    Cs(&'a str),
    Pack(&'a str),
    Subj(SubjectStripeId, &'a str),
    Tile(SuperTileId, &'a str),
    Vec(SubjectStripeId, &'a str),
    Ann(WindowId, &'a str),
}

enum KvLoadedRecord {
    Cs(CsBucketPayload),
    Pack(PackBucketPayload),
    Subj(SubjectStripeId, SubjStripePayload),
    Tile(SuperTileId, SuperTileDescriptor),
    Vec(SubjectStripeId, StripeVectorRecord),
    Ann(WindowId, AnnotationTableRef),
}

async fn fetch_all_bounded<'a, I, Fut, T>(
    items: I,
    max_in_flight: usize,
    mut make_fut: impl FnMut(I::Item) -> Fut,
) -> Result<Vec<T>, CoreError>
where
    I: IntoIterator,
    Fut: Future<Output = Result<T, CoreError>> + 'a,
{
    let mut pending = items.into_iter();
    let limit = max_in_flight.max(1);
    let mut active: Vec<Pin<Box<Fut>>> = Vec::with_capacity(limit);
    let mut results = Vec::new();
    loop {
        while active.len() < limit {
            let Some(item) = pending.next() else {
                break;
            };
            active.push(Box::pin(make_fut(item)));
        }
        if active.is_empty() {
            return Ok(results);
        }
        let (idx, res) = std::future::poll_fn(|cx| {
            for (i, fut) in active.iter_mut().enumerate() {
                if let Poll::Ready(res) = fut.as_mut().poll(cx) {
                    return Poll::Ready((i, res));
                }
            }
            Poll::Pending
        })
        .await;
        drop(active.swap_remove(idx));
        results.push(res?);
    }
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
        let mut jobs: Vec<KvLoadJob<'_>> = Vec::with_capacity(
            ptrs.subj
                .len()
                .saturating_add(ptrs.tile.len())
                .saturating_add(ptrs.vec.len())
                .saturating_add(ptrs.ann.len())
                .saturating_add(if include_cs_and_pack {
                    ptrs.cs.len().saturating_add(ptrs.pack.len())
                } else {
                    0
                }),
        );
        if include_cs_and_pack {
            for key in ptrs.cs.values() {
                jobs.push(KvLoadJob::Cs(key.as_str()));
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

        let kv = manifests.kv();
        let loaded = fetch_all_bounded(jobs, MAX_CONCURRENT_KV_FETCHES, |job| async move {
            match job {
                KvLoadJob::Cs(key) => {
                    let p: CsBucketPayload = read_kv_record(kv, key).await?;
                    Ok(KvLoadedRecord::Cs(p))
                }
                KvLoadJob::Pack(key) => {
                    let p: PackBucketPayload = read_kv_record(kv, key).await?;
                    Ok(KvLoadedRecord::Pack(p))
                }
                KvLoadJob::Subj(stripe, key) => {
                    let p: SubjStripePayload = read_kv_record(kv, key).await?;
                    Ok(KvLoadedRecord::Subj(stripe, p))
                }
                KvLoadJob::Tile(tile_id, key) => {
                    let desc: SuperTileDescriptor = read_kv_record(kv, key).await?;
                    Ok(KvLoadedRecord::Tile(tile_id, desc))
                }
                KvLoadJob::Vec(stripe, key) => {
                    let rec: StripeVectorRecord = read_kv_record(kv, key).await?;
                    Ok(KvLoadedRecord::Vec(stripe, rec))
                }
                KvLoadJob::Ann(window, key) => {
                    let rec: AnnotationTableRef = read_kv_record(kv, key).await?;
                    Ok(KvLoadedRecord::Ann(window, rec))
                }
            }
        })
        .await?;

        let mut out = Self::default();
        for item in loaded {
            match item {
                KvLoadedRecord::Cs(p) => out.callsets.extend(p.entries),
                KvLoadedRecord::Pack(p) => out.blob_packs.extend(p.entries),
                KvLoadedRecord::Subj(stripe, p) => {
                    if !p.entries.is_empty() {
                        out.karyotypes.insert(stripe, p.entries);
                    }
                }
                KvLoadedRecord::Tile(tile_id, desc) => {
                    out.super_tiles.insert(tile_id, desc);
                }
                KvLoadedRecord::Vec(stripe, rec) => {
                    out.stripe_vectors.insert(stripe, rec);
                }
                KvLoadedRecord::Ann(window, rec) => {
                    out.annotations.insert(window, rec);
                }
            }
        }
        if include_cs_and_pack {
            out.rebuild_subject_index();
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
