//! KV persistence, AEAD encryption for `WCSP` sample pages, over-limit `WALP` page splitting,
//! and sharded lazy reads for unified in-catalog metadata (#29).

use std::collections::{BTreeMap, BTreeSet};

use bytes::Bytes;
use warptile_core::wire::MAGIC_WARPENC_V1;
use warptile_core::{
    ContigId, CoreError, EnvelopeCryptor, GlobalSubjectId, LocalSubjectId, SubjectStripeId,
    WindowId,
};

use super::{CatalogContigRegistry, CatalogMetaRef, StagedCatalogMeta};
use crate::allele_pages::{
    AlleleMetadataPage, CatalogAlleleRecord, MAX_PAGE_BYTES, SampleMetadataPage,
};
use crate::frame::{fresh_object_uid, sha256_hex};
use crate::kv::CatalogKvStore;
use crate::manifest::ManifestManager;
use crate::manifest_directory::{U64DirShard, WindowDirShard, u64_l1_shard};
use crate::tile_pages::WindowPageId;

/// Reserved KEK slot for store-level encrypted `WCSP` sample metadata pages.
///
/// Real `GlobalSubjectId`s occupy `0..2^48`, so `u64::MAX` is permanently disjoint from every
/// real subject and is never destroyed by per-subject GDPR crypto-shredding.
pub const CATALOG_SAMPLE_META_KEY_SUBJECT: GlobalSubjectId = GlobalSubjectId(u64::MAX);

const WCSP_AAD_DOMAIN: &[u8] = b"WARPTILE_WCSP_V1|";

fn wcsp_aad(stripe: SubjectStripeId, key: &str) -> Vec<u8> {
    let mut aad = Vec::with_capacity(WCSP_AAD_DOMAIN.len() + 4 + key.len());
    aad.extend_from_slice(WCSP_AAD_DOMAIN);
    aad.extend_from_slice(&stripe.0.to_le_bytes());
    aad.extend_from_slice(key.as_bytes());
    aad
}

/// Persists `staged` metadata changes onto `base` by touching **only** dirty contig, allele, and
/// sample pages plus their L1 directory shards.
///
/// # Errors
/// Returns KV, encryption, conflict, or encoding/decoding errors.
pub async fn persist_staged_meta<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    base: Option<&CatalogMetaRef>,
    staged: &StagedCatalogMeta,
    shredded_subjects: &BTreeSet<GlobalSubjectId>,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Option<CatalogMetaRef>, CoreError> {
    if staged.is_empty() {
        return Ok(base.cloned());
    }
    let mut next = base.cloned().unwrap_or_default();
    let was_encrypted = next.samples_encrypted;
    let samples_encrypted = was_encrypted || cryptor.is_some();
    if samples_encrypted && cryptor.is_none() {
        return Err(CoreError::DecryptionFailed(
            "encrypted catalog metadata requires an active EnvelopeCryptor".to_owned(),
        ));
    }
    if samples_encrypted && !was_encrypted && !next.sample_l1_shards.is_empty() {
        migrate_plaintext_samples_to_encrypted(manifests, &mut next, shredded_subjects, cryptor)
            .await?;
    }
    next.samples_encrypted = samples_encrypted;

    if !staged.contigs.is_empty() {
        let old_reg = match &next.contigs_key {
            Some(key) => load_contigs_by_key(manifests, key).await?,
            None => CatalogContigRegistry::default(),
        };
        let mut reg = old_reg.clone();
        for entry in staged.contigs.values() {
            reg.upsert_checked(entry.clone())?;
        }
        if reg != old_reg || next.contigs_key.is_none() {
            let key = put_immutable_dedup(manifests, "meta/contigs", reg.encode()?).await?;
            next.contigs_key = Some(key);
        }
    }

    if !staged.added_alleles.is_empty() || !staged.removed_alleles.is_empty() {
        persist_staged_alleles(manifests, &mut next, staged).await?;
    }
    if !staged.sample_changes.is_empty() {
        persist_staged_samples(manifests, &mut next, staged, shredded_subjects, cryptor).await?;
    }

    Ok(Some(next))
}

async fn persist_staged_alleles<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    next: &mut CatalogMetaRef,
    staged: &StagedCatalogMeta,
) -> Result<(), CoreError> {
    let budget = staged
        .max_allele_page_bytes
        .unwrap_or(MAX_PAGE_BYTES)
        .min(MAX_PAGE_BYTES);
    let mut dirty_pages: BTreeSet<WindowPageId> = staged.added_alleles.keys().copied().collect();
    dirty_pages.extend(staged.removed_alleles.keys().copied());
    let mut by_contig: BTreeMap<u32, Vec<WindowPageId>> = BTreeMap::new();
    for page_id in dirty_pages {
        by_contig
            .entry(u32::from(page_id.contig.0))
            .or_default()
            .push(page_id);
    }
    for (contig_shard, pages) in by_contig {
        let old_l1 = match next.allele_l1_shards.get(&contig_shard) {
            Some(key) => load_window_dir_shard(manifests, key).await?,
            None => WindowDirShard::default(),
        };
        let mut l1 = old_l1.clone();
        for page_id in pages {
            let old_page = load_allele_bucket_from_shard(manifests, &l1, page_id).await?;
            let mut page = old_page.clone();
            if let Some(removed) = staged.removed_alleles.get(&page_id) {
                let count = page.remove_many(removed);
                next.total_alleles = next.total_alleles.saturating_sub(count);
            }
            if let Some(added) = staged.added_alleles.get(&page_id) {
                let count = page.upsert_many(added.iter().cloned());
                next.total_alleles = next.total_alleles.saturating_add(count);
            }
            if page == old_page {
                continue;
            }
            let old_chunk_ids: Vec<WindowPageId> = l1
                .entries
                .range(bucket_chunk_range(page_id))
                .map(|(&id, _)| id)
                .collect();
            for id in old_chunk_ids {
                l1.entries.remove(&id);
            }
            let chunks = page.split_to_budget(budget)?;
            for (idx, chunk) in chunks.into_iter().enumerate() {
                let stripes = u32::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
                    context: "allele page chunk index",
                })?;
                let chunk_id = WindowPageId {
                    contig: page_id.contig,
                    windows: page_id.windows,
                    stripes,
                };
                let ns = format!(
                    "meta/alleles/p{:05}_{:08}_{stripes:04}",
                    page_id.contig.0, page_id.windows
                );
                let key = put_immutable_dedup(manifests, &ns, chunk.encode()?).await?;
                l1.entries.insert(chunk_id, key);
            }
        }
        if l1 == old_l1 {
            continue;
        }
        if l1.entries.is_empty() {
            next.allele_l1_shards.remove(&contig_shard);
        } else {
            let l1_ns = format!("meta/allele_dir/c{contig_shard:05}");
            let l1_key = put_immutable_dedup(manifests, &l1_ns, l1.encode()?).await?;
            next.allele_l1_shards.insert(contig_shard, l1_key);
        }
    }
    Ok(())
}

async fn persist_staged_samples<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    next: &mut CatalogMetaRef,
    staged: &StagedCatalogMeta,
    shredded_subjects: &BTreeSet<GlobalSubjectId>,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<(), CoreError> {
    let mut by_l1: BTreeMap<u32, Vec<SubjectStripeId>> = BTreeMap::new();
    for &stripe in staged.sample_changes.keys() {
        by_l1
            .entry(u64_l1_shard(u64::from(stripe.0)))
            .or_default()
            .push(stripe);
    }
    for (l1_id, stripes) in by_l1 {
        let old_l1 = match next.sample_l1_shards.get(&l1_id) {
            Some(key) => load_u64_dir_shard(manifests, key).await?,
            None => U64DirShard::default(),
        };
        let mut l1 = old_l1.clone();
        for stripe in stripes {
            let old_page = match l1.entries.get(&u64::from(stripe.0)) {
                Some(key) => {
                    load_sample_page_by_key(manifests, stripe, key, next.samples_encrypted, cryptor)
                        .await?
                        .1
                }
                None => SampleMetadataPage::default(),
            };
            let mut page = old_page.clone();
            if let Some(changes) = staged.sample_changes.get(&stripe) {
                for (&subj, change) in changes {
                    if shredded_subjects.contains(&subj) || change.is_none() {
                        if page.remove(subj.local_id()) {
                            next.total_samples = next.total_samples.saturating_sub(1);
                        }
                    } else if let Some(rec) = change
                        && page.upsert(rec.clone())
                    {
                        next.total_samples = next.total_samples.saturating_add(1);
                    }
                }
            }
            let stale_shredded: Vec<LocalSubjectId> = page
                .entries
                .iter()
                .filter(|(_, rec)| shredded_subjects.contains(&rec.subject))
                .map(|(&local, _)| local)
                .collect();
            for local in stale_shredded {
                if page.remove(local) {
                    next.total_samples = next.total_samples.saturating_sub(1);
                }
            }
            if page == old_page && l1.entries.contains_key(&u64::from(stripe.0)) {
                continue;
            }
            if page.entries.is_empty() {
                l1.entries.remove(&u64::from(stripe.0));
            } else {
                let key =
                    write_sample_page(manifests, stripe, &page, next.samples_encrypted, cryptor)
                        .await?;
                l1.entries.insert(u64::from(stripe.0), key);
            }
        }
        if l1 == old_l1 {
            continue;
        }
        if l1.entries.is_empty() {
            next.sample_l1_shards.remove(&l1_id);
        } else {
            let l1_ns = format!("meta/sample_dir/g{l1_id:08}");
            let l1_key = put_immutable_dedup(manifests, &l1_ns, l1.encode()?).await?;
            next.sample_l1_shards.insert(l1_id, l1_key);
        }
    }
    Ok(())
}

async fn migrate_plaintext_samples_to_encrypted<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    next: &mut CatalogMetaRef,
    shredded_subjects: &BTreeSet<GlobalSubjectId>,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<(), CoreError> {
    let shard_ids: Vec<u32> = next.sample_l1_shards.keys().copied().collect();
    for l1_id in shard_ids {
        let Some(l1_key) = next.sample_l1_shards.get(&l1_id).cloned() else {
            continue;
        };
        let mut l1 = load_u64_dir_shard(manifests, &l1_key).await?;
        let stripe_keys: Vec<(u64, String)> =
            l1.entries.iter().map(|(&k, v)| (k, v.clone())).collect();
        for (stripe_u64, page_key) in stripe_keys {
            let stripe = SubjectStripeId(
                u32::try_from(stripe_u64)
                    .map_err(|_| CoreError::Codec("sample stripe overflow".to_owned()))?,
            );
            let mut page = load_sample_page_by_key(manifests, stripe, &page_key, false, None)
                .await?
                .1;
            let stale: Vec<LocalSubjectId> = page
                .entries
                .iter()
                .filter(|(_, rec)| shredded_subjects.contains(&rec.subject))
                .map(|(&local, _)| local)
                .collect();
            for local in stale {
                if page.remove(local) {
                    next.total_samples = next.total_samples.saturating_sub(1);
                }
            }
            if page.entries.is_empty() {
                l1.entries.remove(&stripe_u64);
            } else {
                let enc_key = write_sample_page(manifests, stripe, &page, true, cryptor).await?;
                l1.entries.insert(stripe_u64, enc_key);
            }
        }
        if l1.entries.is_empty() {
            next.sample_l1_shards.remove(&l1_id);
        } else {
            let l1_ns = format!("meta/sample_dir/g{l1_id:08}");
            let new_l1_key = put_immutable_dedup(manifests, &l1_ns, l1.encode()?).await?;
            next.sample_l1_shards.insert(l1_id, new_l1_key);
        }
    }
    Ok(())
}

async fn write_sample_page<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    stripe: SubjectStripeId,
    page: &SampleMetadataPage,
    encrypted: bool,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<String, CoreError> {
    let encoded = page.encode(stripe)?;
    if encrypted {
        let cryptor = cryptor.ok_or_else(|| {
            CoreError::DecryptionFailed(
                "encrypted WCSP sample page write requires an EnvelopeCryptor".to_owned(),
            )
        })?;
        let uid = fresh_object_uid()?;
        let key = manifests.prefixed_key(&format!("meta/samples/s{:010}/{uid}.wcsp.enc", stripe.0));
        let aad = wcsp_aad(stripe, &key);
        let _ = cryptor.provision_subjects_batch(&[CATALOG_SAMPLE_META_KEY_SUBJECT])?;
        let sealed = cryptor.encrypt_with_aad(CATALOG_SAMPLE_META_KEY_SUBJECT, &encoded, &aad)?;
        manifests
            .kv()
            .put_if_not_exists(&key, Bytes::from(sealed))
            .await?;
        Ok(key)
    } else {
        let ns = format!("meta/samples/s{:010}", stripe.0);
        put_immutable_dedup(manifests, &ns, encoded).await
    }
}

/// Loads the contig registry referenced by `meta_ref`.
///
/// # Errors
/// Returns KV or decoding errors.
pub async fn load_contigs<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    meta_ref: &CatalogMetaRef,
) -> Result<CatalogContigRegistry, CoreError> {
    match &meta_ref.contigs_key {
        Some(key) => load_contigs_by_key(manifests, key).await,
        None => Ok(CatalogContigRegistry::default()),
    }
}

/// Loads ONLY the alleles in `window`.
///
/// # Errors
/// Returns KV or decoding errors.
pub async fn load_alleles_in_window<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    meta_ref: &CatalogMetaRef,
    window: WindowId,
) -> Result<Vec<CatalogAlleleRecord>, CoreError> {
    let contig_shard = u32::from(window.contig.0);
    let Some(l1_key) = meta_ref.allele_l1_shards.get(&contig_shard) else {
        return Ok(Vec::new());
    };
    let l1 = load_window_dir_shard(manifests, l1_key).await?;
    let page_id = WindowPageId::of_annotation(window);
    let page = load_allele_bucket_from_shard(manifests, &l1, page_id).await?;
    Ok(page.by_window.get(&window).cloned().unwrap_or_default())
}

/// Loads alleles across `[first_win_idx, last_win_idx]` on `contig`, loading each L1 shard and
/// each `256`-window `WALP` bucket **at most once** instead of once per window.
///
/// # Errors
/// Returns KV or decoding errors.
pub async fn load_alleles_in_windows<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    meta_ref: &CatalogMetaRef,
    contig: ContigId,
    first_win_idx: u32,
    last_win_idx: u32,
) -> Result<BTreeMap<WindowId, Vec<CatalogAlleleRecord>>, CoreError> {
    if first_win_idx > last_win_idx {
        return Ok(BTreeMap::new());
    }
    let contig_shard = u32::from(contig.0);
    let Some(l1_key) = meta_ref.allele_l1_shards.get(&contig_shard) else {
        return Ok(BTreeMap::new());
    };
    let l1 = load_window_dir_shard(manifests, l1_key).await?;
    let first_bucket = WindowPageId::of_annotation(WindowId {
        contig,
        window_idx: first_win_idx,
    });
    let last_bucket = WindowPageId::of_annotation(WindowId {
        contig,
        window_idx: last_win_idx,
    });
    let mut out: BTreeMap<WindowId, Vec<CatalogAlleleRecord>> = BTreeMap::new();
    for bucket_idx in first_bucket.windows..=last_bucket.windows {
        let bucket_id = WindowPageId {
            contig,
            windows: bucket_idx,
            stripes: 0,
        };
        let page = load_allele_bucket_from_shard(manifests, &l1, bucket_id).await?;
        for (win, recs) in page.by_window {
            if win.contig == contig
                && win.window_idx >= first_win_idx
                && win.window_idx <= last_win_idx
            {
                out.insert(win, recs);
            }
        }
    }
    Ok(out)
}

/// Loads ONLY the sample page for `stripe`.
///
/// # Errors
/// Returns KV, decryption, or decoding errors.
pub async fn load_samples_in_stripe<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    meta_ref: &CatalogMetaRef,
    stripe: SubjectStripeId,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<SampleMetadataPage, CoreError> {
    let l1_id = u64_l1_shard(u64::from(stripe.0));
    let Some(l1_key) = meta_ref.sample_l1_shards.get(&l1_id) else {
        return Ok(SampleMetadataPage::default());
    };
    let l1 = load_u64_dir_shard(manifests, l1_key).await?;
    let Some(page_key) = l1.entries.get(&u64::from(stripe.0)) else {
        return Ok(SampleMetadataPage::default());
    };
    Ok(load_sample_page_by_key(
        manifests,
        stripe,
        page_key,
        meta_ref.samples_encrypted,
        cryptor,
    )
    .await?
    .1)
}

/// Collects all KV keys (contigs + L1 shards + L2 allele/sample pages) referenced by `meta_ref`.
///
/// # Errors
/// Returns KV or decoding errors.
pub async fn collect_all_meta_keys<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    meta_ref: &CatalogMetaRef,
) -> Result<BTreeSet<String>, CoreError> {
    let mut keys: BTreeSet<String> = meta_ref.direct_keys().map(str::to_owned).collect();
    for l1_key in meta_ref.allele_l1_shards.values() {
        let l1 = load_window_dir_shard(manifests, l1_key).await?;
        keys.extend(l1.entries.into_values());
    }
    for l1_key in meta_ref.sample_l1_shards.values() {
        let l1 = load_u64_dir_shard(manifests, l1_key).await?;
        keys.extend(l1.entries.into_values());
    }
    Ok(keys)
}

const fn bucket_chunk_range(page_id: WindowPageId) -> std::ops::RangeInclusive<WindowPageId> {
    let start = WindowPageId {
        contig: page_id.contig,
        windows: page_id.windows,
        stripes: 0,
    };
    let end = WindowPageId {
        contig: page_id.contig,
        windows: page_id.windows,
        stripes: u32::MAX,
    };
    start..=end
}

async fn load_allele_bucket_from_shard<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    l1: &WindowDirShard,
    page_id: WindowPageId,
) -> Result<AlleleMetadataPage, CoreError> {
    let mut merged = AlleleMetadataPage::default();
    for (_, key) in l1.entries.range(bucket_chunk_range(page_id)) {
        let chunk = load_allele_page_by_key(manifests, key).await?;
        for (_, recs) in chunk.by_window {
            let _ = merged.upsert_many(recs);
        }
    }
    Ok(merged)
}

async fn load_contigs_by_key<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    key: &str,
) -> Result<CatalogContigRegistry, CoreError> {
    let val = manifests
        .kv()
        .get(key)
        .await?
        .ok_or_else(|| CoreError::NotFound(format!("catalog contigs {key}")))?;
    CatalogContigRegistry::decode(&val.value)
}

async fn load_window_dir_shard<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    key: &str,
) -> Result<WindowDirShard, CoreError> {
    let val = manifests
        .kv()
        .get(key)
        .await?
        .ok_or_else(|| CoreError::NotFound(format!("catalog allele L1 shard {key}")))?;
    WindowDirShard::decode(&val.value)
}

async fn load_u64_dir_shard<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    key: &str,
) -> Result<U64DirShard, CoreError> {
    let val = manifests
        .kv()
        .get(key)
        .await?
        .ok_or_else(|| CoreError::NotFound(format!("catalog sample L1 shard {key}")))?;
    U64DirShard::decode(&val.value)
}

async fn load_allele_page_by_key<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    key: &str,
) -> Result<AlleleMetadataPage, CoreError> {
    let val = manifests
        .kv()
        .get(key)
        .await?
        .ok_or_else(|| CoreError::NotFound(format!("catalog allele page {key}")))?;
    AlleleMetadataPage::decode(&val.value)
}

async fn load_sample_page_by_key<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    stripe: SubjectStripeId,
    key: &str,
    expect_encrypted: bool,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<(SubjectStripeId, SampleMetadataPage), CoreError> {
    let val = manifests
        .kv()
        .get(key)
        .await?
        .ok_or_else(|| CoreError::NotFound(format!("catalog sample page {key}")))?;
    let is_sealed = val.value.starts_with(&MAGIC_WARPENC_V1);
    if expect_encrypted && !is_sealed {
        return Err(CoreError::DecryptionFailed(format!(
            "refusing unencrypted WCSP sample page {key} in encrypted store"
        )));
    }
    let decoded = if expect_encrypted || is_sealed {
        let cryptor = cryptor.ok_or_else(|| {
            CoreError::DecryptionFailed(format!(
                "encrypted WCSP sample page {key} requires an EnvelopeCryptor"
            ))
        })?;
        let aad = wcsp_aad(stripe, key);
        let plain = cryptor.decrypt_with_aad(CATALOG_SAMPLE_META_KEY_SUBJECT, &val.value, &aad)?;
        SampleMetadataPage::decode(&plain)?
    } else {
        SampleMetadataPage::decode(&val.value)?
    };
    if decoded.0 != stripe {
        return Err(CoreError::Codec(format!(
            "sample page {key} stripe {:?} != expected {:?}",
            decoded.0, stripe
        )));
    }
    Ok(decoded)
}

async fn put_immutable_dedup<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    namespace: &str,
    encoded: Vec<u8>,
) -> Result<String, CoreError> {
    let hash = sha256_hex(&encoded);
    let key = manifests.prefixed_key(&format!("{namespace}/{hash}.meta"));
    let payload = Bytes::from(encoded);
    match manifests
        .kv()
        .put_if_not_exists(&key, payload.clone())
        .await
    {
        Ok(_) => Ok(key),
        // Never resurrect an unreferenced content-addressed key that concurrent cleanup may delete.
        Err(CoreError::CasConflict { .. }) => {
            let uid = fresh_object_uid()?;
            let unique = manifests.prefixed_key(&format!("{namespace}/{hash}-{uid}.meta"));
            manifests.kv().put_if_not_exists(&unique, payload).await?;
            Ok(unique)
        }
        Err(e) => Err(e),
    }
}
