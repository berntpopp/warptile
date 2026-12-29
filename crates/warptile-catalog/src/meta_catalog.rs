//! Unified in-catalog metadata (`contigs`, sharded `alleles`, sharded `samples`) committed
//! atomically inside the single MVCC root [`crate::ManifestSnapshot`] (#29).
//!
//! Eliminates the split-brain between `warptile-catalog` and `warptile-cli`'s sidecar
//! `warptile_meta/` directory while remaining 100% backward compatible with v0.2/v0.3 stores
//! (whose manifests have `meta_catalog: None`).

use std::collections::{BTreeMap, BTreeSet};

use bytes::Bytes;
use serde::{Deserialize, Serialize};
use warptile_core::{
    ContigId, ContigPloidyKind, CoreError, GlobalSubjectId, SubjectStripeId, WindowId,
};

use crate::allele_pages::{
    AlleleMetadataPage, CatalogAlleleRecord, CatalogSampleRecord, SampleMetadataPage,
};
use crate::frame::{
    MAGIC_KV_PARTITION_V1, decode_json_frame, encode_json_frame, fresh_object_uid, map_as_vec,
    sha256_hex,
};
use crate::kv::CatalogKvStore;
use crate::manifest::ManifestManager;
use crate::manifest_directory::{U64DirShard, WindowDirShard, u64_l1_shard};
use crate::tile_pages::WindowPageId;

/// Contig metadata entry stored in [`CatalogContigRegistry`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogContigEntry {
    /// Numeric catalog contig identifier.
    pub id: ContigId,
    /// Primary contig name (e.g. `"chr1"` or `"1"`).
    pub name: String,
    /// Contig length in bases, if declared.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length: Option<u64>,
    /// Ploidy classification (`Autosome`, `ChrX`, `ChrY`, `Mitochondrial`).
    #[serde(default = "default_autosome")]
    pub ploidy: ContigPloidyKind,
}

const fn default_autosome() -> ContigPloidyKind {
    ContigPloidyKind::Autosome
}

/// Bidirectional contig registry persisted inside the catalog KV store.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogContigRegistry {
    /// Contigs indexed by [`ContigId`].
    #[serde(with = "map_as_vec")]
    pub entries: BTreeMap<ContigId, CatalogContigEntry>,
}

impl CatalogContigRegistry {
    /// Registers or updates a contig entry.
    pub fn upsert(&mut self, entry: CatalogContigEntry) {
        self.entries.insert(entry.id, entry);
    }

    /// Resolves a contig name (including `1 <-> chr1`, `X <-> chrX`, `Y <-> chrY`, `MT <-> chrM`
    /// aliasing) to its [`ContigId`].
    #[must_use]
    pub fn id_of(&self, name: &str) -> Option<ContigId> {
        if let Some(entry) = self.entries.values().find(|e| e.name == name) {
            return Some(entry.id);
        }
        let target = normalize_human_alias(name)?;
        self.entries
            .values()
            .find(|e| normalize_human_alias(&e.name) == Some(target))
            .map(|e| e.id)
    }

    /// Resolves a [`ContigId`] to its primary contig name.
    #[must_use]
    pub fn name_of(&self, id: ContigId) -> Option<&str> {
        self.entries.get(&id).map(|e| e.name.as_str())
    }

    /// Encodes the registry into a CRC32-verified KV frame.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on serialization failure.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        encode_json_frame(MAGIC_KV_PARTITION_V1, self)
    }

    /// Decodes a registry frame produced by [`Self::encode`].
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], or [`CoreError::Codec`].
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        decode_json_frame(MAGIC_KV_PARTITION_V1, bytes)
    }
}

/// Compact root pointer block for unified in-catalog metadata embedded in [`crate::ManifestSnapshot`].
///
/// Uses 2-level L1 shards (`allele_l1_shards` keyed by `contig`, `sample_l1_shards` keyed by
/// `stripe >> 8`) so opening a million/billion-sample catalog never loads monolithic `alleles.wmeta`
/// or `samples.wsmp` tables.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogMetaRef {
    /// KV key of the serialized [`CatalogContigRegistry`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub contigs_key: Option<String>,
    /// L1 directory shards (`contig_id -> WindowDirShard KV key`) pointing to `WALP` allele pages.
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub allele_l1_shards: BTreeMap<u32, String>,
    /// L1 directory shards (`stripe >> 8 -> U64DirShard KV key`) pointing to `WCSP` sample pages.
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub sample_l1_shards: BTreeMap<u32, String>,
    /// Total distinct alleles registered across all `WALP` pages.
    #[serde(default)]
    pub total_alleles: u64,
    /// Total samples registered across all `WCSP` pages.
    #[serde(default)]
    pub total_samples: u64,
}

impl CatalogMetaRef {
    /// Returns `true` when no metadata objects are referenced yet.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.contigs_key.is_none()
            && self.allele_l1_shards.is_empty()
            && self.sample_l1_shards.is_empty()
    }

    /// Iterates over all top-level KV keys referenced directly by this root (contigs + L1 shards).
    pub fn direct_keys(&self) -> impl Iterator<Item = &str> {
        self.contigs_key
            .as_deref()
            .into_iter()
            .chain(self.allele_l1_shards.values().map(String::as_str))
            .chain(self.sample_l1_shards.values().map(String::as_str))
    }
}

/// Staged in-memory metadata mutations awaiting atomic commit inside [`crate::WarptileEngine::flush`].
#[derive(Debug, Clone, Default)]
pub struct StagedCatalogMeta {
    /// Dirty contig entries to merge into [`CatalogContigRegistry`].
    pub contigs: BTreeMap<ContigId, CatalogContigEntry>,
    /// Newly added alleles grouped by their `256`-window [`WindowPageId`].
    pub added_alleles: BTreeMap<WindowPageId, Vec<CatalogAlleleRecord>>,
    /// Newly added/updated samples grouped by [`SubjectStripeId`].
    pub updated_samples: BTreeMap<SubjectStripeId, Vec<CatalogSampleRecord>>,
    /// Scrubbed/erased subjects grouped by [`SubjectStripeId`].
    pub removed_samples: BTreeMap<SubjectStripeId, BTreeSet<GlobalSubjectId>>,
}

impl StagedCatalogMeta {
    /// Returns `true` when no metadata mutations are staged.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.contigs.is_empty()
            && self.added_alleles.is_empty()
            && self.updated_samples.is_empty()
            && self.removed_samples.is_empty()
    }

    /// Clears all staged mutations after a successful commit.
    pub fn clear(&mut self) {
        *self = Self::default();
    }
}

/// Persists `staged` metadata changes onto `base` by touching **only** dirty contig, allele, and
/// sample pages plus their L1 directory shards.
///
/// # Errors
/// Returns KV, encoding, or decoding errors.
pub async fn persist_staged_meta<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    base: Option<&CatalogMetaRef>,
    staged: &StagedCatalogMeta,
) -> Result<Option<CatalogMetaRef>, CoreError> {
    if staged.is_empty() {
        return Ok(base.cloned());
    }
    let mut next = base.cloned().unwrap_or_default();

    if !staged.contigs.is_empty() {
        let mut reg = match &next.contigs_key {
            Some(key) => load_contigs_by_key(manifests, key).await?,
            None => CatalogContigRegistry::default(),
        };
        for entry in staged.contigs.values() {
            reg.upsert(entry.clone());
        }
        let key = put_immutable(manifests, "meta/contigs", reg.encode()?).await?;
        next.contigs_key = Some(key);
    }

    if !staged.added_alleles.is_empty() {
        persist_staged_alleles(manifests, &mut next, staged).await?;
    }
    if !staged.updated_samples.is_empty() || !staged.removed_samples.is_empty() {
        persist_staged_samples(manifests, &mut next, staged).await?;
    }

    Ok(Some(next))
}

async fn persist_staged_alleles<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    next: &mut CatalogMetaRef,
    staged: &StagedCatalogMeta,
) -> Result<(), CoreError> {
    let mut by_contig: BTreeMap<u32, Vec<(WindowPageId, &Vec<CatalogAlleleRecord>)>> =
        BTreeMap::new();
    for (&page_id, recs) in &staged.added_alleles {
        by_contig
            .entry(u32::from(page_id.contig.0))
            .or_default()
            .push((page_id, recs));
    }
    for (contig_shard, pages) in by_contig {
        let mut l1 = match next.allele_l1_shards.get(&contig_shard) {
            Some(key) => load_window_dir_shard(manifests, key).await?,
            None => WindowDirShard::default(),
        };
        for (page_id, recs) in pages {
            let mut page = match l1.entries.get(&page_id) {
                Some(key) => load_allele_page_by_key(manifests, key).await?,
                None => AlleleMetadataPage::default(),
            };
            let added = page.upsert_many(recs.iter().cloned());
            next.total_alleles = next.total_alleles.saturating_add(added);
            let ns = format!(
                "meta/alleles/p{:05}_{:08}",
                page_id.contig.0, page_id.windows
            );
            let key = put_immutable(manifests, &ns, page.encode()?).await?;
            l1.entries.insert(page_id, key);
        }
        let l1_ns = format!("meta/allele_dir/c{contig_shard:05}");
        let l1_key = put_immutable(manifests, &l1_ns, l1.encode()?).await?;
        next.allele_l1_shards.insert(contig_shard, l1_key);
    }
    Ok(())
}

async fn persist_staged_samples<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    next: &mut CatalogMetaRef,
    staged: &StagedCatalogMeta,
) -> Result<(), CoreError> {
    let mut dirty_stripes: BTreeSet<SubjectStripeId> =
        staged.updated_samples.keys().copied().collect();
    dirty_stripes.extend(staged.removed_samples.keys().copied());
    let mut by_l1: BTreeMap<u32, Vec<SubjectStripeId>> = BTreeMap::new();
    for stripe in dirty_stripes {
        by_l1
            .entry(u64_l1_shard(u64::from(stripe.0)))
            .or_default()
            .push(stripe);
    }
    for (l1_id, stripes) in by_l1 {
        let mut l1 = match next.sample_l1_shards.get(&l1_id) {
            Some(key) => load_u64_dir_shard(manifests, key).await?,
            None => U64DirShard::default(),
        };
        for stripe in stripes {
            let mut page = match l1.entries.get(&u64::from(stripe.0)) {
                Some(key) => load_sample_page_by_key(manifests, key).await?.1,
                None => SampleMetadataPage::default(),
            };
            if let Some(removed) = staged.removed_samples.get(&stripe) {
                for subj in removed {
                    if page.remove(subj.local_id()) {
                        next.total_samples = next.total_samples.saturating_sub(1);
                    }
                }
            }
            if let Some(added) = staged.updated_samples.get(&stripe) {
                for rec in added {
                    if page.upsert(rec.clone()) {
                        next.total_samples = next.total_samples.saturating_add(1);
                    }
                }
            }
            if page.entries.is_empty() {
                l1.entries.remove(&u64::from(stripe.0));
            } else {
                let ns = format!("meta/samples/s{:010}", stripe.0);
                let key = put_immutable(manifests, &ns, page.encode(stripe)?).await?;
                l1.entries.insert(u64::from(stripe.0), key);
            }
        }
        if l1.entries.is_empty() {
            next.sample_l1_shards.remove(&l1_id);
        } else {
            let l1_ns = format!("meta/sample_dir/g{l1_id:08}");
            let l1_key = put_immutable(manifests, &l1_ns, l1.encode()?).await?;
            next.sample_l1_shards.insert(l1_id, l1_key);
        }
    }
    Ok(())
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

/// Loads ONLY the alleles in `window` (fetching at most 1 L1 shard and 1 `WALP` L2 page).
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
    let Some(page_key) = l1.entries.get(&page_id) else {
        return Ok(Vec::new());
    };
    let page = load_allele_page_by_key(manifests, page_key).await?;
    Ok(page.by_window.get(&window).cloned().unwrap_or_default())
}

/// Loads ONLY the sample page for `stripe` (fetching at most 1 L1 shard and 1 `WCSP` L2 page).
///
/// # Errors
/// Returns KV or decoding errors.
pub async fn load_samples_in_stripe<K: CatalogKvStore>(
    manifests: &ManifestManager<K>,
    meta_ref: &CatalogMetaRef,
    stripe: SubjectStripeId,
) -> Result<SampleMetadataPage, CoreError> {
    let l1_id = u64_l1_shard(u64::from(stripe.0));
    let Some(l1_key) = meta_ref.sample_l1_shards.get(&l1_id) else {
        return Ok(SampleMetadataPage::default());
    };
    let l1 = load_u64_dir_shard(manifests, l1_key).await?;
    let Some(page_key) = l1.entries.get(&u64::from(stripe.0)) else {
        return Ok(SampleMetadataPage::default());
    };
    Ok(load_sample_page_by_key(manifests, page_key).await?.1)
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
    key: &str,
) -> Result<(SubjectStripeId, SampleMetadataPage), CoreError> {
    let val = manifests
        .kv()
        .get(key)
        .await?
        .ok_or_else(|| CoreError::NotFound(format!("catalog sample page {key}")))?;
    SampleMetadataPage::decode(&val.value)
}

async fn put_immutable<K: CatalogKvStore>(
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
        Err(CoreError::CasConflict { .. }) => {
            let uid = fresh_object_uid()?;
            let unique = manifests.prefixed_key(&format!("{namespace}/{hash}-{uid}.meta"));
            manifests.kv().put_if_not_exists(&unique, payload).await?;
            Ok(unique)
        }
        Err(e) => Err(e),
    }
}

fn normalize_human_alias(name: &str) -> Option<u8> {
    let bare = name
        .strip_prefix("chr")
        .or_else(|| name.strip_prefix("CHR"))
        .unwrap_or(name);
    if let Ok(n) = bare.parse::<u8>()
        && (1..=22).contains(&n)
    {
        return Some(n);
    }
    match bare.to_ascii_uppercase().as_str() {
        "X" => Some(23),
        "Y" => Some(24),
        "M" | "MT" => Some(25),
        _ => None,
    }
}
