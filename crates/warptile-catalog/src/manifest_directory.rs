//! Two-level binary manifest directory (`< 4 KiB` root -> L1 shard pages -> L2 leaf pages).
//!
//! At billion-sample scale (`15,259` stripes × `47,000` windows = `717.2M` logical tiles),
//! storing every `WindowPageId -> key` pointer directly inside the root JSON `ManifestSnapshot`
//! bloats the root manifest to `> 36 MiB` and forces every writer to deserialize all `~187k` page
//! pointers into RAM.
//!
//! This module replaces the flat pointer maps with a 2-level binary directory:
//! - **L0 root (`ManifestDirectoryRoot`)**: compact root embedded in `ManifestSnapshot`, holding
//!   only L1 shard pointers (`u32 -> String`). At `N = 10^9` (`15,259` stripes, `256` stripes per
//!   L1 tile shard), the tile directory has only `60` L1 entries (`< 4 KiB` serialized).
//! - **L1 shard pages (`MAGIC_MANIFEST_DIR_V1`)**: Zstd-compressed binary pages mapping L2 keys
//!   (`WindowPageId` or `u64`) to content-addressed L2 leaf keys.
//! - **Lazy I/O**: readers load only L1 shards matching their queried window/stripe; writers load
//!   and rewrite only L1 shards touched by dirty pages, leaving untouched shards unloaded.

use std::collections::{BTreeMap, BTreeSet};

use bytes::Bytes;
use serde::{Deserialize, Serialize};
use warptile_core::{CoreError, SubjectStripeId, WindowId};

use crate::frame::{
    MAX_CONCURRENT_IO, fresh_object_uid, len_u64, map_as_vec, run_bounded, sha256_hex,
};
use crate::kv::CatalogKvStore;
use crate::manifest::{ManifestManager, PartitionPointers};
use crate::tile_pages::WindowPageId;

/// Binary frame magic for L1 manifest directory pages.
pub const MAGIC_MANIFEST_DIR_V1: [u8; 8] = *b"WMDR\x01\x00\x00\x00";

/// Number of L2 tile stripe-groups (`16` stripes each) grouped into one L1 tile directory shard.
/// `1 << 4 = 16` L2 stripe-groups = `256` subject stripes (`16,777,216` humans) per L1 shard.
/// At `10^9` humans (`15,259` stripes), the root manifest holds only `60` L1 tile shard pointers.
pub const TILE_L1_STRIPE_GROUP_SHIFT: u32 = 4;

/// Number of `u64` L2 pages grouped into one L1 shard (`256` L2 pages per L1 shard).
pub const U64_L1_BUCKET_SHIFT: u32 = 8;

/// Computes the L1 shard id for a tile or annotation [`WindowPageId`].
#[must_use]
pub const fn tile_l1_shard(page: WindowPageId) -> u32 {
    page.stripes >> TILE_L1_STRIPE_GROUP_SHIFT
}

/// Computes the L1 shard id for a stripe.
#[must_use]
pub const fn stripe_l1_shard(stripe: SubjectStripeId) -> u32 {
    stripe.0 >> (4 + TILE_L1_STRIPE_GROUP_SHIFT)
}

/// Computes the L1 shard id for a `u64` page identifier (`callsets`, `subjects`, `subj`, `pack`,
/// `vectors`).
#[must_use]
pub fn u64_l1_shard(page_id: u64) -> u32 {
    u32::try_from(page_id >> U64_L1_BUCKET_SHIFT).unwrap_or(u32::MAX)
}

/// Logical directory namespace inside [`ManifestDirectoryRoot`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum DirectoryNamespace {
    /// Tile L2 pages (`WindowPageId -> key`).
    Tiles,
    /// Annotation L2 pages (`WindowPageId -> key`).
    Annotations,
    /// Callset L2 pages (`u64 -> key`).
    Callsets,
    /// Subject index L2 pages (`u64 -> key`).
    Subjects,
    /// Karyotype L2 pages (`u64 -> key`).
    Karyotypes,
    /// Blob pack L2 pages (`u64 -> key`).
    Packs,
    /// Stripe vector L2 pages (`u64 -> key`).
    Vectors,
}

impl DirectoryNamespace {
    const fn kv_prefix(self) -> &'static str {
        match self {
            Self::Tiles => "dir/tile",
            Self::Annotations => "dir/ann",
            Self::Callsets => "dir/cs",
            Self::Subjects => "dir/cidx",
            Self::Karyotypes => "dir/subj",
            Self::Packs => "dir/pack",
            Self::Vectors => "dir/vec",
        }
    }
}

/// Compact L0 root directory embedded in [`crate::ManifestSnapshot`].
///
/// Even at `N = 10^9` humans (`15,259` stripes × `47,000` windows), this root holds only `O(10^2)`
/// L1 shard pointers (`< 4 KiB` encoded).
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ManifestDirectoryRoot {
    /// L1 tile directory shards (`stripe_supergroup -> L1 KV key`).
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub tile_shards: BTreeMap<u32, String>,
    /// L1 annotation directory shards (`window_supergroup -> L1 KV key`).
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub annotation_shards: BTreeMap<u32, String>,
    /// L1 callset directory shards.
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub callset_shards: BTreeMap<u32, String>,
    /// L1 subject-index directory shards.
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub subject_shards: BTreeMap<u32, String>,
    /// L1 karyotype directory shards.
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub karyotype_shards: BTreeMap<u32, String>,
    /// L1 pack directory shards.
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub pack_shards: BTreeMap<u32, String>,
    /// L1 vector directory shards.
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub vector_shards: BTreeMap<u32, String>,
    /// Total L2 tile page entries indexed across all L1 tile shards.
    #[serde(default)]
    pub total_tile_pages: u64,
}

impl ManifestDirectoryRoot {
    /// Returns `true` if no L1 shards are registered in any namespace.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.tile_shards.is_empty()
            && self.annotation_shards.is_empty()
            && self.callset_shards.is_empty()
            && self.subject_shards.is_empty()
            && self.karyotype_shards.is_empty()
            && self.pack_shards.is_empty()
            && self.vector_shards.is_empty()
    }

    /// Iterates over every L1 shard KV key referenced by this root (for GC liveness tracking).
    pub fn all_shard_keys(&self) -> impl Iterator<Item = &str> {
        self.tile_shards
            .values()
            .chain(self.annotation_shards.values())
            .chain(self.callset_shards.values())
            .chain(self.subject_shards.values())
            .chain(self.karyotype_shards.values())
            .chain(self.pack_shards.values())
            .chain(self.vector_shards.values())
            .map(String::as_str)
    }

    fn map_for(&self, ns: DirectoryNamespace) -> &BTreeMap<u32, String> {
        match ns {
            DirectoryNamespace::Tiles => &self.tile_shards,
            DirectoryNamespace::Annotations => &self.annotation_shards,
            DirectoryNamespace::Callsets => &self.callset_shards,
            DirectoryNamespace::Subjects => &self.subject_shards,
            DirectoryNamespace::Karyotypes => &self.karyotype_shards,
            DirectoryNamespace::Packs => &self.pack_shards,
            DirectoryNamespace::Vectors => &self.vector_shards,
        }
    }

    fn map_for_mut(&mut self, ns: DirectoryNamespace) -> &mut BTreeMap<u32, String> {
        match ns {
            DirectoryNamespace::Tiles => &mut self.tile_shards,
            DirectoryNamespace::Annotations => &mut self.annotation_shards,
            DirectoryNamespace::Callsets => &mut self.callset_shards,
            DirectoryNamespace::Subjects => &mut self.subject_shards,
            DirectoryNamespace::Karyotypes => &mut self.karyotype_shards,
            DirectoryNamespace::Packs => &mut self.pack_shards,
            DirectoryNamespace::Vectors => &mut self.vector_shards,
        }
    }
}

#[path = "manifest_directory_wire.rs"]
mod wire;
pub use wire::{U64DirShard, WindowDirShard};

/// I/O counters for observability and scale tests verifying sub-linear directory I/O.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct DirectoryIoStats {
    /// Number of L1 shards read from KV.
    pub shards_read: u64,
    /// Number of L1 shards written to KV.
    pub shards_written: u64,
    /// Total bytes read across L1 shards.
    pub bytes_read: u64,
    /// Total bytes written across L1 shards.
    pub bytes_written: u64,
}

/// Lazy 2-level directory accessor over [`ManifestManager`].
///
/// Never loads untouched L1 shards into RAM. Readers load only shards matching their queried
/// window/stripe; writers load and mutate only shards containing dirty L2 pages.
#[derive(Debug, Clone)]
pub struct PagedCatalogDirectory {
    root: ManifestDirectoryRoot,
    stats: DirectoryIoStats,
}

impl PagedCatalogDirectory {
    /// Wraps an existing L0 root without performing any KV reads (O(1) cold open).
    #[must_use]
    pub const fn new(root: ManifestDirectoryRoot) -> Self {
        Self {
            root,
            stats: DirectoryIoStats {
                shards_read: 0,
                shards_written: 0,
                bytes_read: 0,
                bytes_written: 0,
            },
        }
    }

    /// Current compact L0 root directory.
    #[must_use]
    pub const fn root(&self) -> &ManifestDirectoryRoot {
        &self.root
    }

    /// Consumes this accessor and returns its updated [`ManifestDirectoryRoot`].
    #[must_use]
    pub fn into_root(self) -> ManifestDirectoryRoot {
        self.root
    }

    /// Cumulative L1 shard I/O statistics observed by this accessor.
    #[must_use]
    pub const fn stats(&self) -> DirectoryIoStats {
        self.stats
    }

    /// Resolves a single tile L2 page pointer by fetching at most **one** L1 tile shard.
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn get_tile_page<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        page: WindowPageId,
    ) -> Result<Option<String>, CoreError> {
        let shard_id = tile_l1_shard(page);
        let Some(shard) = self
            .load_window_shard(manifests, DirectoryNamespace::Tiles, shard_id)
            .await?
        else {
            return Ok(None);
        };
        Ok(shard.entries.get(&page).cloned())
    }

    /// Resolves all tile L2 pages for a specific `stripe` across all contigs/windows by fetching
    /// at most **one** L1 tile shard (crucial for billion-sample writers appending one stripe!).
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn tile_pages_for_stripe<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        stripe: SubjectStripeId,
    ) -> Result<BTreeMap<WindowPageId, String>, CoreError> {
        let shard_id = stripe_l1_shard(stripe);
        let Some(shard) = self
            .load_window_shard(manifests, DirectoryNamespace::Tiles, shard_id)
            .await?
        else {
            return Ok(BTreeMap::new());
        };
        let target_stripe_group = stripe.0 >> 4;
        Ok(shard
            .entries
            .into_iter()
            .filter(|(p, _)| p.stripes == target_stripe_group)
            .collect())
    }

    /// Resolves all tile L2 pages overlapping `window` across all stripes (bounded parallel L1
    /// reads, returning only entries matching `window`'s page group).
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn tile_pages_for_window<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        window: WindowId,
    ) -> Result<BTreeMap<WindowPageId, String>, CoreError> {
        let shard_keys: Vec<String> = self.root.tile_shards.values().cloned().collect();
        let kv = manifests.kv();
        let fetched = run_bounded(&shard_keys, MAX_CONCURRENT_IO, |key| async move {
            let val = kv
                .get(key)
                .await?
                .ok_or_else(|| CoreError::NotFound(format!("L1 directory shard {key}")))?;
            Ok(val.value)
        })
        .await?;
        let mut out = BTreeMap::new();
        for raw in fetched {
            self.stats.shards_read = self.stats.shards_read.saturating_add(1);
            self.stats.bytes_read = self
                .stats
                .bytes_read
                .saturating_add(len_u64(raw.len(), "L1 shard bytes")?);
            let shard = WindowDirShard::decode(&raw)?;
            for (page, key) in shard.entries {
                if page.has_window(window) {
                    out.insert(page, key);
                }
            }
        }
        Ok(out)
    }

    /// Applies incremental mutations (`Some(key)` = upsert, `None` = delete) to tile L2 page
    /// pointers, reading and rewriting **only** the L1 shards touched by `updates`.
    ///
    /// # Errors
    /// Returns KV or encoding errors.
    pub async fn apply_tile_updates<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        updates: &BTreeMap<WindowPageId, Option<String>>,
    ) -> Result<(), CoreError> {
        if updates.is_empty() {
            return Ok(());
        }
        let mut by_shard: BTreeMap<u32, Vec<(WindowPageId, Option<&String>)>> = BTreeMap::new();
        for (&page, val) in updates {
            by_shard
                .entry(tile_l1_shard(page))
                .or_default()
                .push((page, val.as_ref()));
        }
        for (shard_id, shard_updates) in by_shard {
            let mut shard = self
                .load_window_shard(manifests, DirectoryNamespace::Tiles, shard_id)
                .await?
                .unwrap_or_default();
            let before_len = len_u64(shard.entries.len(), "shard len")?;
            for (page, key) in shard_updates {
                match key {
                    Some(k) => {
                        shard.entries.insert(page, k.clone());
                    }
                    None => {
                        shard.entries.remove(&page);
                    }
                }
            }
            let after_len = len_u64(shard.entries.len(), "shard len")?;
            self.root.total_tile_pages = self
                .root
                .total_tile_pages
                .saturating_sub(before_len)
                .saturating_add(after_len);
            if shard.entries.is_empty() {
                self.root.tile_shards.remove(&shard_id);
            } else {
                let encoded = shard.encode()?;
                let new_key = self
                    .write_shard(manifests, DirectoryNamespace::Tiles, shard_id, encoded)
                    .await?;
                self.root.tile_shards.insert(shard_id, new_key);
            }
        }
        Ok(())
    }

    /// Applies incremental mutations to a `u64`-keyed namespace (`Callsets`, `Subjects`,
    /// `Karyotypes`, `Packs`, `Vectors`), reading and rewriting only touched L1 shards.
    ///
    /// # Errors
    /// Returns KV or encoding errors.
    pub async fn apply_u64_updates<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        ns: DirectoryNamespace,
        updates: &BTreeMap<u64, Option<String>>,
    ) -> Result<(), CoreError> {
        if updates.is_empty() {
            return Ok(());
        }
        let mut by_shard: BTreeMap<u32, Vec<(u64, Option<&String>)>> = BTreeMap::new();
        for (&page_id, val) in updates {
            by_shard
                .entry(u64_l1_shard(page_id))
                .or_default()
                .push((page_id, val.as_ref()));
        }
        for (shard_id, shard_updates) in by_shard {
            let mut shard = self
                .load_u64_shard(manifests, ns, shard_id)
                .await?
                .unwrap_or_default();
            for (id, key) in shard_updates {
                match key {
                    Some(k) => {
                        shard.entries.insert(id, k.clone());
                    }
                    None => {
                        shard.entries.remove(&id);
                    }
                }
            }
            if shard.entries.is_empty() {
                self.root.map_for_mut(ns).remove(&shard_id);
            } else {
                let encoded = shard.encode()?;
                let new_key = self.write_shard(manifests, ns, shard_id, encoded).await?;
                self.root.map_for_mut(ns).insert(shard_id, new_key);
            }
        }
        Ok(())
    }

    /// Resolves a single `u64`-keyed L2 page pointer by fetching at most one L1 shard.
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn get_u64_page<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        ns: DirectoryNamespace,
        page_id: u64,
    ) -> Result<Option<String>, CoreError> {
        let shard_id = u64_l1_shard(page_id);
        let Some(shard) = self.load_u64_shard(manifests, ns, shard_id).await? else {
            return Ok(None);
        };
        Ok(shard.entries.get(&page_id).cloned())
    }

    /// Builds a 2-level [`ManifestDirectoryRoot`] from a flat [`PartitionPointers`].
    ///
    /// # Errors
    /// Returns KV or encoding errors.
    pub async fn from_flat_pointers<K: CatalogKvStore>(
        manifests: &ManifestManager<K>,
        ptrs: &PartitionPointers,
    ) -> Result<Self, CoreError> {
        let mut dir = Self::new(ManifestDirectoryRoot::default());
        let tile_updates: BTreeMap<WindowPageId, Option<String>> = ptrs
            .tiles
            .iter()
            .map(|(&k, v)| (k, Some(v.clone())))
            .collect();
        dir.apply_tile_updates(manifests, &tile_updates).await?;

        let mut ann_by_shard: BTreeMap<u32, WindowDirShard> = BTreeMap::new();
        for (&page, key) in &ptrs.annotations {
            ann_by_shard
                .entry(u32::from(page.contig.0))
                .or_default()
                .entries
                .insert(page, key.clone());
        }
        for (shard_id, shard) in ann_by_shard {
            let encoded = shard.encode()?;
            let key = dir
                .write_shard(
                    manifests,
                    DirectoryNamespace::Annotations,
                    shard_id,
                    encoded,
                )
                .await?;
            dir.root.annotation_shards.insert(shard_id, key);
        }

        for (ns, map) in [
            (DirectoryNamespace::Callsets, &ptrs.callsets),
            (DirectoryNamespace::Subjects, &ptrs.subjects),
            (DirectoryNamespace::Packs, &ptrs.pack),
        ] {
            let updates: BTreeMap<u64, Option<String>> =
                map.iter().map(|(&k, v)| (k, Some(v.clone()))).collect();
            dir.apply_u64_updates(manifests, ns, &updates).await?;
        }
        let subj_updates: BTreeMap<u64, Option<String>> = ptrs
            .subj
            .iter()
            .map(|(&k, v)| (u64::from(k.0), Some(v.clone())))
            .collect();
        dir.apply_u64_updates(manifests, DirectoryNamespace::Karyotypes, &subj_updates)
            .await?;
        let vec_updates: BTreeMap<u64, Option<String>> = ptrs
            .vectors
            .iter()
            .map(|(&k, v)| (u64::from(k), Some(v.clone())))
            .collect();
        dir.apply_u64_updates(manifests, DirectoryNamespace::Vectors, &vec_updates)
            .await?;
        Ok(dir)
    }

    /// Collects all L2 keys referenced across all L1 shards (used by full GC sweeps).
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn collect_all_l2_keys<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
    ) -> Result<BTreeSet<String>, CoreError> {
        let mut out = BTreeSet::new();
        for ns in [DirectoryNamespace::Tiles, DirectoryNamespace::Annotations] {
            let ids: Vec<u32> = self.root.map_for(ns).keys().copied().collect();
            for id in ids {
                if let Some(shard) = self.load_window_shard(manifests, ns, id).await? {
                    out.extend(shard.entries.into_values());
                }
            }
        }
        for ns in [
            DirectoryNamespace::Callsets,
            DirectoryNamespace::Subjects,
            DirectoryNamespace::Karyotypes,
            DirectoryNamespace::Packs,
            DirectoryNamespace::Vectors,
        ] {
            let ids: Vec<u32> = self.root.map_for(ns).keys().copied().collect();
            for id in ids {
                if let Some(shard) = self.load_u64_shard(manifests, ns, id).await? {
                    out.extend(shard.entries.into_values());
                }
            }
        }
        Ok(out)
    }

    async fn load_window_shard<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        ns: DirectoryNamespace,
        shard_id: u32,
    ) -> Result<Option<WindowDirShard>, CoreError> {
        let Some(key) = self.root.map_for(ns).get(&shard_id).cloned() else {
            return Ok(None);
        };
        let raw = self.read_raw_shard(manifests, &key).await?;
        WindowDirShard::decode(&raw).map(Some)
    }

    async fn load_u64_shard<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        ns: DirectoryNamespace,
        shard_id: u32,
    ) -> Result<Option<U64DirShard>, CoreError> {
        let Some(key) = self.root.map_for(ns).get(&shard_id).cloned() else {
            return Ok(None);
        };
        let raw = self.read_raw_shard(manifests, &key).await?;
        U64DirShard::decode(&raw).map(Some)
    }

    async fn read_raw_shard<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        key: &str,
    ) -> Result<Bytes, CoreError> {
        let val = manifests
            .kv()
            .get(key)
            .await?
            .ok_or_else(|| CoreError::NotFound(format!("L1 directory shard {key}")))?;
        self.stats.shards_read = self.stats.shards_read.saturating_add(1);
        self.stats.bytes_read = self
            .stats
            .bytes_read
            .saturating_add(len_u64(val.value.len(), "L1 shard bytes")?);
        Ok(val.value)
    }

    async fn write_shard<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        ns: DirectoryNamespace,
        shard_id: u32,
        encoded: Vec<u8>,
    ) -> Result<String, CoreError> {
        let hash = sha256_hex(&encoded);
        let prefix = ns.kv_prefix();
        let base_key = manifests.prefixed_key(&format!("{prefix}/s{shard_id:08}/{hash}.dir"));
        if let Some(existing) = self.root.map_for(ns).get(&shard_id)
            && existing.contains(&hash)
        {
            return Ok(existing.clone());
        }
        let byte_len = len_u64(encoded.len(), "L1 shard bytes")?;
        let payload = Bytes::from(encoded);
        let key = match manifests
            .kv()
            .put_if_not_exists(&base_key, payload.clone())
            .await
        {
            Ok(_) => base_key,
            Err(CoreError::CasConflict { .. }) => {
                let uid = fresh_object_uid()?;
                let unique =
                    manifests.prefixed_key(&format!("{prefix}/s{shard_id:08}/{hash}-{uid}.dir"));
                manifests.kv().put_if_not_exists(&unique, payload).await?;
                unique
            }
            Err(e) => return Err(e),
        };
        self.stats.shards_written = self.stats.shards_written.saturating_add(1);
        self.stats.bytes_written = self.stats.bytes_written.saturating_add(byte_len);
        Ok(key)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
#[path = "manifest_directory_tests.rs"]
mod tests;
