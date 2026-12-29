//! Incremental diff sync and full hydration between 2-level [`PagedCatalogDirectory`] and
//! [`PartitionPointers`] (#29).

use std::collections::{BTreeMap, BTreeSet};
use std::ops::RangeInclusive;

use warptile_core::{CoreError, SubjectStripeId, WindowId};

use crate::kv::CatalogKvStore;
use crate::manifest::{ManifestManager, PartitionPointers};
use crate::manifest_directory::WindowDirShard;
use crate::manifest_directory::{DirectoryNamespace, ManifestDirectoryRoot, PagedCatalogDirectory};
use crate::tile_pages::WindowPageId;

impl PagedCatalogDirectory {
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

    /// Materializes a [`PartitionPointers`] map by reading all L1 shards referenced by this
    /// directory root (used when a full-partition reader/writer opens a V9 manifest whose flat
    /// `partitions` map was omitted on disk).
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn to_flat_pointers<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
    ) -> Result<PartitionPointers, CoreError> {
        let mut ptrs = PartitionPointers::default();
        self.hydrate_window_namespace(manifests, DirectoryNamespace::Tiles, &mut ptrs.tiles)
            .await?;
        self.hydrate_window_namespace(
            manifests,
            DirectoryNamespace::Annotations,
            &mut ptrs.annotations,
        )
        .await?;
        self.hydrate_u64_namespace(manifests, DirectoryNamespace::Callsets, &mut ptrs.callsets)
            .await?;
        self.hydrate_u64_namespace(manifests, DirectoryNamespace::Subjects, &mut ptrs.subjects)
            .await?;
        self.hydrate_u64_namespace(manifests, DirectoryNamespace::Packs, &mut ptrs.pack)
            .await?;
        let mut subj_raw = BTreeMap::new();
        self.hydrate_u64_namespace(manifests, DirectoryNamespace::Karyotypes, &mut subj_raw)
            .await?;
        for (k, v) in subj_raw {
            let stripe = u32::try_from(k).map_err(|_| {
                CoreError::Codec(format!("karyotype directory stripe overflow {k}"))
            })?;
            ptrs.subj.insert(SubjectStripeId(stripe), v);
        }
        let mut vec_raw = BTreeMap::new();
        self.hydrate_u64_namespace(manifests, DirectoryNamespace::Vectors, &mut vec_raw)
            .await?;
        for (k, v) in vec_raw {
            let group = u32::try_from(k)
                .map_err(|_| CoreError::Codec(format!("vector directory group overflow {k}")))?;
            ptrs.vectors.insert(group, v);
        }
        Ok(ptrs)
    }

    /// Resolves ONLY the L2 page pointers needed to query `windows` (tiles overlapping `windows`,
    /// annotations for touched contigs/windows, stripe vectors, and on-demand karyotype pointers),
    /// skipping ALL `callsets`, `subjects`, `packs`, and untouched contig annotation L1 shards
    /// (`#29`).
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn to_window_scoped_pointers<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        windows: &[RangeInclusive<WindowId>],
    ) -> Result<PartitionPointers, CoreError> {
        let mut ptrs = PartitionPointers::default();
        if windows.is_empty() {
            return Ok(ptrs);
        }
        let overlaps = |page: &WindowPageId| {
            let (first, last) = page.windows();
            windows
                .iter()
                .any(|range| first <= *range.end() && last >= *range.start())
        };
        // 1. Tile L1 shards: keep only L2 tile pages overlapping `windows`.
        let tile_ids: Vec<u32> = self.root.tile_shards.keys().copied().collect();
        for id in tile_ids {
            if let Some(shard) = self
                .load_window_shard(manifests, DirectoryNamespace::Tiles, id)
                .await?
            {
                for (page, key) in shard.entries {
                    if overlaps(&page) {
                        ptrs.tiles.insert(page, key);
                    }
                }
            }
        }
        // 2. Annotation L1 shards: load ONLY contigs touched by `windows`.
        let mut contigs: BTreeSet<u32> = BTreeSet::new();
        for range in windows {
            for c in range.start().contig.0..=range.end().contig.0 {
                contigs.insert(u32::from(c));
            }
        }
        for contig_shard in contigs {
            if let Some(shard) = self
                .load_window_shard(manifests, DirectoryNamespace::Annotations, contig_shard)
                .await?
            {
                for (page, key) in shard.entries {
                    if overlaps(&page) {
                        ptrs.annotations.insert(page, key);
                    }
                }
            }
        }
        // 3. Stripe vectors (tiny O(stripes/256)) and on-demand karyotype page pointers.
        let mut vec_raw = BTreeMap::new();
        self.hydrate_u64_namespace(manifests, DirectoryNamespace::Vectors, &mut vec_raw)
            .await?;
        for (k, v) in vec_raw {
            let group = u32::try_from(k)
                .map_err(|_| CoreError::Codec(format!("vector directory group overflow {k}")))?;
            ptrs.vectors.insert(group, v);
        }
        let mut subj_raw = BTreeMap::new();
        self.hydrate_u64_namespace(manifests, DirectoryNamespace::Karyotypes, &mut subj_raw)
            .await?;
        for (k, v) in subj_raw {
            let stripe = u32::try_from(k).map_err(|_| {
                CoreError::Codec(format!("karyotype directory stripe overflow {k}"))
            })?;
            ptrs.subj.insert(SubjectStripeId(stripe), v);
        }
        Ok(ptrs)
    }

    /// Resolves ONLY the stripe vector L2 pointers (0 tile/callset/pack/annotation L1 reads).
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn to_vector_pointers_only<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
    ) -> Result<PartitionPointers, CoreError> {
        let mut ptrs = PartitionPointers::default();
        let mut vec_raw = BTreeMap::new();
        self.hydrate_u64_namespace(manifests, DirectoryNamespace::Vectors, &mut vec_raw)
            .await?;
        for (k, v) in vec_raw {
            let group = u32::try_from(k)
                .map_err(|_| CoreError::Codec(format!("vector directory group overflow {k}")))?;
            ptrs.vectors.insert(group, v);
        }
        Ok(ptrs)
    }

    async fn hydrate_window_namespace<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        ns: DirectoryNamespace,
        out: &mut BTreeMap<WindowPageId, String>,
    ) -> Result<(), CoreError> {
        let ids: Vec<u32> = self.root.map_for(ns).keys().copied().collect();
        for id in ids {
            if let Some(shard) = self.load_window_shard(manifests, ns, id).await? {
                out.extend(shard.entries);
            }
        }
        Ok(())
    }

    async fn hydrate_u64_namespace<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        ns: DirectoryNamespace,
        out: &mut BTreeMap<u64, String>,
    ) -> Result<(), CoreError> {
        let ids: Vec<u32> = self.root.map_for(ns).keys().copied().collect();
        for id in ids {
            if let Some(shard) = self.load_u64_shard(manifests, ns, id).await? {
                out.extend(shard.entries);
            }
        }
        Ok(())
    }

    /// Incrementally updates **only** the L1 directory shards whose L2 pointers changed between
    /// `before` and `after`, keeping the 2-level directory atomically in sync with every commit.
    ///
    /// # Errors
    /// Returns KV or encoding/decoding errors.
    pub async fn sync_from_flat_diff<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        before: &PartitionPointers,
        after: &PartitionPointers,
    ) -> Result<(), CoreError> {
        let tile_diff = diff_window_maps(&before.tiles, &after.tiles);
        if !tile_diff.is_empty() {
            self.apply_tile_updates(manifests, &tile_diff).await?;
        }
        let ann_diff = diff_window_maps(&before.annotations, &after.annotations);
        if !ann_diff.is_empty() {
            self.apply_annotation_updates(manifests, &ann_diff).await?;
        }
        for (ns, old_map, new_map) in [
            (
                DirectoryNamespace::Callsets,
                &before.callsets,
                &after.callsets,
            ),
            (
                DirectoryNamespace::Subjects,
                &before.subjects,
                &after.subjects,
            ),
            (DirectoryNamespace::Packs, &before.pack, &after.pack),
        ] {
            let diff = diff_u64_maps(old_map, new_map);
            if !diff.is_empty() {
                self.apply_u64_updates(manifests, ns, &diff).await?;
            }
        }
        let old_subj: BTreeMap<u64, String> = before
            .subj
            .iter()
            .map(|(&k, v)| (u64::from(k.0), v.clone()))
            .collect();
        let new_subj: BTreeMap<u64, String> = after
            .subj
            .iter()
            .map(|(&k, v)| (u64::from(k.0), v.clone()))
            .collect();
        let subj_diff = diff_u64_maps(&old_subj, &new_subj);
        if !subj_diff.is_empty() {
            self.apply_u64_updates(manifests, DirectoryNamespace::Karyotypes, &subj_diff)
                .await?;
        }
        let old_vec: BTreeMap<u64, String> = before
            .vectors
            .iter()
            .map(|(&k, v)| (u64::from(k), v.clone()))
            .collect();
        let new_vec: BTreeMap<u64, String> = after
            .vectors
            .iter()
            .map(|(&k, v)| (u64::from(k), v.clone()))
            .collect();
        let vec_diff = diff_u64_maps(&old_vec, &new_vec);
        if !vec_diff.is_empty() {
            self.apply_u64_updates(manifests, DirectoryNamespace::Vectors, &vec_diff)
                .await?;
        }
        Ok(())
    }

    async fn apply_annotation_updates<K: CatalogKvStore>(
        &mut self,
        manifests: &ManifestManager<K>,
        updates: &BTreeMap<WindowPageId, Option<String>>,
    ) -> Result<(), CoreError> {
        let mut by_shard: BTreeMap<u32, Vec<(WindowPageId, Option<&String>)>> = BTreeMap::new();
        for (&page, key) in updates {
            by_shard
                .entry(u32::from(page.contig.0))
                .or_default()
                .push((page, key.as_ref()));
        }
        for (shard_id, entries) in by_shard {
            let mut shard = self
                .load_window_shard(manifests, DirectoryNamespace::Annotations, shard_id)
                .await?
                .unwrap_or_default();
            for (page, maybe_key) in entries {
                match maybe_key {
                    Some(k) => {
                        shard.entries.insert(page, k.clone());
                    }
                    None => {
                        shard.entries.remove(&page);
                    }
                }
            }
            if shard.entries.is_empty() {
                self.root.annotation_shards.remove(&shard_id);
            } else {
                let encoded = shard.encode()?;
                let new_key = self
                    .write_shard(
                        manifests,
                        DirectoryNamespace::Annotations,
                        shard_id,
                        encoded,
                    )
                    .await?;
                self.root.annotation_shards.insert(shard_id, new_key);
            }
        }
        Ok(())
    }
}

fn diff_window_maps(
    before: &BTreeMap<WindowPageId, String>,
    after: &BTreeMap<WindowPageId, String>,
) -> BTreeMap<WindowPageId, Option<String>> {
    let mut out = BTreeMap::new();
    for (&k, v) in after {
        if before.get(&k) != Some(v) {
            out.insert(k, Some(v.clone()));
        }
    }
    for &k in before.keys() {
        if !after.contains_key(&k) {
            out.insert(k, None);
        }
    }
    out
}

fn diff_u64_maps(
    before: &BTreeMap<u64, String>,
    after: &BTreeMap<u64, String>,
) -> BTreeMap<u64, Option<String>> {
    let mut out = BTreeMap::new();
    for (&k, v) in after {
        if before.get(&k) != Some(v) {
            out.insert(k, Some(v.clone()));
        }
    }
    for &k in before.keys() {
        if !after.contains_key(&k) {
            out.insert(k, None);
        }
    }
    out
}
