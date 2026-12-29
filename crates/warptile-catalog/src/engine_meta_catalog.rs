//! Native in-catalog metadata (`contigs`, sharded `alleles`, sharded `samples`, `.wtl.ann`
//! annotations), 2-level manifest directory access, and LSM delta-summary operations on
//! [`WarptileEngine`] (#29).
//!
//! Enables Rust, Python, and SQL embedders to resolve contigs, allele bases, sample records, and
//! annotations directly through `warptile-catalog` without `warptile-cli` or monolithic
//! `alleles.wmeta` loads.

use std::collections::{BTreeMap, BTreeSet};

use bytes::Bytes;
use warptile_core::{
    AlleleUid, ConsequenceSet, ContigId, ContigPloidyKind, CoreError, GlobalSubjectId, SnapshotSeq,
    SubjectStripeId, WindowId,
};

use crate::allele_pages::{CatalogAlleleRecord, CatalogSampleRecord, SampleMetadataPage};
use crate::engine::{DATA_PREFIX, WarptileEngine};
use crate::frame::{fresh_object_uid, len_u64, put_create_bytes};
use crate::lsm_summary::{LsmWindowSummary, SummaryDeltaRef, WindowSummaryDelta};
use crate::manifest::WindowSummaryRef;
use crate::manifest_directory::{ManifestDirectoryRoot, PagedCatalogDirectory};
use crate::meta_catalog::{
    CatalogContigEntry, CatalogContigRegistry, CatalogMetaRef, load_alleles_in_window,
    load_contigs, load_samples_in_stripe,
};
use crate::packed::read_stored;
use crate::tile_pages::WindowPageId;

impl WarptileEngine {
    /// Stages a contig entry in the unified catalog metadata (committed atomically by [`Self::flush`]).
    pub fn register_catalog_contig(
        &mut self,
        id: ContigId,
        name: impl Into<String>,
        length: Option<u64>,
        ploidy: ContigPloidyKind,
    ) {
        self.set_contig_ploidy_kind(id, ploidy);
        self.staged_meta.contigs.insert(
            id,
            CatalogContigEntry {
                id,
                name: name.into(),
                length,
                ploidy,
            },
        );
    }

    /// Stages allele descriptors into their `256`-window `WALP` pages (committed atomically by
    /// [`Self::flush`], touching only dirty window pages).
    pub fn register_catalog_alleles(
        &mut self,
        records: impl IntoIterator<Item = CatalogAlleleRecord>,
    ) {
        for rec in records {
            let page_id = WindowPageId::of_annotation(rec.window());
            self.staged_meta
                .added_alleles
                .entry(page_id)
                .or_default()
                .push(rec);
        }
    }

    /// Stages a sample descriptor into its stripe-sharded `WCSP` page (committed atomically by
    /// [`Self::flush`]).
    pub fn register_catalog_sample(&mut self, record: CatalogSampleRecord) {
        if let Ok(stripe) = record.subject.stripe_id() {
            if let Some(removed) = self.staged_meta.removed_samples.get_mut(&stripe) {
                removed.remove(&record.subject);
            }
            self.staged_meta
                .updated_samples
                .entry(stripe)
                .or_default()
                .push(record);
        }
    }

    /// Stages removal of `subject` from the unified sample table (e.g., GDPR erasure).
    pub fn remove_catalog_sample(&mut self, subject: GlobalSubjectId) {
        if let Ok(stripe) = subject.stripe_id() {
            self.staged_meta
                .removed_samples
                .entry(stripe)
                .or_default()
                .insert(subject);
        }
    }

    /// Returns the unified catalog metadata root pointer, or `None` for legacy v0.2/v0.3 stores.
    #[must_use]
    pub fn catalog_meta_ref(&self) -> Option<&CatalogMetaRef> {
        self.committed.meta_catalog.as_deref()
    }

    /// Loads the unified [`CatalogContigRegistry`], merging any staged contig registrations.
    /// Returns an empty registry for legacy v0.2/v0.3 stores without in-catalog metadata.
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn catalog_contigs(&self) -> Result<CatalogContigRegistry, CoreError> {
        let mut reg = match self.committed.meta_catalog.as_ref() {
            Some(meta_ref) => load_contigs(&self.manifests, meta_ref).await?,
            None => CatalogContigRegistry::default(),
        };
        for entry in self.staged_meta.contigs.values() {
            reg.upsert(entry.clone());
        }
        Ok(reg)
    }

    /// Queries alleles in `window` strictly on demand (fetches at most 1 L1 shard + 1 `WALP` page),
    /// merging any staged allele registrations for `window`.
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn query_catalog_alleles_in_window(
        &self,
        window: WindowId,
    ) -> Result<Vec<CatalogAlleleRecord>, CoreError> {
        let mut out = match self.committed.meta_catalog.as_ref() {
            Some(meta_ref) => load_alleles_in_window(&self.manifests, meta_ref, window).await?,
            None => Vec::new(),
        };
        let page_id = WindowPageId::of_annotation(window);
        if let Some(staged) = self.staged_meta.added_alleles.get(&page_id) {
            for rec in staged {
                if rec.window() == window && !out.iter().any(|e| e.allele_uid == rec.allele_uid) {
                    out.push(rec.clone());
                }
            }
            out.sort_unstable_by_key(CatalogAlleleRecord::sort_key);
        }
        Ok(out)
    }

    /// Queries alleles overlapping `[start_0based, end_0based_excl)` on `contig` by loading **only**
    /// the overlapping windows' `WALP` pages.
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn query_catalog_alleles_in_region(
        &self,
        contig: ContigId,
        start_0based: u32,
        end_0based_excl: u32,
    ) -> Result<Vec<CatalogAlleleRecord>, CoreError> {
        if start_0based >= end_0based_excl {
            return Ok(Vec::new());
        }
        let first_win = WindowId::from_linear_pos(contig, start_0based).0;
        let last_win = WindowId::from_linear_pos(contig, end_0based_excl.saturating_sub(1)).0;
        let mut out = Vec::new();
        for w_idx in first_win.window_idx..=last_win.window_idx {
            let win = WindowId {
                contig,
                window_idx: w_idx,
            };
            for rec in self.query_catalog_alleles_in_window(win).await? {
                if rec.pos_0based >= start_0based && rec.pos_0based < end_0based_excl {
                    out.push(rec);
                }
            }
        }
        Ok(out)
    }

    /// Queries the sample page for `stripe` strictly on demand (fetches at most 1 L1 shard + 1
    /// `WCSP` page), merging staged updates and removals.
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn query_catalog_samples_in_stripe(
        &self,
        stripe: SubjectStripeId,
    ) -> Result<SampleMetadataPage, CoreError> {
        let mut page = match self.committed.meta_catalog.as_ref() {
            Some(meta_ref) => load_samples_in_stripe(&self.manifests, meta_ref, stripe).await?,
            None => SampleMetadataPage::default(),
        };
        if let Some(removed) = self.staged_meta.removed_samples.get(&stripe) {
            for subj in removed {
                page.remove(subj.local_id());
            }
        }
        if let Some(updated) = self.staged_meta.updated_samples.get(&stripe) {
            for rec in updated {
                page.upsert(rec.clone());
            }
        }
        Ok(page)
    }

    /// Looks up a single subject's sample record by loading only its owning stripe's `WCSP` page.
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn query_catalog_sample(
        &self,
        subject: GlobalSubjectId,
    ) -> Result<Option<CatalogSampleRecord>, CoreError> {
        let stripe = subject.stripe_id()?;
        let page = self.query_catalog_samples_in_stripe(stripe).await?;
        Ok(page.entries.get(&subject.local_id()).cloned())
    }

    /// Resolves persisted `.wtl.ann` allele consequences for `window` natively via
    /// `warptile-catalog` (merging staged uncommitted annotations).
    ///
    /// # Errors
    /// Returns object-store or decoding errors.
    pub fn query_catalog_annotations_in_window(
        &self,
        window: WindowId,
    ) -> Result<BTreeMap<AlleleUid, ConsequenceSet>, CoreError> {
        let mut out = BTreeMap::new();
        if let Some(ann_ref) = self.partitions.annotations.get(&window) {
            let table = self.tile_cache.get_or_load_annotation(ann_ref)?;
            let n = u32::try_from(table.len()).unwrap_or(0);
            for row in 0..n {
                if let (Some(uid), Some(set)) = (table.allele_uid(row), table.consequences(row))
                    && !set.is_empty()
                {
                    out.insert(uid, set);
                }
            }
        }
        if let Some(staged) = self.staged_annotations.get(&window) {
            for (&uid, &set) in staged {
                if set.is_empty() {
                    out.remove(&uid);
                } else {
                    out.insert(uid, set);
                }
            }
        }
        Ok(out)
    }

    /// Appends an immutable [`WindowSummaryDelta`] (`WSMD`) segment to `window`'s summary log
    /// without rewriting existing `.wsum` base objects (`O(batch)` I/O).
    ///
    /// # Errors
    /// Returns encoding or object-store errors.
    pub async fn append_window_summary_delta(
        &mut self,
        delta: &WindowSummaryDelta,
    ) -> Result<SummaryDeltaRef, CoreError> {
        let encoded = delta.encode()?;
        let byte_len = len_u64(encoded.len(), "summary delta length")?;
        let uid = fresh_object_uid()?;
        let object_key = format!(
            "{DATA_PREFIX}/summaries/deltas/c{:05}_w{:010}_{uid}.wsmd",
            delta.window.contig.0, delta.window.window_idx
        );
        put_create_bytes(&self.store, &object_key, Bytes::from(encoded)).await?;
        let delta_ref = SummaryDeltaRef {
            object_key,
            byte_len,
            snapshot_seq: delta.snapshot_seq.0,
            stripe_count: u32::try_from(delta.watermarks.len()).unwrap_or(u32::MAX),
            allele_count: u32::try_from(delta.allele_deltas.len()).unwrap_or(u32::MAX),
        };
        let mut summary = self
            .partitions
            .window_summary(delta.window)
            .cloned()
            .unwrap_or_else(|| WindowSummaryRef {
                object_key: String::new(),
                byte_len: 0,
                deltas: Vec::new(),
            });
        summary.deltas.push(delta_ref.clone());
        self.partitions
            .set_window_summary(delta.window, summary, &mut self.dirty_partitions);
        Ok(delta_ref)
    }

    /// Loads and folds all appended [`WindowSummaryDelta`] segments for `window` into an
    /// [`LsmWindowSummary`].
    ///
    /// # Errors
    /// Returns object-store or decoding errors.
    pub async fn load_lsm_window_summary(
        &self,
        window: WindowId,
    ) -> Result<Option<LsmWindowSummary>, CoreError> {
        let Some(summary_ref) = self.partitions.window_summary(window) else {
            return Ok(None);
        };
        if summary_ref.deltas.is_empty() {
            return Ok(None);
        }
        let mut lsm = LsmWindowSummary::new(window);
        for dref in &summary_ref.deltas {
            let raw = read_stored(&self.store, &dref.object_key).await?;
            let delta = WindowSummaryDelta::decode(&raw)?;
            lsm.apply_delta(&delta)?;
        }
        Ok(Some(lsm))
    }

    /// Compacts `window`'s LSM delta chain into a single checkpoint delta if it has at least
    /// `min_deltas` uncompacted segments, replacing the delta list atomically on next [`Self::flush`].
    ///
    /// # Errors
    /// Returns object-store, encoding, or decoding errors.
    pub async fn compact_window_summary_deltas(
        &mut self,
        window: WindowId,
        min_deltas: usize,
    ) -> Result<bool, CoreError> {
        let Some(mut lsm) = self.load_lsm_window_summary(window).await? else {
            return Ok(false);
        };
        if lsm.uncompacted_deltas < min_deltas {
            return Ok(false);
        }
        let seq = SnapshotSeq(self.committed.seq.0.saturating_add(1));
        let ckpt = lsm.compact_to_checkpoint(seq)?;
        let encoded = ckpt.encode()?;
        let byte_len = len_u64(encoded.len(), "compacted summary delta length")?;
        let uid = fresh_object_uid()?;
        let object_key = format!(
            "{DATA_PREFIX}/summaries/deltas/c{:05}_w{:010}_ckpt_{uid}.wsmd",
            window.contig.0, window.window_idx
        );
        put_create_bytes(&self.store, &object_key, Bytes::from(encoded)).await?;
        let ckpt_ref = SummaryDeltaRef {
            object_key,
            byte_len,
            snapshot_seq: seq.0,
            stripe_count: u32::try_from(ckpt.watermarks.len()).unwrap_or(u32::MAX),
            allele_count: u32::try_from(ckpt.allele_deltas.len()).unwrap_or(u32::MAX),
        };
        let mut summary = self
            .partitions
            .window_summary(window)
            .cloned()
            .unwrap_or_else(|| WindowSummaryRef {
                object_key: String::new(),
                byte_len: 0,
                deltas: Vec::new(),
            });
        summary.deltas = vec![ckpt_ref];
        self.partitions
            .set_window_summary(window, summary, &mut self.dirty_partitions);
        Ok(true)
    }

    /// Opens a lazy 2-level [`PagedCatalogDirectory`] rooted at the current committed snapshot's
    /// L0 directory (O(1), zero L1 shard reads until queried).
    #[must_use]
    pub fn open_paged_directory(&self) -> PagedCatalogDirectory {
        let root = self
            .committed
            .directory
            .as_deref()
            .cloned()
            .unwrap_or_default();
        PagedCatalogDirectory::new(root)
    }

    /// Materializes the current flat [`crate::PartitionPointers`] into a 2-level
    /// [`ManifestDirectoryRoot`] and stages it on the next snapshot commit (`MAGIC_MANIFEST_V9`).
    ///
    /// # Errors
    /// Returns KV or encoding errors.
    pub async fn enable_two_level_directory(&mut self) -> Result<ManifestDirectoryRoot, CoreError> {
        let dir =
            PagedCatalogDirectory::from_flat_pointers(&self.manifests, &self.staged.partitions)
                .await?;
        let root = dir.into_root();
        self.staged.directory = Some(Box::new(root.clone()));
        Ok(root)
    }

    /// Collects all KV keys currently live in `directory` and `meta_catalog` of `snap`.
    pub(crate) async fn collect_v9_live_keys(
        &self,
        snap: &crate::manifest::ManifestSnapshot,
    ) -> Result<BTreeSet<String>, CoreError> {
        let mut live = BTreeSet::new();
        if let Some(dir_root) = &snap.directory {
            live.extend(dir_root.all_shard_keys().map(str::to_owned));
            let mut dir = PagedCatalogDirectory::new((**dir_root).clone());
            live.extend(dir.collect_all_l2_keys(&self.manifests).await?);
        }
        if let Some(meta_ref) = &snap.meta_catalog {
            live.extend(
                crate::meta_catalog::collect_all_meta_keys(&self.manifests, meta_ref).await?,
            );
        }
        Ok(live)
    }
}
