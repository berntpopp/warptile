//! Native in-catalog metadata (`contigs`, sharded `alleles`, sharded `samples`, `.wtl.ann`
//! annotations), 2-level manifest directory access, and LSM delta-summary operations on
//! [`WarptileEngine`] (#29).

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
    load_alleles_in_windows, load_contigs, load_samples_in_stripe,
};
use crate::packed::read_stored;
use crate::query_region::SiteCounts;
use crate::tile_pages::WindowPageId;
use crate::window_summary::allele_list_digest;

impl WarptileEngine {
    /// Stages a contig entry in the unified catalog metadata (committed atomically by [`Self::flush`]).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] when opened with `lazy_directory: true`.
    pub fn register_catalog_contig(
        &mut self,
        id: ContigId,
        name: impl Into<String>,
        length: Option<u64>,
        ploidy: ContigPloidyKind,
    ) -> Result<(), CoreError> {
        self.ensure_writable()?;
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
        Ok(())
    }

    /// Configures the maximum uncompressed byte size per `WALP` allele sub-page before splitting.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] when opened with `lazy_directory: true`.
    pub fn set_catalog_allele_page_budget(
        &mut self,
        max_raw_bytes: usize,
    ) -> Result<(), CoreError> {
        self.ensure_writable()?;
        self.staged_meta.max_allele_page_bytes = Some(max_raw_bytes);
        Ok(())
    }

    /// Stages allele descriptors into their `256`-window `WALP` pages (committed atomically by
    /// [`Self::flush`], touching only dirty window pages).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] when opened with `lazy_directory: true`.
    pub fn register_catalog_alleles(
        &mut self,
        records: impl IntoIterator<Item = CatalogAlleleRecord>,
    ) -> Result<(), CoreError> {
        self.ensure_writable()?;
        for rec in records {
            let win = rec.window();
            let page_id = WindowPageId::of_annotation(win);
            if let Some(rem_win) = self
                .staged_meta
                .removed_alleles
                .get_mut(&page_id)
                .and_then(|m| m.get_mut(&win))
            {
                rem_win.remove(&rec.allele_uid);
            }
            self.staged_meta
                .added_alleles
                .entry(page_id)
                .or_default()
                .push(rec);
        }
        Ok(())
    }

    /// Stages removal of pruned/erased alleles from their `256`-window `WALP` pages (committed
    /// atomically by [`Self::flush`]).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] when opened with `lazy_directory: true`.
    pub fn remove_catalog_alleles(
        &mut self,
        alleles: impl IntoIterator<Item = (WindowId, AlleleUid)>,
    ) -> Result<(), CoreError> {
        self.ensure_writable()?;
        for (win, uid) in alleles {
            let page_id = WindowPageId::of_annotation(win);
            if let Some(added) = self.staged_meta.added_alleles.get_mut(&page_id) {
                added.retain(|r| !(r.window() == win && r.allele_uid == uid));
            }
            self.staged_meta
                .removed_alleles
                .entry(page_id)
                .or_default()
                .entry(win)
                .or_default()
                .insert(uid);
        }
        Ok(())
    }

    /// Stages a sample descriptor into its stripe-sharded `WCSP` page (last-write-wins before
    /// [`Self::flush`]).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] when opened with `lazy_directory: true`.
    pub fn register_catalog_sample(
        &mut self,
        record: CatalogSampleRecord,
    ) -> Result<(), CoreError> {
        self.ensure_writable()?;
        if let Ok(stripe) = record.subject.stripe_id() {
            self.staged_meta
                .sample_changes
                .entry(stripe)
                .or_default()
                .insert(record.subject, Some(record));
        }
        Ok(())
    }

    /// Stages removal of `subject` from the unified sample table (e.g., GDPR erasure; overrides
    /// any earlier uncommitted registration in the same flush).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] when opened with `lazy_directory: true`.
    pub fn remove_catalog_sample(&mut self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        self.ensure_writable()?;
        if let Ok(stripe) = subject.stripe_id() {
            self.staged_meta
                .sample_changes
                .entry(stripe)
                .or_default()
                .insert(subject, None);
        }
        Ok(())
    }

    /// Returns the unified catalog metadata root pointer, or `None` for legacy v0.2/v0.3 stores.
    #[must_use]
    pub fn catalog_meta_ref(&self) -> Option<&CatalogMetaRef> {
        self.committed.meta_catalog.as_deref()
    }

    /// Returns `true` when this store has unified in-catalog metadata (either committed or staged).
    #[must_use]
    pub fn has_catalog_metadata(&self) -> bool {
        self.committed.meta_catalog.is_some() || !self.staged_meta.is_empty()
    }

    /// Loads the unified [`CatalogContigRegistry`], returning `Ok(None)` on legacy v0.2/v0.3
    /// stores that have no in-catalog metadata (`meta_catalog == None`).
    ///
    /// # Errors
    /// Returns KV, conflict, or decoding errors.
    pub async fn catalog_contigs_opt(&self) -> Result<Option<CatalogContigRegistry>, CoreError> {
        if !self.has_catalog_metadata() {
            return Ok(None);
        }
        self.catalog_contigs().await.map(Some)
    }

    /// Loads the unified [`CatalogContigRegistry`], merging any staged contig registrations.
    ///
    /// # Errors
    /// Returns KV, conflict, or decoding errors.
    pub async fn catalog_contigs(&self) -> Result<CatalogContigRegistry, CoreError> {
        let mut reg = match self.committed.meta_catalog.as_ref() {
            Some(meta_ref) => load_contigs(&self.manifests, meta_ref).await?,
            None => CatalogContigRegistry::default(),
        };
        for entry in self.staged_meta.contigs.values() {
            reg.upsert_checked(entry.clone())?;
        }
        Ok(reg)
    }

    /// Queries alleles in `window` strictly on demand, returning `Ok(None)` on legacy v0.2/v0.3
    /// stores without in-catalog metadata.
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn query_catalog_alleles_in_window_opt(
        &self,
        window: WindowId,
    ) -> Result<Option<Vec<CatalogAlleleRecord>>, CoreError> {
        if !self.has_catalog_metadata() {
            return Ok(None);
        }
        self.query_catalog_alleles_in_window(window).await.map(Some)
    }

    /// Queries alleles in `window` strictly on demand (fetches at most 1 L1 shard + its `WALP`
    /// bucket), merging any staged additions and removals for `window`.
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
        self.apply_staged_window_alleles(window, &mut out);
        Ok(out)
    }

    /// Queries alleles overlapping `[start_0based, end_0based_excl)` on `contig` by loading each
    /// touched L1 shard and `256`-window `WALP` bucket **at most once**.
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
        let mut by_window = match self.committed.meta_catalog.as_ref() {
            Some(meta_ref) => {
                load_alleles_in_windows(
                    &self.manifests,
                    meta_ref,
                    contig,
                    first_win.window_idx,
                    last_win.window_idx,
                )
                .await?
            }
            None => BTreeMap::new(),
        };
        let mut out = Vec::new();
        for w_idx in first_win.window_idx..=last_win.window_idx {
            let win = WindowId {
                contig,
                window_idx: w_idx,
            };
            let mut recs = by_window.remove(&win).unwrap_or_default();
            self.apply_staged_window_alleles(win, &mut recs);
            for rec in recs {
                if rec.pos_0based >= start_0based && rec.pos_0based < end_0based_excl {
                    out.push(rec);
                }
            }
        }
        Ok(out)
    }

    fn apply_staged_window_alleles(&self, window: WindowId, out: &mut Vec<CatalogAlleleRecord>) {
        let page_id = WindowPageId::of_annotation(window);
        if let Some(removed) = self
            .staged_meta
            .removed_alleles
            .get(&page_id)
            .and_then(|m| m.get(&window))
        {
            out.retain(|rec| !removed.contains(&rec.allele_uid));
        }
        if let Some(staged) = self.staged_meta.added_alleles.get(&page_id) {
            let mut seen: BTreeSet<AlleleUid> = out.iter().map(|r| r.allele_uid).collect();
            for rec in staged {
                if rec.window() == window && seen.insert(rec.allele_uid) {
                    out.push(rec.clone());
                }
            }
            out.sort_unstable_by_key(CatalogAlleleRecord::sort_key);
        }
    }

    /// Queries the sample page for `stripe` strictly on demand (fetches at most 1 L1 shard and 1
    /// `WCSP` page, decrypting automatically when the store is encrypted), merging staged changes.
    ///
    /// # Errors
    /// Returns KV, decryption, or decoding errors.
    pub async fn query_catalog_samples_in_stripe(
        &self,
        stripe: SubjectStripeId,
    ) -> Result<SampleMetadataPage, CoreError> {
        let mut page = match self.committed.meta_catalog.as_ref() {
            Some(meta_ref) => {
                load_samples_in_stripe(&self.manifests, meta_ref, stripe, self.cryptor.as_deref())
                    .await?
            }
            None => SampleMetadataPage::default(),
        };
        if let Some(changes) = self.staged_meta.sample_changes.get(&stripe) {
            for (&subj, change) in changes {
                if self.staged.shredded_subjects.contains(&subj) || change.is_none() {
                    page.remove(subj.local_id());
                } else if let Some(rec) = change {
                    page.upsert(rec.clone());
                }
            }
        }
        Ok(page)
    }

    /// Looks up a single subject's sample record by loading only its owning stripe's `WCSP` page.
    ///
    /// # Errors
    /// Returns KV, decryption, or decoding errors.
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
        self.query_context().ensure_hydrated()?;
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
    /// Returns [`CoreError::NotFound`] if `window` has no compacted tile, or encoding/storage
    /// errors.
    pub async fn append_window_summary_delta(
        &mut self,
        delta: &WindowSummaryDelta,
    ) -> Result<SummaryDeltaRef, CoreError> {
        self.ensure_writable()?;
        if self
            .partitions
            .tiles_of_window(delta.window)
            .next()
            .is_none()
        {
            return Err(CoreError::NotFound(format!(
                "cannot attach summary delta: window {:?} has no compacted tile",
                delta.window
            )));
        }
        if let Some(existing) = self.partitions.window_summary(delta.window)
            && let Some(max_seq) = existing.deltas.iter().map(|d| d.snapshot_seq).max()
            && delta.snapshot_seq.0 <= max_seq
        {
            return Err(CoreError::Codec(format!(
                "window summary delta snapshot_seq {} must be strictly greater than existing max {max_seq} for {:?}",
                delta.snapshot_seq.0, delta.window
            )));
        }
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
        self.staged.has_summary_deltas = true;
        Ok(delta_ref)
    }

    /// Loads and folds all appended [`WindowSummaryDelta`] segments for `window` into an
    /// [`LsmWindowSummary`]. When a base `.wsum` object exists, use
    /// [`Self::load_lsm_window_summary_with_alleles`] to fold deltas onto the decoded base counts.
    ///
    /// # Errors
    /// Returns object-store or decoding errors.
    pub async fn load_lsm_window_summary(
        &self,
        window: WindowId,
    ) -> Result<Option<LsmWindowSummary>, CoreError> {
        self.load_lsm_window_summary_with_alleles(window, &[]).await
    }

    /// Loads the optional `.wsum` base summary (for `listed_alleles`) and folds all appended
    /// [`WindowSummaryDelta`] segments onto it in order.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::Storage`] if a referenced base `.wsum` or
    /// delta object is missing/corrupt or if folding fails.
    pub async fn load_lsm_window_summary_with_alleles(
        &self,
        window: WindowId,
        listed_alleles: &[AlleleUid],
    ) -> Result<Option<LsmWindowSummary>, CoreError> {
        let Some(summary_ref) = self.partitions.window_summary(window) else {
            return Ok(None);
        };
        if summary_ref.deltas.is_empty() && summary_ref.object_key.is_empty() {
            return Ok(None);
        }
        let mut lsm = if summary_ref.object_key.is_empty() {
            LsmWindowSummary::new(window)
        } else {
            if listed_alleles.is_empty() {
                return Err(CoreError::Codec(format!(
                    "window {window:?} has a base .wsum summary; pass exact listed_alleles via \
                     load_lsm_window_summary_with_alleles"
                )));
            }
            let base_wsum = self.fetch_summary(summary_ref)?;
            let digest = allele_list_digest(listed_alleles);
            if !base_wsum.covers(&digest) || base_wsum.rows().len() != listed_alleles.len() {
                return Err(CoreError::Codec(format!(
                    "base .wsum allele list digest mismatch for {window:?}; rebuild base summary \
                     before folding LSM deltas"
                )));
            }
            let mut base_counts: BTreeMap<AlleleUid, SiteCounts> = BTreeMap::new();
            let distinct = base_wsum.distinct();
            for (uid, &row_idx) in listed_alleles.iter().zip(base_wsum.rows().iter()) {
                let idx = usize::try_from(row_idx)
                    .map_err(|_| CoreError::Codec("base .wsum row index overflow".to_owned()))?;
                let counts = distinct.get(idx).copied().ok_or_else(|| {
                    CoreError::Codec(format!("base .wsum row index {idx} out of bounds"))
                })?;
                base_counts.insert(*uid, counts);
            }
            let watermarks: BTreeMap<SubjectStripeId, (u64, u64)> = self
                .partitions
                .tiles_of_window(window)
                .map(|t| (t.stripe, (t.generation, t.folded_lsn)))
                .collect();
            LsmWindowSummary::from_base(window, watermarks, base_counts)
        };
        if summary_ref.deltas.is_empty() && lsm.counts.is_empty() {
            return Ok(None);
        }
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
        self.compact_window_summary_deltas_with_alleles(window, &[], min_deltas)
            .await
    }

    /// Like [`Self::compact_window_summary_deltas`], folding any existing `.wsum` base summary for
    /// `listed_alleles` into the compacted checkpoint so subsequent reads never double-count.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if `window` lacks a tile, or encoding/storage errors.
    pub async fn compact_window_summary_deltas_with_alleles(
        &mut self,
        window: WindowId,
        listed_alleles: &[AlleleUid],
        min_deltas: usize,
    ) -> Result<bool, CoreError> {
        self.ensure_writable()?;
        if self.partitions.tiles_of_window(window).next().is_none() {
            return Err(CoreError::NotFound(format!(
                "cannot compact summary deltas: window {window:?} has no compacted tile"
            )));
        }
        let Some(mut lsm) = self
            .load_lsm_window_summary_with_alleles(window, listed_alleles)
            .await?
        else {
            return Ok(false);
        };
        if lsm.uncompacted_deltas < min_deltas {
            return Ok(false);
        }
        let highest_folded = self
            .partitions
            .window_summary(window)
            .and_then(|s| s.deltas.iter().map(|d| d.snapshot_seq).max())
            .unwrap_or(0);
        let seq = SnapshotSeq(self.committed.seq.0.saturating_add(1).max(highest_folded));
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
        // Checkpoint subsumes any prior `.wsum` base + delta chain.
        let summary = WindowSummaryRef {
            object_key: String::new(),
            byte_len: 0,
            deltas: vec![ckpt_ref],
        };
        self.partitions
            .set_window_summary(window, summary, &mut self.dirty_partitions);
        self.staged.has_summary_deltas = true;
        Ok(true)
    }

    /// Opens a lazy 2-level [`PagedCatalogDirectory`] rooted at the current committed snapshot's
    /// L0 directory (`O(1)`, zero L1 shard reads until queried).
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
        self.ensure_writable()?;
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
