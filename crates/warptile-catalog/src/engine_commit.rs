//! Copy-on-write `flush()` on [`WarptileEngine`]: stage the complete next state, commit it with one
//! compare-and-swap, then switch the in-memory state over. Stripe-disjoint rebase lives in
//! [`crate::engine_rebase`].

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use warptile_core::{
    AlleleUid, BlobPackId, ConsequenceClass, ConsequenceSet, CoreError, SexKaryotype, SnapshotSeq,
    SubjectStripeId, WindowId,
};
use warptile_stripe::AlleleAnnotationTable;

use crate::blob_pack::{BlobPackBuilder, BlobPackDescriptor};
use crate::deletion_vectors::{EncodedVector, StripeMvccVector};
use crate::engine::{DATA_PREFIX, WarptileEngine};
use crate::engine_gc::page_keys;
use crate::engine_rebase::{
    collect_keys_beside, partition_obsolete_segments, rebind_wal_packs, retain_unshared,
};
use crate::engine_repack::{ANNOTATION_EXTENSION, ANNOTATIONS};
use crate::frame::{fresh_object_uid, len_u64, put_create_bytes};
use crate::manifest::{
    AnnotationTableRef, CallsetDescriptor, HeaderTemplateEntry, ManifestSnapshot,
    PartitionPointers, StripeStateRef, StripeVectorRecord, VectorRef, WindowSummaryRef,
};
use crate::manifest_manager::jittered_backoff;
use crate::memwal::{WINDOW_GLOBAL_STRIPE, WalEntry, WalRecord, WalSegmentRef};
use crate::memwal_segment::{fetch_segments, write_segment};
use crate::packed::Packer;
use crate::partitions::{CatalogPartitions, DirtyPartitions};

/// Pre-uploaded immutable artifacts for a batch of compacted stripes, applied atomically in one CAS.
pub(crate) struct StagedStripeCompaction {
    pub(crate) stripe: SubjectStripeId,
    pub(crate) generation: u64,
    pub(crate) folded_lsn: u64,
    pub(crate) purged_vector: StripeMvccVector,
    pub(crate) uploaded_tiles: Vec<(WindowId, StripeStateRef)>,
    pub(crate) removed_windows: Vec<WindowId>,
    /// Summaries that are right once the tiles are stored.
    pub(crate) summaries: Vec<(WindowId, WindowSummaryRef)>,
}

impl StagedStripeCompaction {
    fn changed_windows(&self) -> impl Iterator<Item = WindowId> + '_ {
        let uploaded = self.uploaded_tiles.iter().map(|&(window, _)| window);
        uploaded.chain(self.removed_windows.iter().copied())
    }
}

pub(crate) struct BuiltAnnotation {
    reference: AnnotationTableRef,
    table: Arc<AlleleAnnotationTable>,
}

/// Registrations of a bulk load, applied to the commit candidate only, so that a failed commit
/// leaves no trace in the engine.
#[derive(Debug)]
pub(crate) struct BulkRegistration {
    pub(crate) sealed_packs: Vec<BlobPackDescriptor>,
    pub(crate) callsets: Vec<CallsetDescriptor>,
    /// Callsets known before that get another status.
    pub(crate) changed: Vec<CallsetDescriptor>,
    pub(crate) karyotype: SexKaryotype,
}

impl BulkRegistration {
    fn apply(
        &self,
        snap: &mut ManifestSnapshot,
        parts: &mut CatalogPartitions,
        dirty: &mut DirtyPartitions,
    ) {
        for desc in &self.sealed_packs {
            parts.insert_pack(desc.clone(), dirty);
        }
        for desc in &self.changed {
            parts.upsert_callset(desc.clone(), dirty);
        }
        for desc in &self.callsets {
            if let Some(digest) = desc.header_template_sha256 {
                snap.header_templates
                    .entry(digest)
                    .and_modify(|e| e.ref_count = e.ref_count.saturating_add(1))
                    .or_insert(HeaderTemplateEntry {
                        first_callset: desc.callset_id,
                        ref_count: 1,
                    });
            }
            parts.upsert_callset(desc.clone(), dirty);
            if self.karyotype != SexKaryotype::Unknown {
                parts.set_karyotype(desc.subject, self.karyotype, dirty);
            }
        }
    }
}

/// A complete catalog state that is ready to be committed.
#[derive(Debug, Clone)]
pub(crate) struct StagedCommit {
    pub(crate) snap: ManifestSnapshot,
    pub(crate) parts: CatalogPartitions,
    pub(crate) dirty: DirtyPartitions,
    pub(crate) vectors: BTreeMap<SubjectStripeId, StripeMvccVector>,
    /// Keys of WAL segments whose entries are already in this engine's memory.
    pub(crate) own_segments: BTreeSet<String>,
    /// Pack descriptors rebound during CAS rebase, applied to `self.wal` once the commit succeeds.
    pub(crate) pack_remap: BTreeMap<BlobPackId, BlobPackDescriptor>,
    /// Staged WAL segment keys rewritten during pack rebinding.
    pub(crate) replaced_segments: Vec<String>,
}

impl WarptileEngine {
    /// Seals the open `.blob` pack, persists pending `MemWAL` entries, dirty `.wtl.ann` annotation
    /// tables, and dirty MVCC vectors via `PutMode::Create`, and commits a new snapshot — mutating
    /// in-memory state **only after** the commit succeeds.
    ///
    /// An engine without durable WAL rebases onto snapshots that touched other stripes. An engine
    /// that claimed the store never rebases: a newer snapshot means it was fenced off.
    ///
    /// # Errors
    /// Returns storage errors, [`CoreError::CasConflict`] on non-rebaseable write-write conflicts,
    /// or [`CoreError::Storage`] if another writer took over the store.
    pub async fn flush(&mut self) -> Result<Arc<ManifestSnapshot>, CoreError> {
        Box::pin(self.flush_with_compactions(&[], None)).await
    }

    /// Uploads the pending `MemWAL` entries that `compactions` do not fold, as a segment that is
    /// live only once the manifest references it. Karyotypes are complete in the pages of the same
    /// commit, and nothing else asks for them, while a cohort file may have one for each person.
    async fn stage_pending_segment(
        &self,
        compactions: &[StagedStripeCompaction],
    ) -> Result<Option<WalSegmentRef>, CoreError> {
        let folded: BTreeMap<SubjectStripeId, u64> = compactions
            .iter()
            .map(|c| (c.stripe, c.folded_lsn))
            .collect();
        let pending: Vec<_> = self
            .wal
            .pending()
            .into_iter()
            .filter(|e| {
                e.shard.stripe != WINDOW_GLOBAL_STRIPE
                    && !matches!(e.record, WalRecord::SetKaryotype { .. })
                    && folded.get(&e.shard.stripe).is_none_or(|&lsn| e.lsn > lsn)
            })
            .collect();
        let segment_id = self.staged.next_wal_segment;
        write_segment(&self.store, DATA_PREFIX, segment_id, None, &pending).await
    }

    /// Builds the complete next catalog state without touching the engine.
    async fn stage_commit(
        &self,
        compactions: &[StagedStripeCompaction],
        bulk: Option<&BulkRegistration>,
        staged_seal: Option<&BlobPackDescriptor>,
        annotations: &BTreeMap<WindowId, Option<BuiltAnnotation>>,
    ) -> Result<StagedCommit, CoreError> {
        let mut vectors = self.vectors.clone();
        let mut parts = self.partitions.clone();
        let mut dirty = self.dirty_partitions.clone();
        let mut dirty_vectors = self.dirty_vectors.clone();
        let mut snap = self.staged.clone();

        if let Some(bulk) = bulk {
            bulk.apply(&mut snap, &mut parts, &mut dirty);
        }
        if let Some(redactions) = &self.redactions {
            redactions.apply(&mut snap, &mut parts, &mut dirty);
        }
        if let Some(sealed) = staged_seal {
            parts.insert_pack(sealed.clone(), &mut dirty);
        }
        if let Some(seg) = self.stage_pending_segment(compactions).await? {
            snap.next_wal_segment = seg.segment_id.saturating_add(1);
            snap.wal_segments.push(seg);
        }
        for comp in compactions {
            vectors.insert(comp.stripe, comp.purged_vector.clone());
            dirty_vectors.insert(comp.stripe);
            dirty.touched_stripes.insert(comp.stripe);
            for window in comp.changed_windows() {
                parts.clear_window_summary(window, &mut dirty);
            }
            for &window in &comp.removed_windows {
                parts.set_tile_stripe(window, comp.stripe, None, &mut dirty);
            }
            for (window, sref) in &comp.uploaded_tiles {
                parts.set_tile_stripe(*window, comp.stripe, Some(sref.clone()), &mut dirty);
            }
            for (window, summary) in &comp.summaries {
                parts.set_window_summary(*window, summary.clone(), &mut dirty);
            }
        }
        for (&window, built) in annotations {
            if let Some(b) = built {
                parts.annotations.insert(window, b.reference.clone());
            } else {
                parts.annotations.remove(&window);
            }
            dirty.ann_windows.insert(window);
        }
        let records = self
            .stage_vector_records(&vectors, &parts, &dirty_vectors, compactions)
            .await?;
        for (stripe, rec) in records {
            parts.stripe_vectors.insert(stripe, rec);
            dirty.vec_stripes.insert(stripe);
            dirty.touched_stripes.insert(stripe);
        }

        let head_lsn = self.wal.last_lsn();
        snap.window_global_folded_lsn = head_lsn;
        snap.last_lsn = snap.last_lsn.max(head_lsn);
        snap.wal_segments = partition_obsolete_segments(&snap, &parts).1;
        let own_segments = snap
            .wal_segments
            .iter()
            .map(|s| s.object_key.clone())
            .collect();
        Ok(StagedCommit {
            snap,
            parts,
            dirty,
            vectors,
            own_segments,
            pack_remap: BTreeMap::new(),
            replaced_segments: Vec::new(),
        })
    }

    pub(crate) async fn flush_with_compactions(
        &mut self,
        compactions: &[StagedStripeCompaction],
        bulk: Option<&BulkRegistration>,
    ) -> Result<Arc<ManifestSnapshot>, CoreError> {
        Box::pin(self.flush_with_compactions_inner(compactions, bulk)).await
    }

    async fn persist_v9_candidate(&self, cand: &mut StagedCommit) -> Result<(), CoreError> {
        let prev_ptrs = cand.snap.partitions.clone();
        cand.snap.partitions = Box::pin(cand.parts.write_dirty_to_kv(
            &self.manifests,
            &cand.snap.partitions,
            &cand.dirty,
        ))
        .await?;
        if let Some(dir_root) = cand.snap.directory.take() {
            let mut dir = crate::manifest_directory::PagedCatalogDirectory::new(*dir_root);
            Box::pin(dir.sync_from_flat_diff(&self.manifests, &prev_ptrs, &cand.snap.partitions))
                .await?;
            cand.snap.directory = Some(Box::new(dir.into_root()));
        }
        if !self.staged_meta.is_empty() {
            cand.snap.meta_catalog = Box::pin(crate::meta_catalog::persist_staged_meta(
                &self.manifests,
                cand.snap.meta_catalog.as_deref(),
                &self.staged_meta,
                &cand.snap.shredded_subjects,
                self.cryptor.as_deref(),
            ))
            .await?
            .map(Box::new);
        }
        cand.snap.has_summary_deltas = cand
            .parts
            .super_tiles
            .values()
            .flat_map(|t| t.stripes.values())
            .any(|s| {
                s.window_summary
                    .as_ref()
                    .is_some_and(|w| !w.deltas.is_empty())
            });
        cand.snap.counts = cand.parts.counts();
        cand.snap.wal_open = self.writer.claimed && self.config.durable_wal;
        Ok(())
    }

    async fn v9_keys_for(&self, snap: &ManifestSnapshot) -> Result<BTreeSet<String>, CoreError> {
        if snap.directory.is_some() || snap.meta_catalog.is_some() {
            self.collect_v9_live_keys(snap).await
        } else {
            Ok(BTreeSet::new())
        }
    }

    async fn flush_with_compactions_inner(
        &mut self,
        compactions: &[StagedStripeCompaction],
        bulk: Option<&BulkRegistration>,
    ) -> Result<Arc<ManifestSnapshot>, CoreError> {
        self.ensure_writable()?;
        if self.writer.lost {
            return Err(self.lost_store_err());
        }
        if self.committed.wal_open {
            // Unreferenced segments may exist; own the tail before committing past it.
            self.ensure_writer().await?;
        }
        let open_pack = self.packs.open_builder().map(BlobPackBuilder::pack_id);
        let staged_seal = match (open_pack, bulk) {
            // The bulk load continued a copy of the open pack and sealed it.
            (Some(id), Some(bulk)) if bulk.sealed_packs.iter().any(|d| d.pack_id == id) => None,
            _ => self.packs.stage_seal_open().await?,
        };
        let annotations = self.stage_dirty_annotations().await?;
        let cow = self
            .stage_commit(compactions, bulk, staged_seal.as_ref(), &annotations)
            .await?;

        let base_seq = self.committed.seq;
        let mut last_err = CoreError::CasConflict {
            expected: base_seq.0,
            actual: base_seq.0,
        };
        for attempt in 0..=self.config.commit_retries {
            if attempt > 0 {
                tokio::time::sleep(jittered_backoff(attempt - 1)).await;
            }
            let latest = self
                .manifests
                .load_latest()
                .await?
                .ok_or_else(|| CoreError::NotFound("manifest disappeared".to_owned()))?;
            let rebased = latest.seq != base_seq;
            if rebased && (self.writer.claimed || latest.wal_open) {
                return Err(self.lost_store_err());
            }
            let mut cand = if rebased {
                Box::pin(self.rebase_onto_fresh(&latest, &cow)).await?
            } else {
                cow.clone()
            };
            // Read everything the new state needs now: after the commit nothing may fail.
            let foreign_wal = self.load_foreign_wal(&cand).await?;

            self.persist_v9_candidate(&mut cand).await?;

            let mut new_refs = BTreeSet::new();
            let mut old_refs = BTreeSet::new();
            let (before, now) = (&self.committed_partitions, &cand.parts);
            collect_keys_beside(&cand.snap, now, Some(before), &mut new_refs);
            collect_keys_beside(&self.committed, before, Some(now), &mut old_refs);
            // Pages of packs that this commit does not change need no look.
            let (new, old) = (
                &cand.parts.blob_packs,
                &self.committed_partitions.blob_packs,
            );
            new_refs.extend(new.objects_missing_in(old, &cand.dirty.pack_buckets));
            let dropped_packs = old.objects_missing_in(new, &cand.dirty.pack_buckets);
            cand.parts.ensure_read()?;
            self.verify_objects_exist(new_refs.difference(&old_refs))
                .await?;

            let old_v9 = self.v9_keys_for(&self.committed).await?;
            let new_v9 = self.v9_keys_for(&cand.snap).await?;
            self.guard_commit(latest.seq).await?;
            match self.manifests.commit(latest.seq, cand.snap).await {
                Ok(snap) => {
                    old_refs.extend(
                        self.staged
                            .wal_segments
                            .iter()
                            .map(|s| s.object_key.clone()),
                    );
                    let mut dropped: BTreeSet<String> =
                        old_refs.difference(&new_refs).cloned().collect();
                    retain_unshared(&mut dropped, &cand.parts, &self.committed_partitions);
                    dropped.extend(dropped_packs);
                    dropped.extend(cand.replaced_segments.iter().cloned());
                    self.note_superseded(latest.seq, &snap.partitions, &old_v9, &new_v9);
                    let next = StagedCommit { snap, ..cand };
                    self.install_commit(next, compactions, annotations, foreign_wal);
                    self.writer.superseded.extend(dropped);
                    return Ok(Arc::clone(&self.committed));
                }
                Err(conflict @ CoreError::CasConflict { .. }) => last_err = conflict,
                Err(e) => return Err(e),
            }
        }
        Err(last_err)
    }

    /// Remembers what the catalog no longer needs after a commit upon snapshot `parent`.
    fn note_superseded(
        &mut self,
        parent: SnapshotSeq,
        pages: &PartitionPointers,
        old_v9: &BTreeSet<String>,
        new_v9: &BTreeSet<String>,
    ) {
        self.writer.superseded_snapshots.push(parent);
        let new = page_keys(pages);
        let old = page_keys(&self.committed.partitions);
        let dropped = old.difference(&new).map(|key| (*key).to_owned());
        self.writer.superseded_pages.extend(dropped);
        self.writer
            .superseded_pages
            .extend(old_v9.difference(new_v9).cloned());
    }

    /// Loads the entries of WAL segments that another writer committed and this engine never saw.
    async fn load_foreign_wal(&self, cand: &StagedCommit) -> Result<Vec<WalEntry>, CoreError> {
        let foreign: Vec<WalSegmentRef> = cand
            .snap
            .wal_segments
            .iter()
            .filter(|s| !cand.own_segments.contains(&s.object_key))
            .cloned()
            .collect();
        let loaded = fetch_segments(&self.store, &foreign).await?;
        Ok(loaded
            .into_iter()
            .flatten()
            .filter(|e| {
                e.shard.stripe != WINDOW_GLOBAL_STRIPE
                    && e.lsn > cand.parts.folded_lsn(e.shard.stripe)
            })
            .collect())
    }

    /// Switches the in-memory state to a committed snapshot. Infallible by design.
    fn install_commit(
        &mut self,
        mut next: StagedCommit,
        compactions: &[StagedStripeCompaction],
        annotations: BTreeMap<WindowId, Option<BuiltAnnotation>>,
        foreign_wal: Vec<WalEntry>,
    ) {
        // Every capsule is in a committed pack now.
        if let Some(open) = self.packs.open_builder() {
            self.wal.clear_sealed_capsule_journals(open.pack_id());
        }
        rebind_wal_packs(&mut self.wal, &next.pack_remap);
        self.packs.discard_open();
        self.packs.adopt(&next.parts.blob_packs);
        let head_lsn = self.wal.last_lsn();
        self.wal.mark_durable(head_lsn);
        self.wal.evict_stripe_up_to(WINDOW_GLOBAL_STRIPE, head_lsn);
        for comp in compactions {
            self.wal.evict_stripe_up_to(comp.stripe, comp.folded_lsn);
        }
        if !foreign_wal.is_empty() {
            self.wal.restore(foreign_wal);
        }
        self.wal
            .ensure_next_lsn(next.snap.last_lsn.saturating_add(1));
        for (window, built) in annotations {
            if let Some(b) = built {
                self.tile_cache
                    .put_annotation(b.reference.object_key, b.table);
            }
            self.staged_annotations.remove(&window);
        }
        if !next.snap.wal_open {
            self.writer.claimed = false;
        }
        let index = &next.snap.partitions.subjects;
        next.parts.callsets.adopt_index(index);
        self.vectors = next.vectors;
        self.dirty_vectors.clear();
        self.dirty_partitions.clear();
        self.staged_meta.clear();
        self.committed_partitions = next.parts.clone();
        self.partitions = next.parts;
        self.staged = next.snap.clone();
        self.committed = Arc::new(next.snap);
    }

    async fn stage_dirty_annotations(
        &self,
    ) -> Result<BTreeMap<WindowId, Option<BuiltAnnotation>>, CoreError> {
        let mut out = BTreeMap::new();
        let (store, limits) = self.packing();
        let prefix = ANNOTATIONS.to_owned();
        let mut packer = Packer::new(store, prefix, ANNOTATION_EXTENSION, limits);
        for (&window, staged_map) in &self.staged_annotations {
            let mut merged: BTreeMap<AlleleUid, ConsequenceSet> = BTreeMap::new();
            if let Some(existing_ref) = self.partitions.annotations.get(&window) {
                let old_table = self.tile_cache.get_or_load_annotation(existing_ref)?;
                let n = u32::try_from(old_table.len()).unwrap_or(0);
                for row in 0..n {
                    if let (Some(uid), Some(set)) =
                        (old_table.allele_uid(row), old_table.consequences(row))
                        && !set.is_empty()
                    {
                        merged.insert(uid, set);
                    }
                }
            }
            for (&uid, &set) in staged_map {
                if set.is_empty() {
                    merged.remove(&uid);
                } else {
                    merged.insert(uid, set);
                }
            }
            if merged.is_empty() {
                out.insert(window, None);
                continue;
            }
            let mut table = AlleleAnnotationTable::new(window);
            for (&uid, &set) in &merged {
                let classes: Vec<ConsequenceClass> = set.iter().collect();
                table.insert_allele(uid, &classes)?;
            }
            let bytes = table.encode()?;
            let byte_len = len_u64(bytes.len(), "annotation table length")?;
            let reference = AnnotationTableRef {
                window,
                object_key: String::new(),
                byte_len,
                allele_count: u32::try_from(table.len()).unwrap_or(u32::MAX),
            };
            let table = Arc::new(table);
            let built = BuiltAnnotation { reference, table };
            packer.add(built, &[&bytes]).await?;
        }
        for (mut built, keys) in packer.finish().await? {
            for object_key in keys {
                built.reference.object_key = object_key;
            }
            out.insert(built.reference.window, Some(built));
        }
        Ok(out)
    }

    async fn stage_vector_records(
        &self,
        vectors: &BTreeMap<SubjectStripeId, StripeMvccVector>,
        parts: &CatalogPartitions,
        dirty_vecs: &BTreeSet<SubjectStripeId>,
        compactions: &[StagedStripeCompaction],
    ) -> Result<BTreeMap<SubjectStripeId, StripeVectorRecord>, CoreError> {
        let mut comp_meta: BTreeMap<SubjectStripeId, (u64, u64)> = BTreeMap::new();
        for c in compactions {
            comp_meta.insert(c.stripe, (c.generation, c.folded_lsn));
        }
        let mut out = BTreeMap::new();
        for &stripe in dirty_vecs {
            let Some(vector) = vectors.get(&stripe) else {
                continue;
            };
            let reference = match vector.encode()? {
                EncodedVector::Inline(bytes) => VectorRef::Inline { bytes },
                EncodedVector::Puffin(bytes) => {
                    let uid = fresh_object_uid()?;
                    let object_key = format!("{DATA_PREFIX}/vectors/{:010}/{uid}.puffin", stripe.0);
                    let byte_len = len_u64(bytes.len(), "puffin vector length")?;
                    put_create_bytes(&self.store, &object_key, bytes).await?;
                    VectorRef::Puffin {
                        object_key,
                        byte_len,
                    }
                }
            };
            let (generation, folded_lsn) = comp_meta
                .get(&stripe)
                .copied()
                .unwrap_or_else(|| (parts.generation(stripe), parts.folded_lsn(stripe)));
            out.insert(
                stripe,
                StripeVectorRecord {
                    stripe,
                    generation,
                    folded_lsn,
                    vector: reference,
                },
            );
        }
        Ok(out)
    }
}
