//! Copy-on-write `flush()`, post-CAS in-memory mutation, and `gc_unreferenced_objects()` on
//! [`WarptileEngine`]. Stripe-disjoint CAS conflict rebase lives in [`crate::engine_rebase`].

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::sync::Arc;

use object_store::ObjectStoreExt as _;
use object_store::path::Path;
use warptile_core::{
    AlleleUid, BlobPackId, ConsequenceClass, ConsequenceSet, CoreError, SubjectStripeId, WindowId,
};
use warptile_stripe::AlleleAnnotationTable;

use crate::blob_pack::BlobPackDescriptor;
use crate::deletion_vectors::{EncodedVector, StripeMvccVector};
use crate::engine::{DATA_PREFIX, WarptileEngine, load_vectors};
use crate::engine_rebase::{collect_referenced_keys, partition_obsolete_segments};
use crate::frame::{fresh_object_uid, len_u64, put_create_bytes, store_err};
use crate::manifest::{
    AnnotationTableRef, ManifestSnapshot, StripeStateRef, StripeVectorRecord, VectorRef,
};
use crate::manifest_manager::jittered_backoff;
use crate::memwal::{ShardedMemWal, WINDOW_GLOBAL_STRIPE, WalSegmentRef};
use crate::partitions::CatalogPartitions;

/// Pre-uploaded immutable artifacts for a batch of compacted stripes, applied atomically in one CAS.
pub(crate) struct StagedStripeCompaction {
    pub(crate) stripe: SubjectStripeId,
    pub(crate) generation: u64,
    pub(crate) folded_lsn: u64,
    pub(crate) purged_vector: StripeMvccVector,
    pub(crate) uploaded_tiles: Vec<(WindowId, StripeStateRef)>,
    pub(crate) removed_windows: Vec<WindowId>,
}

struct BuiltAnnotation {
    reference: AnnotationTableRef,
    table: Arc<AlleleAnnotationTable>,
}

impl WarptileEngine {
    /// Seals the open `.blob` pack, persists pending `MemWAL` entries, dirty `.wtl.ann` annotation
    /// tables, and dirty MVCC vectors via `PutMode::Create`, and commits a new snapshot with
    /// stripe-disjoint CAS rebase — mutating in-memory `wal` and dirty sets **only after** CAS succeeds.
    ///
    /// # Errors
    /// Returns storage errors or [`CoreError::CasConflict`] on non-rebaseable write-write conflicts.
    pub async fn flush(&mut self) -> Result<Arc<ManifestSnapshot>, CoreError> {
        self.flush_with_compactions(&[]).await
    }

    #[expect(
        clippy::too_many_lines,
        reason = "atomic two-phase copy-on-write stage -> CAS rebase -> commit"
    )]
    pub(crate) async fn flush_with_compactions(
        &mut self,
        compactions: &[StagedStripeCompaction],
    ) -> Result<Arc<ManifestSnapshot>, CoreError> {
        let mut staged_seal: Option<BlobPackDescriptor> = self.packs.stage_seal_open().await?;

        let compacted_folded: BTreeMap<SubjectStripeId, u64> = compactions
            .iter()
            .map(|c| (c.stripe, c.folded_lsn))
            .collect();
        let mut next_seg_id = self.staged.next_wal_segment;
        let pending_entries: Vec<_> = self
            .wal
            .pending()
            .into_iter()
            .filter(|e| {
                if e.shard.stripe == WINDOW_GLOBAL_STRIPE {
                    return false;
                }
                compacted_folded
                    .get(&e.shard.stripe)
                    .is_none_or(|&folded| e.lsn > folded)
            })
            .cloned()
            .collect();
        let staged_wal_seg: Option<(WalSegmentRef, u64)> = if pending_entries.is_empty() {
            None
        } else {
            let refs: Vec<&_> = pending_entries.iter().collect();
            let first_lsn = pending_entries.first().map_or(0, |e| e.lsn);
            let last_lsn = pending_entries.last().map_or(0, |e| e.lsn);
            let stripes = pending_entries.iter().map(|e| e.shard.stripe).collect();
            let raw = crate::memwal::encode_segment(next_seg_id, &refs)?;
            let object_key = crate::memwal::fresh_segment_key(DATA_PREFIX, next_seg_id)?;
            let byte_len = len_u64(raw.len(), "WAL segment length")?;
            let entry_count = crate::frame::len_u32(pending_entries.len(), "WAL entry count")?;
            put_create_bytes(&self.store, &object_key, raw).await?;
            let seg = WalSegmentRef {
                segment_id: next_seg_id,
                object_key,
                first_lsn,
                last_lsn,
                entry_count,
                stripes,
                byte_len,
            };
            next_seg_id = next_seg_id.saturating_add(1);
            Some((seg, last_lsn))
        };

        let built_annotations = self.stage_dirty_annotations().await?;

        let mut cow_vectors = self.vectors.clone();
        let mut cow_parts = self.partitions.clone();
        let mut cow_dirty = self.dirty_partitions.clone();
        let mut cow_dirty_vecs = self.dirty_vectors.clone();
        let mut cow_snap = self.staged.clone();

        if let Some(ref sealed) = staged_seal {
            cow_parts.insert_pack(sealed.clone(), &mut cow_dirty);
        }
        if let Some((ref seg, _)) = staged_wal_seg {
            cow_snap.wal_segments.push(seg.clone());
            cow_snap.next_wal_segment = next_seg_id;
        }
        for comp in compactions {
            cow_vectors.insert(comp.stripe, comp.purged_vector.clone());
            cow_dirty_vecs.insert(comp.stripe);
            cow_dirty.touched_stripes.insert(comp.stripe);
            for &rem_win in &comp.removed_windows {
                cow_parts.set_tile_stripe(rem_win, comp.stripe, None, &mut cow_dirty);
            }
            for (win, sref) in &comp.uploaded_tiles {
                cow_parts.set_tile_stripe(*win, comp.stripe, Some(sref.clone()), &mut cow_dirty);
            }
        }
        for (&window, built) in &built_annotations {
            if let Some(b) = built {
                cow_parts.annotations.insert(window, b.reference.clone());
            } else {
                cow_parts.annotations.remove(&window);
            }
            cow_dirty.ann_windows.insert(window);
        }

        let staged_vec_refs = self
            .stage_vector_records(&cow_vectors, &cow_parts, &cow_dirty_vecs, compactions)
            .await?;
        for (stripe, rec) in &staged_vec_refs {
            cow_parts.stripe_vectors.insert(*stripe, rec.clone());
            cow_dirty.vec_stripes.insert(*stripe);
            cow_dirty.touched_stripes.insert(*stripe);
        }

        let wal_head_lsn = self.wal.last_lsn();
        cow_snap.window_global_folded_lsn = wal_head_lsn;
        cow_snap.last_lsn = cow_snap.last_lsn.max(wal_head_lsn);
        let (_, live_segs) = partition_obsolete_segments(&cow_snap, &cow_parts);
        cow_snap.wal_segments = live_segs;

        let base_seq = self.committed.seq;
        let mut last_err = CoreError::CasConflict {
            expected: base_seq.0,
            actual: base_seq.0,
        };
        let mut pack_rebind: Option<(BlobPackId, BlobPackDescriptor)> = None;

        for attempt in 0..=self.config.commit_retries {
            if attempt > 0 {
                tokio::time::sleep(jittered_backoff(attempt - 1)).await;
            }
            let latest_snap = self
                .manifests
                .load_latest()
                .await?
                .ok_or_else(|| CoreError::NotFound("manifest disappeared".to_owned()))?;

            let rebased = latest_snap.seq != base_seq;
            let (target_seq, mut cand_snap, mut cand_parts, cand_dirty) = if rebased {
                let fresh_parts =
                    CatalogPartitions::load(&self.manifests, &latest_snap.partitions).await?;
                self.rebase_onto_fresh(
                    &latest_snap,
                    &fresh_parts,
                    &cow_snap,
                    &cow_parts,
                    &cow_dirty,
                    &mut staged_seal,
                    &mut pack_rebind,
                )
                .await?
            } else {
                (
                    base_seq,
                    cow_snap.clone(),
                    cow_parts.clone(),
                    cow_dirty.clone(),
                )
            };

            cand_parts.rebuild_subject_index();
            cand_snap.partitions = cand_parts
                .write_dirty_to_kv(&self.manifests, &cand_snap.partitions, &cand_dirty)
                .await?;
            cand_snap.counts = cand_parts.counts();

            match self.manifests.commit(target_seq, cand_snap).await {
                Ok(committed_snap) => {
                    if let Some((old_pid, ref new_desc)) = pack_rebind {
                        self.wal.rebind_pack_id(old_pid, new_desc.pack_id);
                    }
                    if let Some(sealed_desc) = staged_seal {
                        let pid = sealed_desc.pack_id;
                        self.packs.commit_staged_seal(sealed_desc);
                        self.wal.clear_sealed_capsule_journals(pid);
                    }
                    for desc in cand_parts.blob_packs.values() {
                        self.packs.register_descriptor(desc.clone());
                    }
                    let durable_lsn = staged_wal_seg
                        .map_or(wal_head_lsn, |(_, seg_lsn)| seg_lsn.max(wal_head_lsn));
                    self.wal.mark_durable(durable_lsn);
                    self.wal
                        .evict_stripe_up_to(WINDOW_GLOBAL_STRIPE, wal_head_lsn);
                    for comp in compactions {
                        self.wal.evict_stripe_up_to(comp.stripe, comp.folded_lsn);
                    }
                    for (win, built) in built_annotations {
                        if let Some(b) = built {
                            self.tile_cache
                                .put_annotation(b.reference.object_key, b.table);
                        }
                        self.staged_annotations.remove(&win);
                    }
                    if rebased {
                        self.vectors = load_vectors(&self.store, &cand_parts).await?;
                    } else {
                        self.vectors = cow_vectors;
                    }
                    self.dirty_vectors.clear();
                    self.dirty_partitions.clear();
                    self.committed_partitions = cand_parts.clone();
                    self.partitions = cand_parts;
                    self.committed = Arc::new(committed_snap.clone());
                    self.staged = committed_snap;
                    return Ok(Arc::clone(&self.committed));
                }
                Err(conflict @ CoreError::CasConflict { .. }) => last_err = conflict,
                Err(e) => return Err(e),
            }
        }
        Err(last_err)
    }

    async fn stage_dirty_annotations(
        &self,
    ) -> Result<BTreeMap<WindowId, Option<BuiltAnnotation>>, CoreError> {
        let mut out = BTreeMap::new();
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
            let uid_tok = fresh_object_uid()?;
            let object_key = format!(
                "{DATA_PREFIX}/annotations/c{:05}_w{:010}/{uid_tok}.wtl.ann",
                window.contig.0, window.window_idx
            );
            put_create_bytes(&self.store, &object_key, bytes).await?;
            let allele_count = u32::try_from(table.len()).unwrap_or(u32::MAX);
            out.insert(
                window,
                Some(BuiltAnnotation {
                    reference: AnnotationTableRef {
                        window,
                        object_key,
                        byte_len,
                        allele_count,
                    },
                    table: Arc::new(table),
                }),
            );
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

    /// Garbage-collects superseded unreferenced `.wtl`, `.wtl.col`, `.wtl.ann`, `.wal`, and
    /// `.puffin` objects under `data/`, protecting all objects referenced by the latest committed
    /// snapshot, the local committed snapshot, and any uncommitted staged state.
    ///
    /// Returns the number of deleted objects.
    ///
    /// # Errors
    /// Returns object-store listing or deletion errors.
    pub async fn gc_unreferenced_objects(&self) -> Result<u64, CoreError> {
        let mut live_keys = BTreeSet::new();
        collect_referenced_keys(&self.committed, &self.committed_partitions, &mut live_keys);
        collect_referenced_keys(&self.staged, &self.partitions, &mut live_keys);
        if let Some(latest) = self.manifests.load_latest().await? {
            let latest_parts = CatalogPartitions::load(&self.manifests, &latest.partitions).await?;
            collect_referenced_keys(&latest, &latest_parts, &mut live_keys);
        }
        let tail = ShardedMemWal::discover_unflushed_tail(
            &self.store,
            DATA_PREFIX,
            self.committed.last_lsn,
            &live_keys,
        )
        .await?;
        for (seg, _) in tail {
            live_keys.insert(seg.object_key);
        }

        let mut deleted = 0_u64;
        for subdir in ["tiles", "columns", "annotations", "vectors", "wal"] {
            let root = Path::from(format!("{DATA_PREFIX}/{subdir}").as_str());
            let mut queue = VecDeque::from([root]);
            while let Some(dir) = queue.pop_front() {
                let listing = match self.store.list_with_delimiter(Some(&dir)).await {
                    Ok(l) => l,
                    Err(object_store::Error::NotFound { .. }) => continue,
                    Err(e) => return Err(store_err(&e)),
                };
                for sub in listing.common_prefixes {
                    queue.push_back(sub);
                }
                for obj in listing.objects {
                    if !live_keys.contains(obj.location.as_ref()) {
                        self.store
                            .delete(&obj.location)
                            .await
                            .map_err(|e| store_err(&e))?;
                        deleted = deleted.saturating_add(1);
                    }
                }
            }
        }
        Ok(deleted)
    }
}
