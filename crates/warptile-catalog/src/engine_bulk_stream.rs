//! Window-chunked streaming bulk-ingest and compaction session on [`WarptileEngine`].
//!
//! [`BulkWindowIngestSession`] caps peak RAM at `O(chunk_windows * samples)` by compacting and
//! uploading `.wtl` + `.wtl.col` Super-Tiles window-chunk by window-chunk, immediately dropping
//! chunk facts and `.wtl` byte buffers while deferring the atomic MVCC CAS manifest commit until
//! all windows and `.warp` capsules finish.

#[path = "engine_bulk_columns.rs"]
mod columns;

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::sync::Arc;
use std::time::Instant;

use bytes::Bytes;
use object_store::ObjectStore;
use tokio::task::JoinSet;
use warptile_core::{
    CallsetId, CoreError, GlobalSubjectId, PartitionKind, SexKaryotype, SubjectStripeId, WindowId,
};

use super::types::{BulkCallsetMeta, BulkCapsulePayload};
use super::{
    BulkIngestReport, MAX_CONCURRENT_TILE_UPLOADS, build_tile_state_ref, collect_one_upload,
    seal_capsules_parallel,
};
use crate::blob_pack::{BlobPackDescriptor, BlobPackManager, CapsuleLocation};
use crate::compactor::compact_window_direct_facts;
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::engine_commit::{BulkRegistration, StagedStripeCompaction};
use crate::facts::{Fact, apply_wal};
use crate::frame::{len_u64, put_create_bytes};
use crate::hidden_slots::HiddenSlots;
use crate::manifest::{CallsetDescriptor, INGEST_RULES_VERSION, StripeStateRef};
use crate::memwal::CATALOG_WINDOW;
use crate::model::CallsetStatus;
use crate::tile_codec::{EncodedStripeTile, TileBuildOptions, extract_facts_from_tile_view};

/// Stateful streaming bulk-ingest session compacting and uploading `.wtl` Super-Tiles
/// window-chunk by window-chunk before committing one atomic MVCC CAS manifest snapshot.
#[derive(Debug)]
pub struct BulkWindowIngestSession {
    callsets_meta: Vec<BulkCallsetMeta>,
    callset_subjects: HashMap<CallsetId, GlobalSubjectId>,
    karyotype: SexKaryotype,
    wal_snap_lsn: u64,
    /// Slots of this session whose stored facts must not come back.
    hidden: HiddenSlots,
    working_vectors: BTreeMap<SubjectStripeId, StripeMvccVector>,
    /// Engine vectors at session start, to detect changes that the session's tiles would miss.
    base_vectors: BTreeMap<SubjectStripeId, Option<StripeMvccVector>>,
    /// Session-private copy of the pack allocator, so that an abandoned session leaves the engine's
    /// open pack as it was.
    packs: BlobPackManager,
    /// Held while the session is open; see `WarptileEngine::ensure_no_bulk_session`.
    open_guard: Arc<()>,
    stripe_meta: BTreeMap<SubjectStripeId, (u64, u64)>,
    /// Per-stripe staged window outcomes: `Some(sref)` uploaded tile, `None` removed window.
    staged_windows: BTreeMap<SubjectStripeId, BTreeMap<WindowId, Option<StripeStateRef>>>,
    capsule_locations: HashMap<CallsetId, CapsuleLocation>,
    sealed_packs: Vec<BlobPackDescriptor>,
    report: BulkIngestReport,
}

type UploadedTile = (SubjectStripeId, WindowId, StripeStateRef);
type WindowWork = (
    SubjectStripeId,
    WindowId,
    u64,
    u64,
    Option<BTreeMap<Fact, i64>>,
    Vec<Fact>,
);
type CompactedWin = (
    SubjectStripeId,
    WindowId,
    u64,
    u64,
    Option<EncodedStripeTile>,
);
type UploadTask = (
    SubjectStripeId,
    WindowId,
    StripeStateRef,
    Bytes,
    Option<Vec<u8>>,
);

pub(super) fn begin_session<M: Into<BulkCallsetMeta>>(
    engine: &WarptileEngine,
    callsets_meta: impl IntoIterator<Item = M>,
    karyotype: SexKaryotype,
) -> Result<BulkWindowIngestSession, CoreError> {
    engine.ensure_no_bulk_session()?;
    let meta_list: Vec<BulkCallsetMeta> = callsets_meta.into_iter().map(Into::into).collect();
    let mut seen_callsets = HashSet::with_capacity(meta_list.len());
    let mut seen_slots = HashSet::with_capacity(meta_list.len());
    let mut callset_subjects = HashMap::with_capacity(meta_list.len());
    let mut working_vectors: BTreeMap<SubjectStripeId, StripeMvccVector> = BTreeMap::new();
    let mut hidden = HiddenSlots::default();

    for meta in &meta_list {
        if engine.staged.shredded_subjects.contains(&meta.subject)
            || engine
                .cryptor
                .as_ref()
                .is_some_and(|c| c.is_shredded(meta.subject))
        {
            return Err(CoreError::CryptoShredded(meta.subject));
        }
        let stripe = meta.subject.stripe_id()?;
        if engine.partitions.callsets.contains_key(&meta.callset_id)
            || !seen_callsets.insert(meta.callset_id)
        {
            return Err(CoreError::Storage(format!(
                "duplicate callset {}",
                meta.callset_id.0
            )));
        }
        let slot_active = engine
            .partitions
            .callsets_of(meta.subject)
            .iter()
            .any(|cid| {
                engine.partitions.callsets.get(cid).is_some_and(|c| {
                    c.status == CallsetStatus::Active
                        && c.modality == meta.modality
                        && c.partition == meta.partition
                })
            });
        if slot_active || !seen_slots.insert((meta.subject, meta.modality, meta.partition)) {
            return Err(CoreError::Storage(format!(
                "active {:?} slot exists for subject {} modality {:?}",
                meta.partition, meta.subject.0, meta.modality
            )));
        }
        callset_subjects.insert(meta.callset_id, meta.subject);
        hidden.note(engine, meta.subject, meta.modality, meta.partition);
        let vector = working_vectors.entry(stripe).or_insert_with(|| {
            engine
                .vectors
                .get(&stripe)
                .cloned()
                .unwrap_or_else(|| StripeMvccVector::new(stripe))
        });
        let local = meta.subject.local_id();
        vector.untombstone(local);
        match meta.partition {
            PartitionKind::GermlineDiploid => vector.activate(local, meta.modality),
            PartitionKind::SomaticDisjoint => {
                vector.register_subject(local);
            }
        }
    }

    let base_vectors = working_vectors
        .keys()
        .map(|&s| (s, engine.vectors.get(&s).cloned()))
        .collect();
    let wal_snap_lsn = engine.wal.last_lsn();
    let mut stripe_meta = BTreeMap::new();
    for &stripe in working_vectors.keys() {
        let next_gen = engine.partitions.generation(stripe).checked_add(1).ok_or(
            CoreError::IntegerOverflow {
                context: "compaction generation",
            },
        )?;
        stripe_meta.insert(
            stripe,
            (
                next_gen,
                wal_snap_lsn.max(engine.partitions.folded_lsn(stripe)),
            ),
        );
    }

    Ok(BulkWindowIngestSession {
        callsets_meta: meta_list,
        callset_subjects,
        karyotype,
        wal_snap_lsn,
        working_vectors,
        hidden,
        base_vectors,
        packs: engine.packs.clone(),
        open_guard: Arc::clone(&engine.writer.bulk_sessions),
        stripe_meta,
        staged_windows: BTreeMap::new(),
        capsule_locations: HashMap::new(),
        sealed_packs: Vec::new(),
        report: BulkIngestReport::default(),
    })
}

impl BulkWindowIngestSession {
    /// Accumulates parsed record and reference-block counts reported in [`BulkIngestReport`].
    pub const fn record_counts(&mut self, records: usize, ref_blocks: usize) {
        self.report.total_records = self.report.total_records.saturating_add(records);
        self.report.total_ref_blocks = self.report.total_ref_blocks.saturating_add(ref_blocks);
    }

    /// Returns the number of `(stripe, window)` `.wtl` tiles uploaded so far in this session.
    #[must_use]
    pub fn compacted_tile_count(&self) -> usize {
        self.staged_windows
            .values()
            .flat_map(BTreeMap::values)
            .filter(|v| v.is_some())
            .count()
    }

    /// Returns the number of `.warp` capsules sealed and uploaded so far in this session.
    #[must_use]
    pub fn uploaded_capsule_count(&self) -> usize {
        self.capsule_locations.len()
    }

    /// Compacts only the `(stripe, window)` entries in `window_facts` in parallel via `rayon`,
    /// uploads their `.wtl` + `.wtl.col` objects concurrently (bounded 16-way `JoinSet`), records
    /// their [`StripeStateRef`]s, and immediately drops `window_facts` and raw `.wtl` buffers.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for unregistered stripes or `.wtl` encoding failures, or
    /// [`CoreError::Storage`] on object-store upload failures.
    pub async fn compact_and_upload_window_chunk(
        &mut self,
        engine: &mut WarptileEngine,
        window_facts: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>,
    ) -> Result<usize, CoreError> {
        if window_facts.is_empty() {
            return Ok(0);
        }
        let mut work = Vec::with_capacity(window_facts.len());
        for ((stripe, window), added) in window_facts {
            if added.is_empty() {
                continue;
            }
            let &(generation, folded_lsn) = self.stripe_meta.get(&stripe).ok_or_else(|| {
                CoreError::Codec(format!(
                    "window chunk references unregistered stripe {}",
                    stripe.0
                ))
            })?;
            let base = self.load_window_base_facts(engine, stripe, window)?;
            let added_ct = len_u64(added.len(), "streaming bulk fact count")?;
            self.report.total_added_events =
                self.report.total_added_events.saturating_add(added_ct);
            work.push((stripe, window, generation, folded_lsn, base, added));
        }
        let skip_aux = !engine.storage_profile().has_aux_column();
        self.compact_and_upload_work(&engine.store, work, skip_aux)
            .await
    }

    /// Seals and uploads a batch of `.warp` capsules into `.blob` packs concurrently, immediately
    /// freeing the capsule byte buffers after upload.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on unregistered, mismatched, or duplicate callset IDs or
    /// storage errors, or [`CoreError::CryptoShredded`] for shredded subjects.
    pub async fn seal_and_upload_capsule_chunk<P: Into<BulkCapsulePayload>>(
        &mut self,
        engine: &mut WarptileEngine,
        capsules: impl IntoIterator<Item = P>,
    ) -> Result<usize, CoreError> {
        let t_seal = Instant::now();
        let mut raw = Vec::new();
        let mut seen = HashSet::new();
        for item in capsules {
            let p: BulkCapsulePayload = item.into();
            let Some(&expected) = self.callset_subjects.get(&p.callset_id) else {
                return Err(CoreError::Storage(format!(
                    "unregistered callset {}",
                    p.callset_id.0
                )));
            };
            if expected != p.subject {
                return Err(CoreError::Storage(format!(
                    "subject {} mismatches {} for callset {}",
                    p.subject.0, expected.0, p.callset_id.0
                )));
            }
            if self.capsule_locations.contains_key(&p.callset_id) || !seen.insert(p.callset_id) {
                return Err(CoreError::Storage(format!(
                    "duplicate capsule {}",
                    p.callset_id.0
                )));
            }
            raw.push((p.callset_id, p.subject, p.capsule_bytes));
        }
        if raw.is_empty() {
            return Ok(0);
        }
        let ids: Vec<CallsetId> = raw.iter().map(|(cid, _, _)| *cid).collect();
        let pack_items = seal_capsules_parallel(engine.cryptor.as_ref(), raw)?;
        let (locations, sealed_packs) = self.packs.append_capsules_batch(pack_items).await?;
        if locations.len() != ids.len() {
            return Err(CoreError::Storage(format!(
                "blob pack location count {} mismatches chunk count {}",
                locations.len(),
                ids.len()
            )));
        }
        let count = ids.len();
        self.capsule_locations
            .extend(ids.into_iter().zip(locations));
        self.sealed_packs.extend(sealed_packs);
        self.report.seal_and_pack_ms += t_seal.elapsed().as_secs_f64() * 1000.0;
        Ok(count)
    }

    /// Seals and uploads remaining `.warp` capsules, flushes the trailing `.blob` pack, finalizes
    /// any untouched WAL or tombstone-affected windows, and commits one atomic MVCC CAS snapshot.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if any callset is missing its capsule payload or on storage
    /// errors, or [`CoreError::CasConflict`] on non-rebaseable concurrent manifest conflicts.
    pub async fn finish_with_capsules<P: Into<BulkCapsulePayload>>(
        mut self,
        engine: &mut WarptileEngine,
        capsules: impl IntoIterator<Item = P>,
    ) -> Result<BulkIngestReport, CoreError> {
        let _ = self.seal_and_upload_capsule_chunk(engine, capsules).await?;
        if self.callsets_meta.is_empty() {
            self.report.committed_seq = engine.committed.seq.0;
            return Ok(self.report);
        }
        let t_pack = Instant::now();
        if let Some(trailing) = self.packs.flush_open_pack().await? {
            self.sealed_packs.push(trailing);
        }
        let mut descs = Vec::with_capacity(self.callsets_meta.len());
        for meta in &self.callsets_meta {
            let location = self
                .capsule_locations
                .remove(&meta.callset_id)
                .ok_or_else(|| {
                    CoreError::Storage(format!("missing capsule for callset {}", meta.callset_id.0))
                })?;
            descs.push(CallsetDescriptor {
                callset_id: meta.callset_id,
                subject: meta.subject,
                modality: meta.modality,
                partition: meta.partition,
                location: Some(location),
                status: CallsetStatus::Active,
                header_template_sha256: meta.header_template_sha256,
                ingest_rules: INGEST_RULES_VERSION,
            });
        }
        self.report.seal_and_pack_ms += t_pack.elapsed().as_secs_f64() * 1000.0;
        self.finalize_and_commit(engine, descs).await
    }

    /// Commits MVCC vectors, `.wtl` tiles, karyotypes, and `CallsetDescriptor { location: None }`
    /// records for a locus-only (`StorageProfile::LocusBcf` / `StorageProfile::LocusGt`) ingest
    /// session with **zero** `.blob` pack allocation or Axis 1 I/O.
    ///
    /// # Errors
    /// Propagates window compaction, upload, or MVCC CAS commit errors.
    pub async fn finish_locus_only(
        mut self,
        engine: &mut WarptileEngine,
    ) -> Result<BulkIngestReport, CoreError> {
        if self.callsets_meta.is_empty() {
            self.report.committed_seq = engine.committed.seq.0;
            return Ok(self.report);
        }
        let descs: Vec<CallsetDescriptor> = self
            .callsets_meta
            .iter()
            .map(|meta| CallsetDescriptor {
                callset_id: meta.callset_id,
                subject: meta.subject,
                modality: meta.modality,
                partition: meta.partition,
                location: None,
                status: CallsetStatus::Active,
                header_template_sha256: meta.header_template_sha256,
                ingest_rules: INGEST_RULES_VERSION,
            })
            .collect();
        self.finalize_and_commit(engine, descs).await
    }

    async fn finalize_and_commit(
        mut self,
        engine: &mut WarptileEngine,
        descs: Vec<CallsetDescriptor>,
    ) -> Result<BulkIngestReport, CoreError> {
        if !Arc::ptr_eq(&self.open_guard, &engine.writer.bulk_sessions)
            || self
                .base_vectors
                .iter()
                .any(|(stripe, base)| engine.vectors.get(stripe) != base.as_ref())
        {
            return Err(CoreError::Storage(
                "the store changed under this bulk session; nothing was committed, run it again"
                    .to_owned(),
            ));
        }
        self.compact_untouched_incremental_windows(engine).await?;

        let t_commit = Instant::now();
        let compacted_stripes = self.working_vectors.len();
        let mut staged_batch = Vec::with_capacity(compacted_stripes);
        for (stripe, mut vector) in self.working_vectors {
            let _ = vector.purge_tombstones();
            let (generation, folded_lsn) = self
                .stripe_meta
                .get(&stripe)
                .copied()
                .unwrap_or((1, self.wal_snap_lsn));
            let (mut uploaded_tiles, mut removed_windows) = (Vec::new(), Vec::new());
            if let Some(wins) = self.staged_windows.remove(&stripe) {
                for (w, outcome) in wins {
                    match outcome {
                        Some(sref) => uploaded_tiles.push((w, sref)),
                        None => removed_windows.push(w),
                    }
                }
            }
            staged_batch.push(StagedStripeCompaction {
                stripe,
                generation,
                folded_lsn,
                purged_vector: vector,
                uploaded_tiles,
                removed_windows,
            });
        }
        let registration = BulkRegistration {
            sealed_packs: self.sealed_packs,
            callsets: descs,
            changed: Vec::new(),
            karyotype: self.karyotype,
        };
        let snapshot = engine
            .flush_with_compactions(&staged_batch, Some(&registration))
            .await?;
        self.report.upload_and_commit_ms += t_commit.elapsed().as_secs_f64() * 1000.0;
        self.report.committed_seq = snapshot.seq.0;
        self.report.callset_count = self.callsets_meta.len();
        self.report.compacted_stripes = compacted_stripes;
        Ok(self.report)
    }

    /// Commits the session when all `.warp` capsules were already uploaded via
    /// [`Self::seal_and_upload_capsule_chunk`].
    ///
    /// # Errors
    /// Propagates [`Self::finish_with_capsules`] errors.
    pub async fn finish(self, engine: &mut WarptileEngine) -> Result<BulkIngestReport, CoreError> {
        self.finish_with_capsules(engine, std::iter::empty::<BulkCapsulePayload>())
            .await
    }

    async fn compact_untouched_incremental_windows(
        &mut self,
        engine: &WarptileEngine,
    ) -> Result<(), CoreError> {
        let wal_view = engine.wal.view_at(self.wal_snap_lsn);
        let mut work = Vec::new();
        for (&stripe, vector) in &self.working_vectors {
            let mut windows: BTreeSet<WindowId> = wal_view
                .windows_of_stripe(stripe)
                .into_iter()
                .filter(|&w| w != CATALOG_WINDOW)
                .collect();
            if vector.tombstone_ratio() > 0.0 || self.hidden.concern(stripe) {
                windows.extend(engine.partitions.compacted_windows_of_stripe(stripe));
            }
            let (generation, folded_lsn) = self
                .stripe_meta
                .get(&stripe)
                .copied()
                .unwrap_or((1, self.wal_snap_lsn));
            for window in windows {
                if !self
                    .staged_windows
                    .get(&stripe)
                    .is_some_and(|m| m.contains_key(&window))
                {
                    let base = self.load_window_base_facts(engine, stripe, window)?;
                    work.push((stripe, window, generation, folded_lsn, base, Vec::new()));
                }
            }
        }
        let skip_aux = !engine.storage_profile().has_aux_column();
        let _ = self
            .compact_and_upload_work(&engine.store, work, skip_aux)
            .await?;
        Ok(())
    }

    fn load_window_base_facts(
        &self,
        engine: &WarptileEngine,
        stripe: SubjectStripeId,
        window: WindowId,
    ) -> Result<Option<BTreeMap<Fact, i64>>, CoreError> {
        if let Some(outcome) = self
            .staged_windows
            .get(&stripe)
            .and_then(|m| m.get(&window))
        {
            return match outcome {
                Some(sref) => {
                    let c = engine.tile_cache.get_or_load_tile(sref)?;
                    Ok(Some(extract_facts_from_tile_view(
                        stripe,
                        &c.view,
                        c.aux.as_deref(),
                    )?))
                }
                None => Ok(None),
            };
        }
        let existing_ref = engine.partitions.tile_stripe_ref(window, stripe);
        let wal_view = engine.wal.view_at(self.wal_snap_lsn);
        let mut wal_entries = wal_view.entries(window, stripe).peekable();
        if existing_ref.is_none() && wal_entries.peek().is_none() {
            return Ok(None);
        }
        let mut counts = if let Some(sref) = existing_ref {
            let c = engine.tile_cache.get_or_load_tile(sref)?;
            extract_facts_from_tile_view(stripe, &c.view, c.aux.as_deref())?
        } else {
            BTreeMap::new()
        };
        apply_wal(&mut counts, window, wal_entries);
        self.hidden.remove_from(&mut counts);
        Ok(Some(counts))
    }

    async fn compact_and_upload_work(
        &mut self,
        store: &Arc<dyn ObjectStore>,
        work: Vec<WindowWork>,
        skip_aux: bool,
    ) -> Result<usize, CoreError> {
        if work.is_empty() {
            return Ok(0);
        }
        let t_compact = Instant::now();
        let vectors = &self.working_vectors;
        let tile_opts = TileBuildOptions {
            compute_planes: false,
            skip_aux,
        };
        let compact_one = |(stripe, window, generation, folded_lsn, base, added): WindowWork| {
            let vector = vectors.get(&stripe).ok_or_else(|| {
                CoreError::Codec(format!("missing MVCC vector for stripe {}", stripe.0))
            })?;
            let out = compact_window_direct_facts(
                stripe, window, generation, base, added, vector, tile_opts,
            )?;
            Ok((stripe, window, generation, folded_lsn, out.encoded))
        };
        let compacted: Vec<CompactedWin> = if work.len() <= 1 {
            work.into_iter()
                .map(compact_one)
                .collect::<Result<_, _>>()?
        } else {
            use rayon::prelude::*;
            work.into_par_iter()
                .map(compact_one)
                .collect::<Result<_, _>>()?
        };
        self.report.fact_and_compact_ms += t_compact.elapsed().as_secs_f64() * 1000.0;
        self.upload_compacted(store, compacted).await
    }

    async fn upload_compacted(
        &mut self,
        store: &Arc<dyn ObjectStore>,
        compacted: Vec<CompactedWin>,
    ) -> Result<usize, CoreError> {
        let t_upload = Instant::now();
        let mut tasks = Vec::with_capacity(compacted.len());
        for (stripe, window, generation, folded_lsn, encoded) in compacted {
            let Some(encoded) = encoded else {
                self.staged_windows
                    .entry(stripe)
                    .or_default()
                    .insert(window, None);
                continue;
            };
            let sref = build_tile_state_ref(window, stripe, generation, folded_lsn, &encoded)?;
            tasks.push((
                stripe,
                window,
                sref,
                Bytes::from(encoded.wtl_bytes),
                encoded.aux_col_bytes,
            ));
        }
        let uploaded = upload_stream_tiles_concurrent(store, tasks).await?;
        let count = uploaded.len();
        for (stripe, window, state_ref) in uploaded {
            self.staged_windows
                .entry(stripe)
                .or_default()
                .insert(window, Some(state_ref));
        }
        self.report.upload_and_commit_ms += t_upload.elapsed().as_secs_f64() * 1000.0;
        Ok(count)
    }
}

async fn upload_stream_tiles_concurrent(
    store: &Arc<dyn ObjectStore>,
    tasks: Vec<UploadTask>,
) -> Result<Vec<UploadedTile>, CoreError> {
    let mut results = Vec::with_capacity(tasks.len());
    let mut join_set: JoinSet<Result<UploadedTile, CoreError>> = JoinSet::new();
    for (stripe, window, sref, wtl_bytes, aux_bytes) in tasks {
        while join_set.len() >= MAX_CONCURRENT_TILE_UPLOADS {
            collect_one_upload(&mut join_set, &mut results).await?;
        }
        let store_ref = Arc::clone(store);
        join_set.spawn(async move {
            put_create_bytes(&store_ref, &sref.object_key, wtl_bytes).await?;
            if let (Some(k), Some(b)) = (&sref.aux_column_key, aux_bytes) {
                put_create_bytes(&store_ref, k, b).await?;
            }
            Ok((stripe, window, sref))
        });
    }
    while !join_set.is_empty() {
        collect_one_upload(&mut join_set, &mut results).await?;
    }
    Ok(results)
}
