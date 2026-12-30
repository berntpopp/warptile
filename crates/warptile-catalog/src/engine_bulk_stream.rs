//! Window-chunked streaming bulk-ingest and compaction session on [`WarptileEngine`].
//!
//! [`BulkWindowIngestSession`] caps peak RAM at `O(chunk_windows * samples)` by compacting
//! `.wtl` + `.wtl.col` Super-Tiles window-chunk by window-chunk, immediately dropping chunk facts
//! and `.wtl` byte buffers while deferring the atomic MVCC CAS manifest commit until all windows
//! and `.warp` capsules finish. Single-wave sessions stream tiles directly to object storage;
//! multi-wave sessions can opt into local tile-part spooling via
//! [`BulkWindowIngestSession::enable_wave_spool`] so each `(stripe, window)` is united once at
//! commit with zero intermediate `.wtls` rewrites.

#[path = "engine_bulk_columns.rs"]
mod columns;
#[path = "engine_bulk_parts.rs"]
mod parts;
#[path = "engine_bulk_windows.rs"]
mod windows;

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::path::PathBuf;
use std::sync::Arc;
use std::time::Instant;

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    CallsetId, CoreError, GlobalSubjectId, PartitionKind, SexKaryotype, SubjectStripeId, WindowId,
};

use super::types::{BulkCallsetMeta, BulkCapsulePayload};
use super::{BulkIngestReport, seal_capsules_parallel};
use crate::blob_pack::{BlobPackDescriptor, BlobPackManager, CapsuleLocation};
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::engine_commit::{BulkRegistration, StagedStripeCompaction};
use crate::facts::Fact;
use crate::frame::len_u64;
use crate::hidden_slots::HiddenSlots;
use crate::manifest::{CallsetDescriptor, INGEST_RULES_VERSION, StripeStateRef};
use crate::memwal::CATALOG_WINDOW;
use crate::model::CallsetStatus;
use crate::tile_writer::TileWriter;
use crate::window_handover::CountedTiles;
use parts::{CompactedTile, TilePartSpool};
use windows::{Added, Newcomers, WindowWork};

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
    /// Stripes to which only other people belong so far.
    newcomers: BTreeMap<SubjectStripeId, Newcomers>,
    /// Session-private copy of the pack allocator, so that an abandoned session leaves the engine's
    /// open pack as it was.
    packs: BlobPackManager,
    /// Held while the session is open; see `WarptileEngine::ensure_no_bulk_session`.
    open_guard: Arc<()>,
    stripe_meta: BTreeMap<SubjectStripeId, (u64, u64)>,
    /// Per-stripe staged window outcomes: `Some(sref)` uploaded tile, `None` removed window.
    staged_windows: BTreeMap<SubjectStripeId, BTreeMap<WindowId, Option<StripeStateRef>>>,
    /// Temporary local `$TMPDIR` spool of per-wave tile parts united once at commit (#62).
    spooled_parts: TilePartSpool,
    /// Tiles on their way to the store.
    writers: BTreeMap<SubjectStripeId, TileWriter<WindowId>>,
    /// Windows with a tile that was built again from facts, which tells nothing about what it has
    /// in common with the stored one.
    rebuilt_windows: BTreeSet<WindowId>,
    counted_tiles: Box<CountedTiles>,
    capsule_locations: HashMap<CallsetId, CapsuleLocation>,
    sealed_packs: Vec<BlobPackDescriptor>,
    report: BulkIngestReport,
}

type CompactedWin = (SubjectStripeId, WindowId, Option<CompactedTile>);

fn newcomers(
    engine: &WarptileEngine,
    callsets: &[BulkCallsetMeta],
) -> Result<BTreeMap<SubjectStripeId, Newcomers>, CoreError> {
    let mut added: BTreeMap<SubjectStripeId, Bitmap> = BTreeMap::new();
    for meta in callsets {
        let of_stripe = added.entry(meta.subject.stripe_id()?).or_default();
        of_stripe.add(u32::from(meta.subject.local_id().0));
    }
    let known = added.iter().filter_map(|(&stripe, added)| {
        let before = engine.vectors.get(&stripe);
        Some((stripe, Newcomers::of(before, added)?))
    });
    Ok(known.collect())
}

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
                        && c.domain == meta.domain
                })
            });
        if slot_active
            || !seen_slots.insert((meta.subject, meta.modality, meta.partition, meta.domain))
        {
            return Err(CoreError::Storage(format!(
                "active {:?} slot exists for subject {} modality {:?} domain {:?}",
                meta.partition, meta.subject.0, meta.modality, meta.domain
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
    let newcomers = newcomers(engine, &meta_list)?;
    let wal_snap_lsn = engine.wal.last_lsn();
    let stripe_meta = working_vectors.keys().map(|&stripe| {
        let next = engine.partitions.generation(stripe).checked_add(1);
        let generation = next.ok_or(CoreError::IntegerOverflow {
            context: "compaction generation",
        })?;
        let folded_lsn = wal_snap_lsn.max(engine.partitions.folded_lsn(stripe));
        Ok((stripe, (generation, folded_lsn)))
    });
    let stripe_meta = stripe_meta.collect::<Result<_, CoreError>>()?;

    Ok(BulkWindowIngestSession {
        callsets_meta: meta_list,
        callset_subjects,
        karyotype,
        wal_snap_lsn,
        working_vectors,
        hidden,
        newcomers,
        base_vectors,
        packs: engine.packs.clone(),
        open_guard: Arc::clone(&engine.writer.bulk_sessions),
        stripe_meta,
        staged_windows: BTreeMap::new(),
        spooled_parts: TilePartSpool::default(),
        writers: BTreeMap::new(),
        rebuilt_windows: BTreeSet::new(),
        counted_tiles: Box::default(),
        capsule_locations: HashMap::new(),
        sealed_packs: Vec::new(),
        report: BulkIngestReport::default(),
    })
}

impl BulkWindowIngestSession {
    /// Enables temporary local tile-part spooling for multi-wave ingests so each `(stripe, window)`
    /// is united once at commit with zero intermediate `.wtls` rewrites or orphaned tile files.
    ///
    /// Uses `dir` when provided, or `std::env::temp_dir()` otherwise. When the engine has an
    /// active [`EnvelopeCryptor`](warptile_core::EnvelopeCryptor), spooled parts are encrypted
    /// under an ephemeral per-session ChaCha20-Poly1305 key before touching disk.
    pub fn enable_wave_spool(&mut self, dir: Option<PathBuf>) {
        self.spooled_parts.enable(dir);
    }

    /// Accumulates parsed record and reference-block counts reported in [`BulkIngestReport`].
    pub const fn record_counts(&mut self, records: usize, ref_blocks: usize) {
        self.report.total_records = self.report.total_records.saturating_add(records);
        self.report.total_ref_blocks = self.report.total_ref_blocks.saturating_add(ref_blocks);
    }

    /// Returns the number of `(stripe, window)` `.wtl` tiles built so far in this session.
    #[must_use]
    pub fn compacted_tile_count(&self) -> usize {
        let staged = self
            .staged_windows
            .values()
            .flat_map(BTreeMap::values)
            .filter(|v| v.is_some())
            .count();
        staged.saturating_add(
            self.spooled_parts
                .window_count_excluding(&self.staged_windows),
        )
    }

    /// Returns the number of `.warp` capsules sealed and uploaded so far in this session.
    #[must_use]
    pub fn uploaded_capsule_count(&self) -> usize {
        self.capsule_locations.len()
    }

    /// Compacts only the `(stripe, window)` entries in `window_facts` in parallel via `rayon`,
    /// adds their `.wtl` tiles and `.wtl.col` sidecars to packed objects, and drops `window_facts`. Every
    /// object that is full is stored when this returns. The commit stores the rest.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for unregistered stripes or `.wtl` encoding failures, or
    /// [`CoreError::Storage`] on object-store upload failures.
    pub async fn compact_and_upload_window_chunk(
        &mut self,
        engine: &mut WarptileEngine,
        window_facts: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>,
    ) -> Result<usize, CoreError> {
        let count = self.start_window_chunk(engine, window_facts).await?;
        let started = Instant::now();
        for writer in self.writers.values_mut() {
            writer.wait_for_uploads().await?;
        }
        self.report.upload_and_commit_ms += started.elapsed().as_secs_f64() * 1000.0;
        Ok(count)
    }

    /// As [`Self::compact_and_upload_window_chunk`], but uploads may go on until the commit, which
    /// waits for them.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for unregistered stripes or `.wtl` encoding failures, or
    /// [`CoreError::Storage`] on temporary spool or object-store upload failures.
    pub async fn start_window_chunk(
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
            let added_ct = len_u64(added.len(), "streaming bulk fact count")?;
            self.report.total_added_events =
                self.report.total_added_events.saturating_add(added_ct);
            let added = Added::Facts(added);
            work.push(WindowWork {
                stripe,
                window,
                added,
            });
        }
        self.compact_and_upload_work(engine, work).await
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
                domain: meta.domain,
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
                domain: meta.domain,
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
        self.flush_spooled_parts(engine).await?;
        self.compact_untouched_incremental_windows(engine).await?;
        self.place_tiles().await?;

        let added_people = Box::new(self.added_people(engine));
        let t_commit = Instant::now();
        let compacted_stripes = self.working_vectors.len();
        let mut staged_batch = Vec::with_capacity(compacted_stripes);
        for (stripe, mut vector) in self.working_vectors {
            if vector.tombstone_count() == 0 {
                self.counted_tiles.counted_for(&vector);
            }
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
                        Some(sref) => {
                            self.counted_tiles.name(w, stripe, &sref);
                            uploaded_tiles.push((w, sref));
                        }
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
                summaries: Vec::new(),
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
        engine.added_people = added_people;
        engine.counted_tiles = self.counted_tiles;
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
            for window in windows {
                if !self
                    .staged_windows
                    .get(&stripe)
                    .is_some_and(|m| m.contains_key(&window))
                {
                    let added = Added::Facts(Vec::new());
                    work.push(WindowWork {
                        stripe,
                        window,
                        added,
                    });
                }
            }
        }
        self.compact_and_upload_work(engine, work).await?;
        Ok(())
    }

    /// Hands new tiles over to be stored. They stay [unplaced](StripeStateRef::is_placed) until
    /// [`Self::place_tiles`].
    async fn upload_compacted(
        &mut self,
        engine: &WarptileEngine,
        compacted: Vec<CompactedWin>,
    ) -> Result<usize, CoreError> {
        let t_upload = Instant::now();
        let mut count = 0_usize;
        for (stripe, window, encoded) in compacted {
            let staged = self.staged_windows.entry(stripe).or_default();
            let Some(encoded) = encoded else {
                staged.insert(window, None);
                continue;
            };
            let (store, limits) = engine.packing();
            let limits = limits.shared_by(self.working_vectors.len());
            let meta = self.stripe_meta.get(&stripe).copied();
            let (generation, folded_lsn) = meta.unwrap_or((1, self.wal_snap_lsn));
            let writer = match self.writers.entry(stripe) {
                Entry::Occupied(known) => known.into_mut(),
                Entry::Vacant(new) => {
                    let tiles = (stripe, generation, folded_lsn);
                    new.insert(TileWriter::new(store, tiles, limits)?)
                }
            };
            let state = writer.add(&encoded.files(), window).await?;
            staged.insert(window, Some(state));
            count = count.saturating_add(1);
        }
        self.report.upload_and_commit_ms += t_upload.elapsed().as_secs_f64() * 1000.0;
        Ok(count)
    }

    /// Whether the tile of a window waits to be stored.
    fn waits(&self, stripe: SubjectStripeId, window: WindowId) -> bool {
        let staged = self
            .staged_windows
            .get(&stripe)
            .and_then(|m| m.get(&window));
        let staged = staged.and_then(Option::as_ref);
        staged.is_some_and(|tile| !tile.is_placed())
    }

    /// Waits until all tiles are stored, and notes where.
    async fn place_tiles(&mut self) -> Result<(), CoreError> {
        for (stripe, writer) in &mut self.writers {
            let mut staged = self.staged_windows.get_mut(stripe);
            for (stored, window) in writer.finish().await? {
                let tile = staged.as_mut().and_then(|m| m.get_mut(&window)?.as_mut());
                if let Some(tile) = tile {
                    tile.place_newest(stored);
                }
            }
        }
        Ok(())
    }
}
