//! Parallel streaming bulk-ingest and direct compaction fast path bypassing `MemWAL` triple-buffering.
//!
//! [`WarptileEngine::ingest_bulk_and_compact`] eliminates the three bottlenecks of serial
//! `ingest_callset` + `compact_stripes_batch`:
//! 1. Parallel capsule envelope sealing (`rayon`) and concurrent `.blob` pack assembly + upload
//!    (`rayon` + bounded `tokio::task::JoinSet`), freeing raw capsule buffers before compaction.
//! 2. Parallel per-window fact derivation (`rayon` `try_fold`/`try_reduce`), dropping each
//!    [`CallsetSubmission`] immediately after extracting its compact window-partitioned [`Fact`]s
//!    with **zero** `WalRecord` serialization or `ShardedMemWal` buffering.
//! 3. Direct parallel `.wtl` Super-Tile compaction and concurrent `.wtl` / `.wtl.col` object-store
//!    upload (`JoinSet`, bounded concurrency = 16), committed in a single atomic MVCC CAS snapshot.

#[path = "engine_bulk_stream.rs"]
mod stream;
#[path = "engine_bulk_types.rs"]
mod types;

use std::collections::{BTreeMap, HashSet};
use std::sync::Arc;
use std::time::Instant;

pub use self::stream::BulkWindowIngestSession;
pub use self::types::{BulkCallsetMeta, BulkCapsulePayload, BulkIngestReport};

use bytes::Bytes;
use object_store::path::Path;
use object_store::{ObjectStore, PutMode, PutOptions, PutPayload};
use tokio::task::JoinSet;
use warptile_core::wire::{MAGIC_WARP_V1, MAGIC_WARPENC_V1};
use warptile_core::{
    AlleleUid, CallsetId, CoreError, EnvelopeCryptor, GlobalSubjectId, PartitionKind, SexKaryotype,
    SubjectStripeId, WindowId,
};

use crate::blob_pack::{BlobPackDescriptor, CapsuleLocation};
use crate::compactor::{StripeCompactionResult, compact_stripe_from_window_facts};
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::engine_commit::StagedStripeCompaction;
use crate::facts::{Fact, apply_fact_delta, derive_callset_facts};
use crate::frame::{len_u64, put_create_bytes, store_err};
use crate::manifest::{CallsetDescriptor, HeaderTemplateEntry, StripeStateRef};
use crate::memwal::CATALOG_WINDOW;
use crate::model::{CallsetStatus, CallsetSubmission, PlaneEntry};
use crate::tile_codec::{TileAuxData, classify_live_planes, extract_facts_from_tile_view};

/// Maximum concurrent `.wtl` / `.wtl.col` uploads during bulk compaction.
const MAX_CONCURRENT_TILE_UPLOADS: usize = 16;

struct TileUploadTask {
    stripe_idx: usize,
    window: WindowId,
    state_ref: StripeStateRef,
    wtl_bytes: Bytes,
    aux_col_bytes: Option<Vec<u8>>,
    aux_data: Option<TileAuxData>,
}

struct TileUploadResult {
    stripe_idx: usize,
    window: WindowId,
    state_ref: StripeStateRef,
    wtl_bytes: Bytes,
    aux_data: Option<TileAuxData>,
}

type StripeBaseState = (
    BTreeMap<WindowId, BTreeMap<Fact, i64>>,
    BTreeMap<WindowId, BTreeMap<AlleleUid, PlaneEntry>>,
);

impl WarptileEngine {
    /// Bulk-ingests `submissions`, sealing and packing `.warp` capsules in parallel, deriving
    /// per-window facts and compacting touched stripes directly into `.wtl` Super-Tiles (bypassing
    /// `ShardedMemWal`), uploading all `.wtl` + `.wtl.col` objects concurrently, and committing
    /// one atomic MVCC CAS manifest snapshot with zero `.wal` segments written.
    ///
    /// Fully supports incremental bulk loads on top of an already-compacted or WAL-buffered store.
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] for shredded subjects, [`CoreError::Storage`] for
    /// duplicate callset IDs, occupied `(subject, modality, partition)` slots, or object-store
    /// failures, validation/codec errors from fact derivation or `.wtl` encoding, or
    /// [`CoreError::CasConflict`] on non-rebaseable concurrent manifest conflicts.
    pub async fn ingest_bulk_and_compact(
        &mut self,
        mut submissions: Vec<CallsetSubmission>,
        karyotype: SexKaryotype,
    ) -> Result<BulkIngestReport, CoreError> {
        if submissions.is_empty() {
            return Ok(BulkIngestReport {
                committed_seq: self.committed.seq.0,
                ..BulkIngestReport::default()
            });
        }

        let (callset_count, total_records, total_ref_blocks) =
            self.validate_bulk_submissions(&submissions)?;

        // Step B: Parallel capsule envelope sealing + concurrent .blob pack assembly & upload
        // (skipped completely in locus-only mode when no capsule bytes are supplied).
        let t_seal = Instant::now();
        let locus_only_no_caps = self.storage_profile().is_locus_only()
            && submissions.iter().all(|s| s.capsule_bytes.is_empty());
        let (callset_descs, sealed_packs) = if locus_only_no_caps {
            (build_locus_only_descriptors(&submissions), Vec::new())
        } else {
            let raw_capsules: Vec<(CallsetId, GlobalSubjectId, Vec<u8>)> = submissions
                .iter_mut()
                .map(|sub| {
                    (
                        sub.callset_id,
                        sub.subject,
                        std::mem::take(&mut sub.capsule_bytes),
                    )
                })
                .collect();
            let pack_items = seal_capsules_parallel(self.cryptor.as_ref(), raw_capsules)?;
            let (locations, mut packs) = self.packs.append_capsules_batch(pack_items).await?;
            if let Some(trailing) = self.packs.flush_open_pack().await? {
                packs.push(trailing);
            }
            (build_callset_descriptors(&submissions, locations)?, packs)
        };
        let seal_and_pack_ms = t_seal.elapsed().as_secs_f64() * 1000.0;

        // Step C: Parallel per-window fact derivation + direct .wtl compaction (zero MemWAL).
        let t_compact = Instant::now();
        let wal_snap_lsn = self.wal.last_lsn();
        let (compacted_results, total_added_events) =
            self.derive_and_compact_bulk(submissions, &callset_descs, wal_snap_lsn)?;
        let fact_and_compact_ms = t_compact.elapsed().as_secs_f64() * 1000.0;

        // Step D: Concurrent .wtl + .wtl.col upload & single atomic CAS manifest commit.
        let t_upload = Instant::now();
        let compacted_stripes = compacted_results.len();
        let (staged_batch, upload_tasks) = prepare_tile_upload_tasks(compacted_results)?;
        let uploaded = upload_tiles_concurrent(&self.store, upload_tasks).await?;
        let staged_batch = self.finish_uploaded_tiles(staged_batch, uploaded)?;

        self.register_bulk_metadata(sealed_packs, callset_descs, karyotype);
        let snapshot = self.flush_with_compactions(&staged_batch).await?;
        let upload_and_commit_ms = t_upload.elapsed().as_secs_f64() * 1000.0;

        Ok(BulkIngestReport {
            committed_seq: snapshot.seq.0,
            callset_count,
            total_records,
            total_ref_blocks,
            total_added_events,
            compacted_stripes,
            seal_and_pack_ms,
            fact_and_compact_ms,
            upload_and_commit_ms,
        })
    }

    /// Starts a stateful window-chunked streaming bulk-ingest session.
    ///
    /// # Errors
    /// Propagates subject validation, slot conflict, or generation overflow errors.
    pub fn begin_bulk_window_ingest<M: Into<BulkCallsetMeta>>(
        &self,
        callsets_meta: impl IntoIterator<Item = M>,
        karyotype: SexKaryotype,
    ) -> Result<BulkWindowIngestSession, CoreError> {
        stream::begin_session(self, callsets_meta, karyotype)
    }

    /// Streams window chunks and `.warp` capsules through `BulkWindowIngestSession`.
    ///
    /// # Errors
    /// Propagates session validation, compaction, upload, or CAS commit errors.
    pub async fn ingest_bulk_window_stream<
        M: Into<BulkCallsetMeta>,
        P: Into<BulkCapsulePayload>,
    >(
        &mut self,
        callsets_meta: impl IntoIterator<Item = M>,
        karyotype: SexKaryotype,
        window_chunks: impl IntoIterator<Item = BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>>,
        capsules: impl IntoIterator<Item = P>,
    ) -> Result<BulkIngestReport, CoreError> {
        let mut session = self.begin_bulk_window_ingest(callsets_meta, karyotype)?;
        for chunk in window_chunks {
            let _ = session.compact_and_upload_window_chunk(self, chunk).await?;
        }
        session.finish_with_capsules(self, capsules).await
    }

    fn validate_bulk_submissions(
        &self,
        submissions: &[CallsetSubmission],
    ) -> Result<(usize, usize, usize), CoreError> {
        let mut seen_callsets = HashSet::with_capacity(submissions.len());
        let mut seen_slots = HashSet::with_capacity(submissions.len());
        let mut total_records = 0_usize;
        let mut total_ref_blocks = 0_usize;

        for sub in submissions {
            if self.staged.shredded_subjects.contains(&sub.subject)
                || self
                    .cryptor
                    .as_ref()
                    .is_some_and(|c| c.is_shredded(sub.subject))
            {
                return Err(CoreError::CryptoShredded(sub.subject));
            }
            let _ = sub.subject.stripe_id()?;
            if self.partitions.callsets.contains_key(&sub.callset_id) {
                return Err(CoreError::Storage(format!(
                    "callset {} is already registered",
                    sub.callset_id.0
                )));
            }
            if !seen_callsets.insert(sub.callset_id) {
                return Err(CoreError::Storage(format!(
                    "duplicate callset {} in bulk batch",
                    sub.callset_id.0
                )));
            }
            let slot_active = self.partitions.callsets_of(sub.subject).iter().any(|cid| {
                self.partitions.callsets.get(cid).is_some_and(|c| {
                    c.status == CallsetStatus::Active
                        && c.modality == sub.modality
                        && c.partition == sub.partition
                })
            });
            if slot_active || !seen_slots.insert((sub.subject, sub.modality, sub.partition)) {
                return Err(CoreError::Storage(format!(
                    "active {:?} callset already exists for subject {} modality {:?}; use replace_callset",
                    sub.partition, sub.subject.0, sub.modality
                )));
            }
            total_records = total_records.saturating_add(sub.records.len());
            total_ref_blocks = total_ref_blocks.saturating_add(sub.ref_blocks.len());
        }
        Ok((submissions.len(), total_records, total_ref_blocks))
    }

    fn derive_and_compact_bulk(
        &self,
        submissions: Vec<CallsetSubmission>,
        descs: &[CallsetDescriptor],
        wal_snap_lsn: u64,
    ) -> Result<(Vec<(StripeCompactionResult, u64)>, u64), CoreError> {
        let mut by_stripe: BTreeMap<SubjectStripeId, Vec<CallsetSubmission>> = BTreeMap::new();
        for sub in submissions {
            by_stripe
                .entry(sub.subject.stripe_id()?)
                .or_default()
                .push(sub);
        }

        let mut working_vectors: BTreeMap<SubjectStripeId, StripeMvccVector> = BTreeMap::new();
        for desc in descs {
            let stripe = desc.subject.stripe_id()?;
            let vector = working_vectors.entry(stripe).or_insert_with(|| {
                self.vectors
                    .get(&stripe)
                    .cloned()
                    .unwrap_or_else(|| StripeMvccVector::new(stripe))
            });
            let local = desc.subject.local_id();
            vector.untombstone(local);
            match desc.partition {
                PartitionKind::GermlineDiploid => vector.activate(local, desc.modality),
                PartitionKind::SomaticDisjoint => {
                    vector.register_subject(local);
                }
            }
        }

        let min_dp = self.staged.policy.min_dp;
        let mut total_added_events = 0_u64;
        let mut results = Vec::with_capacity(by_stripe.len());

        for (stripe, stripe_subs) in by_stripe {
            let (added_by_window, added_events) =
                derive_stripe_window_facts_parallel(stripe_subs, min_dp)?;
            total_added_events = total_added_events.saturating_add(added_events);

            let (base_facts, previous_planes) =
                self.load_existing_stripe_state(stripe, wal_snap_lsn)?;
            let working_vec = working_vectors
                .remove(&stripe)
                .unwrap_or_else(|| StripeMvccVector::new(stripe));
            let current_generation = self.partitions.generation(stripe);
            let folded_lsn = wal_snap_lsn.max(self.partitions.folded_lsn(stripe));

            let skip_aux = !self.storage_profile().has_aux_column();
            let compacted = compact_stripe_from_window_facts(
                stripe,
                current_generation,
                working_vec,
                base_facts,
                added_by_window,
                &previous_planes,
                skip_aux,
            )?;
            results.push((compacted, folded_lsn));
        }

        Ok((results, total_added_events))
    }

    fn load_existing_stripe_state(
        &self,
        stripe: SubjectStripeId,
        wal_snap_lsn: u64,
    ) -> Result<StripeBaseState, CoreError> {
        let existing_windows = self.partitions.compacted_windows_of_stripe(stripe);
        let wal_view = self.wal.view_at(wal_snap_lsn);
        let wal_windows = wal_view.windows_of_stripe(stripe);
        if existing_windows.is_empty() && wal_windows.is_empty() {
            return Ok((BTreeMap::new(), BTreeMap::new()));
        }

        let mut base_facts: BTreeMap<WindowId, BTreeMap<Fact, i64>> = BTreeMap::new();
        let mut prev_planes: BTreeMap<WindowId, BTreeMap<AlleleUid, PlaneEntry>> = BTreeMap::new();
        for window in existing_windows {
            if let Some(sref) = self.partitions.tile_stripe_ref(window, stripe) {
                let cached = self.tile_cache.get_or_load_tile(sref)?;
                let facts_map =
                    extract_facts_from_tile_view(stripe, &cached.view, cached.aux.as_deref())?;
                let live_vec: Vec<Fact> = facts_map.keys().copied().collect();
                prev_planes.insert(window, classify_live_planes(&live_vec));
                base_facts.insert(window, facts_map);
            }
        }
        for window in wal_windows {
            if window == CATALOG_WINDOW {
                continue;
            }
            let counts = base_facts.entry(window).or_default();
            for entry in wal_view.entries(window, stripe) {
                if let Some((w, fact, sign)) = Fact::from_record(&entry.record)
                    && w == window
                {
                    apply_fact_delta(counts, fact, sign);
                }
            }
        }
        Ok((base_facts, prev_planes))
    }

    fn finish_uploaded_tiles(
        &self,
        mut staged: Vec<StagedStripeCompaction>,
        uploaded: Vec<TileUploadResult>,
    ) -> Result<Vec<StagedStripeCompaction>, CoreError> {
        let mut by_stripe: Vec<BTreeMap<WindowId, StripeStateRef>> =
            vec![BTreeMap::new(); staged.len()];
        for item in uploaded {
            self.tile_cache.put_encoded_tile(
                item.state_ref.object_key.clone(),
                item.wtl_bytes,
                item.aux_data,
            )?;
            if let Some(slot) = by_stripe.get_mut(item.stripe_idx) {
                slot.insert(item.window, item.state_ref);
            }
        }
        for (comp, tiles_map) in staged.iter_mut().zip(by_stripe) {
            comp.uploaded_tiles = tiles_map.into_iter().collect();
        }
        Ok(staged)
    }

    fn register_bulk_metadata(
        &mut self,
        sealed_packs: Vec<BlobPackDescriptor>,
        callset_descs: Vec<CallsetDescriptor>,
        karyotype: SexKaryotype,
    ) {
        for desc in sealed_packs {
            let pid = desc.pack_id;
            self.partitions
                .insert_pack(desc, &mut self.dirty_partitions);
            self.wal.clear_sealed_capsule_journals(pid);
        }
        for desc in callset_descs {
            if let Some(digest) = desc.header_template_sha256 {
                let cid = desc.callset_id;
                self.staged
                    .header_templates
                    .entry(digest)
                    .and_modify(|e| e.ref_count = e.ref_count.saturating_add(1))
                    .or_insert(HeaderTemplateEntry {
                        first_callset: cid,
                        ref_count: 1,
                    });
            }
            let subject = desc.subject;
            self.partitions
                .upsert_callset(desc, &mut self.dirty_partitions);
            if karyotype != SexKaryotype::Unknown {
                self.partitions
                    .set_karyotype(subject, karyotype, &mut self.dirty_partitions);
            }
        }
    }
}

fn build_locus_only_descriptors(submissions: &[CallsetSubmission]) -> Vec<CallsetDescriptor> {
    submissions
        .iter()
        .map(|sub| CallsetDescriptor {
            callset_id: sub.callset_id,
            subject: sub.subject,
            modality: sub.modality,
            partition: sub.partition,
            location: None,
            status: CallsetStatus::Active,
            header_template_sha256: sub.header_template_sha256,
        })
        .collect()
}

fn build_callset_descriptors(
    submissions: &[CallsetSubmission],
    locations: Vec<CapsuleLocation>,
) -> Result<Vec<CallsetDescriptor>, CoreError> {
    if submissions.len() != locations.len() {
        return Err(CoreError::Storage(format!(
            "blob pack location count {} mismatches submission count {}",
            locations.len(),
            submissions.len()
        )));
    }
    Ok(submissions
        .iter()
        .zip(locations)
        .map(|(sub, location)| CallsetDescriptor {
            callset_id: sub.callset_id,
            subject: sub.subject,
            modality: sub.modality,
            partition: sub.partition,
            location: Some(location),
            status: CallsetStatus::Active,
            header_template_sha256: sub.header_template_sha256,
        })
        .collect())
}

fn seal_capsules_parallel(
    cryptor: Option<&Arc<dyn EnvelopeCryptor>>,
    raw_capsules: Vec<(CallsetId, GlobalSubjectId, Vec<u8>)>,
) -> Result<Vec<(CallsetId, Vec<u8>)>, CoreError> {
    use rayon::prelude::*;
    let Some(cryptor) = cryptor else {
        return Ok(raw_capsules
            .into_iter()
            .map(|(cid, _, raw)| (cid, raw))
            .collect());
    };
    if raw_capsules.len() <= 1 {
        raw_capsules
            .into_iter()
            .map(|(cid, subject, raw)| seal_one_capsule(cryptor.as_ref(), cid, subject, raw))
            .collect()
    } else {
        let subjects: Vec<GlobalSubjectId> = raw_capsules.iter().map(|&(_, s, _)| s).collect();
        let _ = cryptor.provision_subjects_batch(&subjects)?;
        raw_capsules
            .into_par_iter()
            .map(|(cid, subject, raw)| seal_one_capsule(cryptor.as_ref(), cid, subject, raw))
            .collect()
    }
}

fn seal_one_capsule(
    cryptor: &dyn EnvelopeCryptor,
    callset_id: CallsetId,
    subject: GlobalSubjectId,
    raw: Vec<u8>,
) -> Result<(CallsetId, Vec<u8>), CoreError> {
    if cryptor.is_shredded(subject) {
        return Err(CoreError::CryptoShredded(subject));
    }
    let already_warp_enc =
        raw.starts_with(&MAGIC_WARP_V1) && raw.get(10).is_some_and(|f| f & 0x04 != 0);
    if already_warp_enc || raw.starts_with(&MAGIC_WARPENC_V1) {
        return Ok((callset_id, raw));
    }
    let sealed = cryptor.encrypt_with_aad(subject, &raw, &callset_id.0.to_le_bytes())?;
    Ok((callset_id, sealed))
}

fn derive_stripe_window_facts_parallel(
    submissions: Vec<CallsetSubmission>,
    min_dp: u32,
) -> Result<(BTreeMap<WindowId, Vec<Fact>>, u64), CoreError> {
    use rayon::prelude::*;
    submissions
        .into_par_iter()
        .try_fold(
            || (BTreeMap::<WindowId, Vec<Fact>>::new(), 0_u64),
            |(mut by_win, mut count), sub| -> Result<_, CoreError> {
                let sub_facts = derive_callset_facts(&sub, min_dp)?;
                drop(sub);
                count = count.saturating_add(len_u64(sub_facts.len(), "bulk derived fact count")?);
                for (window, fact) in sub_facts {
                    by_win.entry(window).or_default().push(fact);
                }
                Ok((by_win, count))
            },
        )
        .try_reduce(
            || (BTreeMap::<WindowId, Vec<Fact>>::new(), 0_u64),
            |(mut lhs, lhs_count), (rhs, rhs_count)| {
                for (window, mut rhs_vec) in rhs {
                    let entry = lhs.entry(window).or_default();
                    if entry.len() < rhs_vec.len() {
                        std::mem::swap(entry, &mut rhs_vec);
                    }
                    entry.extend(rhs_vec);
                }
                Ok((lhs, lhs_count.saturating_add(rhs_count)))
            },
        )
}

fn prepare_tile_upload_tasks(
    compacted_results: Vec<(StripeCompactionResult, u64)>,
) -> Result<(Vec<StagedStripeCompaction>, Vec<TileUploadTask>), CoreError> {
    let mut staged = Vec::with_capacity(compacted_results.len());
    let mut tasks = Vec::new();

    for (stripe_idx, (res, folded_lsn)) in compacted_results.into_iter().enumerate() {
        let stripe = res.stripe;
        let generation = res.generation;
        staged.push(StagedStripeCompaction {
            stripe,
            generation,
            folded_lsn,
            purged_vector: res.vector,
            uploaded_tiles: Vec::new(),
            removed_windows: res.removed_windows,
        });
        for (window, encoded) in res.tiles {
            let state_ref =
                stream::build_tile_state_ref(window, stripe, generation, folded_lsn, &encoded)?;
            tasks.push(TileUploadTask {
                stripe_idx,
                window,
                state_ref,
                wtl_bytes: Bytes::from(encoded.wtl_bytes),
                aux_col_bytes: encoded.aux_col_bytes,
                aux_data: encoded.aux_data,
            });
        }
    }
    Ok((staged, tasks))
}

async fn upload_tiles_concurrent(
    store: &Arc<dyn ObjectStore>,
    tasks: Vec<TileUploadTask>,
) -> Result<Vec<TileUploadResult>, CoreError> {
    let mut results = Vec::with_capacity(tasks.len());
    let mut join_set: JoinSet<Result<TileUploadResult, CoreError>> = JoinSet::new();

    for task in tasks {
        while join_set.len() >= MAX_CONCURRENT_TILE_UPLOADS {
            collect_one_upload(&mut join_set, &mut results).await?;
        }
        let store_ref = Arc::clone(store);
        join_set.spawn(async move {
            put_create_shared_bytes(
                &store_ref,
                &task.state_ref.object_key,
                task.wtl_bytes.clone(),
            )
            .await?;
            if let (Some(k), Some(b)) = (&task.state_ref.aux_column_key, task.aux_col_bytes) {
                put_create_bytes(&store_ref, k, b).await?;
            }
            Ok(TileUploadResult {
                stripe_idx: task.stripe_idx,
                window: task.window,
                state_ref: task.state_ref,
                wtl_bytes: task.wtl_bytes,
                aux_data: task.aux_data,
            })
        });
    }
    while !join_set.is_empty() {
        collect_one_upload(&mut join_set, &mut results).await?;
    }
    Ok(results)
}

async fn collect_one_upload<T: 'static>(
    join_set: &mut JoinSet<Result<T, CoreError>>,
    results: &mut Vec<T>,
) -> Result<(), CoreError> {
    let Some(joined) = join_set.join_next().await else {
        return Ok(());
    };
    match joined {
        Ok(Ok(res)) => {
            results.push(res);
            Ok(())
        }
        Ok(Err(err)) => {
            join_set.abort_all();
            Err(err)
        }
        Err(join_err) => {
            join_set.abort_all();
            Err(CoreError::Storage(format!(
                "super-tile upload task failed: {join_err}"
            )))
        }
    }
}

async fn put_create_shared_bytes(
    store: &Arc<dyn ObjectStore>,
    key: &str,
    bytes: Bytes,
) -> Result<(), CoreError> {
    match store
        .put_opts(
            &Path::from(key),
            PutPayload::from(bytes),
            PutOptions::from(PutMode::Create),
        )
        .await
    {
        Ok(_) => Ok(()),
        Err(object_store::Error::AlreadyExists { .. }) => Err(CoreError::CasConflict {
            expected: 0,
            actual: 1,
        }),
        Err(e) => Err(store_err(&e)),
    }
}
