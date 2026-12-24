//! Direct in-place `.wtl` GDPR subject scrub fast path on [`WarptileEngine`].
//!
//! When a stripe is already compacted (zero pending data deltas in `ShardedMemWal`),
//! [`shred_and_scrub_stripe_inplace`] downloads the stripe's `.wtl` (and optional `.wtl.col`)
//! objects concurrently, scrubs the shredded subject directly in parallel via `rayon` using
//! [`SuperTile::scrub_subjects`] and [`TileAuxData::scrub_subjects`], uploads the rewritten
//! objects via `PutMode::Create`, invalidates stale cache entries, and commits an atomic MVCC CAS
//! manifest snapshot — avoiding full `Fact` re-extraction and `BTreeMap` compaction overhead.

use std::collections::BTreeSet;
use std::sync::Arc;

use bytes::Bytes;
use croaring::Bitmap;
use object_store::path::Path;
use object_store::{ObjectStore, PutMode, PutOptions, PutPayload};
use serde::{Deserialize, Serialize};
use tokio::task::JoinSet;
use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, LocalSubjectId, SubjectStripeId, WindowId,
};
use warptile_stripe::SuperTile;

use crate::compactor::CompactionOptions;
use crate::engine::{DATA_PREFIX, WarptileEngine, fetch};
use crate::engine_commit::StagedStripeCompaction;
use crate::frame::{fresh_object_uid, len_u64, put_create_bytes, store_err};
use crate::manifest::StripeStateRef;
use crate::memwal::{CATALOG_WINDOW, WalRecord};
use crate::tile_codec::{TileAuxData, fresh_wtl_object_key};

/// Maximum concurrent object-store `.wtl` / `.wtl.col` reads or writes during in-place scrub.
const MAX_CONCURRENT_TILE_UPLOADS: usize = 16;
/// Bounded window wave size (`2` windows loaded, scrubbed, and uploaded at a time) to cap RAM.
const SCRUB_WAVE_WINDOW_CHUNK: usize = 2;

/// Detailed GDPR crypto-shred + scrub + GC report returned by
/// [`WarptileEngine::shred_and_scrub_subject_detailed`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ShredScrubReport {
    /// `true` if `subject` was newly shredded; `false` if already shredded.
    pub newly_shredded: bool,
    /// Alleles completely pruned from the stripe because `subject` was their sole carrier.
    pub pruned_alleles: Vec<AlleleUid>,
    /// Number of superseded unreferenced objects deleted by the integrated GC pass.
    pub gc_deleted_objects: u64,
}

struct LoadedWindowTile {
    window: WindowId,
    old_object_key: String,
    raw_wtl: Bytes,
    raw_aux: Option<Bytes>,
}

struct PendingUploadItem {
    window: WindowId,
    old_object_key: String,
    state_ref: StripeStateRef,
    wtl_bytes: Bytes,
    aux_col_bytes: Option<Vec<u8>>,
}

struct UpdatedScrubWindow {
    upload: PendingUploadItem,
    pruned_alleles: Vec<AlleleUid>,
}

enum ScrubbedWindow {
    Removed {
        window: WindowId,
        old_object_key: String,
        pruned_alleles: Vec<AlleleUid>,
    },
    Updated(Box<UpdatedScrubWindow>),
}

struct UploadedScrubTile {
    window: WindowId,
    old_object_key: String,
    state_ref: StripeStateRef,
}

/// Returns `true` when `stripe` has a registered MVCC vector and no pending data/callset deltas
/// in `ShardedMemWal`, making direct in-place `.wtl` scrubbing semantics-equivalent to full
/// stripe compaction.
pub(crate) fn can_scrub_stripe_inplace(engine: &WarptileEngine, stripe: SubjectStripeId) -> bool {
    if !engine.vectors.contains_key(&stripe) {
        return false;
    }
    let view = engine.wal.view();
    if !view.windows_of_stripe(stripe).is_empty() {
        return false;
    }
    !view.entries(CATALOG_WINDOW, stripe).any(|e| {
        matches!(
            e.record,
            WalRecord::RegisterCallset(_) | WalRecord::RetireCallset { .. }
        )
    })
}

fn prepare_scrub_vector(
    engine: &WarptileEngine,
    stripe: SubjectStripeId,
    shredded_local: LocalSubjectId,
) -> Result<(crate::deletion_vectors::StripeMvccVector, Bitmap), CoreError> {
    let mut purged_vector = engine
        .vectors
        .get(&stripe)
        .cloned()
        .ok_or_else(|| CoreError::NotFound(format!("stripe vector {}", stripe.0)))?;
    let mut shred_bm = purged_vector.purge_tombstones();
    let local_raw = u32::from(shredded_local.0);
    shred_bm.add(local_raw);
    purged_vector.registered_subjects.remove(local_raw);
    for plane in &mut purged_vector.active_by_modality {
        plane.remove(local_raw);
    }
    purged_vector.total_registered_slots = purged_vector.registered_subjects.cardinality();
    Ok((purged_vector, shred_bm))
}

/// Scrubs `shredded_local` (plus any previously tombstoned subjects in `stripe`) directly from
/// every compacted `.wtl` and `.wtl.col` object of `stripe` in bounded 2-window streaming waves
/// (load 2 -> scrub & re-encode 2 in parallel -> upload 2 -> drop decoded tiles and `aux_data`),
/// commits an atomic MVCC CAS snapshot, invalidates stale cache entries, and returns all pruned
/// [`AlleleUid`]s.
///
/// # Errors
/// Returns storage, `.wtl` / `.wtl.col` codec, or manifest CAS commit errors.
pub(crate) async fn shred_and_scrub_stripe_inplace(
    engine: &mut WarptileEngine,
    stripe: SubjectStripeId,
    shredded_local: LocalSubjectId,
) -> Result<Vec<AlleleUid>, CoreError> {
    let (purged_vector, shred_bm) = prepare_scrub_vector(engine, stripe, shredded_local)?;
    let generation =
        engine
            .partitions
            .generation(stripe)
            .checked_add(1)
            .ok_or(CoreError::IntegerOverflow {
                context: "scrub compaction generation",
            })?;
    let folded_lsn = engine
        .wal
        .last_lsn()
        .max(engine.partitions.folded_lsn(stripe));
    let skip_aux = !engine.storage_profile().has_aux_column();

    let mut window_refs: Vec<(WindowId, StripeStateRef)> = engine
        .partitions
        .compacted_windows_of_stripe(stripe)
        .into_iter()
        .filter_map(|w| {
            engine
                .partitions
                .tile_stripe_ref(w, stripe)
                .cloned()
                .map(|sref| (w, sref))
        })
        .collect();

    let mut pruned_set: BTreeSet<AlleleUid> = BTreeSet::new();
    let mut removed_windows: Vec<WindowId> = Vec::new();
    let mut old_keys_to_invalidate: Vec<String> = Vec::new();
    let mut uploaded_refs: Vec<(WindowId, StripeStateRef)> = Vec::new();

    while !window_refs.is_empty() {
        let split_at = window_refs.len().min(SCRUB_WAVE_WINDOW_CHUNK);
        let wave_refs: Vec<(WindowId, StripeStateRef)> = window_refs.drain(..split_at).collect();
        let loaded = load_stripe_tiles_concurrent(&engine.store, wave_refs).await?;
        let scrubbed = scrub_loaded_tiles_parallel(
            loaded, stripe, generation, folded_lsn, &shred_bm, skip_aux,
        )?;

        let mut wave_uploads: Vec<PendingUploadItem> = Vec::with_capacity(scrubbed.len());
        for item in scrubbed {
            match item {
                ScrubbedWindow::Removed {
                    window,
                    old_object_key,
                    pruned_alleles,
                } => {
                    pruned_set.extend(pruned_alleles);
                    removed_windows.push(window);
                    old_keys_to_invalidate.push(old_object_key);
                }
                ScrubbedWindow::Updated(upd) => {
                    pruned_set.extend(upd.pruned_alleles);
                    wave_uploads.push(upd.upload);
                }
            }
        }

        let wave_uploaded = upload_scrubbed_tiles_concurrent(&engine.store, wave_uploads).await?;
        for done in wave_uploaded {
            old_keys_to_invalidate.push(done.old_object_key);
            uploaded_refs.push((done.window, done.state_ref));
        }
    }

    uploaded_refs.sort_by_key(|&(w, _)| w);
    removed_windows.sort_unstable();

    let staged = StagedStripeCompaction {
        stripe,
        generation,
        folded_lsn,
        purged_vector,
        uploaded_tiles: uploaded_refs,
        removed_windows,
    };
    engine.flush_with_compactions(&[staged]).await?;

    for old_key in old_keys_to_invalidate {
        engine.tile_cache.invalidate(&old_key);
    }

    Ok(pruned_set.into_iter().collect())
}

impl WarptileEngine {
    pub(crate) async fn shred_and_scrub_subject_impl(
        &mut self,
        subject: GlobalSubjectId,
    ) -> Result<ShredScrubReport, CoreError> {
        let newly_shredded = self.shred_subject(subject)?;
        let stripe = subject.stripe_id()?;
        let local = subject.local_id();
        let pruned_alleles = if can_scrub_stripe_inplace(self, stripe) {
            shred_and_scrub_stripe_inplace(self, stripe, local).await?
        } else if self.vectors.contains_key(&stripe) {
            let _ = self
                .compact_stripe(stripe, CompactionOptions { force: true })
                .await?;
            Vec::new()
        } else {
            self.flush().await?;
            Vec::new()
        };
        let gc_deleted_objects = self.gc_unreferenced_objects().await?;
        Ok(ShredScrubReport {
            newly_shredded,
            pruned_alleles,
            gc_deleted_objects,
        })
    }

    /// Executes [`Self::shred_subject`], immediately scrubs `subject` from its stripe's `.wtl`
    /// Super-Tiles (using bounded 2-window in-place scrubbing when no pending WAL deltas exist,
    /// or full stripe compaction otherwise), commits a clean manifest snapshot, runs
    /// [`Self::gc_unreferenced_objects`], and returns a [`ShredScrubReport`] including the exact
    /// `gc_deleted_objects` count (avoiding a redundant second GC scan by callers).
    ///
    /// # Errors
    /// Propagates shred, scrub/compaction, manifest commit, or GC errors.
    pub async fn shred_and_scrub_subject_detailed(
        &mut self,
        subject: GlobalSubjectId,
    ) -> Result<ShredScrubReport, CoreError> {
        self.shred_and_scrub_subject_impl(subject).await
    }

    /// Executes [`Self::shred_subject`], immediately scrubs `subject` from its stripe's `.wtl`
    /// Super-Tiles (using the direct in-place `.wtl` scrubber when no pending WAL deltas exist,
    /// or full stripe compaction otherwise), commits a clean manifest snapshot, runs
    /// [`Self::gc_unreferenced_objects`], and returns `(newly_shredded, pruned_alleles)`.
    ///
    /// # Errors
    /// Propagates shred, scrub/compaction, manifest commit, or GC errors.
    pub async fn shred_and_scrub_subject_with_report(
        &mut self,
        subject: GlobalSubjectId,
    ) -> Result<(bool, Vec<AlleleUid>), CoreError> {
        let report = self.shred_and_scrub_subject_impl(subject).await?;
        Ok((report.newly_shredded, report.pruned_alleles))
    }
}

fn tile_is_empty(tile: &SuperTile, aux: Option<&TileAuxData>) -> bool {
    if aux.is_some_and(|a| !a.is_empty())
        || !tile.alleles().is_empty()
        || !tile.somatic().is_empty()
    {
        return false;
    }
    tile.sections().all(|sec| {
        sec.callability.active().is_empty()
            && sec.sites.is_empty()
            && sec.stars.is_empty()
            && sec.ploidy.is_empty()
            && sec.witnesses.is_empty()
            && sec.targeted.is_empty()
            && sec.heteroplasmy.is_empty()
            && sec.spanning_deletions.is_empty()
    })
}

fn restore_surviving_witness_alleles(
    tile: SuperTile,
    pruned_alleles: &mut Vec<AlleleUid>,
) -> Result<SuperTile, CoreError> {
    let mut missing: Vec<(AlleleUid, u32)> = Vec::new();
    for sec in tile.sections() {
        for w in &sec.witnesses {
            if tile.allele_index(&w.witness.allele_uid).is_none() {
                missing.push((w.witness.allele_uid, w.witness.pos_0based));
            }
        }
    }
    if missing.is_empty() {
        return Ok(tile);
    }
    let mut builder = warptile_stripe::SuperTileBuilder::new(tile.id());
    if !tile.boundary().is_empty() {
        builder.set_boundary(tile.boundary().clone())?;
    }
    for allele in tile.alleles() {
        builder.add_allele(allele.uid, allele.pos_0based)?;
    }
    let mut restored_set: BTreeSet<AlleleUid> = BTreeSet::new();
    for (uid, pos) in missing {
        builder.add_allele(uid, pos)?;
        restored_set.insert(uid);
    }
    for sec in tile.sections() {
        builder.add_section(sec.clone(), &warptile_core::AssayScope::FullGenome)?;
    }
    for som in tile.somatic() {
        builder.add_somatic(som.clone())?;
    }
    pruned_alleles.retain(|uid| !restored_set.contains(uid));
    builder.build()
}

fn scrub_one_loaded_tile(
    loaded: LoadedWindowTile,
    stripe: SubjectStripeId,
    generation: u64,
    folded_lsn: u64,
    shred_bm: &Bitmap,
    skip_aux: bool,
) -> Result<ScrubbedWindow, CoreError> {
    let mut tile = SuperTile::decode_wire(&loaded.raw_wtl)?;
    drop(loaded.raw_wtl);
    let mut report = tile.scrub_subjects(shred_bm)?;
    tile = restore_surviving_witness_alleles(tile, &mut report.pruned_alleles)?;

    let scrubbed_aux = match loaded.raw_aux {
        Some(raw) if !skip_aux => {
            let mut aux = TileAuxData::decode_from_detached_column(&raw)?;
            drop(raw);
            aux.scrub_subjects(shred_bm);
            // The sidecar names the deletion behind every remaining `*`, so the index can be exact.
            let origins: BTreeSet<AlleleUid> =
                aux.star_facts.iter().map(|s| s.origin_allele).collect();
            let alleles: BTreeSet<AlleleUid> = tile.alleles().iter().map(|a| a.uid).collect();
            tile.retain_boundary(|s| {
                alleles.contains(&s.allele_uid) || origins.contains(&s.allele_uid)
            })?;
            (!aux.is_empty()).then_some(aux)
        }
        _ => None,
    };

    if tile_is_empty(&tile, scrubbed_aux.as_ref()) {
        return Ok(ScrubbedWindow::Removed {
            window: loaded.window,
            old_object_key: loaded.old_object_key,
            pruned_alleles: report.pruned_alleles,
        });
    }

    let wtl_vec = tile.encode_wire()?;
    drop(tile);
    let byte_len = len_u64(wtl_vec.len(), ".wtl Super-Tile length")?;
    let object_key = fresh_wtl_object_key(DATA_PREFIX, loaded.window, stripe, generation)?;

    let (aux_column_key, aux_col_bytes, aux_needed_for_an) = match scrubbed_aux {
        Some(aux) => {
            let col_bytes = aux.encode_as_detached_column(loaded.window, stripe, generation)?;
            let needed = aux.needs_aux_for_an();
            drop(aux);
            let uid = fresh_object_uid()?;
            let key = format!(
                "{DATA_PREFIX}/tiles/c{:05}_w{:010}_g{:010}/s{:010}_gen{generation:010}_{uid}.wtl.col",
                loaded.window.contig.0,
                loaded.window.window_idx,
                stripe.stripe_group(),
                stripe.0
            );
            (Some(key), Some(col_bytes), Some(needed))
        }
        None => (None, None, Some(false)),
    };

    Ok(ScrubbedWindow::Updated(Box::new(UpdatedScrubWindow {
        upload: PendingUploadItem {
            window: loaded.window,
            old_object_key: loaded.old_object_key,
            state_ref: StripeStateRef {
                stripe,
                object_key,
                aux_column_key,
                generation,
                folded_lsn,
                byte_len,
                aux_needed_for_an,
            },
            wtl_bytes: Bytes::from(wtl_vec),
            aux_col_bytes,
        },
        pruned_alleles: report.pruned_alleles,
    })))
}

fn scrub_loaded_tiles_parallel(
    loaded: Vec<LoadedWindowTile>,
    stripe: SubjectStripeId,
    generation: u64,
    folded_lsn: u64,
    shred_bm: &Bitmap,
    skip_aux: bool,
) -> Result<Vec<ScrubbedWindow>, CoreError> {
    if loaded.len() <= 1 {
        loaded
            .into_iter()
            .map(|item| {
                scrub_one_loaded_tile(item, stripe, generation, folded_lsn, shred_bm, skip_aux)
            })
            .collect()
    } else {
        use rayon::prelude::*;
        loaded
            .into_par_iter()
            .map(|item| {
                scrub_one_loaded_tile(item, stripe, generation, folded_lsn, shred_bm, skip_aux)
            })
            .collect()
    }
}

async fn load_stripe_tiles_concurrent(
    store: &Arc<dyn ObjectStore>,
    refs: Vec<(WindowId, StripeStateRef)>,
) -> Result<Vec<LoadedWindowTile>, CoreError> {
    let mut out = Vec::with_capacity(refs.len());
    let mut join_set: JoinSet<Result<LoadedWindowTile, CoreError>> = JoinSet::new();

    for (window, sref) in refs {
        while join_set.len() >= MAX_CONCURRENT_TILE_UPLOADS {
            collect_one_load(&mut join_set, &mut out).await?;
        }
        let store_ref = Arc::clone(store);
        join_set.spawn(async move {
            let raw_wtl = fetch(&store_ref, &sref.object_key).await?;
            let raw_aux = match sref.aux_column_key {
                Some(aux_key) => Some(fetch(&store_ref, &aux_key).await?),
                None => None,
            };
            Ok(LoadedWindowTile {
                window,
                old_object_key: sref.object_key,
                raw_wtl,
                raw_aux,
            })
        });
    }
    while !join_set.is_empty() {
        collect_one_load(&mut join_set, &mut out).await?;
    }
    Ok(out)
}

async fn collect_one_load(
    join_set: &mut JoinSet<Result<LoadedWindowTile, CoreError>>,
    out: &mut Vec<LoadedWindowTile>,
) -> Result<(), CoreError> {
    let Some(joined) = join_set.join_next().await else {
        return Ok(());
    };
    match joined {
        Ok(Ok(tile)) => {
            out.push(tile);
            Ok(())
        }
        Ok(Err(err)) => {
            join_set.abort_all();
            Err(err)
        }
        Err(join_err) => {
            join_set.abort_all();
            Err(CoreError::Storage(format!(
                "scrub tile load task failed: {join_err}"
            )))
        }
    }
}

async fn upload_scrubbed_tiles_concurrent(
    store: &Arc<dyn ObjectStore>,
    items: Vec<PendingUploadItem>,
) -> Result<Vec<UploadedScrubTile>, CoreError> {
    let mut out = Vec::with_capacity(items.len());
    let mut join_set: JoinSet<Result<UploadedScrubTile, CoreError>> = JoinSet::new();

    for item in items {
        while join_set.len() >= MAX_CONCURRENT_TILE_UPLOADS {
            collect_one_upload(&mut join_set, &mut out).await?;
        }
        let store_ref = Arc::clone(store);
        join_set.spawn(async move {
            put_create_shared_bytes(&store_ref, &item.state_ref.object_key, item.wtl_bytes).await?;
            if let (Some(aux_key), Some(aux_bytes)) =
                (&item.state_ref.aux_column_key, item.aux_col_bytes)
            {
                put_create_bytes(&store_ref, aux_key, aux_bytes).await?;
            }
            Ok(UploadedScrubTile {
                window: item.window,
                old_object_key: item.old_object_key,
                state_ref: item.state_ref,
            })
        });
    }
    while !join_set.is_empty() {
        collect_one_upload(&mut join_set, &mut out).await?;
    }
    Ok(out)
}

async fn collect_one_upload(
    join_set: &mut JoinSet<Result<UploadedScrubTile, CoreError>>,
    out: &mut Vec<UploadedScrubTile>,
) -> Result<(), CoreError> {
    let Some(joined) = join_set.join_next().await else {
        return Ok(());
    };
    match joined {
        Ok(Ok(tile)) => {
            out.push(tile);
            Ok(())
        }
        Ok(Err(err)) => {
            join_set.abort_all();
            Err(err)
        }
        Err(join_err) => {
            join_set.abort_all();
            Err(CoreError::Storage(format!(
                "scrub tile upload task failed: {join_err}"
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
