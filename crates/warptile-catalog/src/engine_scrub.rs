//! Direct in-place `.wtl` GDPR subject scrub fast path on [`WarptileEngine`].
//!
//! When a stripe is already compacted (zero pending data deltas in `ShardedMemWal`),
//! [`shred_and_scrub_stripe_inplace`] downloads the stripe's `.wtl` (and optional `.wtl.col`)
//! objects concurrently, scrubs the shredded subject directly in parallel via `rayon` using
//! [`SuperTile::scrub_subjects`] and [`TileAuxData::scrub_subjects`], uploads the rewritten
//! objects via `PutMode::Create`, invalidates stale cache entries, and commits an atomic MVCC CAS
//! manifest snapshot — avoiding full `Fact` re-extraction and `BTreeMap` compaction overhead.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{AlleleUid, CoreError, LocalSubjectId, SubjectStripeId};
use warptile_stripe::{BoundaryIndex, SuperTile, dequantize_gq, quantize_gq};

use crate::engine::WarptileEngine;
use crate::engine_commit::StagedStripeCompaction;
use crate::engine_rewrite::{NewTile, StoredWindow, rewrite_windows};
use crate::manifest::StripeStateRef;
use crate::memwal::{CATALOG_WINDOW, WalRecord};
use crate::tile_codec::TileAuxData;
use crate::window_summary_carry::{Listed, ScrubbedStripe};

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
            WalRecord::RegisterCallset(_)
                | WalRecord::AttachCapsule(_)
                | WalRecord::RetireCallset { .. }
                | WalRecord::UseCallset { .. }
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
/// every compacted `.wtl` and `.wtl.col` object of `stripe`, a few windows at a time,
/// commits an atomic MVCC CAS snapshot, invalidates stale cache entries, and returns all pruned
/// [`AlleleUid`]s.
///
/// # Errors
/// Returns storage, `.wtl` / `.wtl.col` codec, or manifest CAS commit errors.
pub(crate) async fn shred_and_scrub_stripe_inplace(
    engine: &mut WarptileEngine,
    stripe: SubjectStripeId,
    shredded_local: LocalSubjectId,
    listed: Option<Listed<'_>>,
) -> Result<Vec<AlleleUid>, CoreError> {
    let (purged_vector, shred_bm) = prepare_scrub_vector(engine, stripe, shredded_local)?;
    let generation = engine.partitions.generation(stripe).checked_add(1);
    let generation = generation.ok_or(CoreError::IntegerOverflow {
        context: "scrub compaction generation",
    })?;
    let folded_lsn = engine
        .wal
        .last_lsn()
        .max(engine.partitions.folded_lsn(stripe));
    let skip_aux = !engine.storage_profile().has_aux_column();

    let windows = engine.stored_windows_of(stripe);
    let old: Vec<StripeStateRef> = windows.iter().filter_map(|w| w.1.clone()).collect();
    let scrub = move |stored: StoredWindow, _| {
        scrub_window(stored, stripe, generation, &shred_bm, skip_aux).map(Some)
    };
    let tiles = (stripe, generation, folded_lsn);
    let done = rewrite_windows(engine.packing(), windows, tiles, scrub).await?;

    let mut pruned: BTreeSet<AlleleUid> = BTreeSet::new();
    let mut staged = StagedStripeCompaction {
        stripe,
        generation,
        folded_lsn,
        purged_vector,
        uploaded_tiles: Vec::new(),
        removed_windows: Vec::new(),
        summaries: Vec::new(),
    };
    for window in done {
        pruned.extend(window.info);
        match window.state_ref {
            Some(state) => staged.uploaded_tiles.push((window.window, state)),
            None => staged.removed_windows.push(window.window),
        }
    }
    if let Some(listed) = listed {
        let scrubbed = ScrubbedStripe {
            stripe,
            vector: &staged.purged_vector,
            tiles: &staged.uploaded_tiles,
            pruned: &pruned,
        };
        staged.summaries = engine.carry_window_summaries(&scrubbed, listed).await?;
    }
    engine.flush_with_compactions(&[staged], None).await?;
    for tile in &old {
        engine.tile_cache.invalidate_tile(tile);
    }
    Ok(pruned.into_iter().collect())
}

pub(crate) fn tile_is_empty(tile: &SuperTile, aux: Option<&TileAuxData>) -> bool {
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
            && sec.star_ploidy.is_empty()
            && sec.witnesses.is_empty()
            && sec.targeted.is_empty()
            && sec.heteroplasmy.is_empty()
            && sec.spanning_deletions.is_empty()
    })
}

/// Re-adds alleles that surviving witnesses still need and drops boundary surrogates whose allele
/// no surviving fact refers to (it may have been carried only by the shredded subject).
fn rebuild_scrubbed_tile(
    tile: SuperTile,
    star_origins: &BTreeSet<AlleleUid>,
    pruned_alleles: &mut Vec<AlleleUid>,
) -> Result<SuperTile, CoreError> {
    let mut missing: BTreeMap<AlleleUid, u32> = BTreeMap::new();
    for sec in tile.sections() {
        for w in &sec.witnesses {
            if tile.allele_index(&w.witness.allele_uid).is_none() {
                missing.insert(w.witness.allele_uid, w.witness.pos_0based);
            }
        }
    }
    let surrogates: Vec<_> = tile
        .boundary()
        .surrogates()
        .iter()
        .filter(|s| {
            tile.allele_index(&s.allele_uid).is_some()
                || missing.contains_key(&s.allele_uid)
                || star_origins.contains(&s.allele_uid)
        })
        .copied()
        .collect();
    if missing.is_empty() && surrogates.len() == tile.boundary().len() {
        return Ok(tile);
    }
    let mut builder = warptile_stripe::SuperTileBuilder::new(tile.id());
    if !surrogates.is_empty() {
        builder.set_boundary(BoundaryIndex::build(tile.id().window, surrogates)?)?;
    }
    for allele in tile.alleles() {
        builder.add_allele(allele.uid, allele.pos_0based)?;
    }
    for (&uid, &pos) in &missing {
        builder.add_allele(uid, pos)?;
    }
    for sec in tile.sections() {
        builder.add_section(sec.clone(), &warptile_core::AssayScope::FullGenome)?;
    }
    for som in tile.somatic() {
        builder.add_somatic(som.clone())?;
    }
    pruned_alleles.retain(|uid| !missing.contains_key(uid));
    builder.build()
}

/// Removes the subjects of `people` from a tile and its sidecar. Also returns the alleles that
/// nobody else has.
pub(crate) fn without_people(
    mut tile: SuperTile,
    mut aux: Option<TileAuxData>,
    people: &Bitmap,
) -> Result<(SuperTile, Option<TileAuxData>, Vec<AlleleUid>), CoreError> {
    let mut report = tile.scrub_subjects(people)?;
    if let Some(aux) = &mut aux {
        aux.scrub_subjects(people);
        // The sidecar names the deletion behind every remaining `*`, so the index can be exact.
        let origins: BTreeSet<AlleleUid> = aux.star_facts.iter().map(|s| s.origin_allele).collect();
        let alleles: BTreeSet<AlleleUid> = tile.alleles().iter().map(|a| a.uid).collect();
        tile.retain_boundary(|s| {
            alleles.contains(&s.allele_uid) || origins.contains(&s.allele_uid)
        })?;
    }
    keep_gq_in_tile(&mut tile, aux.as_mut());
    let star_origins = aux
        .iter()
        .flat_map(|aux| aux.star_facts.iter().map(|s| s.origin_allele))
        .collect();
    let tile = rebuild_scrubbed_tile(tile, &star_origins, &mut report.pruned_alleles)?;
    Ok((tile, aux, report.pruned_alleles))
}

/// Moves the qualities of the sites that are no longer common from the sidecar to the tile, where
/// queries look for them.
fn keep_gq_in_tile(tile: &mut SuperTile, aux: Option<&mut TileAuxData>) {
    let Some(aux) = aux else {
        tile.fill_rare_gq(|_, _, _| 0);
        return;
    };
    tile.fill_rare_gq(|modality, uid, local| {
        let exact = aux.get_exact_call_attr(modality, uid, local);
        exact.map_or(0, |(gq, _)| gq)
    });
    for section in tile.sections() {
        for site in section.sites.iter().filter(|s| !s.gq_bins().is_empty()) {
            let index = usize::try_from(site.allele_idx()).ok();
            let Some(allele) = index.and_then(|i| tile.alleles().get(i)) else {
                continue;
            };
            let key = (section.modality, allele.uid);
            if let Some(exact) = aux.exact_call_attrs.get_mut(&key) {
                exact.retain(|&(local, gq, hom)| {
                    dequantize_gq(quantize_gq(gq)) != gq
                        || hom != site.hom_alt().contains(u32::from(local))
                });
                if exact.is_empty() {
                    aux.exact_call_attrs.remove(&key);
                }
            }
        }
    }
}

/// Returns the tile without the subjects of `shred_bm`, and the alleles that nobody else has.
fn scrub_window(
    stored: StoredWindow,
    stripe: SubjectStripeId,
    generation: u64,
    shred_bm: &Bitmap,
    skip_aux: bool,
) -> Result<(Option<NewTile>, Vec<AlleleUid>), CoreError> {
    let window = stored.window;
    let Some((raw_wtl, raw_aux)) = stored.one_tile(stripe, generation)? else {
        return Ok((None, Vec::new()));
    };
    let tile = SuperTile::decode_for_rewrite(&raw_wtl)?;
    let aux = raw_aux.filter(|_| !skip_aux);
    let aux = aux.map(|raw| TileAuxData::decode_from_detached_column(&raw));
    let (tile, aux, pruned) = without_people(tile, aux.transpose()?, shred_bm)?;
    let aux = aux.filter(|aux| !aux.is_empty());
    if tile_is_empty(&tile, aux.as_ref()) {
        return Ok((None, pruned));
    }
    let aux_col_bytes = aux
        .as_ref()
        .map(|aux| aux.encode_as_detached_column(window, stripe, generation))
        .transpose()?;
    let tile = NewTile {
        wtl_bytes: tile.encode_wire()?,
        aux_col_bytes,
        aux_needed_for_an: aux.is_some_and(|aux| aux.needs_aux_for_an()),
    };
    Ok((Some(tile), pruned))
}
