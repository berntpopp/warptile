//! Forgetting alleles that nobody carries any more, for stores without `.warp` capsules.
//!
//! A file can say about an allele that a subject has no call on its record although the position is
//! called ([`OwnFact`](crate::facts::OwnFact)). In a file with several samples that record may exist
//! only because of a carrier who was erased. In profiles with capsules it is part of the subject's own
//! capsule. Without them nothing else in the store names the allele, so the call goes with the last
//! carrier, and the allele is then answered like one that no file has: by the call at its position.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use warptile_core::{AlleleUid, ConsequenceSet, CoreError, SubjectStripeId, WindowId};
use warptile_stripe::SuperTile;

use crate::compactor::CompactionOptions;
use crate::engine::WarptileEngine;
use crate::engine_commit::StagedStripeCompaction;
use crate::engine_rewrite::{NewTile, StoredWindow, TileBytes, rewrite_windows};
use crate::engine_scrub::can_scrub_stripe_inplace;
use crate::facts::allele_linear_locus;
use crate::manifest::StripeStateRef;
use crate::memwal::WalRecord;
use crate::tile_codec::TileAuxData;

impl WarptileEngine {
    /// Removes the calls on the records of those of `alleles` that no live callset carries, from the
    /// tiles and the log of every stripe. Returns whether there were any. Capsules are not changed.
    /// Safe to repeat after an error.
    ///
    /// # Errors
    /// Returns storage, decoding, or commit errors.
    pub async fn forget_alleles(
        &mut self,
        alleles: &BTreeSet<AlleleUid>,
    ) -> Result<bool, CoreError> {
        let candidates: Vec<AlleleUid> = alleles.iter().copied().collect();
        let live = self.alleles_with_live_calls(&candidates, None)?;
        let gone = candidates.into_iter().filter(|uid| !live.contains(uid));
        let mut by_window: BTreeMap<WindowId, BTreeSet<AlleleUid>> = BTreeMap::new();
        for uid in gone {
            if let Some((contig, pos, _)) = allele_linear_locus(&uid) {
                let window = WindowId::from_linear_pos(contig, pos).0;
                by_window.entry(window).or_default().insert(uid);
            }
        }
        let mut found = false;
        let stripes: Vec<SubjectStripeId> = self.vectors.keys().copied().collect();
        for stripe in stripes {
            found |= self.forget_in_stripe(stripe, &by_window).await?;
        }
        Ok(found)
    }

    async fn forget_in_stripe(
        &mut self,
        stripe: SubjectStripeId,
        by_window: &BTreeMap<WindowId, BTreeSet<AlleleUid>>,
    ) -> Result<bool, CoreError> {
        let in_log = {
            let view = self.wal.view();
            by_window.iter().any(|(window, gone)| {
                view.entries(*window, stripe).any(|e| {
                    matches!(&e.record, WalRecord::OwnCallDelta { fact, .. }
                        if gone.contains(&fact.allele_uid))
                })
            })
        };
        if !in_log && self.tiles_with_own_calls(stripe, by_window)?.is_empty() {
            return Ok(false);
        }
        if !can_scrub_stripe_inplace(self, stripe) {
            let force = CompactionOptions { force: true };
            self.compact_stripe(stripe, force).await?;
        }
        let affected = self.tiles_with_own_calls(stripe, by_window)?;
        if affected.is_empty() {
            return Ok(true);
        }
        let mut windows = self.stored_windows_of(stripe);
        windows.retain(|(window, _)| affected.contains(window));
        let old: Vec<StripeStateRef> = windows.iter().filter_map(|w| w.1.clone()).collect();
        let generation = self.partitions.generation(stripe).checked_add(1);
        let generation = generation.ok_or(CoreError::IntegerOverflow {
            context: "compaction generation",
        })?;
        let folded = self.partitions.folded_lsn(stripe);
        let folded_lsn = self.wal.last_lsn().max(folded);
        let vector = self.vectors.get(&stripe).cloned();
        let vector =
            vector.ok_or_else(|| CoreError::NotFound(format!("stripe vector {}", stripe.0)))?;
        let gone = by_window.clone();
        let forget = move |stored: StoredWindow, _| {
            let window = stored.window;
            let tile = stored.one_tile(stripe, generation)?;
            Ok(Some((forget_in_window(tile, gone.get(&window))?, ())))
        };
        let tiles = (stripe, generation, folded_lsn);
        let done = rewrite_windows(self.packing(), windows, tiles, forget).await?;
        let uploaded = done
            .into_iter()
            .filter_map(|w| Some((w.window, w.state_ref?)));
        let staged = StagedStripeCompaction {
            stripe,
            generation,
            folded_lsn,
            purged_vector: vector,
            uploaded_tiles: uploaded.collect(),
            removed_windows: Vec::new(),
            summaries: Vec::new(),
        };
        self.flush_with_compactions(&[staged], None).await?;
        for tile in &old {
            self.tile_cache.invalidate_tile(tile);
        }
        Ok(true)
    }

    /// The windows of `by_window` whose tile of `stripe` holds calls on the records of its alleles.
    fn tiles_with_own_calls(
        &self,
        stripe: SubjectStripeId,
        by_window: &BTreeMap<WindowId, BTreeSet<AlleleUid>>,
    ) -> Result<HashSet<WindowId>, CoreError> {
        let mut out = HashSet::new();
        for (window, gone) in by_window {
            let Some(tile) = self.partitions.tile_stripe_ref(*window, stripe) else {
                continue;
            };
            let view = self.tile_cache.get_or_load_tile(tile)?.view;
            let named: Vec<u32> = gone.iter().filter_map(|a| view.allele_index(a)).collect();
            for entry in view.section_directory()? {
                if named.is_empty() || entry.stripe != stripe {
                    continue;
                }
                let section = view.decode_section(stripe, entry.modality)?;
                if section.is_some_and(|s| named.iter().any(|i| s.own_calls_of(*i).is_some())) {
                    out.insert(*window);
                }
            }
        }
        Ok(out)
    }

    /// Removes the annotations of `alleles` from the catalog, with the next commit. Returns whether there
    /// were any.
    ///
    /// # Errors
    /// Returns annotation storage or decoding errors.
    pub fn stage_annotation_removal(
        &mut self,
        alleles: &BTreeSet<AlleleUid>,
    ) -> Result<bool, CoreError> {
        self.ensure_writable()?;
        let mut found = false;
        for uid in alleles {
            let Some((contig, pos, _)) = allele_linear_locus(uid) else {
                continue;
            };
            let window = WindowId::from_linear_pos(contig, pos).0;
            let table = self.load_window_annotation_table(window)?;
            if table.is_some_and(|table| table.row_id(uid).is_some()) {
                self.set_allele_consequence_in_window(window, *uid, ConsequenceSet::EMPTY)?;
                found = true;
            }
        }
        Ok(found)
    }

    /// Where the window summaries are stored.
    #[must_use]
    pub fn summary_keys(&self) -> BTreeSet<String> {
        let tiles = self.partitions.super_tiles.values();
        let tiles = tiles.flat_map(|tile| tile.stripes.values());
        let summaries = tiles.filter_map(|tile| tile.window_summary.as_ref());
        summaries.map(|s| s.object_key.clone()).collect()
    }

    /// Deletes every object and catalog page that the current snapshot does not need, without a grace
    /// period. Older snapshots can then no longer be loaded. Returns the number of deleted objects.
    ///
    /// # Errors
    /// Returns listing or deletion errors, or that another writer took over the store.
    pub async fn erase_history(&mut self) -> Result<u64, CoreError> {
        self.ensure_writer().await?;
        self.purge_unreferenced().await
    }
}

/// The tile without the calls on the records of the alleles in `gone`. The rest of a
/// tile stays, so it is never empty.
fn forget_in_window(
    tile: Option<TileBytes>,
    gone: Option<&BTreeSet<AlleleUid>>,
) -> Result<Option<NewTile>, CoreError> {
    let (Some((wtl, aux)), Some(gone)) = (tile, gone) else {
        return Ok(None);
    };
    let mut tile = SuperTile::decode_for_rewrite(&wtl)?;
    tile.forget_own_calls(gone)?;
    let decoded = aux.as_ref();
    let decoded = decoded.map(|raw| TileAuxData::decode_from_detached_column(raw));
    let aux_needed_for_an = decoded.transpose()?.is_some_and(|a| a.needs_aux_for_an());
    Ok(Some(NewTile {
        wtl_bytes: tile.encode_wire()?,
        aux_col_bytes: aux.map(|raw| raw.to_vec()),
        aux_needed_for_an,
    }))
}
