//! Single-CAS batched `.wtl` stripe compactions on [`WarptileEngine`].

use std::collections::BTreeMap;
use std::sync::Arc;

use warptile_core::{CoreError, SubjectStripeId, WindowId};
use warptile_stripe::{SuperTileView, TileView};

use crate::compactor::{
    CompactionDecision, CompactionOptions, PlaneChange, StripeCompactionResult, WindowInput,
    aux_needed_for_an, compact_window, empty_stripe_result, plane_changes,
};
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::engine_commit::StagedStripeCompaction;
use crate::engine_rewrite::{NewTile, StoredWindow, rewrite_windows};
use crate::facts::Fact;
use crate::memwal::{CATALOG_WINDOW, WalEntry};
use crate::slot_swaps::{SlotSwaps, SwapCount};
use crate::tile_codec::{TileAuxData, classify_live_planes, extract_facts_from_tile_view};

/// Windows compacted at a time. The facts of a dense window of 3,202 subjects take about 250 MB.
const MAX_WINDOWS: usize = 4;

struct WindowCounts {
    facts_before: u64,
    facts_after: u64,
    plane_changes: Vec<PlaneChange>,
    swapped: Vec<SwapCount>,
}

impl WarptileEngine {
    /// Compacts **only** `stripe` when its tombstone ratio is `>= 5%` (or `options.force` is set),
    /// encoding binary `.wtl` Super-Tiles, purging tombstones, reclassifying Common vs. Rare
    /// alleles, and committing an atomic MVCC snapshot.
    ///
    /// Sibling stripes are never read or rewritten.
    ///
    /// # Errors
    /// Returns compaction, object-store, or manifest CAS errors.
    pub async fn compact_stripe(
        &mut self,
        stripe: SubjectStripeId,
        options: CompactionOptions,
    ) -> Result<Option<StripeCompactionResult>, CoreError> {
        let mut results = self.compact_stripes_batch(&[stripe], options).await?;
        Ok(results.pop())
    }

    /// Compacts every stripe whose tombstone ratio meets or exceeds the 5% threshold, batching all
    /// rewritten `.wtl` Super-Tiles and MVCC vectors into a **single** atomic CAS manifest commit!
    ///
    /// # Errors
    /// Returns the first compaction, object-store, or manifest CAS error encountered.
    pub async fn compact_eligible_stripes(
        &mut self,
    ) -> Result<Vec<StripeCompactionResult>, CoreError> {
        let eligible: Vec<SubjectStripeId> = self
            .vectors
            .iter()
            .filter(|(_, v)| v.needs_compaction())
            .map(|(s, _)| *s)
            .collect();
        self.compact_stripes_batch(&eligible, CompactionOptions { force: false })
            .await
    }

    /// Compacts the given `stripes` into binary `.wtl` Super-Tiles and commits all rewritten
    /// tiles and MVCC vectors in a single atomic CAS manifest transaction.
    ///
    /// # Errors
    /// Returns compaction, object-store, or manifest CAS errors.
    pub async fn compact_stripes_batch(
        &mut self,
        stripes: &[SubjectStripeId],
        options: CompactionOptions,
    ) -> Result<Vec<StripeCompactionResult>, CoreError> {
        if stripes.is_empty() {
            return Ok(Vec::new());
        }
        self.ensure_no_bulk_session()?;
        let wal_snap_lsn = self.wal.last_lsn();
        let mut staged = Vec::with_capacity(stripes.len());
        let mut results = Vec::with_capacity(stripes.len());
        for &stripe in stripes {
            let Some(vector) = self.vectors.get(&stripe) else {
                continue;
            };
            let decision = self.compactor.decide(vector, options);
            let CompactionDecision::Compact { forced, .. } = decision else {
                continue;
            };
            let (tiles, result, _) = self
                .rewrite_compacted(vector, forced, wal_snap_lsn, None)
                .await?;
            staged.push(tiles);
            results.push(result);
        }
        if !staged.is_empty() {
            self.flush_with_compactions(&staged, None).await?;
        }
        Ok(results)
    }

    /// Rewrites the stripe of `vector` one window at a time and stores the new tiles without
    /// committing them. With `swaps`, some slots get other facts on the way; what each of them lost
    /// and gained is returned.
    pub(crate) async fn rewrite_compacted(
        &self,
        vector: &StripeMvccVector,
        forced: bool,
        wal_snap_lsn: u64,
        swaps: Option<Arc<SlotSwaps>>,
    ) -> Result<
        (
            StagedStripeCompaction,
            StripeCompactionResult,
            Vec<SwapCount>,
        ),
        CoreError,
    > {
        let stripe = vector.stripe;
        let folded_lsn = wal_snap_lsn.max(self.partitions.folded_lsn(stripe));
        let mut result = empty_stripe_result(vector, self.partitions.generation(stripe), forced)?;
        let generation = result.generation;

        let wal = self.stripe_wal_by_window(stripe, wal_snap_lsn);
        let mut windows: BTreeMap<WindowId, _> =
            self.stored_windows_of(stripe).into_iter().collect();
        let added = swaps.iter().flat_map(|s| s.windows());
        for window in wal.keys().copied().chain(added) {
            windows.entry(window).or_insert(None);
        }
        let skip_aux = !self.storage_profile().has_aux_column();
        let vector = vector.clone();
        let rewrite = move |stored: StoredWindow| {
            let window = stored.window;
            let base = match stored.tile {
                Some((wtl, aux)) => {
                    let view = TileView::from(SuperTileView::open(wtl)?);
                    let aux = aux.map(|raw| TileAuxData::decode_from_detached_column(&raw));
                    extract_facts_from_tile_view(stripe, &view, aux.transpose()?.as_ref())?
                }
                None => BTreeMap::new(),
            };
            let previous: Vec<Fact> = base.keys().copied().collect();
            let previous = classify_live_planes(&previous);
            let input = WindowInput {
                stripe,
                window,
                generation,
                base,
                wal: wal.get(&window).map_or(&[], Vec::as_slice),
                swaps: swaps.as_deref(),
            };
            let out = compact_window(input, &vector, skip_aux)?;
            let mut counts = WindowCounts {
                facts_before: out.facts_before,
                facts_after: out.facts_after,
                plane_changes: Vec::new(),
                swapped: out.swapped,
            };
            let tile = out.encoded.map(|encoded| {
                counts.plane_changes = plane_changes(window, &previous, &encoded.planes);
                NewTile {
                    aux_needed_for_an: aux_needed_for_an(&encoded),
                    wtl_bytes: encoded.wtl_bytes,
                    aux_col_bytes: encoded.aux_col_bytes,
                }
            });
            Ok((tile, counts))
        };
        let tiles = (stripe, generation, folded_lsn);
        let windows = windows.into_iter().collect();
        let done = rewrite_windows(self.packing(), windows, tiles, MAX_WINDOWS, rewrite).await?;

        let mut uploaded_tiles = Vec::with_capacity(done.len());
        let mut swapped = Vec::new();
        for window in done {
            swapped.extend(window.info.swapped);
            result.add_window(
                window.info.facts_before,
                window.info.facts_after,
                window.info.plane_changes,
            );
            match window.state_ref {
                Some(state) => uploaded_tiles.push((window.window, state)),
                None => result.removed_windows.push(window.window),
            }
        }
        let staged = StagedStripeCompaction {
            stripe,
            generation,
            folded_lsn,
            purged_vector: result.vector.clone(),
            uploaded_tiles,
            removed_windows: result.removed_windows.clone(),
        };
        Ok((staged, result, swapped))
    }

    /// Log entries of `stripe` up to `upper_lsn` by window, in log order.
    fn stripe_wal_by_window(
        &self,
        stripe: SubjectStripeId,
        upper_lsn: u64,
    ) -> BTreeMap<WindowId, Vec<WalEntry>> {
        let view = self.wal.view_at(upper_lsn);
        view.windows_of_stripe(stripe)
            .into_iter()
            .filter(|window| *window != CATALOG_WINDOW)
            .map(|window| {
                let mut entries: Vec<WalEntry> = view.entries(window, stripe).cloned().collect();
                entries.sort_by_key(|e| e.lsn);
                (window, entries)
            })
            .collect()
    }
}
