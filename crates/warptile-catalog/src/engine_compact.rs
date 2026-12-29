//! Single-CAS batched `.wtl` stripe compactions on [`WarptileEngine`].

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    CallsetId, CoreError, GlobalSubjectId, LocalSubjectId, SubjectStripeId, WindowId,
};

use crate::compactor::{
    CompactionDecision, CompactionOptions, PlaneChange, StripeCompactionResult, WindowInput,
    aux_needed_for_an, compact_window, empty_stripe_result, plane_changes,
};
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::engine_commit::StagedStripeCompaction;
use crate::engine_rewrite::{NewTile, Room, StoredWindow, TileBytes, rewrite_windows};
use crate::facts::Fact;
use crate::manifest::StripeStateRef;
use crate::memwal::{CATALOG_WINDOW, WalEntry, WalRecord};
use crate::query_overlay::wal_subjects;
use crate::slot_swaps::{SlotSwaps, SwapCount};
use crate::tile_codec::{classify_live_planes, extract_facts_from_tile_view};
use crate::tile_exchange::{Changes, ExchangedTile, Part};

/// People in the log of a stripe of whom its tiles have nothing.
#[derive(Clone, Copy)]
pub(crate) struct Newcomers {
    /// People of the stripe without them.
    before: u64,
    added: u64,
}

impl Newcomers {
    /// Parts of `tile` that stay as they are.
    fn kept(self, tile: &StripeStateRef, engine: &WarptileEngine) -> usize {
        let limits = engine.config.tile_part_limits;
        limits.kept(&tile.sizes(self.before), self.added)
    }
}

struct WindowCounts {
    /// Whether [`Followed::kept`] applies.
    is_part: bool,
    plane_changes: Vec<PlaneChange>,
    swapped: Vec<SwapCount>,
}

/// Tiles that stay when new people get a part of their own.
struct Followed {
    tile: StripeStateRef,
    /// How many of its parts stay. The others are united with the new one.
    kept: usize,
}

impl Followed {
    /// Drops what stays from `stored` and returns `true`, or returns `false` if [`Changes`] need all of
    /// it. What has parts already was looked at when it got the first one.
    fn follow(&self, stored: &mut Vec<TileBytes>, skip_aux: bool) -> Result<bool, CoreError> {
        if !self.tile.parts.is_empty() {
            return Ok(true);
        }
        for (wtl, aux) in stored.iter() {
            if !Part::decode(wtl.clone(), aux.clone(), skip_aux)?.can_exchange() {
                return Ok(false);
            }
        }
        stored.clear();
        Ok(true)
    }

    /// What has to be read of the tile.
    fn to_read(&self) -> Option<StripeStateRef> {
        if self.tile.parts.is_empty() {
            return Some(self.tile.clone());
        }
        self.tile.without_first(self.kept)
    }
}

/// Applies `changes` to one window. Returns `None` if there is too little `room` for the facts of
/// everybody, which only tiles in an older form need.
fn compact_stored(
    place: (SubjectStripeId, WindowId, u64),
    stored: StoredWindow,
    changes: &Changes<'_>,
    (skip_aux, room): (bool, Room),
) -> Result<Option<ExchangedTile>, CoreError> {
    let (stripe, window, generation) = place;
    if room == Room::Planes {
        let parts = stored.parts.into_iter();
        let parts = parts.map(|(wtl, aux)| Part::decode(wtl, aux, skip_aux));
        let parts: Vec<Part> = parts.collect::<Result<_, _>>()?;
        if !parts.iter().all(Part::can_exchange) {
            return Ok(None);
        }
        return changes.apply(place, parts, skip_aux).map(Some);
    }
    let mut base = BTreeMap::new();
    if let Some((wtl, aux)) = stored.one_tile(stripe, generation)? {
        let part = Part::decode(wtl, aux, skip_aux)?;
        base = extract_facts_from_tile_view(stripe, &part.view, part.aux.as_ref())?;
    }
    let previous: Vec<Fact> = base.keys().copied().collect();
    let input = WindowInput {
        stripe,
        window,
        generation,
        base,
        wal: changes.wal,
        swaps: changes.swaps,
    };
    let out = compact_window(input, changes.vector, skip_aux)?;
    Ok(Some(ExchangedTile {
        encoded: out.encoded,
        previous: classify_live_planes(&previous),
        swapped: out.swapped,
    }))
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
        self.ensure_writable()?;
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
        self.compact_stripes_with(stripes, options, false).await
    }

    /// Folds the log of `stripes` into their tiles. If it has only people who are new, they get a
    /// part of their own, so that the tiles of the others need not be written again.
    pub(crate) async fn fold_log(&mut self, stripes: &[SubjectStripeId]) -> Result<(), CoreError> {
        let options = CompactionOptions { force: true };
        self.compact_stripes_with(stripes, options, true).await?;
        Ok(())
    }

    async fn compact_stripes_with(
        &mut self,
        stripes: &[SubjectStripeId],
        options: CompactionOptions,
        into_parts: bool,
    ) -> Result<Vec<StripeCompactionResult>, CoreError> {
        self.ensure_writable()?;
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
            let newcomers = if into_parts {
                self.newcomers_in_log(vector, wal_snap_lsn)?
            } else {
                None
            };
            let more = (None, newcomers);
            let (tiles, result, _) = self
                .rewrite_compacted(vector, forced, wal_snap_lsn, more)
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
    /// and gained is returned. `newcomers` get parts of their own where the tile of the others is
    /// large.
    pub(crate) async fn rewrite_compacted(
        &self,
        vector: &StripeMvccVector,
        forced: bool,
        wal_snap_lsn: u64,
        (swaps, newcomers): (Option<Arc<SlotSwaps>>, Option<Newcomers>),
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
        let mut followed: BTreeMap<WindowId, Followed> = BTreeMap::new();
        if let Some(people) = newcomers {
            windows.retain(|window, _| wal.contains_key(window));
            for (window, old) in &mut windows {
                let Some(tile) = old.take_if(|tile| people.kept(tile, self) > 0) else {
                    continue;
                };
                let kept = people.kept(&tile, self);
                let tile = Followed { tile, kept };
                *old = tile.to_read();
                followed.insert(*window, tile);
            }
        }
        let followed = Arc::new(followed);
        let of_window = Arc::clone(&followed);
        let skip_aux = !self.storage_profile().has_aux_column();
        let vector = vector.clone();
        let rewrite = move |mut stored: StoredWindow, room| {
            let window = stored.window;
            let is_part = match of_window.get(&window) {
                Some(followed) => followed.follow(&mut stored.parts, skip_aux)?,
                None => false,
            };
            let changes = Changes {
                vector: &vector,
                wal: wal.get(&window).map_or(&[], Vec::as_slice),
                swaps: swaps.as_deref(),
            };
            let place = (stripe, window, generation);
            let out = compact_stored(place, stored, &changes, (skip_aux, room))?;
            let Some(out) = out else {
                return Ok(None);
            };
            let mut counts = WindowCounts {
                is_part,
                plane_changes: Vec::new(),
                swapped: out.swapped,
            };
            let tile = out.encoded.map(|encoded| {
                counts.plane_changes = plane_changes(window, &out.previous, &encoded.planes);
                NewTile {
                    aux_needed_for_an: aux_needed_for_an(&encoded),
                    wtl_bytes: encoded.wtl_bytes,
                    aux_col_bytes: encoded.aux_col_bytes,
                }
            });
            Ok(Some((tile, counts)))
        };
        let tiles = (stripe, generation, folded_lsn);
        let windows = windows.into_iter().collect();
        let done = rewrite_windows(self.packing(), windows, tiles, rewrite).await?;

        let mut uploaded_tiles = Vec::with_capacity(done.len());
        let mut swapped = Vec::new();
        for window in done {
            swapped.extend(window.info.swapped);
            result.add_window(window.info.plane_changes);
            let followed = followed.get(&window.window);
            let followed = followed.filter(|_| window.info.is_part).zip(newcomers);
            match (window.state_ref, followed) {
                (Some(new), Some((old, people))) => {
                    let state = old
                        .tile
                        .followed_by(old.kept, new, people.added, !skip_aux)?;
                    uploaded_tiles.push((window.window, state));
                }
                (Some(state), None) => uploaded_tiles.push((window.window, state)),
                // Nothing was added to the old parts.
                (None, Some(_)) => {}
                (None, None) => result.removed_windows.push(window.window),
            }
        }
        let staged = StagedStripeCompaction {
            stripe,
            generation,
            folded_lsn,
            purged_vector: result.vector.clone(),
            uploaded_tiles,
            removed_windows: result.removed_windows.clone(),
            summaries: Vec::new(),
        };
        Ok((staged, result, swapped))
    }

    /// The people of `vector` in its log if they have nothing in the tiles, and nobody was deleted.
    fn newcomers_in_log(
        &self,
        vector: &StripeMvccVector,
        upper_lsn: u64,
    ) -> Result<Option<Newcomers>, CoreError> {
        if vector.tombstone_count() > 0 {
            return Ok(None);
        }
        let log = self.wal.view_at(upper_lsn);
        // A registration leaves the log together with the facts of its callset.
        let registered = log.entries(CATALOG_WINDOW, vector.stripe);
        let registered = registered.filter_map(|entry| match &entry.record {
            WalRecord::RegisterCallset(new) if !new.kept && new.replaces.is_none() => {
                Some(new.callset_id)
            }
            _ => None,
        });
        let registered: BTreeSet<CallsetId> = registered.collect();
        let mut people = Bitmap::new();
        for window in log.windows_of_stripe(vector.stripe) {
            if window != CATALOG_WINDOW {
                people.or_inplace(&wal_subjects(window, log.entries(window, vector.stripe)));
            }
        }
        for local in people.iter() {
            let local = u16::try_from(local).map_err(|_| CoreError::IntegerOverflow {
                context: "subject of a log entry",
            })?;
            let local = LocalSubjectId(local);
            let subject = GlobalSubjectId::from_stripe_and_local(vector.stripe, local);
            let callsets = self.partitions.callsets_of(subject);
            if callsets.is_empty() || !callsets.iter().all(|id| registered.contains(id)) {
                return Ok(None);
            }
        }
        let added = people.cardinality();
        let before = vector.registered_subjects.cardinality();
        Ok(Some(Newcomers {
            before: before.saturating_sub(added),
            added,
        }))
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
