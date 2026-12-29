//! Compaction of the windows of a [`BulkWindowIngestSession`].
//!
//! Windows are handled in parallel and one at a time per thread: loading the stored tile, uniting
//! it with the new subjects and encoding the result. Memory therefore depends on the number of
//! threads and not on the number of windows. Encoded tiles are uploaded in groups of bounded size.

use std::collections::BTreeMap;
use std::time::Instant;

use rayon::prelude::*;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{CoreError, SubjectStripeId, WindowId};

use super::parts::{CompactedTile, RawSpooledPart, rebuild_from_spooled_parts};
use super::{BulkWindowIngestSession, CompactedWin};
use crate::columns::{ColumnarWindow, sort_facts};
use crate::compactor::compact_window_direct_facts;
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::facts::{Fact, apply_wal, is_fact_live};
use crate::frame::len_u64;
use crate::manifest::StripeStateRef;
use crate::memwal::WalEntry;
use crate::query::QueryContext;
use crate::tile_assembled::AssembledTile;
use crate::tile_codec::{
    TileBuildOptions, assemble_columnar_tile, assemble_tile, extract_facts_from_tile_view,
};
use crate::window_handover::CountedTile;
use crate::window_summary_add::{AddedPeople, AddedWindow};

/// Stored tiles of about this size are replaced before the new ones are uploaded.
pub(super) const GROUP_BYTES: u64 = 256 << 20;
/// Windows of a group at most, which bounds small tiles too.
pub(super) const GROUP_WINDOWS: usize = 4096;
/// Windows built again from single facts at the same time. These take hundreds of times the memory
/// of their tile.
const REBUILT_AT_ONCE: usize = 4;

/// New data of one window.
pub(super) enum Added {
    Facts(Vec<Fact>),
    Columns(ColumnarWindow, Option<Vec<Fact>>),
}

impl Added {
    /// Estimated in-memory byte footprint of incoming window work so fresh stores (`tile_bytes == 0`)
    /// still split large batches cleanly against [`GROUP_BYTES`] (#69).
    fn estimated_bytes(&self) -> u64 {
        match self {
            Self::Facts(facts) => {
                u64::try_from(facts.len().saturating_mul(size_of::<Fact>())).unwrap_or(u64::MAX)
            }
            Self::Columns(cols, others) => {
                let col_bytes = u64::try_from(cols.bytes()).unwrap_or(u64::MAX);
                let other_bytes = others.as_ref().map_or(0, |f| {
                    u64::try_from(f.len().saturating_mul(size_of::<Fact>())).unwrap_or(u64::MAX)
                });
                col_bytes.saturating_add(other_bytes)
            }
        }
    }
}

/// Validated data of one window, ready for compaction.
pub(super) enum Prepared {
    Facts(Vec<Fact>),
    Columns(ColumnarWindow),
}

impl Prepared {
    fn into_facts(self, stripe: SubjectStripeId) -> Vec<Fact> {
        match self {
            Self::Facts(facts) => facts,
            Self::Columns(columns) => columns.into_facts(stripe),
        }
    }
}

/// One window to compact.
pub(super) struct WindowWork {
    pub(super) stripe: SubjectStripeId,
    pub(super) window: WindowId,
    pub(super) added: Added,
}

/// People of a session in a stripe that has nothing about them, and of whom none was deleted.
#[derive(Debug, Clone, Copy)]
pub(super) struct Newcomers {
    /// People of the stripe before the session.
    before: u64,
    added: u64,
}

impl Newcomers {
    /// `None` if the stripe was empty or has some of `added` or deleted people.
    pub(super) fn of(before: Option<&StripeMvccVector>, added: &Bitmap) -> Option<Self> {
        let before = before?;
        let mut known = before.active_by_modality.iter();
        let is_apart = before.tombstone_count() == 0
            && !before.registered_subjects.intersect(added)
            && !known.any(|active| active.intersect(added));
        is_apart.then(|| Self {
            before: before.registered_subjects.cardinality(),
            added: added.cardinality(),
        })
    }
}

/// What a session has to add to.
pub(super) enum Stored<'e> {
    Nothing,
    Tile(&'e StripeStateRef),
    /// A tile without data of the people of the session, so they can get a part of their own.
    TileOfOthers(&'e StripeStateRef, Newcomers),
    /// The tile, if any, together with log entries or with facts that must go.
    Facts(Option<&'e StripeStateRef>, Vec<&'e WalEntry>),
}

pub(super) enum RebuildSource {
    Facts(Vec<Fact>),
    Spooled(Vec<RawSpooledPart>),
}

pub(super) enum Outcome {
    /// The new tile, or `None` if nothing is left.
    Replaced(Option<CompactedTile>),
    /// The first tile, with its counts if they are known.
    New(CompactedTile, Option<CountedTile>),
    /// A tile for the first so many of the stored tiles to be followed by.
    Added(usize, CompactedTile),
    /// Nobody was added, so the stored tile stays.
    Unchanged,
    /// The tile must be built again from facts (or deferred spooled parts inside `REBUILT_AT_ONCE`).
    Rebuild(RebuildSource),
}

impl BulkWindowIngestSession {
    pub(super) fn stored<'e>(
        &'e self,
        engine: &'e WarptileEngine,
        stripe: SubjectStripeId,
        window: WindowId,
    ) -> Stored<'e> {
        let staged = self.staged_windows.get(&stripe);
        if let Some(outcome) = staged.and_then(|m| m.get(&window)) {
            return outcome.as_ref().map_or(Stored::Nothing, Stored::Tile);
        }
        let tile = engine.partitions.tile_stripe_ref(window, stripe);
        let wal_view = engine.wal.view_at(self.wal_snap_lsn);
        let log: Vec<&WalEntry> = wal_view.entries(window, stripe).collect();
        match tile {
            None if log.is_empty() => Stored::Nothing,
            Some(tile) if log.is_empty() && !self.hidden.concern(stripe) => {
                match self.newcomers.get(&stripe) {
                    Some(people) => Stored::TileOfOthers(tile, *people),
                    None => Stored::Tile(tile),
                }
            }
            _ => Stored::Facts(tile, log),
        }
    }

    fn stored_facts(
        &self,
        engine: &WarptileEngine,
        stripe: SubjectStripeId,
        window: WindowId,
    ) -> Result<Option<BTreeMap<Fact, i64>>, CoreError> {
        let of_tile = |tile: &StripeStateRef| {
            let stored = engine.tile_cache.get_or_load_tile(tile)?;
            engine.tile_cache.invalidate_tile(tile);
            extract_facts_from_tile_view(stripe, &stored.view, stored.aux.as_deref())
        };
        match self.stored(engine, stripe, window) {
            Stored::Nothing => Ok(None),
            Stored::Tile(tile) | Stored::TileOfOthers(tile, _) => of_tile(tile).map(Some),
            Stored::Facts(tile, log) => {
                let mut counts = tile.map(of_tile).transpose()?.unwrap_or_default();
                apply_wal(&mut counts, window, log.into_iter());
                self.hidden.remove_from(&mut counts);
                Ok(Some(counts))
            }
        }
    }

    pub(super) fn vector_of(
        &self,
        stripe: SubjectStripeId,
    ) -> Result<&StripeMvccVector, CoreError> {
        self.working_vectors
            .get(&stripe)
            .ok_or_else(|| CoreError::Codec(format!("missing MVCC vector for stripe {}", stripe.0)))
    }

    pub(super) fn meta_of(&self, stripe: SubjectStripeId) -> Result<(u64, u64), CoreError> {
        self.stripe_meta.get(&stripe).copied().ok_or_else(|| {
            CoreError::Codec(format!(
                "window chunk references unregistered stripe {}",
                stripe.0
            ))
        })
    }

    pub(super) fn count_new_tile(
        &self,
        engine: &WarptileEngine,
        window: WindowId,
        stripe: SubjectStripeId,
        tile: warptile_stripe::SuperTile,
    ) -> Result<Option<CountedTile>, CoreError> {
        if self.counted_tiles.is_full() {
            return Ok(None);
        }
        let ctx = QueryContext {
            vectors: &self.working_vectors,
            ..engine.query_context()
        };
        CountedTile::of(ctx, window, stripe, tile)
    }

    /// Unites `new` with an existing stored `tile`, returning `None` when a fact rebuild is needed.
    pub(super) fn unite_with_stored(
        engine: &WarptileEngine,
        tile: &StripeStateRef,
        newcomers: Option<Newcomers>,
        mut new: AssembledTile,
        vector: &StripeMvccVector,
        opts: TileBuildOptions,
        generation: u64,
    ) -> Result<Option<Outcome>, CoreError> {
        let mut tiles = tile.tiles().into_owned();
        let kept = newcomers.map_or(0, |people| {
            let limits = engine.config.tile_part_limits;
            limits.kept(&tile.sizes(people.before), people.added)
        });
        let united = tiles.split_off(kept);
        // What has parts already was looked at when it got the first one.
        if united.is_empty()
            && let [only] = tiles.as_slice()
        {
            let stored = engine.tile_cache.get_or_load_tile(only)?;
            engine.tile_cache.invalidate_tile(only);
            if !AssembledTile::can_have_parts(&stored, vector, !opts.skip_aux)? {
                return Ok(None);
            }
        }
        for part in united.iter().rev() {
            let stored = engine.tile_cache.get_or_load_tile(part)?;
            // It is about to be replaced.
            engine.tile_cache.invalidate_tile(part);
            let stored = AssembledTile::of_stored(stored, vector, !opts.skip_aux)?;
            let Some(stored) = stored.filter(|stored| !stored.shares_subjects(&new)) else {
                return Ok(None);
            };
            new = stored.unite(new)?;
        }
        let encoded = new.encode(generation)?;
        Ok(Some(if kept == 0 {
            Outcome::Replaced(Some(CompactedTile::Encoded(encoded)))
        } else {
            Outcome::Added(kept, CompactedTile::Encoded(encoded))
        }))
    }

    /// Adds subjects to the planes of a window, or tells that its facts are needed.
    fn compact_planes(
        &self,
        engine: &WarptileEngine,
        stripe: SubjectStripeId,
        window: WindowId,
        added: Prepared,
        opts: TileBuildOptions,
    ) -> Result<Outcome, CoreError> {
        let vector = self.vector_of(stripe)?;
        let (generation, _) = self.meta_of(stripe)?;
        let (tile, newcomers) = match self.stored(engine, stripe, window) {
            Stored::Nothing => {
                let assembled = match added {
                    Prepared::Columns(columns) => {
                        assemble_columnar_tile(window, stripe, &columns, opts.skip_aux)?
                    }
                    Prepared::Facts(facts) => {
                        let (tile, _) =
                            assemble(stripe, window, Prepared::Facts(facts), vector, opts)?;
                        if tile.tile.sections().next().is_none() && tile.tile.somatic().is_empty() {
                            return Ok(Outcome::Replaced(None));
                        }
                        tile
                    }
                };
                let (encoded, tile) = assembled.encode_and_keep(generation)?;
                let counted = self.count_new_tile(engine, window, stripe, tile)?;
                return Ok(Outcome::New(CompactedTile::Encoded(encoded), counted));
            }
            Stored::Tile(tile) => (tile, None),
            Stored::TileOfOthers(tile, people) => (tile, Some(people)),
            Stored::Facts(..) => {
                return Ok(Outcome::Rebuild(RebuildSource::Facts(
                    added.into_facts(stripe),
                )));
            }
        };
        if matches!(&added, Prepared::Facts(facts) if facts.is_empty()) {
            return Ok(Outcome::Rebuild(RebuildSource::Facts(Vec::new())));
        }
        let (new, added) = assemble(stripe, window, added, vector, opts)?;
        if new.tile.sections().next().is_none() && new.tile.somatic().is_empty() {
            return Ok(Outcome::Unchanged);
        }
        let outcome =
            Self::unite_with_stored(engine, tile, newcomers, new, vector, opts, generation)?;
        Ok(outcome
            .unwrap_or_else(|| Outcome::Rebuild(RebuildSource::Facts(added.into_facts(stripe)))))
    }

    pub(super) fn prepare_work(
        &self,
        stripe: SubjectStripeId,
        added: Added,
    ) -> Result<(Prepared, usize), CoreError> {
        match added {
            Added::Facts(facts) => Ok((Prepared::Facts(facts), 0)),
            Added::Columns(mut columns, others) => {
                columns.normalize()?;
                self.check_active(stripe, &columns)?;
                if let Some(others) = others {
                    let mut all = columns.into_facts(stripe);
                    all.extend(others);
                    let events = all.len();
                    Ok((Prepared::Facts(all), events))
                } else {
                    let events = columns.event_count();
                    Ok((Prepared::Columns(columns), events))
                }
            }
        }
    }

    pub(super) async fn compact_and_upload_work(
        &mut self,
        engine: &WarptileEngine,
        work: Vec<WindowWork>,
    ) -> Result<usize, CoreError> {
        let opts = TileBuildOptions {
            compute_planes: false,
            skip_aux: !engine.storage_profile().has_aux_column(),
        };
        let mut direct = Vec::new();
        let mut spooled = Vec::new();
        let spool_enabled = self.spooled_parts.is_enabled();
        for item in work {
            let use_spool = match &item.added {
                Added::Facts(facts) => spool_enabled && !facts.is_empty(),
                Added::Columns(..) => self.spooled_parts.contains(item.stripe, item.window),
            };
            if use_spool {
                spooled.push(item);
            } else {
                direct.push(item);
            }
        }
        let mut count = self.spool_work_parts(spooled, opts, engine.cryptor.is_some())?;
        let mut work = direct.into_iter().peekable();
        while work.peek().is_some() {
            let mut group = Vec::new();
            let mut bytes = 0_u64;
            while (group.is_empty() || bytes < GROUP_BYTES)
                && group.len() < GROUP_WINDOWS
                && let Some(next) = work.next()
            {
                let tile = engine.partitions.tile_stripe_ref(next.window, next.stripe);
                let stored = tile.map_or(0, StripeStateRef::tile_bytes);
                let incoming = next.added.estimated_bytes();
                bytes = bytes.saturating_add(stored.saturating_add(incoming));
                group.push(next);
            }
            if group.iter().any(|w| self.waits(w.stripe, w.window)) {
                // A window that comes again is united with its staged tile, which must be there to read.
                self.place_tiles().await?;
            }
            let started = Instant::now();
            let session = &*self;
            let outcomes: Vec<(SubjectStripeId, WindowId, usize, Outcome)> = group
                .into_par_iter()
                .map(|work| {
                    let (stripe, window) = (work.stripe, work.window);
                    let (prepared, events) = session.prepare_work(stripe, work.added)?;
                    let outcome = session.compact_planes(engine, stripe, window, prepared, opts)?;
                    Ok((stripe, window, events, outcome))
                })
                .collect::<Result<_, CoreError>>()?;
            self.report.fact_and_compact_ms += started.elapsed().as_secs_f64() * 1000.0;
            count = count.saturating_add(self.apply_outcomes(engine, outcomes, opts).await?);
        }
        Ok(count)
    }

    pub(super) async fn apply_outcomes(
        &mut self,
        engine: &WarptileEngine,
        outcomes: Vec<(SubjectStripeId, WindowId, usize, Outcome)>,
        opts: TileBuildOptions,
    ) -> Result<usize, CoreError> {
        let mut done: Vec<CompactedWin> = Vec::with_capacity(outcomes.len());
        let mut rebuilt = Vec::new();
        let mut after = BTreeMap::new();
        for (stripe, window, events, outcome) in outcomes {
            if events > 0 {
                let events = len_u64(events, "streaming bulk fact count")?;
                self.report.total_added_events =
                    self.report.total_added_events.saturating_add(events);
            }
            self.counted_tiles.set(window, stripe, None);
            match outcome {
                Outcome::New(tile, counted) => {
                    self.counted_tiles.set(window, stripe, counted);
                    done.push((stripe, window, Some(tile)));
                }
                Outcome::Replaced(tile) => {
                    done.push((stripe, window, tile));
                }
                Outcome::Added(kept, tile) => {
                    done.push((stripe, window, Some(tile)));
                    after.insert((stripe, window), kept);
                }
                Outcome::Unchanged => {}
                Outcome::Rebuild(source) => {
                    self.rebuilt_windows.insert(window);
                    rebuilt.push((stripe, window, source));
                }
            }
        }
        let mut count = self.upload_compacted(engine, done).await?;
        for ((stripe, window), kept) in after {
            self.keep_parts(engine, stripe, window, kept)?;
        }

        let mut rebuilt = rebuilt.into_iter().peekable();
        while rebuilt.peek().is_some() {
            let started = Instant::now();
            let few: Vec<_> = rebuilt.by_ref().take(REBUILT_AT_ONCE).collect();
            let session = &*self;
            let done = few
                .into_par_iter()
                .map(|(stripe, window, source)| {
                    let (generation, _) = session.meta_of(stripe)?;
                    let base = session.stored_facts(engine, stripe, window)?;
                    let vector = session.vector_of(stripe)?;
                    let out = match source {
                        RebuildSource::Facts(added) => compact_window_direct_facts(
                            stripe, window, generation, base, added, vector, opts,
                        )?,
                        RebuildSource::Spooled(parts) => rebuild_from_spooled_parts(
                            stripe, window, generation, base, parts, vector, opts,
                        )?,
                    };
                    Ok((stripe, window, out.encoded.map(CompactedTile::Encoded)))
                })
                .collect::<Result<Vec<CompactedWin>, CoreError>>()?;
            self.report.fact_and_compact_ms += started.elapsed().as_secs_f64() * 1000.0;
            count = count.saturating_add(self.upload_compacted(engine, done).await?);
        }
        Ok(count)
    }
}

impl BulkWindowIngestSession {
    /// Puts the first `kept` tiles of the store before the staged one.
    fn keep_parts(
        &mut self,
        engine: &WarptileEngine,
        stripe: SubjectStripeId,
        window: WindowId,
        kept: usize,
    ) -> Result<(), CoreError> {
        let missing = || CoreError::Codec("a new part has no tile to follow".to_owned());
        let stored = engine.partitions.tile_stripe_ref(window, stripe);
        let people = self.newcomers.get(&stripe).ok_or_else(missing)?;
        let staged = self.staged_windows.get_mut(&stripe);
        let staged = staged.and_then(|m| m.get_mut(&window)?.as_mut());
        let staged = staged.ok_or_else(missing)?;
        let has_sidecar = engine.storage_profile().has_aux_column();
        *staged = stored.ok_or_else(missing)?.followed_by(
            kept,
            staged.clone(),
            people.added,
            has_sidecar,
        )?;
        Ok(())
    }

    /// Notes what the window summaries need to know, see [`AddedPeople`]. Call it right before the
    /// commit.
    pub(super) fn added_people(&self, engine: &WarptileEngine) -> AddedPeople {
        let mut out = AddedPeople::default();
        for meta in &self.callsets_meta {
            if let Ok(stripe) = meta.subject.stripe_id() {
                let set = out.subjects.entry(stripe).or_default();
                set.add(u32::from(meta.subject.local_id().0));
            }
        }
        let mut lost = self.rebuilt_windows.clone();
        for (&stripe, windows) in &self.staged_windows {
            for (&window, tile) in windows {
                let Some(summary) = engine.partitions.window_summary(window) else {
                    continue;
                };
                let Some(tile) = tile else {
                    lost.insert(window);
                    continue;
                };
                let old = engine.partitions.tile_stripe_ref(window, stripe);
                let old = old.map(|t| t.data_key().into_owned());
                let keys = (tile.data_key().into_owned(), old);
                let window = out.windows.entry(window).or_insert_with(|| AddedWindow {
                    summary: summary.clone(),
                    tiles: BTreeMap::new(),
                });
                window.tiles.insert(stripe, keys);
            }
        }
        out.windows.retain(|window, _| !lost.contains(window));
        out
    }
}

/// The tile of the new data alone, and this data again in case the tile cannot be used.
pub(super) fn assemble(
    stripe: SubjectStripeId,
    window: WindowId,
    added: Prepared,
    vector: &StripeMvccVector,
    opts: TileBuildOptions,
) -> Result<(AssembledTile, Prepared), CoreError> {
    match added {
        Prepared::Columns(columns) => {
            let tile = assemble_columnar_tile(window, stripe, &columns, opts.skip_aux)?;
            Ok((tile, Prepared::Columns(columns)))
        }
        Prepared::Facts(mut facts) => {
            if facts
                .iter()
                .any(|f| f.subject().stripe_id().ok() != Some(stripe))
            {
                return Err(CoreError::Codec(format!(
                    "compaction input for stripe {} references another stripe",
                    stripe.0
                )));
            }
            sort_facts(&mut facts);
            facts.dedup();
            facts.retain(|fact| is_fact_live(fact, Some(vector)));
            let tile = assemble_tile(window, stripe, None, &facts, opts)?;
            Ok((tile, Prepared::Facts(facts)))
        }
    }
}
