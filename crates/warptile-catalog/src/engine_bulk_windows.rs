//! Compaction of the windows of a [`BulkWindowIngestSession`].
//!
//! Windows are handled in parallel and one at a time per thread: loading the stored tile, uniting
//! it with the new subjects and encoding the result. Memory therefore depends on the number of
//! threads and not on the number of windows. Encoded tiles are uploaded in groups of bounded size.

use std::collections::BTreeMap;
use std::time::Instant;

use rayon::prelude::*;
use warptile_core::{CoreError, SubjectStripeId, WindowId};

use super::{BulkWindowIngestSession, CompactedWin};
use crate::columns::ColumnarWindow;
use crate::compactor::compact_window_direct_facts;
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::facts::{Fact, apply_wal, is_fact_live};
use crate::manifest::StripeStateRef;
use crate::memwal::WalEntry;
use crate::tile_assembled::AssembledTile;
use crate::tile_codec::{
    EncodedStripeTile, TileBuildOptions, assemble_columnar_tile, assemble_tile,
    extract_facts_from_tile_view,
};
use crate::window_summary_add::{AddedPeople, AddedWindow};

/// Stored tiles of about this size are replaced before the new ones are uploaded.
const GROUP_BYTES: u64 = 256 << 20;
/// Windows of a group at most, which bounds small tiles too.
const GROUP_WINDOWS: usize = 4096;
/// Windows built again from single facts at the same time. These take hundreds of times the memory
/// of their tile.
const REBUILT_AT_ONCE: usize = 4;

/// New data of one window.
pub(super) enum Added {
    Facts(Vec<Fact>),
    Columns(ColumnarWindow),
}

impl Added {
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

/// What a session has to add to.
enum Stored<'e> {
    Nothing,
    Tile(&'e StripeStateRef),
    /// The tile, if any, together with log entries or with facts that must go.
    Facts(Option<&'e StripeStateRef>, Vec<&'e WalEntry>),
}

enum Outcome {
    /// The new tile, or `None` if nothing is left.
    Replaced(Option<EncodedStripeTile>),
    /// Nobody was added, so the stored tile stays.
    Unchanged,
    /// The tile must be built again from facts.
    Rebuild(Vec<Fact>),
}

impl BulkWindowIngestSession {
    fn stored<'e>(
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
            Some(tile) if log.is_empty() && !self.hidden.concern(stripe) => Stored::Tile(tile),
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
            engine.tile_cache.invalidate(&tile.object_key);
            extract_facts_from_tile_view(stripe, &stored.view, stored.aux.as_deref())
        };
        match self.stored(engine, stripe, window) {
            Stored::Nothing => Ok(None),
            Stored::Tile(tile) => of_tile(tile).map(Some),
            Stored::Facts(tile, log) => {
                let mut counts = tile.map(of_tile).transpose()?.unwrap_or_default();
                apply_wal(&mut counts, window, log.into_iter());
                self.hidden.remove_from(&mut counts);
                Ok(Some(counts))
            }
        }
    }

    fn vector_of(&self, stripe: SubjectStripeId) -> Result<&StripeMvccVector, CoreError> {
        self.working_vectors
            .get(&stripe)
            .ok_or_else(|| CoreError::Codec(format!("missing MVCC vector for stripe {}", stripe.0)))
    }

    fn meta_of(&self, stripe: SubjectStripeId) -> Result<(u64, u64), CoreError> {
        self.stripe_meta.get(&stripe).copied().ok_or_else(|| {
            CoreError::Codec(format!(
                "window chunk references unregistered stripe {}",
                stripe.0
            ))
        })
    }

    /// Adds subjects to the planes of a window, or tells that its facts are needed.
    fn compact_planes(
        &self,
        engine: &WarptileEngine,
        work: WindowWork,
        opts: TileBuildOptions,
    ) -> Result<Outcome, CoreError> {
        let WindowWork {
            stripe,
            window,
            added,
        } = work;
        let vector = self.vector_of(stripe)?;
        let (generation, _) = self.meta_of(stripe)?;
        let tile = match self.stored(engine, stripe, window) {
            Stored::Nothing => {
                let encoded = match added {
                    Added::Columns(columns) => {
                        let tile = assemble_columnar_tile(window, stripe, columns, opts.skip_aux)?;
                        Some(tile.encode(generation)?)
                    }
                    Added::Facts(facts) => {
                        compact_window_direct_facts(
                            stripe, window, generation, None, facts, vector, opts,
                        )?
                        .encoded
                    }
                };
                return Ok(Outcome::Replaced(encoded));
            }
            Stored::Tile(tile) => tile,
            Stored::Facts(..) => return Ok(Outcome::Rebuild(added.into_facts(stripe))),
        };
        if matches!(&added, Added::Facts(facts) if facts.is_empty()) {
            return Ok(Outcome::Rebuild(Vec::new()));
        }
        let stored = engine.tile_cache.get_or_load_tile(tile)?;
        // It is about to be replaced.
        engine.tile_cache.invalidate(&tile.object_key);
        let Some(stored) = AssembledTile::of_stored(stored, vector, !opts.skip_aux)? else {
            return Ok(Outcome::Rebuild(added.into_facts(stripe)));
        };
        let (new, added) = assemble(stripe, window, added, vector, opts)?;
        if new.tile.sections().next().is_none() && new.tile.somatic().is_empty() {
            return Ok(Outcome::Unchanged);
        }
        if stored.shares_subjects(&new) {
            return Ok(Outcome::Rebuild(added.into_facts(stripe)));
        }
        drop(added);
        let united = stored.unite(new)?;
        Ok(Outcome::Replaced(Some(united.encode(generation)?)))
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
        let mut count = 0_usize;
        let mut work = work.into_iter().peekable();
        while work.peek().is_some() {
            let mut group = Vec::new();
            let mut bytes = 0_u64;
            while bytes < GROUP_BYTES
                && group.len() < GROUP_WINDOWS
                && let Some(next) = work.next()
            {
                let tile = engine.partitions.tile_stripe_ref(next.window, next.stripe);
                bytes = bytes.saturating_add(tile.map_or(0, |t| t.byte_len));
                group.push(next);
            }
            let started = Instant::now();
            let session = &*self;
            let outcomes: Vec<(SubjectStripeId, WindowId, Outcome)> = group
                .into_par_iter()
                .map(|work| {
                    let (stripe, window) = (work.stripe, work.window);
                    let outcome = session.compact_planes(engine, work, opts)?;
                    Ok((stripe, window, outcome))
                })
                .collect::<Result<_, CoreError>>()?;
            let mut done: Vec<CompactedWin> = Vec::with_capacity(outcomes.len());
            let mut rebuilt = Vec::new();
            for (stripe, window, outcome) in outcomes {
                match outcome {
                    Outcome::Replaced(tile) => {
                        let (generation, folded_lsn) = self.meta_of(stripe)?;
                        done.push((stripe, window, generation, folded_lsn, tile));
                    }
                    Outcome::Unchanged => {}
                    Outcome::Rebuild(facts) => {
                        self.rebuilt_windows.insert(window);
                        rebuilt.push((stripe, window, facts));
                    }
                }
            }
            self.report.fact_and_compact_ms += started.elapsed().as_secs_f64() * 1000.0;
            count = count.saturating_add(self.upload_compacted(&engine.store, done).await?);

            let mut rebuilt = rebuilt.into_iter().peekable();
            while rebuilt.peek().is_some() {
                let started = Instant::now();
                let few: Vec<_> = rebuilt.by_ref().take(REBUILT_AT_ONCE).collect();
                let session = &*self;
                let done = few
                    .into_par_iter()
                    .map(|(stripe, window, added)| {
                        let (generation, folded_lsn) = session.meta_of(stripe)?;
                        let base = session.stored_facts(engine, stripe, window)?;
                        let vector = session.vector_of(stripe)?;
                        let out = compact_window_direct_facts(
                            stripe, window, generation, base, added, vector, opts,
                        )?;
                        Ok((stripe, window, generation, folded_lsn, out.encoded))
                    })
                    .collect::<Result<Vec<CompactedWin>, CoreError>>()?;
                self.report.fact_and_compact_ms += started.elapsed().as_secs_f64() * 1000.0;
                count = count.saturating_add(self.upload_compacted(&engine.store, done).await?);
            }
        }
        Ok(count)
    }
}

impl BulkWindowIngestSession {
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
                let keys = (tile.object_key.clone(), old.map(|t| t.object_key.clone()));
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
fn assemble(
    stripe: SubjectStripeId,
    window: WindowId,
    added: Added,
    vector: &StripeMvccVector,
    opts: TileBuildOptions,
) -> Result<(AssembledTile, Added), CoreError> {
    match added {
        Added::Columns(columns) => {
            let tile = assemble_columnar_tile(window, stripe, columns.clone(), opts.skip_aux)?;
            Ok((tile, Added::Columns(columns)))
        }
        Added::Facts(mut facts) => {
            if facts
                .iter()
                .any(|f| f.subject().stripe_id().ok() != Some(stripe))
            {
                return Err(CoreError::Codec(format!(
                    "compaction input for stripe {} references another stripe",
                    stripe.0
                )));
            }
            facts.sort_unstable();
            facts.dedup();
            facts.retain(|fact| is_fact_live(fact, Some(vector)));
            let tile = assemble_tile(window, stripe, None, &facts, opts)?;
            Ok((tile, Added::Facts(facts)))
        }
    }
}
