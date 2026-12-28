//! Temporary `$TMPDIR` tile-part spool and balanced k-way unite for multi-wave
//! [`BulkWindowIngestSession`](super::BulkWindowIngestSession) runs.
//!
//! Each wave encodes only its own subjects per `(stripe, window)` and appends the compressed
//! `.wtl` + optional `.wtl.col` bytes to one unlinked temporary file in `std::env::temp_dir()`.
//! At commit time, parts for each `(stripe, window)` are united once in a balanced binary tree
//! and written to `<store>/data/tiles/` a single time with zero orphaned `.wtls` objects.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom, Write};
use std::sync::Arc;
use std::time::Instant;

use bytes::Bytes;
use rayon::prelude::*;
use warptile_core::{CoreError, SubjectStripeId, WindowId};
use warptile_stripe::{SuperTileView, TileView};

use super::BulkWindowIngestSession;
use super::windows::{Added, GROUP_BYTES, GROUP_WINDOWS, Outcome, Stored, WindowWork, assemble};
use crate::compactor::aux_needed_for_an;
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::facts::Fact;
use crate::frame::len_u64;
use crate::manifest::StripeStateRef;
use crate::query::QueryContext;
use crate::tile_assembled::AssembledTile;
use crate::tile_aux::TileAuxData;
use crate::tile_cache::CachedSuperTile;
use crate::tile_codec::{EncodedStripeTile, TileBuildOptions, extract_facts_from_tile_view};
use crate::tile_writer::TileFiles;
use crate::window_handover::CountedTile;

/// Either a freshly encoded tile or raw spooled `.wtl` + sidecar bytes ready for `TileWriter`.
pub(super) enum CompactedTile {
    Encoded(EncodedStripeTile),
    Raw {
        wtl: Bytes,
        sidecar: Option<Bytes>,
        aux_needed_for_an: bool,
    },
}

impl CompactedTile {
    pub(super) fn files(&self) -> TileFiles<'_> {
        match self {
            Self::Encoded(tile) => tile.files(),
            Self::Raw {
                wtl,
                sidecar,
                aux_needed_for_an,
            } => TileFiles {
                wtl,
                sidecar: sidecar.as_deref(),
                aux_needed_for_an: *aux_needed_for_an,
            },
        }
    }
}

/// On-disk byte location of one wave's encoded tile part inside the anonymous spool file.
#[derive(Debug, Clone, Copy)]
struct SpooledPartRef {
    wtl_offset: u64,
    wtl_len: u64,
    aux_offset: u64,
    aux_len: u64,
    has_aux: bool,
    aux_needed_for_an: bool,
}

impl SpooledPartRef {
    const fn total_bytes(self) -> u64 {
        self.wtl_len.saturating_add(self.aux_len)
    }
}

/// Raw encoded `.wtl` + optional `.wtl.col` bytes read back from the local spool for one wave.
pub(super) struct RawSpooledPart {
    pub(super) wtl: Bytes,
    pub(super) sidecar: Option<Bytes>,
    pub(super) aux_needed_for_an: bool,
}

/// Single anonymous `$TMPDIR` file holding encoded per-wave tile parts until commit.
#[derive(Debug, Default)]
pub(super) struct TilePartSpool {
    file: Option<File>,
    next_offset: u64,
    parts: BTreeMap<(SubjectStripeId, WindowId), Vec<SpooledPartRef>>,
}

impl TilePartSpool {
    pub(super) fn contains(&self, stripe: SubjectStripeId, window: WindowId) -> bool {
        self.parts.contains_key(&(stripe, window))
    }

    pub(super) fn window_count_excluding(
        &self,
        staged: &BTreeMap<SubjectStripeId, BTreeMap<WindowId, Option<StripeStateRef>>>,
    ) -> usize {
        self.parts
            .keys()
            .filter(|&&(stripe, window)| {
                !staged
                    .get(&stripe)
                    .and_then(|wins| wins.get(&window))
                    .is_some_and(Option::is_some)
            })
            .count()
    }

    /// Appends one wave's encoded tile part for `(stripe, window)` to the local spool file.
    pub(super) fn append(
        &mut self,
        stripe: SubjectStripeId,
        window: WindowId,
        tile: &EncodedStripeTile,
    ) -> Result<(), CoreError> {
        let dir = std::env::temp_dir();
        let failed = |e: std::io::Error| {
            CoreError::Storage(format!(
                "write temporary tile-part spool in {}: {e}",
                dir.display()
            ))
        };
        let file = match &mut self.file {
            Some(file) => file,
            none => none.insert(tempfile::tempfile_in(&dir).map_err(failed)?),
        };
        let wtl_offset = self.next_offset;
        let _ = file.seek(SeekFrom::Start(wtl_offset)).map_err(failed)?;
        file.write_all(&tile.wtl_bytes).map_err(failed)?;
        let wtl_len = len_u64(tile.wtl_bytes.len(), "spooled .wtl length")?;
        self.next_offset = self.next_offset.saturating_add(wtl_len);

        let (aux_offset, aux_len, has_aux) = if let Some(sidecar) = &tile.aux_col_bytes {
            let offset = self.next_offset;
            file.write_all(sidecar).map_err(failed)?;
            let len = len_u64(sidecar.len(), "spooled .wtl.col length")?;
            self.next_offset = self.next_offset.saturating_add(len);
            (offset, len, true)
        } else {
            (0, 0, false)
        };

        self.parts
            .entry((stripe, window))
            .or_default()
            .push(SpooledPartRef {
                wtl_offset,
                wtl_len,
                aux_offset,
                aux_len,
                has_aux,
                aux_needed_for_an: aux_needed_for_an(tile),
            });
        Ok(())
    }

    /// Reads and removes the next bounded group of `(stripe, window)` spooled parts in sorted order.
    pub(super) fn take_next_group(
        &mut self,
        max_bytes: u64,
        max_windows: usize,
    ) -> Result<Vec<(SubjectStripeId, WindowId, Vec<RawSpooledPart>)>, CoreError> {
        let mut group = Vec::new();
        let mut group_bytes = 0_u64;
        while group.len() < max_windows {
            let Some(&key) = self.parts.keys().next() else {
                break;
            };
            let entry_bytes: u64 = self.parts.get(&key).map_or(0, |refs| {
                refs.iter()
                    .fold(0_u64, |acc, r| acc.saturating_add(r.total_bytes()))
            });
            if !group.is_empty() && group_bytes.saturating_add(entry_bytes) > max_bytes {
                break;
            }
            if let Some(refs) = self.parts.remove(&key) {
                let raw = self.read_refs(&refs)?;
                group_bytes = group_bytes.saturating_add(entry_bytes);
                group.push((key.0, key.1, raw));
            }
        }
        if self.parts.is_empty() {
            self.file = None;
            self.next_offset = 0;
        }
        Ok(group)
    }

    fn read_refs(&mut self, refs: &[SpooledPartRef]) -> Result<Vec<RawSpooledPart>, CoreError> {
        let Some(file) = &mut self.file else {
            return Err(CoreError::Storage(
                "missing temporary tile-part spool file".to_owned(),
            ));
        };
        let mut out = Vec::with_capacity(refs.len());
        for part in refs {
            let wtl = read_slice(file, part.wtl_offset, part.wtl_len)?;
            let sidecar = if part.has_aux {
                Some(read_slice(file, part.aux_offset, part.aux_len)?)
            } else {
                None
            };
            out.push(RawSpooledPart {
                wtl,
                sidecar,
                aux_needed_for_an: part.aux_needed_for_an,
            });
        }
        Ok(out)
    }
}

fn read_slice(file: &mut File, offset: u64, len: u64) -> Result<Bytes, CoreError> {
    let failed = |e: std::io::Error| CoreError::Storage(format!("read tile-part spool: {e}"));
    let len_usize = usize::try_from(len).map_err(|_| CoreError::IntegerOverflow {
        context: "spooled tile part length",
    })?;
    let mut buf = vec![0_u8; len_usize];
    let _ = file.seek(SeekFrom::Start(offset)).map_err(failed)?;
    file.read_exact(&mut buf).map_err(failed)?;
    Ok(Bytes::from(buf))
}

/// Decodes every wave part and unites them in a balanced binary tree (`O(W log W)` in-memory
/// merges, 1 final encode). Returns `Ok(None)` if any part is non-unitable or shares subjects
/// with another part, signalling the caller to fall back to fact-level rebuild.
pub(super) fn decode_and_unite_parts(
    parts: &[RawSpooledPart],
    vector: &StripeMvccVector,
    with_aux: bool,
) -> Result<Option<AssembledTile>, CoreError> {
    let mut assembled = Vec::with_capacity(parts.len());
    for raw in parts {
        let view = TileView::from(SuperTileView::open(raw.wtl.clone())?);
        let aux = raw
            .sidecar
            .as_deref()
            .map(TileAuxData::decode_from_detached_column)
            .transpose()?
            .map(Arc::new);
        let Some(tile) = AssembledTile::of_stored(CachedSuperTile { view, aux }, vector, with_aux)?
        else {
            return Ok(None);
        };
        assembled.push(tile);
    }
    unite_balanced(assembled)
}

fn unite_balanced(mut tiles: Vec<AssembledTile>) -> Result<Option<AssembledTile>, CoreError> {
    while tiles.len() > 1 {
        let mut next = Vec::with_capacity(tiles.len().div_ceil(2));
        let mut iter = tiles.into_iter();
        while let Some(lhs) = iter.next() {
            if let Some(rhs) = iter.next() {
                if lhs.shares_subjects(&rhs) {
                    return Ok(None);
                }
                next.push(lhs.unite(rhs)?);
            } else {
                next.push(lhs);
            }
        }
        tiles = next;
    }
    Ok(tiles.pop())
}

/// Extracts all facts from every spooled wave part for safe fact-level fallback rebuilds.
pub(super) fn extract_spooled_facts(
    stripe: SubjectStripeId,
    parts: &[RawSpooledPart],
) -> Result<Vec<Fact>, CoreError> {
    let mut facts = Vec::new();
    for raw in parts {
        let view = TileView::from(SuperTileView::open(raw.wtl.clone())?);
        let aux = raw
            .sidecar
            .as_deref()
            .map(TileAuxData::decode_from_detached_column)
            .transpose()?;
        let extracted = extract_facts_from_tile_view(stripe, &view, aux.as_ref())?;
        facts.extend(extracted.into_keys());
    }
    Ok(facts)
}

/// Decodes raw `.wtl` bytes in memory into a [`warptile_stripe::SuperTile`] for handover counting.
fn decode_raw_super_tile(wtl: &Bytes) -> Result<warptile_stripe::SuperTile, CoreError> {
    warptile_stripe::SuperTile::decode_without_phase(wtl)
}

impl BulkWindowIngestSession {
    fn spool_wave_part(
        &self,
        stripe: SubjectStripeId,
        window: WindowId,
        added: Added,
        opts: TileBuildOptions,
    ) -> Result<(usize, Option<EncodedStripeTile>), CoreError> {
        let vector = self.vector_of(stripe)?;
        let (generation, _) = self.meta_of(stripe)?;
        let (prepared, events) = self.prepare_work(stripe, added)?;
        let (new, _) = assemble(stripe, window, prepared, vector, opts)?;
        if new.tile.sections().next().is_none() && new.tile.somatic().is_empty() {
            return Ok((events, None));
        }
        Ok((events, Some(new.encode(generation)?)))
    }

    pub(super) fn spool_work_parts(
        &mut self,
        work: Vec<WindowWork>,
        opts: TileBuildOptions,
    ) -> Result<usize, CoreError> {
        let mut count = 0_usize;
        let mut work = work.into_iter().peekable();
        while work.peek().is_some() {
            let group: Vec<WindowWork> = work.by_ref().take(GROUP_WINDOWS).collect();
            let started = Instant::now();
            let session = &*self;
            let encoded: Vec<(SubjectStripeId, WindowId, usize, Option<EncodedStripeTile>)> = group
                .into_par_iter()
                .map(|item| {
                    let (stripe, window) = (item.stripe, item.window);
                    let (events, tile) =
                        session.spool_wave_part(stripe, window, item.added, opts)?;
                    Ok((stripe, window, events, tile))
                })
                .collect::<Result<_, CoreError>>()?;
            self.report.fact_and_compact_ms += started.elapsed().as_secs_f64() * 1000.0;
            for (stripe, window, events, tile) in encoded {
                if events > 0 {
                    let events = len_u64(events, "streaming bulk fact count")?;
                    self.report.total_added_events =
                        self.report.total_added_events.saturating_add(events);
                }
                if let Some(tile) = tile {
                    self.spooled_parts.append(stripe, window, &tile)?;
                    count = count.saturating_add(1);
                }
            }
        }
        Ok(count)
    }

    fn compact_spooled_window(
        &self,
        engine: &WarptileEngine,
        stripe: SubjectStripeId,
        window: WindowId,
        mut parts: Vec<RawSpooledPart>,
        opts: TileBuildOptions,
    ) -> Result<Outcome, CoreError> {
        let vector = self.vector_of(stripe)?;
        let (generation, _) = self.meta_of(stripe)?;
        let (tile, newcomers) = match self.stored(engine, stripe, window) {
            Stored::Nothing => {
                if parts.len() == 1
                    && let Some(raw) = parts.pop()
                {
                    let ctx = QueryContext {
                        vectors: &self.working_vectors,
                        ..engine.query_context()
                    };
                    let counted = if CountedTile::can_count(ctx, window, stripe) {
                        let tile = decode_raw_super_tile(&raw.wtl)?;
                        CountedTile::of(ctx, window, stripe, tile)?
                    } else {
                        None
                    };
                    return Ok(Outcome::New(
                        CompactedTile::Raw {
                            wtl: raw.wtl,
                            sidecar: raw.sidecar,
                            aux_needed_for_an: raw.aux_needed_for_an,
                        },
                        counted,
                    ));
                }
                let Some(united) = decode_and_unite_parts(&parts, vector, !opts.skip_aux)? else {
                    return Ok(Outcome::Rebuild(extract_spooled_facts(stripe, &parts)?));
                };
                let (encoded, tile) = united.encode_and_keep(generation)?;
                let counted = self.count_new_tile(engine, window, stripe, tile)?;
                return Ok(Outcome::New(CompactedTile::Encoded(encoded), counted));
            }
            Stored::Tile(tile) => (tile, None),
            Stored::TileOfOthers(tile, people) => (tile, Some(people)),
            Stored::Facts(..) => {
                return Ok(Outcome::Rebuild(extract_spooled_facts(stripe, &parts)?));
            }
        };
        let Some(new) = decode_and_unite_parts(&parts, vector, !opts.skip_aux)? else {
            return Ok(Outcome::Rebuild(extract_spooled_facts(stripe, &parts)?));
        };
        if new.tile.sections().next().is_none() && new.tile.somatic().is_empty() {
            return Ok(Outcome::Unchanged);
        }
        let outcome =
            Self::unite_with_stored(engine, tile, newcomers, new, vector, opts, generation)?;
        match outcome {
            Some(done) => Ok(done),
            None => Ok(Outcome::Rebuild(extract_spooled_facts(stripe, &parts)?)),
        }
    }

    /// Unites all spooled per-wave tile parts once per `(stripe, window)` and hands the final
    /// tiles to `TileWriter`, eliminating quadratic multi-wave decode/re-encode amplification.
    pub(super) async fn flush_spooled_parts(
        &mut self,
        engine: &WarptileEngine,
    ) -> Result<(), CoreError> {
        let opts = TileBuildOptions {
            compute_planes: false,
            skip_aux: !engine.storage_profile().has_aux_column(),
        };
        loop {
            let group = self
                .spooled_parts
                .take_next_group(GROUP_BYTES, GROUP_WINDOWS)?;
            if group.is_empty() {
                break;
            }
            if group
                .iter()
                .any(|(stripe, window, _)| self.waits(*stripe, *window))
            {
                self.place_tiles().await?;
            }
            let started = Instant::now();
            let session = &*self;
            let outcomes: Vec<(SubjectStripeId, WindowId, usize, Outcome)> = group
                .into_par_iter()
                .map(|(stripe, window, parts)| {
                    let outcome =
                        session.compact_spooled_window(engine, stripe, window, parts, opts)?;
                    Ok((stripe, window, 0_usize, outcome))
                })
                .collect::<Result<_, CoreError>>()?;
            self.report.fact_and_compact_ms += started.elapsed().as_secs_f64() * 1000.0;
            let _ = self.apply_outcomes(engine, outcomes, opts).await?;
        }
        Ok(())
    }
}
