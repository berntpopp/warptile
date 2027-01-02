//! Temporary local tile-part spool and balanced k-way unite for multi-wave
//! [`BulkWindowIngestSession`](super::BulkWindowIngestSession) runs.
//!
//! When opted in via [`BulkWindowIngestSession::enable_wave_spool`], each wave encodes only its
//! own subjects per `(stripe, window)` and appends the compressed `.wtl` + optional `.wtl.col`
//! bytes to one unlinked temporary file (encrypted with an ephemeral per-session
//! ChaCha20-Poly1305 key whenever the engine has an active `EnvelopeCryptor`). At commit time,
//! parts for each `(stripe, window)` are united once in a balanced binary tree and written to
//! `<store>/data/tiles/` a single time with zero orphaned `.wtls` objects.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::PathBuf;
use std::sync::Arc;
use std::time::Instant;

use bytes::Bytes;
use rayon::prelude::*;
use warptile_capsule::ChaCha20EnvelopeCryptor;
use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId, SubjectStripeId, WindowId};
use warptile_stripe::{SuperTile, SuperTileView, TileView};

use super::BulkWindowIngestSession;
use super::windows::{
    Added, GROUP_BYTES, GROUP_WINDOWS, Outcome, RebuildSource, Stored, WindowWork, assemble,
};
use crate::compactor::{WindowCompactionOutput, aux_needed_for_an, compact_window_direct_facts};
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::facts::Fact;
use crate::facts_fold::apply_fact_delta;
use crate::facts_runs::separate_covers;
use crate::frame::len_u64;
use crate::manifest::StripeStateRef;
use crate::query::QueryContext;
use crate::tile_assembled::AssembledTile;
use crate::tile_aux::TileAuxData;
use crate::tile_cache::CachedSuperTile;
use crate::tile_codec::{EncodedStripeTile, TileBuildOptions, extract_facts_from_tile_view};
use crate::tile_writer::TileFiles;
use crate::window_handover::CountedTile;

/// Key slot inside the spool's private ephemeral keyring (isolated from any store subject key).
const SPOOL_KEY_SUBJECT: GlobalSubjectId = GlobalSubjectId(0);
const SPOOL_AAD_DOMAIN: &[u8] = b"WARPTILE_TILESPOOL_V1";

fn spool_aad(stripe: SubjectStripeId, window: WindowId, part_idx: u32, is_col: bool) -> Vec<u8> {
    let mut aad = Vec::with_capacity(SPOOL_AAD_DOMAIN.len() + 15);
    aad.extend_from_slice(SPOOL_AAD_DOMAIN);
    aad.extend_from_slice(&stripe.0.to_le_bytes());
    aad.extend_from_slice(&window.contig.0.to_le_bytes());
    aad.extend_from_slice(&window.window_idx.to_le_bytes());
    aad.extend_from_slice(&part_idx.to_le_bytes());
    aad.push(u8::from(is_col));
    aad
}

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
    part_idx: u32,
    has_aux: bool,
    encrypted: bool,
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

/// Single anonymous temp file holding encoded per-wave tile parts until commit.
#[derive(Debug, Default)]
pub(super) struct TilePartSpool {
    enabled: bool,
    dir: Option<PathBuf>,
    file: Option<File>,
    cryptor: Option<ChaCha20EnvelopeCryptor>,
    next_offset: u64,
    parts: BTreeMap<(SubjectStripeId, WindowId), Vec<SpooledPartRef>>,
}

impl TilePartSpool {
    pub(super) fn enable(&mut self, dir: Option<PathBuf>) {
        self.enabled = true;
        self.dir = dir;
    }

    pub(super) const fn is_enabled(&self) -> bool {
        self.enabled
    }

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

    fn ensure_cryptor(&mut self) -> Result<&ChaCha20EnvelopeCryptor, CoreError> {
        if self.cryptor.is_none() {
            let cryptor = ChaCha20EnvelopeCryptor::new();
            cryptor.keyring().provision_subject(SPOOL_KEY_SUBJECT)?;
            self.cryptor = Some(cryptor);
        }
        self.cryptor.as_ref().ok_or_else(|| {
            CoreError::DecryptionFailed("missing tile-part spool cryptor".to_owned())
        })
    }

    /// Appends one wave's encoded tile part for `(stripe, window)` to the local spool file.
    pub(super) fn append(
        &mut self,
        stripe: SubjectStripeId,
        window: WindowId,
        tile: &EncodedStripeTile,
        encrypt: bool,
    ) -> Result<(), CoreError> {
        let part_idx = u32::try_from(self.parts.get(&(stripe, window)).map_or(0, Vec::len))
            .map_err(|_| CoreError::IntegerOverflow {
                context: "spooled wave part index",
            })?;
        let (wtl_disk, aux_disk) = if encrypt {
            let cryptor = self.ensure_cryptor()?;
            let wtl_aad = spool_aad(stripe, window, part_idx, false);
            let wtl_enc = cryptor.encrypt_with_aad(SPOOL_KEY_SUBJECT, &tile.wtl_bytes, &wtl_aad)?;
            let aux_enc = tile
                .aux_col_bytes
                .as_deref()
                .map(|raw| {
                    let aad = spool_aad(stripe, window, part_idx, true);
                    cryptor.encrypt_with_aad(SPOOL_KEY_SUBJECT, raw, &aad)
                })
                .transpose()?;
            (wtl_enc, aux_enc)
        } else {
            (Vec::new(), None)
        };
        let wtl_bytes: &[u8] = if encrypt { &wtl_disk } else { &tile.wtl_bytes };
        let aux_bytes: Option<&[u8]> = if encrypt {
            aux_disk.as_deref()
        } else {
            tile.aux_col_bytes.as_deref()
        };

        let dir = self.dir.clone().unwrap_or_else(std::env::temp_dir);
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
        file.write_all(wtl_bytes).map_err(failed)?;
        let wtl_len = len_u64(wtl_bytes.len(), "spooled .wtl length")?;
        self.next_offset = self.next_offset.saturating_add(wtl_len);

        let (aux_offset, aux_len, has_aux) = if let Some(sidecar) = aux_bytes {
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
                part_idx,
                has_aux,
                encrypted: encrypt,
                aux_needed_for_an: aux_needed_for_an(tile),
            });
        Ok(())
    }

    /// Reads and removes the next bounded group of `(stripe, window)` spooled parts in sorted
    /// order, budgeting both spooled bytes and any existing stored/staged tile bytes.
    pub(super) fn take_next_group(
        &mut self,
        max_bytes: u64,
        max_windows: usize,
        existing_bytes: impl Fn(SubjectStripeId, WindowId) -> u64,
    ) -> Result<Vec<(SubjectStripeId, WindowId, Vec<RawSpooledPart>)>, CoreError> {
        let mut group = Vec::new();
        let mut group_bytes = 0_u64;
        while group.len() < max_windows {
            let Some(&key) = self.parts.keys().next() else {
                break;
            };
            let spooled_bytes = self.parts.get(&key).map_or(0, |refs| {
                refs.iter()
                    .fold(0_u64, |acc, r| acc.saturating_add(r.total_bytes()))
            });
            let total_bytes = spooled_bytes.saturating_add(existing_bytes(key.0, key.1));
            if !group.is_empty() && group_bytes.saturating_add(total_bytes) > max_bytes {
                break;
            }
            if let Some(refs) = self.parts.remove(&key) {
                let raw = self.read_refs(key.0, key.1, &refs)?;
                group_bytes = group_bytes.saturating_add(total_bytes);
                group.push((key.0, key.1, raw));
            }
        }
        if self.parts.is_empty() {
            self.file = None;
            self.cryptor = None;
            self.next_offset = 0;
        }
        Ok(group)
    }

    fn read_refs(
        &mut self,
        stripe: SubjectStripeId,
        window: WindowId,
        refs: &[SpooledPartRef],
    ) -> Result<Vec<RawSpooledPart>, CoreError> {
        let Some(file) = &mut self.file else {
            return Err(CoreError::Storage(
                "missing temporary tile-part spool file".to_owned(),
            ));
        };
        let cryptor = self.cryptor.as_ref();
        let mut out = Vec::with_capacity(refs.len());
        for part in refs {
            let raw_wtl = read_slice(file, part.wtl_offset, part.wtl_len)?;
            let wtl = if part.encrypted {
                let c = cryptor.ok_or_else(|| {
                    CoreError::DecryptionFailed("missing tile-part spool cryptor".to_owned())
                })?;
                let aad = spool_aad(stripe, window, part.part_idx, false);
                Bytes::from(c.decrypt_with_aad(SPOOL_KEY_SUBJECT, &raw_wtl, &aad)?)
            } else {
                Bytes::from(raw_wtl)
            };
            let sidecar = if part.has_aux {
                let raw_aux = read_slice(file, part.aux_offset, part.aux_len)?;
                let plain = if part.encrypted {
                    let c = cryptor.ok_or_else(|| {
                        CoreError::DecryptionFailed("missing tile-part spool cryptor".to_owned())
                    })?;
                    let aad = spool_aad(stripe, window, part.part_idx, true);
                    Bytes::from(c.decrypt_with_aad(SPOOL_KEY_SUBJECT, &raw_aux, &aad)?)
                } else {
                    Bytes::from(raw_aux)
                };
                Some(plain)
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

fn read_slice(file: &mut File, offset: u64, len: u64) -> Result<Vec<u8>, CoreError> {
    let failed = |e: std::io::Error| CoreError::Storage(format!("read tile-part spool: {e}"));
    let len_usize = usize::try_from(len).map_err(|_| CoreError::IntegerOverflow {
        context: "spooled tile part length",
    })?;
    let mut buf = vec![0_u8; len_usize];
    let _ = file.seek(SeekFrom::Start(offset)).map_err(failed)?;
    file.read_exact(&mut buf).map_err(failed)?;
    Ok(buf)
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

/// Rebuilds one window from `base` plus spooled wave parts inside the bounded `REBUILT_AT_ONCE`
/// loop, calling [`separate_covers`] per wave part so disjoint `Fact::Cover` + `Fact::Run` sets
/// fold cleanly without overstating `AN`.
pub(super) fn rebuild_from_spooled_parts(
    stripe: SubjectStripeId,
    window: WindowId,
    generation: u64,
    base: Option<BTreeMap<Fact, i64>>,
    parts: Vec<RawSpooledPart>,
    vector: &StripeMvccVector,
    opts: TileBuildOptions,
) -> Result<WindowCompactionOutput, CoreError> {
    let mut counts = BTreeMap::new();
    for raw in parts {
        let view = TileView::from(SuperTileView::open(raw.wtl)?);
        let aux = raw
            .sidecar
            .as_deref()
            .map(TileAuxData::decode_from_detached_column)
            .transpose()?;
        let extracted = extract_facts_from_tile_view(stripe, &view, aux.as_ref())?;
        let mut part_facts: Vec<Fact> = extracted.into_keys().collect();
        separate_covers(&mut counts, &mut part_facts);
        for fact in part_facts {
            if fact.subject().stripe_id().ok() != Some(stripe) {
                return Err(CoreError::Codec(format!(
                    "compaction input for stripe {} references another stripe",
                    stripe.0
                )));
            }
            apply_fact_delta(&mut counts, fact, 1);
        }
    }
    compact_window_direct_facts(
        stripe,
        window,
        generation,
        Some(base.unwrap_or_default()),
        counts.into_keys().collect(),
        vector,
        opts,
    )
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
        encrypt: bool,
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
                    self.spooled_parts.append(stripe, window, &tile, encrypt)?;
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
                    let counted = if !self.counted_tiles.is_full()
                        && CountedTile::can_count(ctx, window, stripe)
                    {
                        let tile = SuperTile::decode_without_phase(&raw.wtl)?;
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
                    return Ok(Outcome::Rebuild(RebuildSource::Spooled(parts)));
                };
                let (encoded, tile) = united.encode_and_keep(generation)?;
                let counted = self.count_new_tile(engine, window, stripe, tile)?;
                return Ok(Outcome::New(CompactedTile::Encoded(encoded), counted));
            }
            Stored::Tile(tile) => (tile, None),
            Stored::TileOfOthers(tile, people) => (tile, Some(people)),
            Stored::Facts(..) => {
                return Ok(Outcome::Rebuild(RebuildSource::Spooled(parts)));
            }
        };
        let Some(new) = decode_and_unite_parts(&parts, vector, !opts.skip_aux)? else {
            return Ok(Outcome::Rebuild(RebuildSource::Spooled(parts)));
        };
        if new.tile.sections().next().is_none() && new.tile.somatic().is_empty() {
            return Ok(Outcome::Unchanged);
        }
        let outcome =
            Self::unite_with_stored(engine, tile, newcomers, new, vector, opts, generation)?;
        match outcome {
            Some(done) => Ok(done),
            None => Ok(Outcome::Rebuild(RebuildSource::Spooled(parts))),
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
            let staged = &self.staged_windows;
            let group = self.spooled_parts.take_next_group(
                GROUP_BYTES,
                GROUP_WINDOWS,
                |stripe, window| {
                    staged
                        .get(&stripe)
                        .and_then(|m| m.get(&window))
                        .and_then(Option::as_ref)
                        .or_else(|| engine.partitions.tile_stripe_ref(window, stripe))
                        .map_or(0, StripeStateRef::tile_bytes)
                },
            )?;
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

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
#[path = "engine_bulk_parts_tests.rs"]
mod tests;
