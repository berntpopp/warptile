//! The coverage of samples: where the depth of sequencing reaches given levels.
//!
//! It is optional and kept beside the genotypes in `coverage/<number>.wcov`, up to
//! [`TRACKS_PER_FILE`] tracks per file. A track belongs to one or more subjects, such as all that
//! were sequenced with one capture kit. A subject has at most one track: that in the file with the
//! highest number. The format is in `docs/spec/wcov-layer-v1.md`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, PoisonError, RwLock};

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use sha2::{Digest as _, Sha256};
use warptile_analytics::{CoverageChange, DepthFilter};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, GlobalSubjectId, SubjectStripeId, WINDOW_SIZE_BP, WindowId};

use crate::chromosome_depth::ChromosomeDepth;
use crate::coverage_input::Track;
use crate::layer_file::{self, Magic};
use crate::store_lock::sync_dir;
use crate::store_sites::{RawBlock, SiteFile};

mod levels;

const MAGIC: Magic = Magic {
    file: *b"WCOV\x01\x00\x00\x00",
    blocks: *b"WCVB\x01\x00\x00\x00",
};
const EXTENSION: &str = "wcov";
/// Tracks compressed together. Neighbours in a file make each other smaller, and all of them are in
/// memory while the file is written.
pub const TRACKS_PER_FILE: usize = 64;
/// A change of the level is stored in the lowest bits of the distance to the previous one.
const LEVEL_BITS: u32 = 4;
/// Most levels of a file.
pub const MAX_LEVELS: usize = (1 << LEVEL_BITS) - 1;
/// Blocks read together when a file is rewritten.
const BLOCKS_PER_READ: usize = 1024;

/// Changes of the level in one window: offset, and number of levels reached from there on.
type Changes = Vec<(u32, u8)>;

/// What a track is about.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TrackInfo {
    /// Name of the input file.
    pub file: String,
    pub sha256: String,
    /// Whether the file listed target regions instead of depths.
    pub targets: bool,
    /// Bases with at least the depth of each level.
    pub bases: Vec<u64>,
    /// `None` for target regions, and if an older release read the file.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub depths: Option<ChromosomeDepth>,
    pub subjects: BTreeSet<u64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct Header {
    /// Version of the writer.
    warptile: String,
    /// Depths, ascending.
    levels: Vec<u32>,
    tracks: Vec<TrackInfo>,
}

struct Part {
    path: PathBuf,
    header: Header,
    blocks: SiteFile,
}

/// All coverage of a store.
pub struct Coverage {
    dir: PathBuf,
    /// Ascending by number.
    parts: Vec<Part>,
}

/// Coverage of one subject.
pub struct SubjectCoverage<'a> {
    pub levels: &'a [u32],
    pub track: &'a TrackInfo,
    part: usize,
    index: usize,
}

impl Part {
    fn open(path: PathBuf) -> Result<Option<Self>, CoreError> {
        let Some((header, blocks)) = layer_file::open(&path, MAGIC)? else {
            return Ok(None);
        };
        let header: Header = serde_json::from_slice(&header)
            .map_err(|e| CoreError::Codec(format!("{}: {e}", path.display())))?;
        Ok(Some(Self {
            path,
            header,
            blocks,
        }))
    }

    fn write(&self, blocks: &[RawBlock]) -> Result<usize, CoreError> {
        write_part(&self.path, &self.header, blocks)
    }
}

fn write_part(path: &Path, header: &Header, blocks: &[RawBlock]) -> Result<usize, CoreError> {
    let header = serde_json::to_vec(header)
        .map_err(|e| CoreError::Codec(format!("encode coverage header: {e}")))?;
    layer_file::write(path, MAGIC, &header, blocks)
}

/// Encodes the changes of the tracks with data in a window.
fn encode_block(window: WindowId, tracks: &[(usize, &Changes)]) -> RawBlock {
    let count = |n: usize| u64::try_from(n).unwrap_or(u64::MAX);
    let mut out = WireWriter::new();
    for (track, changes) in tracks {
        out.write_varint_u64(count(*track));
        out.write_varint_u64(count(changes.len()));
        let mut previous = 0;
        for (offset, level) in *changes {
            let distance = u64::from(offset.saturating_sub(previous));
            out.write_varint_u64(distance << LEVEL_BITS | u64::from(*level));
            previous = *offset;
        }
    }
    RawBlock {
        window,
        count: tracks.len(),
        raw: out.into_bytes(),
    }
}

fn decode_block(count: usize, raw: &[u8]) -> Result<Vec<(usize, Changes)>, CoreError> {
    let damaged = || CoreError::Codec("damaged coverage block".to_owned());
    let mut cur = WireCursor::new(raw);
    let mut out = Vec::new();
    for _ in 0..count {
        let track = usize::try_from(cur.read_varint_u64()?).map_err(|_| damaged())?;
        let mut changes = Vec::new();
        let mut offset = 0_u32;
        for _ in 0..cur.read_varint_u64()? {
            let value = cur.read_varint_u64()?;
            let distance = u32::try_from(value >> LEVEL_BITS).map_err(|_| damaged())?;
            offset = offset.checked_add(distance).ok_or_else(damaged)?;
            let level = value & ((1 << LEVEL_BITS) - 1);
            changes.push((offset, u8::try_from(level).map_err(|_| damaged())?));
        }
        out.push((track, changes));
    }
    Ok(out)
}

impl Coverage {
    /// Opens the coverage below `dir`, which may not exist.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors and checksum or decoding errors.
    pub fn open(dir: &Path) -> Result<Self, CoreError> {
        let paths = layer_file::numbered_in(dir, EXTENSION)?;
        let parts = paths.into_values().map(|path| Part::open(path).transpose());
        Ok(Self {
            dir: dir.to_owned(),
            parts: parts.flatten().collect::<Result<_, _>>()?,
        })
    }

    /// Coverage by subject.
    pub fn subjects(&self) -> BTreeMap<GlobalSubjectId, SubjectCoverage<'_>> {
        let mut out = BTreeMap::new();
        for (part, of) in self.parts.iter().enumerate() {
            for (index, track) in of.header.tracks.iter().enumerate() {
                for subject in &track.subjects {
                    let coverage = SubjectCoverage {
                        levels: &of.header.levels,
                        track,
                        part,
                        index,
                    };
                    out.insert(GlobalSubjectId(*subject), coverage);
                }
            }
        }
        out
    }

    /// Adds tracks in place of what their subjects had. Returns the size of the new file.
    ///
    /// # Errors
    /// Returns read, encoding and write errors.
    pub fn add(
        &mut self,
        levels: &[u32],
        tracks: Vec<(TrackInfo, Track)>,
    ) -> Result<usize, CoreError> {
        let (infos, tracks): (Vec<TrackInfo>, Vec<Track>) = tracks.into_iter().unzip();
        let mut windows: BTreeMap<WindowId, Vec<(usize, &Changes)>> = BTreeMap::new();
        for (index, track) in tracks.iter().enumerate() {
            for (window, changes) in &track.windows {
                windows.entry(*window).or_default().push((index, changes));
            }
        }
        let windows: Vec<_> = windows.into_iter().collect();
        let blocks = windows.par_iter();
        let blocks: Vec<RawBlock> = blocks.map(|(id, t)| encode_block(*id, t)).collect();
        let subjects: BTreeSet<u64> = infos.iter().flat_map(|t| &t.subjects).copied().collect();
        let header = Header {
            warptile: env!("CARGO_PKG_VERSION").to_owned(),
            levels: levels.to_vec(),
            tracks: infos,
        };
        let last = self.parts.last().and_then(|p| p.path.file_stem());
        let last = last.and_then(|s| s.to_str()?.parse::<u64>().ok());
        let number = last.map_or(1, |n| n.saturating_add(1));
        let path = self.dir.join(format!("{number}.{EXTENSION}"));
        let bytes = write_part(&path, &header, &blocks)?;
        // Until this is done, the file with the higher number counts.
        self.retain(|subject| !subjects.contains(&subject.0))?;
        self.parts.extend(Part::open(path)?);
        Ok(bytes)
    }

    /// Erases the coverage of the subjects that `keep` rejects.
    ///
    /// # Errors
    /// Returns read, encoding and write errors.
    pub fn retain(&mut self, keep: impl Fn(GlobalSubjectId) -> bool) -> Result<(), CoreError> {
        for mut part in std::mem::take(&mut self.parts) {
            let subjects = part.header.tracks.iter().flat_map(|t| &t.subjects);
            if subjects.clone().all(|s| keep(GlobalSubjectId(*s))) {
                self.parts.push(part);
                continue;
            }
            let mut numbers: Vec<Option<usize>> = Vec::new();
            let mut kept = 0_usize;
            part.header.tracks.retain_mut(|track| {
                track.subjects.retain(|s| keep(GlobalSubjectId(*s)));
                let stays = !track.subjects.is_empty();
                numbers.push(stays.then_some(kept));
                kept = kept.saturating_add(usize::from(stays));
                stays
            });
            if kept == 0 {
                fs::remove_file(&part.path).map_err(|e| {
                    CoreError::Storage(format!("remove {}: {e}", part.path.display()))
                })?;
                sync_dir(&self.dir)?;
                continue;
            }
            let entries = part.blocks.entries().to_vec();
            let mut blocks: Vec<RawBlock> = Vec::with_capacity(entries.len());
            for entries in entries.chunks(BLOCKS_PER_READ) {
                let bytes = part.blocks.read(entries)?;
                let rewritten = entries.par_iter().map(|entry| {
                    let tracks = decode_block(entry.count(), &bytes.unpack_raw(entry)?)?;
                    let tracks: Vec<(usize, &Changes)> = tracks
                        .iter()
                        .filter_map(|(t, changes)| Some(((*numbers.get(*t)?)?, changes)))
                        .collect();
                    Ok(encode_block(entry.window, &tracks))
                });
                let rewritten: Vec<RawBlock> = rewritten.collect::<Result<_, CoreError>>()?;
                blocks.extend(rewritten.into_iter().filter(|b| b.count > 0));
            }
            part.write(&blocks)?;
            self.parts.extend(Part::open(part.path)?);
        }
        Ok(())
    }

    /// Number of the first track of each file when all are counted together.
    fn first_tracks(&self) -> Vec<u32> {
        let mut tracks = 0_u32;
        let parts = self.parts.iter().map(|part| {
            let count = u32::try_from(part.header.tracks.len()).unwrap_or(u32::MAX);
            let first = tracks;
            tracks = tracks.saturating_add(count);
            first
        });
        parts.collect()
    }

    /// Number of the track of each subject when all are counted together.
    fn track_numbers(&self) -> BTreeMap<GlobalSubjectId, u32> {
        let starts = self.first_tracks();
        let number = |c: &SubjectCoverage<'_>| {
            let index = u32::try_from(c.index).ok()?;
            Some(starts.get(c.part)?.saturating_add(index))
        };
        let subjects = self.subjects();
        let numbers = subjects.iter().filter_map(|(s, c)| Some((*s, number(c)?)));
        numbers.collect()
    }

    /// Genotypes with at least `min_depth` reads.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if coverage was stored without that level.
    pub fn filter(self, min_depth: u32) -> Result<DepthFilter, CoreError> {
        let mut levels = Vec::new();
        for part in &self.parts {
            let level = part.header.levels.iter().position(|l| *l == min_depth);
            let level = level.and_then(|l| u8::try_from(l.saturating_add(1)).ok());
            levels.push(level.ok_or_else(|| {
                CoreError::NotFound(format!(
                    "--min-depth {min_depth}: {} was added with the levels {:?}; choose one of them, \
                     or add the coverage again with --levels",
                    part.path.display(),
                    part.header.levels
                ))
            })?);
        }
        let starts = self.first_tracks();
        let track_of = self.track_numbers();
        let parts: Vec<(Mutex<SiteFile>, u8, u32)> = self
            .parts
            .into_iter()
            .zip(levels)
            .zip(starts)
            .map(|((part, level), start)| (Mutex::new(part.blocks), level, start))
            .collect();
        let parts = Arc::new(parts);
        Ok(DepthFilter::new(track_of, move |window| {
            let mut out = Vec::new();
            for (file, level, start) in parts.iter() {
                read_changes(file, window, *level, *start, &mut out)?;
            }
            out.sort_unstable();
            Ok(out)
        }))
    }

    /// Attaches `.wcov` per-subject coverage scoping and its SHA-256 fingerprint to `policy`.
    ///
    /// # Errors
    /// Propagates coverage open, empty-store, or stripe errors.
    pub fn attach_to_assume_hom_ref(
        dir: &Path,
        policy: warptile_catalog::AssumeHomRef,
    ) -> Result<warptile_catalog::AssumeHomRef, CoreError> {
        let cov = Self::open(dir)?;
        let digest = cov.sidecar_digest();
        Ok(policy
            .with_coverage_digest(digest)
            .with_subject_coverage(cov.into_homref_mask()?))
    }

    /// SHA-256 fingerprint of the active coverage sidecar mapping (`subject -> sha256, targets,
    /// levels, bases`) for LOCO/cache invalidation (`#83.5`).
    #[must_use]
    pub fn sidecar_digest(&self) -> [u8; 32] {
        let subjects = self.subjects();
        let mut h = Sha256::new();
        h.update(b"warptile-wloc-v1-coverage");
        h.update((subjects.len() as u64).to_le_bytes());
        for (subject, cov) in subjects {
            h.update(subject.0.to_le_bytes());
            h.update((cov.track.sha256.len() as u64).to_le_bytes());
            h.update(cov.track.sha256.as_bytes());
            h.update([u8::from(cov.track.targets)]);
            h.update((cov.levels.len() as u64).to_le_bytes());
            for &level in cov.levels {
                h.update(level.to_le_bytes());
            }
            h.update((cov.track.bases.len() as u64).to_le_bytes());
            for &bases in &cov.track.bases {
                h.update(bases.to_le_bytes());
            }
        }
        h.finalize().into()
    }

    /// Builds a per-subject coverage mask callback for `--assume-hom-ref-coverage` (`#83.5`).
    ///
    /// A subject is covered at `(contig, pos)` iff its `.wcov` track (target BED or depth track)
    /// reaches at least its lowest stored level (`reached > 0`) at that position. Subjects without
    /// a `.wcov` track are never promoted. Uses a bounded `RwLock` multi-window cache and decodes
    /// outside the lock so parallel scans never serialize; I/O and decode errors propagate.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if the store has no `.wcov` coverage tracks, or propagates
    /// subject stripe errors.
    #[allow(clippy::type_complexity)]
    pub fn into_homref_mask(
        self,
    ) -> Result<
        impl Fn(SubjectStripeId, warptile_core::ContigId, u32, &mut [u64]) -> Result<(), CoreError>
        + Send
        + Sync,
        CoreError,
    > {
        const MAX_CACHED_WINDOWS: usize = 64;
        type DecodedWindow = Vec<(u32, Vec<(u32, u32)>)>;
        let track_of = self.track_numbers();
        if track_of.is_empty() {
            return Err(CoreError::NotFound(
                "--assume-hom-ref-coverage requires stored .wcov coverage tracks \
                 (`warptile coverage --targets` or `--input`); none found in this store"
                    .to_owned(),
            ));
        }
        let mut by_stripe_track: BTreeMap<(SubjectStripeId, u32), Vec<(usize, u64)>> =
            BTreeMap::new();
        for (subject, track) in track_of {
            let stripe = subject.stripe_id()?;
            let local = subject.local_id().0;
            let (word, bit) = (usize::from(local >> 6), 1_u64 << (local & 63));
            let words = by_stripe_track.entry((stripe, track)).or_default();
            match words.last_mut() {
                Some((last, bits)) if *last == word => *bits |= bit,
                _ => words.push((word, bit)),
            }
        }
        let starts = self.first_tracks();
        let parts: Vec<(Mutex<SiteFile>, u32)> = self
            .parts
            .into_iter()
            .zip(starts)
            .map(|(part, start)| (Mutex::new(part.blocks), start))
            .collect();
        let parts = Arc::new(parts);
        let by_stripe_track = Arc::new(by_stripe_track);
        let cache: Arc<RwLock<BTreeMap<WindowId, Arc<DecodedWindow>>>> =
            Arc::new(RwLock::new(BTreeMap::new()));
        Ok(
            move |stripe: SubjectStripeId,
                  contig: warptile_core::ContigId,
                  pos: u32,
                  mask: &mut [u64]|
                  -> Result<(), CoreError> {
                let (window, offset) = WindowId::from_linear_pos(contig, pos);
                let off = u32::from(offset.0);
                let cached = {
                    let guard = cache.read().unwrap_or_else(PoisonError::into_inner);
                    guard.get(&window).map(Arc::clone)
                };
                let tracks = if let Some(hit) = cached {
                    hit
                } else {
                    let mut decoded = Vec::new();
                    for (file, start) in parts.iter() {
                        for (idx, changes) in read_window(file, window)? {
                            let track =
                                start.saturating_add(u32::try_from(idx).unwrap_or(u32::MAX));
                            let spans = covered_spans(&changes);
                            if !spans.is_empty() {
                                decoded.push((track, spans));
                            }
                        }
                    }
                    let entry = Arc::new(decoded);
                    let mut guard = cache.write().unwrap_or_else(PoisonError::into_inner);
                    if guard.len() >= MAX_CACHED_WINDOWS {
                        guard.pop_first();
                    }
                    guard.insert(window, Arc::clone(&entry));
                    entry
                };
                for (track, spans) in tracks.iter() {
                    let i = spans.partition_point(|&(_, end)| end <= off);
                    if spans.get(i).is_some_and(|&(s, _)| s <= off)
                        && let Some(words) = by_stripe_track.get(&(stripe, *track))
                    {
                        for &(w, bits) in words {
                            if let Some(slot) = mask.get_mut(w) {
                                *slot |= bits;
                            }
                        }
                    }
                }
                Ok(())
            },
        )
    }
}

/// Converts window-local `(offset, reached_level)` transitions into covered `[start, end)` spans.
fn covered_spans(changes: &[(u32, u8)]) -> Vec<(u32, u32)> {
    let mut spans = Vec::new();
    let mut open: Option<u32> = None;
    for &(offset, reached) in changes {
        match (open, reached > 0) {
            (None, true) => open = Some(offset),
            (Some(start), false) => {
                if offset > start {
                    spans.push((start, offset));
                }
                open = None;
            }
            _ => {}
        }
    }
    if let Some(start) = open
        && WINDOW_SIZE_BP > start
    {
        spans.push((start, WINDOW_SIZE_BP));
    }
    spans
}

/// Appends where the tracks of a file start or stop to reach `level`. Their numbers begin at
/// `start`.
fn read_changes(
    file: &Mutex<SiteFile>,
    window: WindowId,
    level: u8,
    start: u32,
    out: &mut Vec<CoverageChange>,
) -> Result<(), CoreError> {
    let base = window.window_idx.saturating_mul(WINDOW_SIZE_BP);
    for (track, changes) in read_window(file, window)? {
        let track = start.saturating_add(u32::try_from(track).unwrap_or(u32::MAX));
        let mut covered = false;
        for (offset, reached) in changes {
            if (reached >= level) != covered {
                covered = !covered;
                out.push(CoverageChange {
                    pos: base.saturating_add(offset),
                    track,
                    covered,
                });
            }
        }
    }
    Ok(())
}

/// Changes of the tracks of a file in a window, by index of the track.
fn read_window(
    file: &Mutex<SiteFile>,
    window: WindowId,
) -> Result<Vec<(usize, Changes)>, CoreError> {
    let (entry, bytes) = {
        let mut file = file.lock().unwrap_or_else(PoisonError::into_inner);
        let found = file.entries().binary_search_by_key(&window, |e| e.window);
        let entry = found.ok().and_then(|i| file.entries().get(i).cloned());
        let Some(entry) = entry else {
            return Ok(Vec::new());
        };
        let bytes = file.read(std::slice::from_ref(&entry))?;
        (entry, bytes)
    };
    decode_block(entry.count(), &bytes.unpack_raw(&entry)?)
}
