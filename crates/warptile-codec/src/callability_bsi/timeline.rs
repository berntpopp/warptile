//! Shared 2-plane `4 kb` checkpoint + sparse `XOR` transition timeline for one `64 kb` window.
//!
//! Each subject contributes a piecewise-constant 2-bit state over window offsets. The
//! timeline stores the exact plane bitmaps at every sub-block start (checkpoints) and, inside
//! each sub-block, only the offsets where at least one subject's state changes, as per-plane
//! `XOR` deltas. Reconstructing the planes at any offset therefore touches one checkpoint plus
//! the transitions of a single sub-block, never the full 65,536-base window.

use crate::RoaringBitmap as Bitmap;
use rayon::prelude::*;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, WINDOW_SIZE_BP};

use crate::bitmap_from_ids;
use crate::wire_ext::{
    bitmap_to_u16s, codec_err, ensure_subject_bound, read_count, read_subject_bitmap,
    read_u16_gaps, read_varint_u32, u16s_to_bitmap, write_bitmap, write_len, write_u16_gaps,
};
use warptile_core::COMMON_PLANE_THRESHOLD;

/// Width of one checkpointed sub-block in base pairs (`4 kb`).
pub const SUBBLOCK_SIZE_BP: u32 = 4096;
/// Number of sub-blocks per `64 kb` window.
pub const SUBBLOCKS_PER_WINDOW: usize = 16;

/// `WBS3` compact subject-set tag: empty set (0 payload bytes).
pub const COMPACT_SET_EMPTY: u8 = 0;
/// `WBS3` compact subject-set tag: sparse `u16` gap-varint list (`1 <= k < 512`).
pub const COMPACT_SET_SPARSE_U16: u8 = 1;
/// `WBS3` compact subject-set tag: portable Roaring bitmap (`k >= 512`).
pub const COMPACT_SET_ROARING: u8 = 2;

/// Interval `(start, end_excl, state)` of window offsets.
pub(crate) type Segment = (u32, u32, u8);

/// Sparse per-plane `XOR` delta applied at one window offset.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PlaneTransition {
    /// Window offset at which the delta takes effect (inclusive).
    pub offset: u16,
    /// Per-plane symmetric-difference bitmaps.
    pub delta: [Bitmap; 2],
}

/// Checkpoints and transitions for all sixteen sub-blocks of one window.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Timeline {
    pub(crate) checkpoints: Vec<[Bitmap; 2]>,
    pub(crate) transitions: Vec<Vec<PlaneTransition>>,
}

impl Default for Timeline {
    fn default() -> Self {
        Self {
            checkpoints: vec![empty_planes(); SUBBLOCKS_PER_WINDOW],
            transitions: vec![Vec::new(); SUBBLOCKS_PER_WINDOW],
        }
    }
}

/// Returns a pair of empty planes.
#[must_use]
pub(crate) fn empty_planes() -> [Bitmap; 2] {
    [Bitmap::new(), Bitmap::new()]
}

/// Returns the index of the `4 kb` sub-block containing window offset `offset`.
#[must_use]
pub(crate) fn subblock_of(offset: u16) -> usize {
    usize::from(offset) / 4096
}

/// Packs `(pos: u16, subject: u16, bits: 1..=3)` into one sortable `u64` key:
/// `(pos << 18) | (subject << 2) | bits`.
#[inline]
fn push_toggle(events: &mut Vec<u64>, pos: u32, bits: u8, subject: u16) {
    if pos >= WINDOW_SIZE_BP || bits == 0 {
        return;
    }
    let key = (u64::from(pos) << 18) | (u64::from(subject) << 2) | u64::from(bits & 0x03);
    events.push(key);
}

#[inline]
fn decode_toggle_key(key: u64) -> (u32, u32, u8) {
    let pos = u32::try_from(key >> 18).unwrap_or(u32::MAX);
    let subject = u32::try_from((key >> 2) & 0xFFFF).unwrap_or(0);
    let bits = u8::try_from(key & 0x03).unwrap_or(0);
    (pos, subject, bits)
}

/// Adds the changes of one subject, given its disjoint and sorted segments of `state != 0`.
fn add_toggles(events: &mut Vec<u64>, subject: u16, segments: &[Segment]) -> Result<(), CoreError> {
    let mut cur: u8 = 0;
    let mut end: u32 = 0;
    for &(s, e, st) in segments {
        if s < end || s >= e || e > WINDOW_SIZE_BP || st == 0 || st > 3 {
            return Err(codec_err(format!(
                "invalid timeline segment [{s}, {e}) state {st} for subject {subject}"
            )));
        }
        if cur != 0 && s > end {
            push_toggle(events, end, cur, subject);
            cur = 0;
        }
        if st != cur {
            push_toggle(events, s, cur ^ st, subject);
            cur = st;
        }
        end = e;
    }
    if cur != 0 {
        push_toggle(events, end, cur, subject);
    }
    Ok(())
}

/// The changes of all subjects by position, given pieces of theirs in any order. `resolve` turns
/// the pieces of one subject into disjoint segments.
fn collect_toggles(
    mut pieces: Vec<(u16, Segment)>,
    resolve: impl Fn(&[(u16, Segment)]) -> Vec<Segment> + Sync,
) -> Result<Vec<u64>, CoreError> {
    if !pieces.is_sorted() {
        pieces.par_sort_unstable();
    }
    let subjects = pieces.par_chunk_by(|a, b| a.0 == b.0);
    let parts = subjects.try_fold(Vec::new, |mut events, of_one| {
        if let Some((subject, _)) = of_one.first() {
            add_toggles(&mut events, *subject, &resolve(of_one))?;
        }
        Ok::<_, CoreError>(events)
    });
    let mut events = parts.try_reduce(Vec::new, |mut all, mut more| {
        if all.is_empty() {
            return Ok(more);
        }
        all.append(&mut more);
        Ok(all)
    })?;
    events.par_sort_unstable();
    Ok(events)
}

pub(crate) fn xor_planes(state: &mut [Bitmap; 2], delta: &[Bitmap; 2]) {
    for (plane, d) in state.iter_mut().zip(delta.iter()) {
        if !d.is_empty() {
            plane.xor_inplace(d);
        }
    }
}

/// A position and who changes there, by plane.
pub(crate) type Delta = (u32, [Bitmap; 2]);

/// The changes of all subjects by position, see [`collect_toggles`].
pub(crate) fn deltas_of(
    pieces: Vec<(u16, Segment)>,
    resolve: impl Fn(&[(u16, Segment)]) -> Vec<Segment> + Sync,
) -> Result<Vec<Delta>, CoreError> {
    let events = collect_toggles(pieces, resolve)?;
    let positions = events.par_chunk_by(|a, b| decode_toggle_key(*a).0 == decode_toggle_key(*b).0);
    Ok(positions.map(delta_of).collect())
}

/// Position and planes of the `events` of one position.
fn delta_of(events: &[u64]) -> Delta {
    let mut at = 0;
    let mut subjects = [Vec::new(), Vec::new()];
    for &key in events {
        let (pos, subject, bits) = decode_toggle_key(key);
        at = pos;
        for (plane, list) in subjects.iter_mut().enumerate() {
            if (bits >> plane) & 1 != 0 {
                list.push(subject);
            }
        }
    }
    (at, subjects.each_ref().map(|list| bitmap_from_ids(list)))
}

/// Adds the `events` of one subject for each of `subjects` to `deltas`, which are by position.
fn add_deltas_of_all(deltas: &mut Vec<Delta>, subjects: &Bitmap, events: &[u64]) {
    for &event in events {
        let (pos, _, bits) = decode_toggle_key(event);
        let at = deltas.partition_point(|delta| delta.0 < pos);
        if deltas.get(at).is_none_or(|delta| delta.0 != pos) {
            deltas.insert(at, (pos, empty_planes()));
        }
        let planes = deltas
            .get_mut(at)
            .into_iter()
            .flat_map(|delta| &mut delta.1);
        for (_, plane) in (0..).zip(planes).filter(|(k, _)| (bits >> k) & 1 == 1) {
            plane.or_inplace(subjects);
        }
    }
}

impl Timeline {
    /// Builds checkpoints and transitions from intervals of the subjects, see [`collect_toggles`],
    /// and from those that all of the subjects `alike` have, who are not in `pieces`.
    pub(crate) fn build(
        pieces: Vec<(u16, Segment)>,
        (alike, segments): &(Bitmap, Vec<Segment>),
        resolve: impl Fn(&[(u16, Segment)]) -> Vec<Segment> + Sync,
    ) -> Result<Self, CoreError> {
        let segments: Vec<_> = segments.iter().map(|s| (0, *s)).collect();
        let events_alike = if alike.is_empty() {
            Vec::new()
        } else {
            collect_toggles(segments, &resolve)?
        };
        let mut deltas = deltas_of(pieces, resolve)?;
        add_deltas_of_all(&mut deltas, alike, &events_alike);
        Self::from_deltas(deltas)
    }

    /// Builds checkpoints and transitions from the changes at ascending positions.
    pub(crate) fn from_deltas(deltas: Vec<Delta>) -> Result<Self, CoreError> {
        let mut deltas = deltas.into_iter().peekable();
        let mut state = empty_planes();
        let mut timeline = Self {
            checkpoints: Vec::with_capacity(SUBBLOCKS_PER_WINDOW),
            transitions: Vec::with_capacity(SUBBLOCKS_PER_WINDOW),
        };
        let mut start: u32 = 0;
        for _ in 0..SUBBLOCKS_PER_WINDOW {
            let end = start + SUBBLOCK_SIZE_BP;
            while let Some((_, delta)) = deltas.next_if(|(pos, _)| *pos <= start) {
                xor_planes(&mut state, &delta);
            }
            timeline.checkpoints.push(state.clone());
            let mut transitions = Vec::new();
            while let Some((pos, delta)) = deltas.next_if(|(pos, _)| *pos < end) {
                xor_planes(&mut state, &delta);
                let offset = u16::try_from(pos).map_err(|_| CoreError::IntegerOverflow {
                    context: "timeline offset",
                })?;
                transitions.push(PlaneTransition { offset, delta });
            }
            timeline.transitions.push(transitions);
            start = end;
        }
        Ok(timeline)
    }
}

/// Applies the transitions with `offset <= target` on top of `state`.
pub(crate) fn apply_transitions(
    state: &mut [Bitmap; 2],
    transitions: &[PlaneTransition],
    target: u16,
) {
    let upto = transitions.partition_point(|t| t.offset <= target);
    for t in transitions.iter().take(upto) {
        xor_planes(state, &t.delta);
    }
}

/// Applies the transitions of a single plane (`plane_idx` in `0..2`) with `offset <= target`.
pub(crate) fn apply_plane_transitions(
    plane: &mut Bitmap,
    plane_idx: usize,
    transitions: &[PlaneTransition],
    target: u16,
) {
    let upto = transitions.partition_point(|t| t.offset <= target);
    for t in transitions.iter().take(upto) {
        if let Some(d) = t.delta.get(plane_idx)
            && !d.is_empty()
        {
            plane.xor_inplace(d);
        }
    }
}

/// Writes a subject bitmap in `WBS3` compact tagged form:
/// `0` = empty, `1` = sparse `u16` gap-varint list (`k < 512`), `2` = Portable Roaring (`k >= 512`).
pub(crate) fn write_compact_subject_set(
    w: &mut WireWriter,
    bitmap: &Bitmap,
) -> Result<(), CoreError> {
    let card = bitmap.cardinality();
    if card == 0 {
        w.write_u8(COMPACT_SET_EMPTY);
    } else if card < u64::from(COMMON_PLANE_THRESHOLD) {
        w.write_u8(COMPACT_SET_SPARSE_U16);
        write_u16_gaps(w, &bitmap_to_u16s(bitmap)?)?;
    } else {
        w.write_u8(COMPACT_SET_ROARING);
        write_bitmap(w, bitmap)?;
    }
    Ok(())
}

/// Reads a subject bitmap written by [`write_compact_subject_set`], checking `< bound`.
pub(crate) fn read_compact_subject_set(
    cur: &mut WireCursor<'_>,
    bound: u32,
) -> Result<Bitmap, CoreError> {
    match cur.read_u8()? {
        COMPACT_SET_EMPTY => Ok(Bitmap::new()),
        COMPACT_SET_SPARSE_U16 => {
            let ids = read_u16_gaps(cur)?;
            let bm = u16s_to_bitmap(&ids);
            ensure_subject_bound(&bm, bound)?;
            Ok(bm)
        }
        COMPACT_SET_ROARING => read_subject_bitmap(cur, bound),
        other => Err(codec_err(format!("unknown WBS3 compact set tag {other}"))),
    }
}

/// Writes one sub-block's transitions as `count | (gap, plane mask, delta bitmaps)*` (`WBSI`/`WBS2`).
pub(crate) fn encode_transitions(
    w: &mut WireWriter,
    transitions: &[PlaneTransition],
    subblock_start: u32,
) -> Result<(), CoreError> {
    encode_transitions_inner(w, transitions, subblock_start, false)
}

/// Writes one sub-block's transitions in `WBS3` compact format (`< 512` subjects as `u16` gaps).
pub(crate) fn encode_transitions_v3(
    w: &mut WireWriter,
    transitions: &[PlaneTransition],
    subblock_start: u32,
) -> Result<(), CoreError> {
    encode_transitions_inner(w, transitions, subblock_start, true)
}

fn encode_transitions_inner(
    w: &mut WireWriter,
    transitions: &[PlaneTransition],
    subblock_start: u32,
    compact_v3: bool,
) -> Result<(), CoreError> {
    write_len(w, transitions.len(), "transition count")?;
    let mut prev = subblock_start;
    for t in transitions {
        let offset = u32::from(t.offset);
        let gap = offset
            .checked_sub(prev)
            .filter(|&g| g > 0)
            .ok_or_else(|| codec_err("transition offsets must strictly increase"))?;
        w.write_varint_u64(u64::from(gap));
        let mut mask = 0_u8;
        for (k, d) in t.delta.iter().enumerate() {
            if !d.is_empty() {
                mask |= 1 << k;
            }
        }
        w.write_u8(mask);
        for d in t.delta.iter().filter(|d| !d.is_empty()) {
            if compact_v3 {
                write_compact_subject_set(w, d)?;
            } else {
                write_bitmap(w, d)?;
            }
        }
        prev = offset;
    }
    Ok(())
}

/// Reads one sub-block's transitions (`WBSI`/`WBS2`), validating offsets in `(start, start + 4096)`.
pub(crate) fn decode_transitions(
    cur: &mut WireCursor<'_>,
    subblock_start: u32,
    bound: u32,
) -> Result<Vec<PlaneTransition>, CoreError> {
    decode_transitions_inner(cur, subblock_start, bound, false)
}

/// Reads one sub-block's transitions (`WBS3`), validating offsets in `(start, start + 4096)`.
pub(crate) fn decode_transitions_v3(
    cur: &mut WireCursor<'_>,
    subblock_start: u32,
    bound: u32,
) -> Result<Vec<PlaneTransition>, CoreError> {
    decode_transitions_inner(cur, subblock_start, bound, true)
}

fn decode_transitions_inner(
    cur: &mut WireCursor<'_>,
    subblock_start: u32,
    bound: u32,
    compact_v3: bool,
) -> Result<Vec<PlaneTransition>, CoreError> {
    let count = read_count(cur, 2, "transition count")?;
    let mut out = Vec::with_capacity(count);
    let mut prev = subblock_start;
    let end = subblock_start + SUBBLOCK_SIZE_BP;
    for _ in 0..count {
        let gap = read_varint_u32(cur, "transition gap")?;
        let offset = prev
            .checked_add(gap)
            .filter(|&o| gap > 0 && o < end)
            .ok_or_else(|| codec_err("transition offset outside sub-block"))?;
        let mask = cur.read_u8()?;
        if mask == 0 || mask > 3 {
            return Err(codec_err(format!("invalid transition plane mask {mask}")));
        }
        let mut delta = empty_planes();
        for (k, d) in delta.iter_mut().enumerate() {
            if (mask >> k) & 1 == 1 {
                *d = if compact_v3 {
                    read_compact_subject_set(cur, bound)?
                } else {
                    read_subject_bitmap(cur, bound)?
                };
                if d.is_empty() {
                    return Err(codec_err("empty delta flagged in transition mask"));
                }
            }
        }
        let offset = u16::try_from(offset).map_err(|_| CoreError::IntegerOverflow {
            context: "transition offset",
        })?;
        out.push(PlaneTransition { offset, delta });
        prev = u32::from(offset);
    }
    Ok(out)
}

/// Clips a genomic `[start, end)` interval to `window`, returning window-relative offsets.
///
/// # Errors
/// Returns [`CoreError::InvalidInterval`] if `start > end`.
pub fn clip_interval_to_window(
    window: warptile_core::WindowId,
    start_0based: u32,
    end_0based_excl: u32,
) -> Result<Option<(u32, u32)>, CoreError> {
    if start_0based > end_0based_excl {
        return Err(CoreError::InvalidInterval {
            start: start_0based,
            end: end_0based_excl,
        });
    }
    let win_start = window.start_pos_0based();
    let win_end = window.end_pos_0based();
    let s = u64::from(start_0based).max(win_start);
    let e = u64::from(end_0based_excl).min(win_end);
    if s >= e {
        return Ok(None);
    }
    let rel = |v: u64| {
        u32::try_from(v - win_start).map_err(|_| CoreError::IntegerOverflow {
            context: "window-relative offset",
        })
    };
    Ok(Some((rel(s)?, rel(e)?)))
}

/// Returns the sorted, merged window-relative `[start, end)` ranges covered by `scope`.
///
/// # Errors
/// Returns [`CoreError::InvalidInterval`] for a scope interval with `start > end`.
pub fn scope_window_ranges(
    scope: &warptile_core::AssayScope,
    window: warptile_core::WindowId,
) -> Result<Vec<(u32, u32)>, CoreError> {
    let mut ranges = match scope {
        warptile_core::AssayScope::FullGenome => return Ok(vec![(0, WINDOW_SIZE_BP)]),
        warptile_core::AssayScope::Empty => return Ok(Vec::new()),
        warptile_core::AssayScope::Intervals(intervals) => {
            let mut out = Vec::new();
            for &(contig, start, end) in intervals {
                if contig == window.contig
                    && let Some(r) = clip_interval_to_window(window, start, end)?
                {
                    out.push(r);
                }
            }
            out
        }
    };
    ranges.sort_unstable();
    let mut merged: Vec<(u32, u32)> = Vec::with_capacity(ranges.len());
    for (s, e) in ranges {
        match merged.last_mut() {
            Some(last) if s <= last.1 => last.1 = last.1.max(e),
            _ => merged.push((s, e)),
        }
    }
    Ok(merged)
}

/// Resolves overlapping `(start, end, state)` pieces into disjoint segments via `resolve`,
/// which maps per-state coverage counts (`counts[s]` for state `s`) to the effective state.
pub(crate) fn resolve_segments(
    pieces: &[(u16, Segment)],
    resolve: impl Fn(&[u32; 4]) -> u8,
) -> Vec<Segment> {
    if let [(_, (s, e, st))] = *pieces {
        let mut counts = [0; 4];
        if let Some(count) = counts.get_mut(usize::from(st)) {
            *count = 1;
        }
        let state = resolve(&counts);
        return if s < e && state != 0 {
            vec![(s, e, state)]
        } else {
            Vec::new()
        };
    }
    let mut events: Vec<(u32, u8, bool)> = Vec::with_capacity(pieces.len() * 2);
    for &(_, (s, e, st)) in pieces {
        if s < e {
            events.push((s, st, true));
            events.push((e, st, false));
        }
    }
    events.sort_unstable();
    let mut counts = [0_u32; 4];
    let mut out: Vec<Segment> = Vec::new();
    let mut idx = 0;
    while let Some(&(pos, _, _)) = events.get(idx) {
        while let Some(&(p, st, open)) = events.get(idx)
            && p == pos
        {
            if let Some(c) = counts.get_mut(usize::from(st)) {
                *c = if open { *c + 1 } else { c.saturating_sub(1) };
            }
            idx += 1;
        }
        let state = resolve(&counts);
        if let Some(&(next, _, _)) = events.get(idx)
            && state != 0
        {
            match out.last_mut() {
                Some(last) if last.1 == pos && last.2 == state => last.1 = next,
                _ => out.push((pos, next, state)),
            }
        }
    }
    out
}

pub(crate) fn intersect_ranges(
    s: u32,
    e: u32,
    ranges: &[(u32, u32)],
    mut emit: impl FnMut(u32, u32),
) {
    for &(rs, re) in ranges {
        let (a, b) = (s.max(rs), e.min(re));
        if a < b {
            emit(a, b);
        }
    }
}
