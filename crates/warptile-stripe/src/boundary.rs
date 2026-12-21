//! `coitrees`-indexed boundary-crossing surrogate directory for one `64 kb` window.
//!
//! Multi-base variants and deletions spanning several windows register a
//! [`BoundarySurrogate`] in **every** overlapped window (including their origin window),
//! so a point query inside any window never needs a leftward lookback scan.

use std::fmt;

use coitrees::{COITree, GenericInterval, Interval, IntervalTree};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{AlleleUid, ContigId, CoreError, WINDOW_SIZE_BP, WindowId};

use crate::wirefmt::{
    expect_eof, finish_with_crc, read_bool, read_count, read_uid, read_window, split_verified,
    write_count, write_uid, write_window,
};

/// Wire size of one surrogate entry (`4 + 4 + 4 + 64 + 1` bytes).
pub const SURROGATE_WIRE_LEN: usize = 77;

/// Pointer to a multi-window allele overlapping a window.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct BoundarySurrogate {
    /// Zero-based inclusive start of the full allele span.
    pub start_0based: u32,
    /// Zero-based exclusive end of the full allele span.
    pub end_0based_excl: u32,
    /// Window containing the allele's start (where the full record lives).
    pub origin_window: WindowId,
    /// Allele identifier.
    pub allele_uid: AlleleUid,
    /// `true` if the allele is a deletion producing downstream `*` alleles.
    pub is_spanning_del: bool,
}

impl BoundarySurrogate {
    /// Returns `true` if `[start, end_excl)` overlaps this surrogate's span.
    #[must_use]
    pub const fn overlaps(&self, start: u32, end_excl: u32) -> bool {
        start < self.end_0based_excl && end_excl > self.start_0based
    }
}

/// Returns every window overlapped by `[start, end_excl)` paired with a surrogate.
///
/// # Errors
/// Returns [`CoreError::InvalidInterval`] if the interval is empty or exceeds the
/// `i32` coordinate range supported by `coitrees`.
pub fn register_spanning_variant(
    contig: ContigId,
    start_0based: u32,
    end_0based_excl: u32,
    allele_uid: AlleleUid,
    is_spanning_del: bool,
) -> Result<Vec<(WindowId, BoundarySurrogate)>, CoreError> {
    check_interval(start_0based, end_0based_excl)?;
    let (origin_window, _) = WindowId::from_linear_pos(contig, start_0based);
    let last_idx = end_0based_excl.saturating_sub(1) / WINDOW_SIZE_BP;
    let surrogate = BoundarySurrogate {
        start_0based,
        end_0based_excl,
        origin_window,
        allele_uid,
        is_spanning_del,
    };
    Ok((origin_window.window_idx..=last_idx)
        .map(|window_idx| (WindowId { contig, window_idx }, surrogate))
        .collect())
}

fn check_interval(start: u32, end_excl: u32) -> Result<(i32, i32), CoreError> {
    let bad = CoreError::InvalidInterval {
        start,
        end: end_excl,
    };
    if end_excl <= start {
        return Err(bad);
    }
    let first = i32::try_from(start).map_err(|_| CoreError::InvalidInterval {
        start,
        end: end_excl,
    })?;
    let last = i32::try_from(end_excl - 1).map_err(|_| bad)?;
    Ok((first, last))
}

/// Interval tree of surrogates overlapping one host window.
///
/// The internal [`COITree`] stores compact `u32` indices into the side `Vec<BoundarySurrogate>`
/// so each tree node stays `16` bytes (`4` nodes per cache line) rather than duplicating `80`-byte
/// [`BoundarySurrogate`] records.
pub struct BoundaryIndex {
    window: WindowId,
    surrogates: Vec<BoundarySurrogate>,
    tree: COITree<u32, u32>,
}

impl fmt::Debug for BoundaryIndex {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("BoundaryIndex")
            .field("window", &self.window)
            .field("surrogates", &self.surrogates)
            .finish_non_exhaustive()
    }
}

impl Clone for BoundaryIndex {
    fn clone(&self) -> Self {
        Self {
            window: self.window,
            surrogates: self.surrogates.clone(),
            tree: build_tree(&self.surrogates),
        }
    }
}

impl PartialEq for BoundaryIndex {
    fn eq(&self, other: &Self) -> bool {
        self.window == other.window && self.surrogates == other.surrogates
    }
}

impl Eq for BoundaryIndex {}

fn build_tree(surrogates: &[BoundarySurrogate]) -> COITree<u32, u32> {
    let intervals: Vec<Interval<u32>> = surrogates
        .iter()
        .enumerate()
        .filter_map(|(idx, s)| {
            let idx_u32 = u32::try_from(idx).ok()?;
            check_interval(s.start_0based, s.end_0based_excl)
                .ok()
                .map(|(first, last)| Interval::new(first, last, idx_u32))
        })
        .collect();
    COITree::new(&intervals)
}

impl BoundaryIndex {
    /// Creates an empty index for `window`.
    #[must_use]
    pub fn empty(window: WindowId) -> Self {
        Self {
            window,
            surrogates: Vec::new(),
            tree: build_tree(&[]),
        }
    }

    /// Builds an index from surrogates; entries are sorted and deduplicated deterministically.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] if a surrogate is empty, lies on another contig,
    /// or does not overlap `window`; [`CoreError::IntegerOverflow`] above `u32::MAX - 1` entries.
    pub fn build(
        window: WindowId,
        mut surrogates: Vec<BoundarySurrogate>,
    ) -> Result<Self, CoreError> {
        let win_start = window.start_pos_0based();
        let win_end = window.end_pos_0based();
        for s in &surrogates {
            check_interval(s.start_0based, s.end_0based_excl)?;
            let overlaps =
                u64::from(s.start_0based) < win_end && u64::from(s.end_0based_excl) > win_start;
            if s.origin_window.contig != window.contig || !overlaps {
                return Err(CoreError::InvalidInterval {
                    start: s.start_0based,
                    end: s.end_0based_excl,
                });
            }
        }
        surrogates.sort_unstable();
        surrogates.dedup();
        if surrogates.len() >= usize::try_from(u32::MAX).unwrap_or(usize::MAX) {
            return Err(CoreError::IntegerOverflow {
                context: "boundary surrogate count",
            });
        }
        let tree = build_tree(&surrogates);
        Ok(Self {
            window,
            surrogates,
            tree,
        })
    }

    /// Builds the index for `window` from the output of [`register_spanning_variant`] calls,
    /// keeping only registrations addressed to `window`.
    ///
    /// # Errors
    /// Same as [`Self::build`].
    pub fn from_registrations<I>(window: WindowId, registrations: I) -> Result<Self, CoreError>
    where
        I: IntoIterator<Item = (WindowId, BoundarySurrogate)>,
    {
        let mine = registrations
            .into_iter()
            .filter(|(w, _)| *w == window)
            .map(|(_, s)| s)
            .collect();
        Self::build(window, mine)
    }

    /// Host window.
    #[must_use]
    pub const fn window(&self) -> WindowId {
        self.window
    }

    /// Sorted surrogates.
    #[must_use]
    pub fn surrogates(&self) -> &[BoundarySurrogate] {
        &self.surrogates
    }

    /// Number of surrogates.
    #[must_use]
    pub fn len(&self) -> usize {
        self.surrogates.len()
    }

    /// Returns `true` if the index is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.surrogates.is_empty()
    }

    /// Returns borrowed references to all surrogates covering `pos_0based`, sorted.
    #[must_use]
    pub fn query_point_refs(&self, pos_0based: u32) -> Vec<&BoundarySurrogate> {
        self.query_interval_refs(pos_0based, pos_0based.saturating_add(1))
    }

    /// Returns borrowed references to all surrogates overlapping `[start, end_excl)`, sorted.
    #[must_use]
    pub fn query_interval_refs(&self, start: u32, end_excl: u32) -> Vec<&BoundarySurrogate> {
        let Ok(first) = i32::try_from(start) else {
            return Vec::new();
        };
        if end_excl <= start {
            return Vec::new();
        }
        let last = i32::try_from(end_excl - 1).unwrap_or(i32::MAX);
        let mut idxs: Vec<u32> = Vec::new();
        self.tree
            .query(first, last, |node| idxs.push(*node.metadata()));
        idxs.sort_unstable();
        idxs.into_iter()
            .filter_map(|i| usize::try_from(i).ok().and_then(|u| self.surrogates.get(u)))
            .collect()
    }

    /// Returns all surrogates covering `pos_0based`, sorted.
    #[must_use]
    pub fn query_point(&self, pos_0based: u32) -> Vec<BoundarySurrogate> {
        self.query_interval(pos_0based, pos_0based.saturating_add(1))
    }

    /// Returns all surrogates overlapping `[start, end_excl)`, sorted.
    #[must_use]
    pub fn query_interval(&self, start: u32, end_excl: u32) -> Vec<BoundarySurrogate> {
        self.query_interval_refs(start, end_excl)
            .into_iter()
            .copied()
            .collect()
    }

    /// Appends the deterministic wire form (without CRC) to `w`.
    ///
    /// Layout: `window | count: u32 | count × (start u32, end u32, origin_window_idx u32,
    /// allele_uid [u8; 64], is_spanning_del u8)`. The origin contig equals the host contig.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if the count exceeds `u32::MAX`.
    pub fn encode_into(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        write_window(w, self.window);
        write_count(w, self.surrogates.len(), "boundary surrogate count")?;
        for s in &self.surrogates {
            w.write_u32(s.start_0based);
            w.write_u32(s.end_0based_excl);
            w.write_u32(s.origin_window.window_idx);
            write_uid(w, s.allele_uid);
            w.write_u8(u8::from(s.is_spanning_del));
        }
        Ok(())
    }

    /// Decodes an index written by [`Self::encode_into`].
    ///
    /// # Errors
    /// Returns wire, interval, or validation errors.
    pub fn decode_from(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        let window = read_window(cur)?;
        let count = read_count(cur, SURROGATE_WIRE_LEN, "boundary surrogate count")?;
        let mut surrogates = Vec::with_capacity(count);
        for _ in 0..count {
            let start_0based = cur.read_u32()?;
            let end_0based_excl = cur.read_u32()?;
            let origin_idx = cur.read_u32()?;
            let allele_uid = read_uid(cur)?;
            let is_spanning_del = read_bool(cur)?;
            surrogates.push(BoundarySurrogate {
                start_0based,
                end_0based_excl,
                origin_window: WindowId {
                    contig: window.contig,
                    window_idx: origin_idx,
                },
                allele_uid,
                is_spanning_del,
            });
        }
        Self::build(window, surrogates)
    }

    /// Encodes a standalone CRC32-protected directory.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on oversized input.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        self.encode_into(&mut w)?;
        Ok(finish_with_crc(w))
    }

    /// Decodes a standalone directory written by [`Self::encode`].
    ///
    /// # Errors
    /// Returns [`CoreError::ChecksumMismatch`] or wire/validation errors.
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let payload = split_verified(bytes)?;
        let mut cur = WireCursor::new(payload);
        let out = Self::decode_from(&mut cur)?;
        expect_eof(&cur, "BoundaryIndex")?;
        Ok(out)
    }
}
