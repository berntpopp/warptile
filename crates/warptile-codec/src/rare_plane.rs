//! Rare Plane (`k_stripe < 512`) codec: columnar multi-site `< 32 KiB` mini-blocks with
//! `32`-site checkpoints, Frame-of-Reference delta site keys, 2-bit cardinality codes, flat
//! little-endian `LocalSubjectId` slices (`k < 16`), and cross-site packed `HOM_ALT` / `PHASE` /
//! `PASS` bitstreams + 4-bit `GQ` nibble stream.
//!
//! Singletons and ultra-rare alleles dominate the site frequency spectrum, so each decoded site
//! stores its carriers as a sorted `SmallVec<[u16; 4]>` (inline for up to four carriers) instead
//! of a Roaring bitmap, avoiding per-container header overhead and heap churn on point lookups.
//! Attribute bit `i` of every plane belongs to carrier rank `i`.

mod miniblock_v2;
mod planes_v2;
pub mod witness;

use crate::RoaringBitmap as Bitmap;
use smallvec::SmallVec;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{COMMON_PLANE_THRESHOLD, CoreError, LocalSubjectId};

use crate::wire_ext::{codec_err, expect_tag, read_count, write_len, write_tag};
use miniblock_v2::{decode_miniblock, encode_miniblock, lookup_in_miniblock};
use planes_v2::{CHECKPOINT_STRIDE, PackEstimator};

/// Exclusive upper bound on the encoded size of one rare mini-block (`32 KiB`).
pub const MAX_RARE_MINIBLOCK_BYTES: usize = 32_768;
/// Step of the linear `GQ` scale (`bin = min(gq / 5, 15)`) that tiles used before
/// [`GQ_BIN_FLOORS`]; see [`LEGACY_GQ_BIN_BASE`].
pub const GQ_NIBBLE_STEP: u8 = 5;
/// In memory, bins `16..=31` stand for bins `0..=15` of the legacy linear scale, so that a bin
/// always carries its own meaning. On the wire both are 4-bit nibbles and the containing `WSTP`
/// flags select the scale.
pub const LEGACY_GQ_BIN_BASE: u8 = 16;
/// Monotonic 16-bin clinical floor table for 4-bit rare-plane `GQ` quantization.
///
/// Preserves `0`, `20` (Band 2), `30` (Band 3), and `99` (the dominant 30× WGS `GQ` value)
/// exactly so `dequantize_gq(quantize_gq(99)) == 99`.
pub const GQ_BIN_FLOORS: [u8; 16] = [0, 1, 3, 5, 8, 10, 13, 15, 20, 25, 30, 40, 50, 60, 80, 99];
/// Number of rare sites per checkpoint record inside a [`RareMiniBlock`].
pub const RARE_CHECKPOINT_STRIDE: usize = CHECKPOINT_STRIDE;

const RARE_PLANE_TAG: [u8; 4] = *b"WRAR";
const DIRECTORY_RECORD_LEN: usize = 16;

/// `(first_key, last_key, offset, len)` of one mini-block in the rare-plane directory.
pub type DirectoryRecord = (u32, u32, usize, usize);

/// Quantizes a genotype quality into a 4-bit nibble (`0..=15`) using [`GQ_BIN_FLOORS`].
///
/// Returns the largest bin `i` in `0..16` such that `GQ_BIN_FLOORS[i] <= gq`.
/// Thresholds `0`, `20`, `30`, and `99` round-trip exactly.
#[must_use]
pub const fn quantize_gq(gq: u8) -> u8 {
    match gq {
        0 => 0,
        1..=2 => 1,
        3..=4 => 2,
        5..=7 => 3,
        8..=9 => 4,
        10..=12 => 5,
        13..=14 => 6,
        15..=19 => 7,
        20..=24 => 8,
        25..=29 => 9,
        30..=39 => 10,
        40..=49 => 11,
        50..=59 => 12,
        60..=79 => 13,
        80..=98 => 14,
        99..=u8::MAX => 15,
    }
}

/// Returns the representative (lower-bound) genotype quality of a bin, via [`GQ_BIN_FLOORS`] or,
/// for bins at or above [`LEGACY_GQ_BIN_BASE`], the legacy linear scale.
#[must_use]
pub const fn dequantize_gq(bin: u8) -> u8 {
    if bin >= LEGACY_GQ_BIN_BASE {
        return (bin & 0x0F) * GQ_NIBBLE_STEP;
    }
    match bin {
        0 => 0,
        1 => 1,
        2 => 3,
        3 => 5,
        4 => 8,
        5 => 10,
        6 => 13,
        7 => 15,
        8 => 20,
        9 => 25,
        10 => 30,
        11 => 40,
        12 => 50,
        13 => 60,
        14 => 80,
        _ => 99,
    }
}

/// One carrier call at a rare site.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct RareCarrierCall {
    /// Stripe-local carrier.
    pub subject: LocalSubjectId,
    /// Homozygous alternate.
    pub hom_alt: bool,
    /// Phased genotype.
    pub phased: bool,
    /// `FILTER == PASS`.
    pub pass: bool,
    /// Genotype quality (quantized to a 4-bit nibble on storage).
    pub gq: u8,
}

/// A rare site: sorted carriers plus rank-aligned packed attribute planes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RareSiteEntry {
    pub(super) site_key: u32,
    pub(super) carriers: SmallVec<[u16; 4]>,
    pub(super) hom_alt: SmallVec<[u8; 4]>,
    pub(super) phased: SmallVec<[u8; 4]>,
    pub(super) pass: SmallVec<[u8; 4]>,
    pub(super) gq_nibbles: SmallVec<[u8; 4]>,
    /// `gq_nibbles` use the legacy linear scale.
    pub(super) legacy_gq: bool,
}

pub(super) const fn bit_bytes(k: usize) -> usize {
    k.div_ceil(8)
}

pub(super) const fn nibble_bytes(k: usize) -> usize {
    k.div_ceil(2)
}

pub(super) fn get_bit(plane: &[u8], rank: usize) -> bool {
    plane
        .get(rank / 8)
        .is_some_and(|byte| (byte >> (rank % 8)) & 1 == 1)
}

fn set_bit(plane: &mut [u8], rank: usize) {
    if let Some(byte) = plane.get_mut(rank / 8) {
        *byte |= 1 << (rank % 8);
    }
}

pub(super) fn get_nibble(plane: &[u8], rank: usize) -> u8 {
    plane
        .get(rank / 2)
        .map_or(0, |byte| (byte >> ((rank % 2) * 4)) & 0x0F)
}

pub(super) fn padding_is_zero_bits(plane: &[u8], k: usize) -> bool {
    let used = k % 8;
    used == 0 || plane.last().is_none_or(|last| last >> used == 0)
}

/// Carriers of a [`RareSiteEntry`] that have an attribute.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CarrierSubset {
    /// Every carrier.
    All,
    /// These, ascending; possibly none.
    Some(Vec<u16>),
}

impl RareSiteEntry {
    /// Builds an entry from unsorted carrier calls.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if there are no calls, `512` or more calls (Common Plane
    /// territory), or duplicate subjects.
    pub fn new(site_key: u32, calls: &[RareCarrierCall]) -> Result<Self, CoreError> {
        Self::with_scale(site_key, calls, false)
    }

    /// Like [`Self::new`], but stores `GQ` on the legacy linear scale, for rewriting tiles that
    /// already use it without losing precision.
    ///
    /// # Errors
    /// As [`Self::new`].
    pub fn new_legacy_gq(site_key: u32, calls: &[RareCarrierCall]) -> Result<Self, CoreError> {
        Self::with_scale(site_key, calls, true)
    }

    fn with_scale(
        site_key: u32,
        calls: &[RareCarrierCall],
        legacy_gq: bool,
    ) -> Result<Self, CoreError> {
        if calls.is_empty() {
            return Err(codec_err("rare site requires at least one carrier"));
        }
        if calls.len() >= usize::try_from(COMMON_PLANE_THRESHOLD).unwrap_or(usize::MAX) {
            return Err(codec_err(format!(
                "rare site {site_key} has {} carriers; k_stripe >= {COMMON_PLANE_THRESHOLD} \
                 belongs to the Common Plane",
                calls.len()
            )));
        }
        let mut sorted: SmallVec<[RareCarrierCall; 8]> = SmallVec::from_slice(calls);
        sorted.sort_unstable_by_key(|c| c.subject);
        if sorted
            .windows(2)
            .any(|w| w.first().map(|c| c.subject) == w.get(1).map(|c| c.subject))
        {
            return Err(codec_err(format!(
                "duplicate carrier at rare site {site_key}"
            )));
        }
        let k = sorted.len();
        let mut entry = Self {
            site_key,
            carriers: sorted.iter().map(|c| c.subject.0).collect(),
            hom_alt: SmallVec::from_elem(0, bit_bytes(k)),
            phased: SmallVec::from_elem(0, bit_bytes(k)),
            pass: SmallVec::from_elem(0, bit_bytes(k)),
            gq_nibbles: SmallVec::from_elem(0, nibble_bytes(k)),
            legacy_gq,
        };
        for (rank, call) in sorted.iter().enumerate() {
            if call.hom_alt {
                set_bit(&mut entry.hom_alt, rank);
            }
            if call.phased {
                set_bit(&mut entry.phased, rank);
            }
            if call.pass {
                set_bit(&mut entry.pass, rank);
            }
            if let Some(byte) = entry.gq_nibbles.get_mut(rank / 2) {
                let nibble = if legacy_gq {
                    (call.gq / GQ_NIBBLE_STEP).min(0x0F)
                } else {
                    quantize_gq(call.gq)
                };
                *byte |= nibble << ((rank % 2) * 4);
            }
        }
        Ok(entry)
    }

    /// Returns the site key.
    #[must_use]
    pub const fn site_key(&self) -> u32 {
        self.site_key
    }

    /// Returns the sorted carrier `LocalSubjectId` values.
    #[must_use]
    pub fn carriers(&self) -> &[u16] {
        &self.carriers
    }

    /// Homozygous carriers.
    #[must_use]
    pub fn hom_alt_carriers(&self) -> CarrierSubset {
        self.subset(&self.hom_alt)
    }

    /// Phased carriers.
    #[must_use]
    pub fn phased_carriers(&self) -> CarrierSubset {
        self.subset(&self.phased)
    }

    /// Carriers with `FILTER == PASS`.
    #[must_use]
    pub fn pass_carriers(&self) -> CarrierSubset {
        self.subset(&self.pass)
    }

    fn subset(&self, plane: &[u8]) -> CarrierSubset {
        if plane.iter().all(|&byte| byte == 0) {
            return CarrierSubset::Some(Vec::new());
        }
        // Usually all are in the set, which is told from whole bytes.
        let (whole, last) = self.carriers.as_chunks::<8>();
        let is_full = |byte: Option<&u8>, len: usize| {
            byte.is_some_and(|byte| usize::try_from(byte.trailing_ones()).is_ok_and(|n| n >= len))
        };
        let full = plane.iter().take(whole.len()).all(|&byte| byte == u8::MAX);
        if full
            && plane.len() >= whole.len()
            && (last.is_empty() || is_full(plane.get(whole.len()), last.len()))
        {
            return CarrierSubset::All;
        }
        let ranked = self.carriers.iter().enumerate();
        let set = ranked.filter(|&(rank, _)| get_bit(plane, rank));
        CarrierSubset::Some(set.map(|(_, &id)| id).collect())
    }

    /// Returns `k_stripe`.
    #[must_use]
    pub fn carrier_count(&self) -> usize {
        self.carriers.len()
    }

    /// Returns the carrier rank of `subject` (binary search).
    #[must_use]
    pub fn rank_of(&self, subject: LocalSubjectId) -> Option<usize> {
        self.carriers.binary_search(&subject.0).ok()
    }

    /// Returns the call at carrier rank `rank` (`gq` is the dequantized nibble).
    #[must_use]
    pub fn call_at(&self, rank: usize) -> Option<RareCarrierCall> {
        let subject = *self.carriers.get(rank)?;
        Some(RareCarrierCall {
            subject: LocalSubjectId(subject),
            hom_alt: get_bit(&self.hom_alt, rank),
            phased: get_bit(&self.phased, rank),
            pass: get_bit(&self.pass, rank),
            gq: self.gq_nibble(rank).map_or(0, dequantize_gq),
        })
    }

    /// Returns the call of `subject`, if it carries the allele.
    #[must_use]
    pub fn call_for(&self, subject: LocalSubjectId) -> Option<RareCarrierCall> {
        self.rank_of(subject).and_then(|rank| self.call_at(rank))
    }

    /// Returns every call in carrier order.
    #[must_use]
    pub fn calls(&self) -> Vec<RareCarrierCall> {
        (0..self.carriers.len())
            .filter_map(|rank| self.call_at(rank))
            .collect()
    }

    /// Returns the `GQ` bin of carrier rank `rank` as accepted by [`dequantize_gq`]: `0..=15`, or
    /// `16..=31` for an entry on the legacy scale.
    #[must_use]
    pub fn gq_nibble(&self, rank: usize) -> Option<u8> {
        let base = if self.legacy_gq {
            LEGACY_GQ_BIN_BASE
        } else {
            0
        };
        (rank < self.carriers.len()).then(|| base + get_nibble(&self.gq_nibbles, rank))
    }

    /// Returns `true` if the stored `GQ` nibbles use the legacy linear scale.
    #[must_use]
    pub const fn has_legacy_gq(&self) -> bool {
        self.legacy_gq
    }

    /// Declares that this entry was decoded from a tile that used the legacy linear scale.
    #[must_use]
    pub const fn into_legacy_gq(mut self) -> Self {
        self.legacy_gq = true;
        self
    }

    /// Returns `true` if carrier at `rank` is homozygous-alternate (`false` if out of bounds).
    #[must_use]
    pub fn is_hom_alt(&self, rank: usize) -> bool {
        rank < self.carriers.len() && get_bit(&self.hom_alt, rank)
    }

    /// Materializes the carriers as a Roaring bitmap (for cascade algebra).
    #[must_use]
    pub fn carrier_bitmap(&self) -> Bitmap {
        self.carriers.iter().map(|&s| u32::from(s)).collect()
    }
}

/// Columnar multi-site rare mini-block (`< 32 KiB`) with `32`-site checkpoints.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RareMiniBlock {
    /// Entries in strictly increasing `site_key` order.
    pub entries: Vec<RareSiteEntry>,
}

impl RareMiniBlock {
    /// Encodes the mini-block in columnar multi-site v2 layout.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if keys are not strictly increasing or the encoded size
    /// would reach [`MAX_RARE_MINIBLOCK_BYTES`].
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        encode_miniblock(&self.entries)
    }

    /// Decodes a mini-block written by [`Self::encode_wire`] (or wrapped with `WZB` Zstd).
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        let raw = crate::zstd_block::decompress_plane_block(bytes, MAX_RARE_MINIBLOCK_BYTES)?;
        Ok(Self {
            entries: decode_miniblock(&raw)?,
        })
    }

    /// Binary-searches the `32`-site checkpoint index and decodes only the matching site
    /// (transparently decompressing `WZB`-wrapped mini-blocks).
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn lookup_in_wire(bytes: &[u8], site_key: u32) -> Result<Option<RareSiteEntry>, CoreError> {
        let raw = crate::zstd_block::decompress_plane_block(bytes, MAX_RARE_MINIBLOCK_BYTES)?;
        lookup_in_miniblock(&raw, site_key)
    }
}

/// Packs rare sites into `< 32 KiB` mini-blocks behind a binary-searchable directory.
///
/// Layout: `tag "WRAR" | varint blocks | blocks × (u32 first, u32 last, u32 offset, u32 len)
/// | concatenated mini-blocks`.
#[derive(Debug, Clone, Copy, Default)]
pub struct RarePlaneCodec;

impl RarePlaneCodec {
    /// Greedily groups strictly increasing entries into `< 32 KiB` columnar mini-blocks.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if keys are not strictly increasing.
    pub fn pack_miniblocks(entries: &[RareSiteEntry]) -> Result<Vec<RareMiniBlock>, CoreError> {
        let mut blocks: Vec<RareMiniBlock> = Vec::new();
        let mut current = RareMiniBlock::default();
        let mut estimator = PackEstimator::default();
        let mut prev_global: Option<u32> = None;
        let mut prev_in_block: Option<u32> = None;
        for entry in entries {
            if prev_global.is_some_and(|p| entry.site_key <= p) {
                return Err(codec_err("rare plane keys must strictly increase"));
            }
            prev_global = Some(entry.site_key);
            if !estimator.can_accept_and_add(entry, prev_in_block) {
                blocks.push(std::mem::take(&mut current));
                estimator = PackEstimator::default();
                let _ = estimator.can_accept_and_add(entry, None);
            }
            prev_in_block = Some(entry.site_key);
            current.entries.push(entry.clone());
        }
        if !current.entries.is_empty() {
            blocks.push(current);
        }
        Ok(blocks)
    }

    /// Encodes the full rare plane.
    ///
    /// # Errors
    /// Returns a validation or framing error.
    pub fn encode(entries: &[RareSiteEntry]) -> Result<Vec<u8>, CoreError> {
        let blocks = Self::pack_miniblocks(entries)?;
        let mut directory = WireWriter::with_capacity(blocks.len() * DIRECTORY_RECORD_LEN);
        let mut data = WireWriter::new();
        for block in &blocks {
            let bytes = block.encode_wire()?;
            let first = block.entries.first().map_or(0, RareSiteEntry::site_key);
            let last = block.entries.last().map_or(0, RareSiteEntry::site_key);
            directory.write_u32(first);
            directory.write_u32(last);
            directory.write_u32(u32::try_from(data.len()).map_err(|_| {
                CoreError::IntegerOverflow {
                    context: "rare plane offset",
                }
            })?);
            directory.write_u32(u32::try_from(bytes.len()).map_err(|_| {
                CoreError::IntegerOverflow {
                    context: "rare mini-block length",
                }
            })?);
            data.write_raw(&bytes);
        }
        let mut w = WireWriter::with_capacity(8 + directory.len() + data.len());
        write_tag(&mut w, RARE_PLANE_TAG);
        write_len(&mut w, blocks.len(), "rare mini-block count")?;
        w.write_raw(directory.as_slice());
        w.write_raw(data.as_slice());
        Ok(w.into_bytes())
    }

    /// Parses the `WRAR` directory without decoding any mini-block payloads, returning
    /// `(first_key, last_key, offset, len)` entries and the concatenated mini-blocks slice.
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed `WRAR` headers.
    pub fn directory_entries(bytes: &[u8]) -> Result<(Vec<DirectoryRecord>, &[u8]), CoreError> {
        Self::directory(bytes)
    }

    fn directory(bytes: &[u8]) -> Result<(Vec<DirectoryRecord>, &[u8]), CoreError> {
        let mut cur = WireCursor::new(bytes);
        expect_tag(&mut cur, RARE_PLANE_TAG)?;
        let count = read_count(&mut cur, DIRECTORY_RECORD_LEN, "rare mini-block count")?;
        let mut dir = Vec::with_capacity(count);
        for _ in 0..count {
            let first = cur.read_u32()?;
            let last = cur.read_u32()?;
            let offset = usize::try_from(cur.read_u32()?).map_err(|_| codec_err("offset"))?;
            let len = usize::try_from(cur.read_u32()?).map_err(|_| codec_err("length"))?;
            dir.push((first, last, offset, len));
        }
        let data = cur.read_slice(cur.remaining())?;
        Ok((dir, data))
    }

    fn block_bytes(data: &[u8], offset: usize, len: usize) -> Result<&[u8], CoreError> {
        let end = offset.checked_add(len).ok_or(CoreError::IntegerOverflow {
            context: "rare mini-block range",
        })?;
        data.get(offset..end)
            .ok_or_else(|| codec_err("rare mini-block range out of bounds"))
    }

    /// Decodes every rare site.
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input or directory inconsistencies.
    pub fn decode(bytes: &[u8]) -> Result<Vec<RareSiteEntry>, CoreError> {
        let (dir, data) = Self::directory(bytes)?;
        let mut out: Vec<RareSiteEntry> = Vec::new();
        let mut expected_offset = 0_usize;
        for (first, last, offset, len) in dir {
            if offset != expected_offset {
                return Err(codec_err("rare directory offsets are not contiguous"));
            }
            expected_offset = offset.saturating_add(len);
            let block = RareMiniBlock::decode_wire(Self::block_bytes(data, offset, len)?)?;
            let ok = block.entries.first().map(RareSiteEntry::site_key) == Some(first)
                && block.entries.last().map(RareSiteEntry::site_key) == Some(last)
                && out.last().is_none_or(|p| p.site_key < first);
            if !ok {
                return Err(codec_err("rare directory key range mismatch"));
            }
            out.extend(block.entries);
        }
        if expected_offset != data.len() {
            return Err(codec_err("trailing bytes after rare mini-blocks"));
        }
        Ok(out)
    }

    /// Looks up one site via directory and mini-block checkpoint binary search.
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn lookup(bytes: &[u8], site_key: u32) -> Result<Option<RareSiteEntry>, CoreError> {
        let (dir, data) = Self::directory(bytes)?;
        let idx = dir.partition_point(|&(_, last, _, _)| last < site_key);
        match dir.get(idx) {
            Some(&(first, _, offset, len)) if first <= site_key => {
                RareMiniBlock::lookup_in_wire(Self::block_bytes(data, offset, len)?, site_key)
            }
            _ => Ok(None),
        }
    }

    /// Looks up the call of `subject` at `site_key`.
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn carrier_call(
        bytes: &[u8],
        site_key: u32,
        subject: LocalSubjectId,
    ) -> Result<Option<RareCarrierCall>, CoreError> {
        Ok(Self::lookup(bytes, site_key)?.and_then(|entry| entry.call_for(subject)))
    }
}
