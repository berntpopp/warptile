//! Rare Plane (`k_stripe < 512`) codec: offset-indexed `< 32 KiB` mini-blocks of unboxed
//! `LocalSubjectId` slices with rank-aligned `HOM_ALT` / `PHASE` / `PASS` bitplanes and a
//! packed 4-bit `GQ` nibble plane.
//!
//! Singletons and ultra-rare alleles dominate the site frequency spectrum, so each site stores
//! its carriers as a sorted `SmallVec<[u16; 4]>` (inline for up to four carriers) instead of a
//! Roaring bitmap, avoiding per-container header overhead. Attribute bit `i` of every plane
//! belongs to carrier rank `i`.

pub mod witness;

use croaring::Bitmap;
use smallvec::SmallVec;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{COMMON_PLANE_THRESHOLD, CoreError, LocalSubjectId};

use crate::wire_ext::{
    codec_err, expect_tag, read_count, read_u16_gaps, write_len, write_tag, write_u16_gaps,
};

/// Exclusive upper bound on the encoded size of one rare mini-block (`32 KiB`).
pub const MAX_RARE_MINIBLOCK_BYTES: usize = 32_768;
/// Quantization step of the 4-bit `GQ` nibble (`nibble = min(gq / 5, 15)`).
pub const GQ_NIBBLE_STEP: u8 = 5;

const RARE_PLANE_TAG: [u8; 4] = *b"WRAR";
const INDEX_RECORD_LEN: usize = 6;
const DIRECTORY_RECORD_LEN: usize = 16;

/// `(first_key, last_key, offset, len)` of one mini-block in the rare-plane directory.
type DirectoryRecord = (u32, u32, usize, usize);

/// Quantizes a genotype quality into a 4-bit nibble (`20` and `30` thresholds stay exact).
#[must_use]
pub const fn quantize_gq(gq: u8) -> u8 {
    let n = gq / GQ_NIBBLE_STEP;
    if n > 15 { 15 } else { n }
}

/// Returns the representative (lower-bound) genotype quality of a nibble.
#[must_use]
pub const fn dequantize_gq(nibble: u8) -> u8 {
    (nibble & 0x0F) * GQ_NIBBLE_STEP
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
    site_key: u32,
    carriers: SmallVec<[u16; 4]>,
    hom_alt: SmallVec<[u8; 4]>,
    phased: SmallVec<[u8; 4]>,
    pass: SmallVec<[u8; 4]>,
    gq_nibbles: SmallVec<[u8; 4]>,
}

fn bit_bytes(k: usize) -> usize {
    k.div_ceil(8)
}

fn nibble_bytes(k: usize) -> usize {
    k.div_ceil(2)
}

fn get_bit(plane: &[u8], rank: usize) -> bool {
    plane
        .get(rank / 8)
        .is_some_and(|byte| (byte >> (rank % 8)) & 1 == 1)
}

fn set_bit(plane: &mut [u8], rank: usize) {
    if let Some(byte) = plane.get_mut(rank / 8) {
        *byte |= 1 << (rank % 8);
    }
}

fn get_nibble(plane: &[u8], rank: usize) -> u8 {
    plane
        .get(rank / 2)
        .map_or(0, |byte| (byte >> ((rank % 2) * 4)) & 0x0F)
}

fn padding_is_zero_bits(plane: &[u8], k: usize) -> bool {
    let used = k % 8;
    used == 0 || plane.last().is_none_or(|last| last >> used == 0)
}

impl RareSiteEntry {
    /// Builds an entry from unsorted carrier calls.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if there are no calls, `512` or more calls (Common Plane
    /// territory), or duplicate subjects.
    pub fn new(site_key: u32, calls: &[RareCarrierCall]) -> Result<Self, CoreError> {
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
        let mut sorted: Vec<RareCarrierCall> = calls.to_vec();
        sorted.sort_by_key(|c| c.subject);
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
                *byte |= quantize_gq(call.gq) << ((rank % 2) * 4);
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
            gq: dequantize_gq(get_nibble(&self.gq_nibbles, rank)),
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

    /// Returns the raw 4-bit `GQ` nibble of carrier rank `rank`.
    #[must_use]
    pub fn gq_nibble(&self, rank: usize) -> Option<u8> {
        (rank < self.carriers.len()).then(|| get_nibble(&self.gq_nibbles, rank))
    }

    /// Materializes the carriers as a Roaring bitmap (for cascade algebra).
    #[must_use]
    pub fn carrier_bitmap(&self) -> Bitmap {
        self.carriers.iter().map(|&s| u32::from(s)).collect()
    }

    fn encode_payload(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        write_u16_gaps(w, &self.carriers)?;
        w.write_raw(&self.hom_alt);
        w.write_raw(&self.phased);
        w.write_raw(&self.pass);
        w.write_raw(&self.gq_nibbles);
        Ok(())
    }

    fn decode_payload(site_key: u32, cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        let carriers = read_u16_gaps(cur)?;
        let k = carriers.len();
        if k == 0 || k >= usize::try_from(COMMON_PLANE_THRESHOLD).unwrap_or(usize::MAX) {
            return Err(codec_err(format!("rare site {site_key} has invalid k {k}")));
        }
        let mut planes: [SmallVec<[u8; 4]>; 3] = Default::default();
        for plane in &mut planes {
            let raw = cur.read_slice(bit_bytes(k))?;
            if !padding_is_zero_bits(raw, k) {
                return Err(codec_err("non-zero padding bits in rare bitplane"));
            }
            *plane = SmallVec::from_slice(raw);
        }
        let gq_raw = cur.read_slice(nibble_bytes(k))?;
        if k % 2 == 1 && gq_raw.last().is_some_and(|b| b >> 4 != 0) {
            return Err(codec_err("non-zero padding nibble in rare GQ plane"));
        }
        let [hom_alt, phased, pass] = planes;
        Ok(Self {
            site_key,
            carriers: SmallVec::from_vec(carriers),
            hom_alt,
            phased,
            pass,
            gq_nibbles: SmallVec::from_slice(gq_raw),
        })
    }

    fn payload_len(&self) -> Result<usize, CoreError> {
        let mut w = WireWriter::new();
        self.encode_payload(&mut w)?;
        Ok(w.len())
    }
}

/// One offset-indexed mini-block: `u16 count | count × (u32 site_key, u16 offset) | payload`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RareMiniBlock {
    /// Entries in strictly increasing `site_key` order.
    pub entries: Vec<RareSiteEntry>,
}

fn index_record(index: &[u8], i: usize) -> Option<(u32, usize)> {
    let start = i.checked_mul(INDEX_RECORD_LEN)?;
    let rec = index.get(start..start.checked_add(INDEX_RECORD_LEN)?)?;
    let (key, off) = rec.split_at_checked(4)?;
    let key = u32::from_le_bytes(<[u8; 4]>::try_from(key).ok()?);
    let off = u16::from_le_bytes(<[u8; 2]>::try_from(off).ok()?);
    Some((key, usize::from(off)))
}

impl RareMiniBlock {
    /// Encodes the mini-block.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if keys are not strictly increasing or the encoded size
    /// would reach [`MAX_RARE_MINIBLOCK_BYTES`].
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        let count = u16::try_from(self.entries.len())
            .map_err(|_| codec_err("too many entries in rare mini-block"))?;
        let mut payload = WireWriter::new();
        let mut index = WireWriter::new();
        let mut prev: Option<u32> = None;
        for entry in &self.entries {
            if prev.is_some_and(|p| entry.site_key <= p) {
                return Err(codec_err("rare mini-block keys must strictly increase"));
            }
            prev = Some(entry.site_key);
            let offset = u16::try_from(payload.len())
                .map_err(|_| codec_err("rare mini-block exceeds 32 KiB"))?;
            index.write_u32(entry.site_key);
            index.write_u16(offset);
            entry.encode_payload(&mut payload)?;
        }
        let mut w = WireWriter::with_capacity(2 + index.len() + payload.len());
        w.write_u16(count);
        w.write_raw(index.as_slice());
        w.write_raw(payload.as_slice());
        if w.len() >= MAX_RARE_MINIBLOCK_BYTES {
            return Err(codec_err(format!(
                "rare mini-block of {} bytes violates < {MAX_RARE_MINIBLOCK_BYTES} limit",
                w.len()
            )));
        }
        Ok(w.into_bytes())
    }

    fn split(bytes: &[u8]) -> Result<(usize, &[u8], &[u8]), CoreError> {
        if bytes.len() >= MAX_RARE_MINIBLOCK_BYTES {
            return Err(codec_err("rare mini-block exceeds 32 KiB"));
        }
        let mut cur = WireCursor::new(bytes);
        let count = usize::from(cur.read_u16()?);
        let index = cur.read_slice(count.saturating_mul(INDEX_RECORD_LEN))?;
        let payload = cur.read_slice(cur.remaining())?;
        Ok((count, index, payload))
    }

    fn entry_at(
        count: usize,
        index: &[u8],
        payload: &[u8],
        i: usize,
    ) -> Result<RareSiteEntry, CoreError> {
        let (key, start) = index_record(index, i).ok_or_else(|| codec_err("bad rare index"))?;
        let end = if i + 1 < count {
            index_record(index, i + 1)
                .ok_or_else(|| codec_err("bad rare index"))?
                .1
        } else {
            payload.len()
        };
        let slice = payload
            .get(start..end)
            .ok_or_else(|| codec_err("rare index offset out of range"))?;
        let mut cur = WireCursor::new(slice);
        let entry = RareSiteEntry::decode_payload(key, &mut cur)?;
        if !cur.is_eof() {
            return Err(codec_err("trailing bytes in rare site payload"));
        }
        Ok(entry)
    }

    /// Decodes a mini-block written by [`Self::encode_wire`].
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        let (count, index, payload) = Self::split(bytes)?;
        if count > 0 && index_record(index, 0).map(|(_, off)| off) != Some(0) {
            return Err(codec_err("first rare index offset must be zero"));
        }
        let mut entries: Vec<RareSiteEntry> = Vec::with_capacity(count);
        for i in 0..count {
            let entry = Self::entry_at(count, index, payload, i)?;
            if entries.last().is_some_and(|p| entry.site_key <= p.site_key) {
                return Err(codec_err("rare mini-block keys must strictly increase"));
            }
            entries.push(entry);
        }
        if count == 0 && !payload.is_empty() {
            return Err(codec_err("trailing payload in empty rare mini-block"));
        }
        Ok(Self { entries })
    }

    /// Binary-searches the offset index and decodes only the matching site.
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn lookup_in_wire(bytes: &[u8], site_key: u32) -> Result<Option<RareSiteEntry>, CoreError> {
        let (count, index, payload) = Self::split(bytes)?;
        let (mut lo, mut hi) = (0_usize, count);
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let (key, _) = index_record(index, mid).ok_or_else(|| codec_err("bad rare index"))?;
            match key.cmp(&site_key) {
                std::cmp::Ordering::Less => lo = mid + 1,
                std::cmp::Ordering::Greater => hi = mid,
                std::cmp::Ordering::Equal => {
                    return Self::entry_at(count, index, payload, mid).map(Some);
                }
            }
        }
        Ok(None)
    }
}

/// Packs rare sites into `< 32 KiB` mini-blocks behind a binary-searchable directory.
///
/// Layout: `tag "WRAR" | varint blocks | blocks × (u32 first, u32 last, u32 offset, u32 len)
/// | concatenated mini-blocks`.
#[derive(Debug, Clone, Copy, Default)]
pub struct RarePlaneCodec;

impl RarePlaneCodec {
    /// Greedily groups strictly increasing entries into mini-blocks under the size limit.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if keys are not strictly increasing.
    pub fn pack_miniblocks(entries: &[RareSiteEntry]) -> Result<Vec<RareMiniBlock>, CoreError> {
        let mut blocks: Vec<RareMiniBlock> = Vec::new();
        let mut current = RareMiniBlock::default();
        let mut size: usize = 2;
        let mut prev: Option<u32> = None;
        for entry in entries {
            if prev.is_some_and(|p| entry.site_key <= p) {
                return Err(codec_err("rare plane keys must strictly increase"));
            }
            prev = Some(entry.site_key);
            let cost = INDEX_RECORD_LEN + entry.payload_len()?;
            if !current.entries.is_empty()
                && (size + cost >= MAX_RARE_MINIBLOCK_BYTES || current.entries.len() == 0xFFFF)
            {
                blocks.push(std::mem::take(&mut current));
                size = 2;
            }
            size += cost;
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
        let mut directory = WireWriter::new();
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
        let mut w = WireWriter::new();
        write_tag(&mut w, RARE_PLANE_TAG);
        write_len(&mut w, blocks.len(), "rare mini-block count")?;
        w.write_raw(directory.as_slice());
        w.write_raw(data.as_slice());
        Ok(w.into_bytes())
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

    /// Looks up one site via directory and mini-block binary search.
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
