//! 3-byte SNV allele keys and append-only `CatalogEpochId` delta coordinate streams.
//!
//! [`AlleleSnvCodec`] packs a 20-bit offset inside a `1 Mbp` coordinate block together with a
//! 4-bit allele code into exactly three big-endian bytes, so the byte order sorts by offset
//! first and allele code second. Codes `0..12` enumerate the twelve canonical `(REF, ALT)`
//! single-nucleotide substitutions; codes `12..=15` are escape tags that redirect to a side
//! table (multi-base indel dictionary, structural variant, graph walk, or novel sequence).

use serde::{Deserialize, Serialize};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{AllelePayload, CatalogEpochId, CoreError};

use crate::wire_ext::{codec_err, read_count, read_varint_u32, write_len};

/// Number of offset bits carried by an [`AlleleSnvCodec`].
pub const SNV_OFFSET_BITS: u32 = 20;
/// Width in base pairs of one SNV coordinate block (`2^20 = 1,048,576`).
pub const SNV_BLOCK_SPAN_BP: u32 = 1 << SNV_OFFSET_BITS;
/// Number of canonical SNV codes (`4 REF × 3 ALT`).
pub const SNV_CANONICAL_CODES: u8 = 12;

/// One of the four canonical DNA nucleotides.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum Nucleotide {
    /// Adenine.
    A = 0,
    /// Cytosine.
    C = 1,
    /// Guanine.
    G = 2,
    /// Thymine.
    T = 3,
}

impl Nucleotide {
    /// All nucleotides in discriminant order.
    pub const ALL: [Self; 4] = [Self::A, Self::C, Self::G, Self::T];

    /// Parses an ASCII base (case-insensitive); returns `None` for anything but `ACGT`.
    #[must_use]
    pub const fn from_ascii(byte: u8) -> Option<Self> {
        match byte {
            b'A' | b'a' => Some(Self::A),
            b'C' | b'c' => Some(Self::C),
            b'G' | b'g' => Some(Self::G),
            b'T' | b't' => Some(Self::T),
            _ => None,
        }
    }

    /// Returns the uppercase ASCII base.
    #[must_use]
    pub const fn to_ascii(self) -> u8 {
        match self {
            Self::A => b'A',
            Self::C => b'C',
            Self::G => b'G',
            Self::T => b'T',
        }
    }

    /// Converts a 2-bit discriminant back into a nucleotide.
    #[must_use]
    pub const fn from_bits(bits: u8) -> Self {
        match bits & 0x03 {
            0 => Self::A,
            1 => Self::C,
            2 => Self::G,
            _ => Self::T,
        }
    }
}

/// Escape tags occupying allele codes `12..=15`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum EscapeTag {
    /// Multi-base insertion/deletion/MNV resolved through the indel dictionary.
    MultiBaseIndel = 12,
    /// Structural variant claim (or region-anchored repeat diplotype).
    StructuralVariant = 13,
    /// Pangenome `rGFA`/`GBZ` graph walk.
    GraphWalk = 14,
    /// Content-addressed novel assembly sequence.
    NovelAssemblySeq = 15,
}

impl EscapeTag {
    /// Converts a 4-bit code into an escape tag (`None` for canonical SNV codes).
    #[must_use]
    pub const fn from_code(code: u8) -> Option<Self> {
        match code {
            12 => Some(Self::MultiBaseIndel),
            13 => Some(Self::StructuralVariant),
            14 => Some(Self::GraphWalk),
            15 => Some(Self::NovelAssemblySeq),
            _ => None,
        }
    }

    /// Returns the 4-bit code (`12..=15`).
    #[must_use]
    pub const fn code(self) -> u8 {
        self as u8
    }
}

/// Fully decoded view of an [`AlleleSnvCodec`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DecodedAllele {
    /// Canonical single-nucleotide substitution.
    Snv {
        /// Offset within the `1 Mbp` block.
        offset: u32,
        /// Reference nucleotide.
        reference: Nucleotide,
        /// Alternate nucleotide (always distinct from `reference`).
        alternate: Nucleotide,
    },
    /// Escape into a side table.
    Escape {
        /// Offset within the `1 Mbp` block.
        offset: u32,
        /// Side-table kind.
        tag: EscapeTag,
    },
}

/// Static 24-byte `(REF, ALT)` lookup table for canonical SNV codes `0..12`.
const DEC_LUT: [(Nucleotide, Nucleotide); 12] = [
    (Nucleotide::A, Nucleotide::C),
    (Nucleotide::A, Nucleotide::G),
    (Nucleotide::A, Nucleotide::T),
    (Nucleotide::C, Nucleotide::A),
    (Nucleotide::C, Nucleotide::G),
    (Nucleotide::C, Nucleotide::T),
    (Nucleotide::G, Nucleotide::A),
    (Nucleotide::G, Nucleotide::C),
    (Nucleotide::G, Nucleotide::T),
    (Nucleotide::T, Nucleotide::A),
    (Nucleotide::T, Nucleotide::C),
    (Nucleotide::T, Nucleotide::G),
];

/// Static 24-byte ASCII `(REF, ALT)` lookup table for canonical SNV codes `0..12`.
const DEC_ASCII_LUT: [[u8; 2]; 12] = [
    *b"AC", *b"AG", *b"AT", *b"CA", *b"CG", *b"CT", *b"GA", *b"GC", *b"GT", *b"TA", *b"TC", *b"TG",
];

#[cold]
#[inline(never)]
fn err_offset_range(offset: u32) -> CoreError {
    codec_err(format!(
        "SNV block offset {offset} exceeds 20-bit range 0..{SNV_BLOCK_SPAN_BP}"
    ))
}

#[cold]
#[inline(never)]
fn err_identical_bases() -> CoreError {
    codec_err("SNV REF and ALT must differ")
}

#[cold]
#[inline(never)]
fn err_non_canonical_code(code: u8) -> CoreError {
    codec_err(format!("code {code} is not a canonical SNV code"))
}

#[cold]
#[inline(never)]
fn err_non_acgt(which: &'static str, base: u8) -> CoreError {
    codec_err(format!("non-ACGT {which} base {base:#04x}"))
}

/// Packed 3-byte allele key: `offset (20 bit) << 4 | code (4 bit)`, big-endian.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct AlleleSnvCodec(pub [u8; 3]);

impl AlleleSnvCodec {
    /// Serialized size in bytes.
    pub const WIRE_LEN: usize = 3;

    fn pack(offset: u32, code: u8) -> Result<Self, CoreError> {
        if offset >= SNV_BLOCK_SPAN_BP {
            return Err(err_offset_range(offset));
        }
        let packed = (offset << 4) | u32::from(code & 0x0F);
        let [_, b0, b1, b2] = packed.to_be_bytes();
        Ok(Self([b0, b1, b2]))
    }

    #[inline]
    const fn packed(self) -> u32 {
        let [b0, b1, b2] = self.0;
        u32::from_be_bytes([0, b0, b1, b2])
    }

    /// Maps a canonical `(REF, ALT)` pair to its code in `0..12`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `reference == alternate`.
    pub fn snv_code(reference: Nucleotide, alternate: Nucleotide) -> Result<u8, CoreError> {
        let r = reference as u8;
        let a = alternate as u8;
        if r == a {
            return Err(err_identical_bases());
        }
        let alt_rank = if a > r { a - 1 } else { a };
        Ok(r * 3 + alt_rank)
    }

    /// Inverse of [`Self::snv_code`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `code >= 12`.
    pub fn snv_pair(code: u8) -> Result<(Nucleotide, Nucleotide), CoreError> {
        if let Some(&pair) = DEC_LUT.get(usize::from(code)) {
            Ok(pair)
        } else {
            Err(err_non_canonical_code(code))
        }
    }

    /// Encodes a canonical SNV from ASCII `REF`/`ALT` bases at `offset`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for non-`ACGT` bases, identical bases, or an offset
    /// outside the 20-bit block range.
    pub fn encode_snv(offset: u32, ref_base: u8, alt_base: u8) -> Result<Self, CoreError> {
        let Some(reference) = Nucleotide::from_ascii(ref_base) else {
            return Err(err_non_acgt("REF", ref_base));
        };
        let Some(alternate) = Nucleotide::from_ascii(alt_base) else {
            return Err(err_non_acgt("ALT", alt_base));
        };
        Self::pack(offset, Self::snv_code(reference, alternate)?)
    }

    /// Decodes a canonical SNV into `(offset, REF ASCII, ALT ASCII)`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if this key is an escape.
    pub fn decode_snv(self) -> Result<(u32, u8, u8), CoreError> {
        let code = self.code();
        if let Some(&[r, a]) = DEC_ASCII_LUT.get(usize::from(code)) {
            Ok((self.offset(), r, a))
        } else {
            Err(err_non_canonical_code(code))
        }
    }

    /// Encodes an escape key at `offset`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `offset` exceeds the 20-bit block range.
    pub fn encode_escape(offset: u32, tag: EscapeTag) -> Result<Self, CoreError> {
        Self::pack(offset, tag.code())
    }

    /// Returns `true` for escape codes `12..=15`.
    #[inline]
    #[must_use]
    pub const fn is_escape(self) -> bool {
        self.code() >= SNV_CANONICAL_CODES
    }

    /// Returns the escape tag, if any.
    #[inline]
    #[must_use]
    pub const fn escape_tag(self) -> Option<EscapeTag> {
        EscapeTag::from_code(self.code())
    }

    /// Returns the 20-bit block offset.
    #[inline]
    #[must_use]
    pub const fn offset(self) -> u32 {
        self.packed() >> 4
    }

    /// Returns the 4-bit allele code.
    #[inline]
    #[must_use]
    pub const fn code(self) -> u8 {
        let [_, _, low] = self.0;
        low & 0x0F
    }

    /// Fully decodes the key without allocating or dividing.
    #[inline]
    #[must_use]
    pub fn decode(self) -> DecodedAllele {
        let offset = self.offset();
        let code = self.code();
        if let Some(&(reference, alternate)) = DEC_LUT.get(usize::from(code)) {
            DecodedAllele::Snv {
                offset,
                reference,
                alternate,
            }
        } else {
            let tag = EscapeTag::from_code(code).unwrap_or(EscapeTag::MultiBaseIndel);
            DecodedAllele::Escape { offset, tag }
        }
    }

    /// Splits a 0-based linear coordinate into `(block_index, block_offset)`.
    #[must_use]
    pub const fn split_coordinate(pos_0based: u64) -> (u64, u32) {
        let block = pos_0based >> SNV_OFFSET_BITS;
        let rem = pos_0based & ((1_u64 << SNV_OFFSET_BITS) - 1);
        // Safety by construction: rem < 2^20.
        #[allow(clippy::cast_possible_truncation)]
        let offset = rem as u32;
        (block, offset)
    }
}

/// A site key plus the optional side-table index used by escape codes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct EncodedSiteRecord {
    /// Packed 3-byte allele key.
    pub key: AlleleSnvCodec,
    /// Side-table index, present if and only if `key.is_escape()`.
    pub escape_payload_index: Option<u32>,
}

impl EncodedSiteRecord {
    /// Builds a record for a canonical payload, choosing the 3-byte SNV form when possible.
    ///
    /// `escape_payload_index` is required whenever the payload cannot be expressed as a
    /// canonical SNV (multi-base `LinearAlt`, graph walks, novel sequences, SV/repeat claims).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the offset is out of range or if an escape payload
    /// lacks a side-table index.
    pub fn from_payload(
        offset: u32,
        payload: &AllelePayload,
        escape_payload_index: Option<u32>,
    ) -> Result<Self, CoreError> {
        let tag = match payload {
            AllelePayload::LinearAlt {
                ref_bases,
                alt_bases,
            } => {
                if let ([r], [a]) = (ref_bases.as_slice(), alt_bases.as_slice())
                    && let Ok(key) = AlleleSnvCodec::encode_snv(offset, *r, *a)
                {
                    return Ok(Self {
                        key,
                        escape_payload_index: None,
                    });
                }
                EscapeTag::MultiBaseIndel
            }
            AllelePayload::GraphWalk { .. } => EscapeTag::GraphWalk,
            AllelePayload::NovelAssemblySeq { .. } => EscapeTag::NovelAssemblySeq,
            AllelePayload::StructuralClaim { .. } | AllelePayload::RepeatDiplotype { .. } => {
                EscapeTag::StructuralVariant
            }
        };
        let index = escape_payload_index
            .ok_or_else(|| codec_err("escape allele requires a side-table payload index"))?;
        Ok(Self {
            key: AlleleSnvCodec::encode_escape(offset, tag)?,
            escape_payload_index: Some(index),
        })
    }

    /// Appends the record (`3` key bytes plus a varint index for escapes).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the escape/index invariant is violated.
    pub fn encode_wire(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        match (self.key.is_escape(), self.escape_payload_index) {
            (false, None) => w.write_raw(&self.key.0),
            (true, Some(index)) => {
                w.write_raw(&self.key.0);
                w.write_varint_u64(u64::from(index));
            }
            _ => return Err(codec_err("escape payload index must accompany escape keys")),
        }
        Ok(())
    }

    /// Reads a record written by [`Self::encode_wire`].
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] or [`CoreError::IntegerOverflow`] on malformed input.
    pub fn decode_wire(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        let key = AlleleSnvCodec(cur.read_array::<3>()?);
        let escape_payload_index = if key.is_escape() {
            Some(read_varint_u32(cur, "escape payload index")?)
        } else {
            None
        };
        Ok(Self {
            key,
            escape_payload_index,
        })
    }
}

/// Append-only encoder for `CatalogEpochId`-segmented LEB128 delta coordinate streams.
///
/// Wire layout per segment: `epoch: u16 LE | count: varint | count × varint delta`, where the
/// first delta of each segment is absolute (base `0`) so segments decode independently.
/// Epochs must be strictly increasing and coordinates non-decreasing within a segment.
#[derive(Debug, Clone, Default)]
pub struct EpochDeltaStreamEncoder {
    out: WireWriter,
    last_epoch: Option<CatalogEpochId>,
    open: Option<OpenSegment>,
}

#[derive(Debug, Clone)]
struct OpenSegment {
    epoch: CatalogEpochId,
    count: usize,
    last: u64,
    payload: WireWriter,
}

impl EpochDeltaStreamEncoder {
    /// Creates an empty stream.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Resumes appending to a previously finished stream after validating it.
    ///
    /// # Errors
    /// Returns a decoding error if `existing` is malformed.
    pub fn resume(existing: &[u8]) -> Result<Self, CoreError> {
        let segments = EpochDeltaStreamDecoder::new(existing).decode_all()?;
        let mut out = WireWriter::with_capacity(existing.len());
        out.write_raw(existing);
        Ok(Self {
            out,
            last_epoch: segments.last().map(|(epoch, _)| *epoch),
            open: None,
        })
    }

    /// Opens a new epoch segment, flushing the previous one.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `epoch` does not strictly exceed the last epoch.
    pub fn begin_epoch(&mut self, epoch: CatalogEpochId) -> Result<(), CoreError> {
        let previous = self.open.as_ref().map(|s| s.epoch).or(self.last_epoch);
        if let Some(prev) = previous
            && epoch <= prev
        {
            return Err(codec_err(format!(
                "catalog epochs must strictly increase: {} after {}",
                epoch.0, prev.0
            )));
        }
        self.flush()?;
        self.open = Some(OpenSegment {
            epoch,
            count: 0,
            last: 0,
            payload: WireWriter::new(),
        });
        Ok(())
    }

    /// Appends a coordinate to the open epoch segment.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if no epoch is open or `coordinate` decreases.
    pub fn push(&mut self, coordinate: u64) -> Result<(), CoreError> {
        let seg = self
            .open
            .as_mut()
            .ok_or_else(|| codec_err("push called before begin_epoch"))?;
        let delta = coordinate.checked_sub(seg.last).ok_or_else(|| {
            codec_err(format!(
                "coordinates must be non-decreasing: {coordinate} after {}",
                seg.last
            ))
        })?;
        seg.payload.write_varint_u64(delta);
        seg.last = coordinate;
        seg.count = seg.count.checked_add(1).ok_or(CoreError::IntegerOverflow {
            context: "epoch segment count",
        })?;
        Ok(())
    }

    fn flush(&mut self) -> Result<(), CoreError> {
        if let Some(seg) = self.open.take() {
            self.out.write_u16(seg.epoch.0);
            write_len(&mut self.out, seg.count, "epoch segment count")?;
            self.out.write_raw(seg.payload.as_slice());
            self.last_epoch = Some(seg.epoch);
        }
        Ok(())
    }

    /// Flushes the open segment and returns the encoded stream.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if a segment count cannot be framed.
    pub fn finish(mut self) -> Result<Vec<u8>, CoreError> {
        self.flush()?;
        Ok(self.out.into_bytes())
    }
}

/// Streaming decoder for [`EpochDeltaStreamEncoder`] output.
#[derive(Debug, Clone)]
pub struct EpochDeltaStreamDecoder<'a> {
    cur: WireCursor<'a>,
    last_epoch: Option<CatalogEpochId>,
}

impl<'a> EpochDeltaStreamDecoder<'a> {
    /// Creates a decoder over `bytes`.
    #[must_use]
    pub const fn new(bytes: &'a [u8]) -> Self {
        Self {
            cur: WireCursor::new(bytes),
            last_epoch: None,
        }
    }

    /// Decodes the next segment, returning `None` at end of stream.
    ///
    /// # Errors
    /// Returns an error on truncation, varint overflow, coordinate overflow, or
    /// non-increasing epochs.
    pub fn next_segment(&mut self) -> Result<Option<(CatalogEpochId, Vec<u64>)>, CoreError> {
        if self.cur.is_eof() {
            return Ok(None);
        }
        let epoch = CatalogEpochId(self.cur.read_u16()?);
        if let Some(prev) = self.last_epoch
            && epoch <= prev
        {
            return Err(codec_err("non-increasing catalog epoch in delta stream"));
        }
        let count = read_count(&mut self.cur, 1, "epoch segment count")?;
        let mut coords = Vec::with_capacity(count);
        let mut acc: u64 = 0;
        for _ in 0..count {
            let delta = self.cur.read_varint_u64()?;
            acc = acc.checked_add(delta).ok_or(CoreError::IntegerOverflow {
                context: "epoch delta accumulation",
            })?;
            coords.push(acc);
        }
        self.last_epoch = Some(epoch);
        Ok(Some((epoch, coords)))
    }

    /// Decodes every remaining segment.
    ///
    /// # Errors
    /// Propagates any [`Self::next_segment`] error.
    pub fn decode_all(mut self) -> Result<Vec<(CatalogEpochId, Vec<u64>)>, CoreError> {
        let mut out = Vec::new();
        while let Some(segment) = self.next_segment()? {
            out.push(segment);
        }
        Ok(out)
    }
}
