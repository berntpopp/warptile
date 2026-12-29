//! Pure-Rust `simple-sds` v0.4 binary primitives for reading native upstream VG/GBWTGraph `.gbz`
//! files (`RawVector`, `IntVector`, `BitVector`, `SparseVector`, `StringArray`,
//! `CompressedStringArray`, `DeduplicatedStringArray`, `Dictionary`, `Tags`).
//!
//! All reads are fixed-width little-endian (`u32`/`u64`) with strict OOM bounds and zero `unsafe`.

use std::io::Read as _;

use warptile_core::CoreError;

use crate::gbz::MAX_GBZ_DECOMPRESSED_BYTES;

/// Maximum permitted elements (`u64` words) in any single Simple-SDS vector (`32M` words = 256 MiB).
pub(crate) const MAX_SDS_WORDS: u64 = MAX_GBZ_DECOMPRESSED_BYTES / 8;
/// Maximum permitted string count in a single `StringArray` / `Dictionary`.
pub(crate) const MAX_SDS_STRINGS: u64 = 16_000_000;

/// Cursor over an 8-byte-aligned Simple-SDS stream of little-endian 64-bit elements.
pub(crate) struct SdsCursor<'a> {
    data: &'a [u8],
    pos: usize,
}

impl<'a> SdsCursor<'a> {
    /// Creates a cursor starting at byte `0`.
    pub(crate) const fn new(data: &'a [u8]) -> Self {
        Self { data, pos: 0 }
    }

    /// Current byte offset from stream start.
    pub(crate) const fn pos(&self) -> usize {
        self.pos
    }

    /// Remaining unread bytes.
    pub(crate) const fn remaining(&self) -> usize {
        self.data.len().saturating_sub(self.pos)
    }

    /// Reads an exact slice of `n` bytes.
    pub(crate) fn read_bytes(&mut self, n: usize) -> Result<&'a [u8], CoreError> {
        let end = self
            .pos
            .checked_add(n)
            .ok_or(CoreError::IntegerOverflow { context: "SDS pos" })?;
        let slice = self.data.get(self.pos..end).ok_or(CoreError::WireEof {
            needed: n,
            remaining: self.remaining(),
        })?;
        self.pos = end;
        Ok(slice)
    }

    /// Reads one little-endian `u32`.
    pub(crate) fn read_u32(&mut self) -> Result<u32, CoreError> {
        let b = self.read_bytes(4)?;
        let mut arr = [0_u8; 4];
        arr.copy_from_slice(b);
        Ok(u32::from_le_bytes(arr))
    }

    /// Reads one little-endian `u64` (Simple-SDS element).
    pub(crate) fn read_u64(&mut self) -> Result<u64, CoreError> {
        let b = self.read_bytes(8)?;
        let mut arr = [0_u8; 8];
        arr.copy_from_slice(b);
        Ok(u64::from_le_bytes(arr))
    }

    /// Reads a Simple-SDS vector of `u64` elements (`len` followed by `len` `u64`s).
    pub(crate) fn read_u64_vec(&mut self, max_elems: u64) -> Result<Vec<u64>, CoreError> {
        let len = self.read_u64()?;
        if len > max_elems {
            return Err(CoreError::Codec(format!(
                "SDS u64 vector length {len} exceeds bound {max_elems}"
            )));
        }
        let count = usize::try_from(len).map_err(|_| CoreError::IntegerOverflow {
            context: "SDS u64 vec length",
        })?;
        let byte_len = count.checked_mul(8).ok_or(CoreError::IntegerOverflow {
            context: "SDS u64 vec bytes",
        })?;
        let raw = self.read_bytes(byte_len)?;
        let mut out = Vec::with_capacity(count);
        for &chunk in raw.as_chunks::<8>().0 {
            out.push(u64::from_le_bytes(chunk));
        }
        Ok(out)
    }

    /// Reads a Simple-SDS byte vector (`len` `u64` + `len` bytes + 0..7 zero padding to 8 bytes).
    pub(crate) fn read_byte_vec(&mut self, max_bytes: u64) -> Result<Vec<u8>, CoreError> {
        let len = self.read_u64()?;
        if len > max_bytes {
            return Err(CoreError::Codec(format!(
                "SDS byte vector length {len} exceeds bound {max_bytes}"
            )));
        }
        let count = usize::try_from(len).map_err(|_| CoreError::IntegerOverflow {
            context: "SDS byte vec length",
        })?;
        let padded = count
            .checked_add(7)
            .map(|v| v & !7)
            .ok_or(CoreError::IntegerOverflow {
                context: "SDS byte vec padding",
            })?;
        let raw = self.read_bytes(padded)?;
        Ok(raw.get(..count).unwrap_or_default().to_vec())
    }

    /// Skips a Simple-SDS optional structure (`elem_count: u64`, then `elem_count * 8` bytes).
    pub(crate) fn skip_optional(&mut self) -> Result<(), CoreError> {
        let elem_count = self.read_u64()?;
        let byte_len = elem_count
            .checked_mul(8)
            .and_then(|b| usize::try_from(b).ok())
            .ok_or(CoreError::IntegerOverflow {
                context: "SDS optional structure bytes",
            })?;
        let _ = self.read_bytes(byte_len)?;
        Ok(())
    }
}

/// Simple-SDS `RawVector`: bit array backed by little-endian `u64` words.
#[derive(Debug, Clone)]
pub(crate) struct RawVector {
    pub(crate) len: u64,
    pub(crate) words: Vec<u64>,
}

impl RawVector {
    pub(crate) fn decode(cur: &mut SdsCursor<'_>) -> Result<Self, CoreError> {
        let len = cur.read_u64()?;
        let words = cur.read_u64_vec(MAX_SDS_WORDS)?;
        let expected_words = len.div_ceil(64);
        if u64::try_from(words.len()).unwrap_or(u64::MAX) != expected_words {
            return Err(CoreError::Codec(format!(
                "SDS RawVector word count {} does not match bit length {len} (expected {expected_words})",
                words.len()
            )));
        }
        Ok(Self { len, words })
    }

    /// Reads `width` bits (`1..=64`) starting at bit offset `bit_offset`.
    pub(crate) fn read_bits(&self, bit_offset: u64, width: u32) -> u64 {
        if width == 0 {
            return 0;
        }
        let word_idx = usize::try_from(bit_offset / 64).unwrap_or(usize::MAX);
        let shift = u32::try_from(bit_offset % 64).unwrap_or(0);
        let lo = self.words.get(word_idx).copied().unwrap_or(0) >> shift;
        let combined = if shift + width > 64 {
            let hi = self
                .words
                .get(word_idx.saturating_add(1))
                .copied()
                .unwrap_or(0);
            lo | (hi << (64 - shift))
        } else {
            lo
        };
        if width >= 64 {
            combined
        } else {
            combined & ((1_u64 << width) - 1)
        }
    }
}

/// Simple-SDS `IntVector`: bit-packed array of `len` unsigned integers of width `width` (`1..=64`).
#[derive(Debug, Clone)]
pub(crate) struct IntVector {
    pub(crate) len: u64,
    pub(crate) width: u32,
    raw: RawVector,
}

impl IntVector {
    pub(crate) fn decode(cur: &mut SdsCursor<'_>) -> Result<Self, CoreError> {
        let len = cur.read_u64()?;
        let width_u64 = cur.read_u64()?;
        if width_u64 == 0 || width_u64 > 64 {
            return Err(CoreError::Codec(format!(
                "SDS IntVector width {width_u64} out of range 1..=64"
            )));
        }
        let width = u32::try_from(width_u64).unwrap_or(64);
        let raw = RawVector::decode(cur)?;
        let expected_bits = len
            .checked_mul(width_u64)
            .ok_or(CoreError::IntegerOverflow {
                context: "SDS IntVector bit count",
            })?;
        if raw.len != expected_bits {
            return Err(CoreError::Codec(format!(
                "SDS IntVector raw bit length {} != len({len}) * width({width})",
                raw.len
            )));
        }
        Ok(Self { len, width, raw })
    }

    /// Returns the `i`-th integer (0-based).
    pub(crate) fn get(&self, i: u64) -> Option<u64> {
        if i >= self.len {
            return None;
        }
        let bit_offset = i.checked_mul(u64::from(self.width))?;
        Some(self.raw.read_bits(bit_offset, self.width))
    }
}

/// Simple-SDS `BitVector`: plain bitvector with 3 optional rank/select support structures skipped.
#[derive(Debug, Clone)]
pub(crate) struct BitVector {
    pub(crate) ones: u64,
    pub(crate) raw: RawVector,
}

impl BitVector {
    pub(crate) fn decode(cur: &mut SdsCursor<'_>) -> Result<Self, CoreError> {
        let ones = cur.read_u64()?;
        let raw = RawVector::decode(cur)?;
        // Optional rank, select_one, select_zero support structures.
        cur.skip_optional()?;
        cur.skip_optional()?;
        cur.skip_optional()?;
        if ones > raw.len {
            return Err(CoreError::Codec(format!(
                "SDS BitVector ones ({ones}) exceeds length ({})",
                raw.len
            )));
        }
        Ok(Self { ones, raw })
    }

    /// Returns the sorted positions of all set bits (`select(0), select(1), ...`).
    pub(crate) fn ones_positions(&self) -> Result<Vec<u64>, CoreError> {
        let max_ones = MAX_SDS_STRINGS.saturating_mul(2);
        if self.ones > max_ones {
            return Err(CoreError::Codec(format!(
                "SDS BitVector ones count {} exceeds safety bound {max_ones}",
                self.ones
            )));
        }
        // Verify actual popcount matches declared `ones` before allocating the output vector.
        let mut actual_ones = 0_u64;
        let full_words = usize::try_from(self.raw.len / 64).unwrap_or(self.raw.words.len());
        let rem_bits = u32::try_from(self.raw.len % 64).unwrap_or(0);
        for (word_idx, &word_val) in self.raw.words.iter().enumerate() {
            let masked = if word_idx < full_words {
                word_val
            } else if word_idx == full_words && rem_bits > 0 {
                word_val & ((1_u64 << rem_bits) - 1)
            } else {
                0
            };
            actual_ones = actual_ones.saturating_add(u64::from(masked.count_ones()));
            if actual_ones > max_ones {
                return Err(CoreError::Codec(format!(
                    "SDS BitVector actual popcount exceeds safety bound {max_ones}"
                )));
            }
        }
        if actual_ones != self.ones {
            return Err(CoreError::Codec(format!(
                "SDS BitVector actual popcount ({actual_ones}) != declared ones ({})",
                self.ones
            )));
        }
        let cap = usize::try_from(actual_ones).map_err(|_| CoreError::IntegerOverflow {
            context: "SDS BitVector ones",
        })?;
        let mut out = Vec::with_capacity(cap);
        for (word_idx, &word_val) in self.raw.words.iter().enumerate() {
            let mut w = if word_idx < full_words {
                word_val
            } else if word_idx == full_words && rem_bits > 0 {
                word_val & ((1_u64 << rem_bits) - 1)
            } else {
                0
            };
            let base = u64::try_from(word_idx).unwrap_or(0).saturating_mul(64);
            while w != 0 {
                let tz = u64::from(w.trailing_zeros());
                out.push(base.saturating_add(tz));
                w &= w - 1;
            }
        }
        Ok(out)
    }
}

/// Simple-SDS `SparseVector`: Elias-Fano sorted integer set (`select(i)` values).
#[derive(Debug, Clone)]
pub(crate) struct SparseVector {
    pub(crate) len: u64,
    pub(crate) values: Vec<u64>,
}

impl SparseVector {
    pub(crate) fn decode(cur: &mut SdsCursor<'_>) -> Result<Self, CoreError> {
        let len = cur.read_u64()?;
        let high = BitVector::decode(cur)?;
        let low = IntVector::decode(cur)?;
        if high.ones != low.len {
            return Err(CoreError::Codec(format!(
                "SDS SparseVector mismatch: high ones ({}) != low len ({})",
                high.ones, low.len
            )));
        }
        let high_ones = high.ones_positions()?;
        if u64::try_from(high_ones.len()).unwrap_or(u64::MAX) != low.len {
            return Err(CoreError::Codec(format!(
                "SDS SparseVector actual set bits ({}) != declared ones ({})",
                high_ones.len(),
                low.len
            )));
        }
        let mut values = Vec::with_capacity(high_ones.len());
        let width = low.width;
        for (idx, h_pos) in high_ones.into_iter().enumerate() {
            let i_u64 = u64::try_from(idx).unwrap_or(0);
            let high_part = h_pos.checked_sub(i_u64).ok_or_else(|| {
                CoreError::Codec("SDS SparseVector high-part underflow".to_owned())
            })?;
            let low_part = low.get(i_u64).unwrap_or(0);
            let shifted = high_part.checked_shl(width).unwrap_or(u64::MAX);
            values.push(shifted.saturating_add(low_part));
        }
        Ok(Self { len, values })
    }
}

/// Slices a contiguous byte buffer by `offsets` (`index.select(i)..index.select(i+1)`).
fn slice_by_offsets(data: &[u8], offsets: &[u64]) -> Result<Vec<Vec<u8>>, CoreError> {
    if u64::try_from(offsets.len()).unwrap_or(u64::MAX) > MAX_SDS_STRINGS {
        return Err(CoreError::Codec(format!(
            "SDS StringArray count {} exceeds bound {MAX_SDS_STRINGS}",
            offsets.len()
        )));
    }
    let mut out = Vec::with_capacity(offsets.len());
    for (i, &start_u64) in offsets.iter().enumerate() {
        let end_u64 = offsets
            .get(i.saturating_add(1))
            .copied()
            .unwrap_or_else(|| u64::try_from(data.len()).unwrap_or(u64::MAX));
        let start = usize::try_from(start_u64).map_err(|_| CoreError::IntegerOverflow {
            context: "SDS string start",
        })?;
        let end = usize::try_from(end_u64).map_err(|_| CoreError::IntegerOverflow {
            context: "SDS string end",
        })?;
        let slice = data.get(start..end).ok_or_else(|| {
            CoreError::Codec(format!(
                "SDS StringArray slice {start}..{end} out of bounds (len={})",
                data.len()
            ))
        })?;
        out.push(slice.to_vec());
    }
    Ok(out)
}

/// Bounded streaming Zstd decompression checking exact expected length (if provided).
pub(crate) fn decompress_zstd_sds(
    compressed: &[u8],
    expected_len: Option<u64>,
    context: &str,
) -> Result<Vec<u8>, CoreError> {
    let cap = expected_len
        .map_or(MAX_GBZ_DECOMPRESSED_BYTES, |n| {
            n.min(MAX_GBZ_DECOMPRESSED_BYTES)
        })
        .saturating_add(1);
    if expected_len.is_some_and(|n| n > MAX_GBZ_DECOMPRESSED_BYTES) {
        return Err(CoreError::Codec(format!(
            "{context} expected decompressed length exceeds bound {MAX_GBZ_DECOMPRESSED_BYTES}"
        )));
    }
    let dec = zstd::stream::Decoder::new(compressed)
        .map_err(|e| CoreError::Codec(format!("init Zstd decoder for {context}: {e}")))?;
    let mut out = Vec::new();
    dec.take(cap)
        .read_to_end(&mut out)
        .map_err(|e| CoreError::Codec(format!("decompress {context}: {e}")))?;
    if u64::try_from(out.len()).unwrap_or(u64::MAX) > MAX_GBZ_DECOMPRESSED_BYTES {
        return Err(CoreError::Codec(format!(
            "{context} decompressed size exceeds bound {MAX_GBZ_DECOMPRESSED_BYTES}"
        )));
    }
    if let Some(exp) = expected_len
        && u64::try_from(out.len()).unwrap_or(u64::MAX) != exp
    {
        return Err(CoreError::Codec(format!(
            "{context} decompressed size {} != expected {exp}",
            out.len()
        )));
    }
    Ok(out)
}

/// Decodes a Simple-SDS `StringArray` (`index`, `alphabet`, `strings`).
pub(crate) fn decode_string_array(cur: &mut SdsCursor<'_>) -> Result<Vec<Vec<u8>>, CoreError> {
    let index = SparseVector::decode(cur)?;
    let alphabet = cur.read_byte_vec(256)?;
    let strings = IntVector::decode(cur)?;
    let total = usize::try_from(strings.len).map_err(|_| CoreError::IntegerOverflow {
        context: "SDS StringArray bytes",
    })?;
    if strings.len > MAX_GBZ_DECOMPRESSED_BYTES {
        return Err(CoreError::Codec(format!(
            "SDS StringArray byte length {} exceeds bound",
            strings.len
        )));
    }
    let mut bytes = Vec::with_capacity(total);
    for i in 0..strings.len {
        let code = strings.get(i).unwrap_or(0);
        let sym = usize::try_from(code)
            .ok()
            .and_then(|k| alphabet.get(k))
            .copied()
            .ok_or_else(|| {
                CoreError::Codec(format!(
                    "SDS StringArray symbol {code} out of alphabet bounds ({})",
                    alphabet.len()
                ))
            })?;
        bytes.push(sym);
    }
    slice_by_offsets(&bytes, &index.values)
}

/// Decodes a `GBWTGraph` v4 `CompressedStringArray` (`index`, `length`, Zstd `data`).
pub(crate) fn decode_compressed_string_array(
    cur: &mut SdsCursor<'_>,
) -> Result<Vec<Vec<u8>>, CoreError> {
    let index = SparseVector::decode(cur)?;
    let length = cur.read_u64()?;
    let compressed = cur.read_byte_vec(MAX_GBZ_DECOMPRESSED_BYTES)?;
    let bytes = if length == 0 && compressed.is_empty() {
        Vec::new()
    } else {
        decompress_zstd_sds(&compressed, Some(length), "GBWTGraph CompressedStringArray")?
    };
    slice_by_offsets(&bytes, &index.values)
}

/// Decodes a `GBWTGraph` v5 `DeduplicatedStringArray`.
pub(crate) fn decode_dedup_string_array(
    cur: &mut SdsCursor<'_>,
) -> Result<Vec<Vec<u8>>, CoreError> {
    let _total_length = cur.read_u64()?;
    let _linearized_length = cur.read_u64()?;
    let data_array_length = cur.read_u64()?;
    let _flags = cur.read_u64()?;
    let offsets = IntVector::decode(cur)?;
    let lengths = IntVector::decode(cur)?;
    let compressed = cur.read_byte_vec(MAX_GBZ_DECOMPRESSED_BYTES)?;
    let n = lengths.len;
    if offsets.len != n.saturating_add(1) {
        return Err(CoreError::Codec(format!(
            "SDS DeduplicatedStringArray offsets len {} != lengths len {} + 1",
            offsets.len, n
        )));
    }
    if n > MAX_SDS_STRINGS {
        return Err(CoreError::Codec(format!(
            "SDS DeduplicatedStringArray string count {n} exceeds bound {MAX_SDS_STRINGS}"
        )));
    }
    let data = if data_array_length == 0 && compressed.is_empty() {
        Vec::new()
    } else {
        decompress_zstd_sds(
            &compressed,
            Some(data_array_length),
            "GBWTGraph DeduplicatedStringArray",
        )?
    };
    let count = usize::try_from(n).unwrap_or(0);
    let mut out = Vec::with_capacity(count.min(65_536));
    let mut total_copied = 0_u64;
    for i in 0..n {
        let off = offsets.get(i).unwrap_or(0);
        let len = lengths.get(i).unwrap_or(0);
        total_copied = total_copied
            .checked_add(len)
            .ok_or(CoreError::IntegerOverflow {
                context: "SDS dedup total copied bytes",
            })?;
        if total_copied > MAX_GBZ_DECOMPRESSED_BYTES {
            return Err(CoreError::Codec(format!(
                "SDS DeduplicatedStringArray cumulative output ({total_copied} bytes) exceeds safety bound {MAX_GBZ_DECOMPRESSED_BYTES}"
            )));
        }
        let start = usize::try_from(off).map_err(|_| CoreError::IntegerOverflow {
            context: "SDS dedup start",
        })?;
        let end = off
            .checked_add(len)
            .and_then(|e| usize::try_from(e).ok())
            .ok_or(CoreError::IntegerOverflow {
                context: "SDS dedup end",
            })?;
        let slice = data.get(start..end).ok_or_else(|| {
            CoreError::Codec(format!(
                "SDS DeduplicatedStringArray slice {start}..{end} out of bounds (len={})",
                data.len()
            ))
        })?;
        out.push(slice.to_vec());
    }
    Ok(out)
}

/// Decodes a Simple-SDS `Dictionary` (`StringArray` + `sorted_ids` `IntVector`), returning strings
/// indexed by their integer ID `0..n`.
pub(crate) fn decode_dictionary(cur: &mut SdsCursor<'_>) -> Result<Vec<String>, CoreError> {
    let raw = decode_string_array(cur)?;
    let _sorted_ids = IntVector::decode(cur)?;
    raw.into_iter()
        .map(|b| {
            String::from_utf8(b)
                .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in SDS Dictionary: {e}")))
        })
        .collect()
}

/// Decodes GBWT / GBZ `Tags` (alternating key/value `StringArray`).
pub(crate) fn decode_tags(cur: &mut SdsCursor<'_>) -> Result<Vec<(String, String)>, CoreError> {
    let items = decode_string_array(cur)?;
    if !items.len().is_multiple_of(2) {
        return Err(CoreError::Codec(format!(
            "GBZ Tags string array has odd length {}",
            items.len()
        )));
    }
    let mut tags = Vec::with_capacity(items.len() / 2);
    for [k, v] in items.as_chunks::<2>().0 {
        let key = String::from_utf8(k.clone())
            .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in GBZ tag key: {e}")))?;
        let val = String::from_utf8(v.clone())
            .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in GBZ tag value: {e}")))?;
        tags.push((key, val));
    }
    Ok(tags)
}

/// Decodes a GBWT little-endian 7-bit varint byte code from `slice` at `*pos`.
pub(crate) fn read_gbwt_bytecode(slice: &[u8], pos: &mut usize) -> Result<u64, CoreError> {
    let mut value = 0_u64;
    let mut shift = 0_u32;
    loop {
        let byte = *slice.get(*pos).ok_or(CoreError::WireEof {
            needed: 1,
            remaining: 0,
        })?;
        *pos = pos.saturating_add(1);
        value |= u64::from(byte & 0x7F)
            .checked_shl(shift)
            .ok_or(CoreError::IntegerOverflow {
                context: "GBWT bytecode",
            })?;
        if (byte & 0x80) == 0 {
            return Ok(value);
        }
        shift = shift.saturating_add(7);
        if shift >= 64 {
            return Err(CoreError::Codec("GBWT bytecode exceeds 64 bits".to_owned()));
        }
    }
}
