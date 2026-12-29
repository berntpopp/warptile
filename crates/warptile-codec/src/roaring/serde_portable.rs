//! Exact Portable Roaring Format v1 serializer and deserializer (bit-for-bit compatible with
//! `CRoaring`, Java `RoaringBitmap`, Go roaring, and existing v0.2–v0.4 `.wtl` stores).

use super::RoaringBitmap;
use super::container::{BITMAP_BYTES, BITMAP_WORDS, Container, MAX_ARRAY_CARD, words_popcnt};

/// Portable Roaring cookie for bitmaps with zero run containers.
const SERIAL_COOKIE_NO_RUN: u32 = 12_346;
/// Portable Roaring cookie (low 16 bits) for bitmaps containing at least one run container.
const SERIAL_COOKIE_RUN: u32 = 12_347;
/// Per the Roaring Portable Spec, when `SERIAL_COOKIE_RUN` is used and container count `< 4`,
/// the 32-bit offset table is omitted.
const NO_OFFSET_THRESHOLD: usize = 4;

#[inline]
fn read_u16_le(bytes: &[u8], off: usize) -> Option<u16> {
    let slice = bytes.get(off..off.checked_add(2)?)?;
    Some(u16::from_le_bytes(slice.try_into().ok()?))
}

#[inline]
fn read_u32_le(bytes: &[u8], off: usize) -> Option<u32> {
    let slice = bytes.get(off..off.checked_add(4)?)?;
    Some(u32::from_le_bytes(slice.try_into().ok()?))
}

fn container_wire_len(c: &Container) -> usize {
    match c {
        Container::Array(v) => v.len().saturating_mul(2),
        Container::Bitmap { .. } => BITMAP_BYTES,
        Container::Run(runs) => 2_usize.saturating_add(runs.len().saturating_mul(4)),
    }
}

fn header_len(count: usize, has_run: bool) -> usize {
    if count == 0 {
        return 8;
    }
    if has_run {
        let base = 4_usize
            .saturating_add(count.div_ceil(8))
            .saturating_add(count.saturating_mul(4));
        if count >= NO_OFFSET_THRESHOLD {
            base.saturating_add(count.saturating_mul(4))
        } else {
            base
        }
    } else {
        8_usize.saturating_add(count.saturating_mul(8))
    }
}

#[must_use]
pub(crate) fn serialized_size(bitmap: &RoaringBitmap) -> usize {
    let count = bitmap.containers.len();
    if count == 0 {
        return 8;
    }
    let has_run = bitmap
        .containers
        .iter()
        .any(|(_, c)| matches!(c, Container::Run(_)));
    let payload: usize = bitmap
        .containers
        .iter()
        .map(|(_, c)| container_wire_len(c))
        .sum();
    header_len(count, has_run).saturating_add(payload)
}

#[must_use]
pub(crate) fn serialize(bitmap: &RoaringBitmap) -> Vec<u8> {
    let count = bitmap.containers.len();
    if count == 0 {
        let mut out = Vec::with_capacity(8);
        out.extend_from_slice(&SERIAL_COOKIE_NO_RUN.to_le_bytes());
        out.extend_from_slice(&0_u32.to_le_bytes());
        return out;
    }
    let has_run = bitmap
        .containers
        .iter()
        .any(|(_, c)| matches!(c, Container::Run(_)));
    let total = serialized_size(bitmap);
    let mut out = Vec::with_capacity(total);
    let count_u32 = u32::try_from(count).unwrap_or(u32::MAX);

    if has_run {
        let cookie = SERIAL_COOKIE_RUN | (count_u32.saturating_sub(1) << 16);
        out.extend_from_slice(&cookie.to_le_bytes());
        let mut run_bitset = vec![0_u8; count.div_ceil(8)];
        for (idx, (_, c)) in bitmap.containers.iter().enumerate() {
            if matches!(c, Container::Run(_))
                && let Some(byte) = run_bitset.get_mut(idx >> 3)
            {
                *byte |= 1_u8 << (idx & 7);
            }
        }
        out.extend_from_slice(&run_bitset);
    } else {
        out.extend_from_slice(&SERIAL_COOKIE_NO_RUN.to_le_bytes());
        out.extend_from_slice(&count_u32.to_le_bytes());
    }

    // Descriptive header: (key: u16, cardinality_minus_1: u16) per container.
    for &(key, ref c) in &bitmap.containers {
        let card_m1 = u16::try_from(c.cardinality().saturating_sub(1)).unwrap_or(u16::MAX);
        out.extend_from_slice(&key.to_le_bytes());
        out.extend_from_slice(&card_m1.to_le_bytes());
    }

    // Offset header (always for NO_RUN; only when count >= 4 for RUN).
    if !has_run || count >= NO_OFFSET_THRESHOLD {
        let mut off = u32::try_from(header_len(count, has_run)).unwrap_or(u32::MAX);
        for (_, c) in &bitmap.containers {
            out.extend_from_slice(&off.to_le_bytes());
            off = off.saturating_add(u32::try_from(container_wire_len(c)).unwrap_or(u32::MAX));
        }
    }

    // Container payloads.
    for (_, c) in &bitmap.containers {
        match c {
            Container::Array(v) => {
                for &x in v {
                    out.extend_from_slice(&x.to_le_bytes());
                }
            }
            Container::Bitmap { words, .. } => {
                for &w in words.as_ref() {
                    out.extend_from_slice(&w.to_le_bytes());
                }
            }
            Container::Run(runs) => {
                let n = u16::try_from(runs.len()).unwrap_or(u16::MAX);
                out.extend_from_slice(&n.to_le_bytes());
                for &(s, lm1) in runs {
                    out.extend_from_slice(&s.to_le_bytes());
                    out.extend_from_slice(&lm1.to_le_bytes());
                }
            }
        }
    }
    out
}

#[must_use]
pub(crate) fn try_deserialize(bytes: &[u8]) -> Option<RoaringBitmap> {
    let cookie = read_u32_le(bytes, 0)?;
    let (count, has_run, run_bitset_start, desc_start) = if cookie == SERIAL_COOKIE_NO_RUN {
        let size = usize::try_from(read_u32_le(bytes, 4)?).ok()?;
        if size == 0 {
            return Some(RoaringBitmap::new());
        }
        (size, false, 0_usize, 8_usize)
    } else if (cookie & 0xFFFF) == SERIAL_COOKIE_RUN {
        let size = usize::try_from((cookie >> 16) + 1).ok()?;
        let bitset_len = size.div_ceil(8);
        let desc = 4_usize.checked_add(bitset_len)?;
        (size, true, 4_usize, desc)
    } else {
        return None;
    };

    if count > 65_536 {
        return None;
    }
    let desc_bytes_len = count.checked_mul(4)?;
    let desc_end = desc_start.checked_add(desc_bytes_len)?;
    if desc_end > bytes.len() {
        return None;
    }

    let mut keys_cards: Vec<(u16, u32)> = Vec::with_capacity(count);
    let mut prev_key: Option<u16> = None;
    for i in 0..count {
        let off = desc_start + i * 4;
        let key = read_u16_le(bytes, off)?;
        let card_m1 = read_u16_le(bytes, off + 2)?;
        if prev_key.is_some_and(|p| key <= p) {
            return None;
        }
        prev_key = Some(key);
        keys_cards.push((key, u32::from(card_m1) + 1));
    }

    let has_offsets = !has_run || count >= NO_OFFSET_THRESHOLD;
    let payload_start = if has_offsets {
        desc_end.checked_add(count.checked_mul(4)?)?
    } else {
        desc_end
    };
    if payload_start > bytes.len() {
        return None;
    }

    let mut containers = Vec::with_capacity(count);
    let mut cursor = payload_start;
    for (i, &(key, card)) in keys_cards.iter().enumerate() {
        if has_offsets {
            let expected_off = usize::try_from(read_u32_le(bytes, desc_end + i * 4)?).ok()?;
            if expected_off != cursor {
                return None;
            }
        }
        let is_run = has_run
            && bytes
                .get(run_bitset_start + (i >> 3))
                .is_some_and(|&b| (b >> (i & 7)) & 1 != 0);
        let (container, consumed) = if is_run {
            parse_run_container(bytes.get(cursor..)?, card)?
        } else if usize::try_from(card).ok()? <= MAX_ARRAY_CARD {
            parse_array_container(bytes.get(cursor..)?, card)?
        } else {
            parse_bitmap_container(bytes.get(cursor..)?, card)?
        };
        cursor = cursor.checked_add(consumed)?;
        containers.push((key, container));
    }
    Some(RoaringBitmap { containers })
}

fn parse_array_container(slice: &[u8], card: u32) -> Option<(Container, usize)> {
    let n = usize::try_from(card).ok()?;
    let byte_len = n.checked_mul(2)?;
    let body = slice.get(..byte_len)?;
    let mut vals = Vec::with_capacity(n);
    let mut prev: Option<u16> = None;
    for chunk in body.as_chunks::<2>().0 {
        let v = u16::from_le_bytes(*chunk);
        if prev.is_some_and(|p| v <= p) {
            return None;
        }
        prev = Some(v);
        vals.push(v);
    }
    Some((Container::Array(vals), byte_len))
}

fn parse_bitmap_container(slice: &[u8], card: u32) -> Option<(Container, usize)> {
    let body = slice.get(..BITMAP_BYTES)?;
    let mut words = Box::new([0_u64; BITMAP_WORDS]);
    for (dst, chunk) in words.iter_mut().zip(body.as_chunks::<8>().0) {
        *dst = u64::from_le_bytes(*chunk);
    }
    if words_popcnt(&words) != card {
        return None;
    }
    Some((
        Container::Bitmap {
            words,
            cardinality: card,
        },
        BITMAP_BYTES,
    ))
}

fn parse_run_container(slice: &[u8], card: u32) -> Option<(Container, usize)> {
    let num_runs = usize::from(read_u16_le(slice, 0)?);
    if num_runs == 0 {
        return None;
    }
    let byte_len = 2_usize.checked_add(num_runs.checked_mul(4)?)?;
    let run_bytes = slice.get(2..byte_len)?;
    let mut runs = Vec::with_capacity(num_runs);
    let mut total = 0_u32;
    let mut prev_end: Option<u32> = None;
    for chunk in run_bytes.as_chunks::<4>().0 {
        let start = u16::from_le_bytes([chunk[0], chunk[1]]);
        let len_m1 = u16::from_le_bytes([chunk[2], chunk[3]]);
        let s32 = u32::from(start);
        let e32 = s32 + u32::from(len_m1);
        if e32 > u32::from(u16::MAX) {
            return None;
        }
        if prev_end.is_some_and(|pe| s32 <= pe.saturating_add(1)) {
            return None;
        }
        total = total.checked_add(u32::from(len_m1) + 1)?;
        prev_end = Some(e32);
        runs.push((start, len_m1));
    }
    if total != card {
        return None;
    }
    Some((Container::Run(runs), byte_len))
}
