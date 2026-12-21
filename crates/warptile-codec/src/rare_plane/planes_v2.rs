//! Attribute plane views, Frame-of-Reference chunk key delta coding, and byte estimation for
//! columnar multi-site `RareMiniBlock` v2.

use smallvec::SmallVec;
use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use super::{
    MAX_RARE_MINIBLOCK_BYTES, RareSiteEntry, bit_bytes, get_bit, get_nibble, nibble_bytes,
    padding_is_zero_bits,
};
use crate::wire_ext::{codec_err, read_varint_u32, varint_len_u64};

pub(super) const CHECKPOINT_STRIDE: usize = 32;
pub(super) const CHECKPOINT_BYTES: usize = 10;
pub(super) const HEADER_BYTES: usize = 9;
pub(super) const RAW_U16_K_LIMIT: usize = 16;
const KEY_MODE_VARINT: u8 = 0xFF;

#[derive(Clone, Copy)]
pub(super) enum BitPlaneView<'a> {
    AllFalse,
    AllTrue,
    Packed(&'a [u8]),
}

impl BitPlaneView<'_> {
    pub(super) fn extract(self, bit_off: usize, k: usize) -> SmallVec<[u8; 4]> {
        let out_bytes = bit_bytes(k);
        match self {
            Self::AllFalse => SmallVec::from_elem(0, out_bytes),
            Self::AllTrue => {
                let mut out = SmallVec::from_elem(0xFF_u8, out_bytes);
                let rem = k % 8;
                if rem != 0
                    && let Some(last) = out.last_mut()
                {
                    *last &= (1_u8 << rem) - 1;
                }
                out
            }
            Self::Packed(src) => {
                let mut out = SmallVec::with_capacity(out_bytes);
                let byte_off = bit_off / 8;
                let shift = bit_off % 8;
                for idx in 0..out_bytes {
                    let b = if shift == 0 {
                        src.get(byte_off + idx).copied().unwrap_or(0)
                    } else {
                        let lo = src.get(byte_off + idx).copied().unwrap_or(0) >> shift;
                        let hi = src.get(byte_off + idx + 1).copied().unwrap_or(0) << (8 - shift);
                        lo | hi
                    };
                    out.push(b);
                }
                let rem = k % 8;
                if rem != 0
                    && let Some(last) = out.last_mut()
                {
                    *last &= (1_u8 << rem) - 1;
                }
                out
            }
        }
    }
}

#[derive(Clone, Copy)]
pub(super) enum GqPlaneView<'a> {
    Packed(&'a [u8]),
    Const(u8),
}

impl GqPlaneView<'_> {
    pub(super) fn extract(self, nib_off: usize, k: usize) -> SmallVec<[u8; 4]> {
        let out_bytes = nibble_bytes(k);
        match self {
            Self::Const(nib) => {
                let pair = (nib & 0x0F) | ((nib & 0x0F) << 4);
                let mut out = SmallVec::from_elem(pair, out_bytes);
                if k % 2 == 1
                    && let Some(last) = out.last_mut()
                {
                    *last &= 0x0F;
                }
                out
            }
            Self::Packed(src) => {
                let mut out = SmallVec::with_capacity(out_bytes);
                let byte_off = nib_off / 2;
                let odd = nib_off % 2 == 1;
                for idx in 0..out_bytes {
                    let b = if odd {
                        let lo = src.get(byte_off + idx).copied().unwrap_or(0) >> 4;
                        let hi = src.get(byte_off + idx + 1).copied().unwrap_or(0) << 4;
                        lo | hi
                    } else {
                        src.get(byte_off + idx).copied().unwrap_or(0)
                    };
                    out.push(b);
                }
                if k % 2 == 1
                    && let Some(last) = out.last_mut()
                {
                    *last &= 0x0F;
                }
                out
            }
        }
    }
}

/// Incremental upper-bound byte estimator for [`super::RarePlaneCodec::pack_miniblocks`].
#[derive(Default)]
pub(super) struct PackEstimator {
    sites: usize,
    carriers: usize,
    meta_upper: usize,
    carrier_bytes: usize,
}

impl PackEstimator {
    pub(super) fn can_accept_and_add(
        &mut self,
        entry: &RareSiteEntry,
        prev_key: Option<u32>,
    ) -> bool {
        let k = entry.carrier_count();
        let new_sites = self.sites + 1;
        let new_carriers = self.carriers + k;
        if new_sites > usize::from(u16::MAX) || new_carriers > usize::from(u16::MAX) {
            return false;
        }
        let in_chunk = self.sites % CHECKPOINT_STRIDE;
        let key_cost = if in_chunk == 0 {
            0
        } else {
            let gap = entry
                .site_key()
                .saturating_sub(prev_key.unwrap_or(0))
                .max(1);
            varint_len_u64(u64::from(gap - 1)) + usize::from(in_chunk == 1)
        };
        let k_cost = match k {
            0..=2 => 0,
            3..=15 => 1,
            _ => varint_len_u64(u64::try_from(k - RAW_U16_K_LIMIT).unwrap_or(0)),
        };
        let c_cost = carrier_encoded_len(entry.carriers());
        let new_meta = self.meta_upper + key_cost + k_cost;
        let new_c_bytes = self.carrier_bytes + c_cost;
        let upper = HEADER_BYTES
            + new_sites.div_ceil(CHECKPOINT_STRIDE) * CHECKPOINT_BYTES
            + new_sites.div_ceil(4)
            + new_meta
            + new_c_bytes
            + 3 * bit_bytes(new_carriers)
            + nibble_bytes(new_carriers);
        if self.sites > 0 && upper >= MAX_RARE_MINIBLOCK_BYTES {
            return false;
        }
        self.sites = new_sites;
        self.carriers = new_carriers;
        self.meta_upper = new_meta;
        self.carrier_bytes = new_c_bytes;
        true
    }
}

fn carrier_encoded_len(carriers: &[u16]) -> usize {
    if carriers.len() < RAW_U16_K_LIMIT {
        carriers.len() * 2
    } else {
        let mut prev: Option<u16> = None;
        let mut sum = 0_usize;
        for &v in carriers {
            let gap = prev.map_or(v, |p| v.saturating_sub(p));
            sum += varint_len_u64(u64::from(gap));
            prev = Some(v);
        }
        sum
    }
}

pub(super) fn encode_chunk_keys(
    entries: &[RareSiteEntry],
    meta: &mut WireWriter,
) -> Result<(), CoreError> {
    if entries.len() <= 1 {
        return Ok(());
    }
    let first = entries.first().map_or(0, RareSiteEntry::site_key);
    let mut prev = first;
    let mut gaps = SmallVec::<[u32; 32]>::with_capacity(entries.len() - 1);
    let mut min_gap = u32::MAX;
    let mut max_gap = 0_u32;
    let mut varint_bytes = 1_usize;
    for e in entries.iter().skip(1) {
        if e.site_key() <= prev {
            return Err(codec_err("rare mini-block keys must strictly increase"));
        }
        let gap = e.site_key() - prev;
        prev = e.site_key();
        min_gap = min_gap.min(gap);
        max_gap = max_gap.max(gap);
        varint_bytes += varint_len_u64(u64::from(gap - 1));
        gaps.push(gap);
    }
    let max_res = max_gap - min_gap;
    let bw = if max_res == 0 {
        0_u8
    } else {
        u8::try_from(32 - max_res.leading_zeros()).unwrap_or(32)
    };
    let for_bytes =
        1 + varint_len_u64(u64::from(min_gap - 1)) + (gaps.len() * usize::from(bw)).div_ceil(8);

    if for_bytes <= varint_bytes {
        meta.write_u8(bw);
        meta.write_varint_u64(u64::from(min_gap - 1));
        if bw > 0 {
            let mut bit_buf = 0_u64;
            let mut bit_cnt = 0_u32;
            for &g in &gaps {
                bit_buf |= u64::from(g - min_gap) << bit_cnt;
                bit_cnt += u32::from(bw);
                while bit_cnt >= 8 {
                    meta.write_u8(u8::try_from(bit_buf & 0xFF).unwrap_or(0));
                    bit_buf >>= 8;
                    bit_cnt -= 8;
                }
            }
            if bit_cnt > 0 {
                meta.write_u8(u8::try_from(bit_buf & 0xFF).unwrap_or(0));
            }
        }
    } else {
        meta.write_u8(KEY_MODE_VARINT);
        for &g in &gaps {
            meta.write_varint_u64(u64::from(g - 1));
        }
    }
    Ok(())
}

pub(super) fn decode_chunk_keys(
    first_key: u32,
    chunk_sites: usize,
    meta_cur: &mut WireCursor<'_>,
) -> Result<SmallVec<[u32; 32]>, CoreError> {
    let mut keys = SmallVec::<[u32; 32]>::with_capacity(chunk_sites);
    keys.push(first_key);
    if chunk_sites <= 1 {
        return Ok(keys);
    }
    let deltas = chunk_sites - 1;
    let mode_bw = meta_cur.read_u8()?;
    let mut cur_key = first_key;
    if mode_bw <= 32 {
        let min_gap = read_varint_u32(meta_cur, "rare key min_gap")?
            .checked_add(1)
            .ok_or_else(|| codec_err("rare key min_gap overflow"))?;
        if mode_bw == 0 {
            for _ in 0..deltas {
                cur_key = cur_key
                    .checked_add(min_gap)
                    .ok_or_else(|| codec_err("rare site_key overflow"))?;
                keys.push(cur_key);
            }
        } else {
            let byte_len = (deltas * usize::from(mode_bw)).div_ceil(8);
            let raw = meta_cur.read_slice(byte_len)?;
            let mask = if mode_bw == 32 {
                u64::from(u32::MAX)
            } else {
                (1_u64 << mode_bw) - 1
            };
            let mut bit_buf = 0_u64;
            let mut bit_cnt = 0_u32;
            let mut iter = raw.iter();
            for _ in 0..deltas {
                while bit_cnt < u32::from(mode_bw) {
                    let b = iter.next().copied().unwrap_or(0);
                    bit_buf |= u64::from(b) << bit_cnt;
                    bit_cnt += 8;
                }
                let res = u32::try_from(bit_buf & mask).unwrap_or(0);
                bit_buf >>= u32::from(mode_bw);
                bit_cnt -= u32::from(mode_bw);
                let gap = min_gap
                    .checked_add(res)
                    .ok_or_else(|| codec_err("rare key gap overflow"))?;
                cur_key = cur_key
                    .checked_add(gap)
                    .ok_or_else(|| codec_err("rare site_key overflow"))?;
                keys.push(cur_key);
            }
            if bit_buf != 0 {
                return Err(codec_err("non-zero padding bits in rare key deltas"));
            }
        }
    } else if mode_bw == KEY_MODE_VARINT {
        for _ in 0..deltas {
            let gap = read_varint_u32(meta_cur, "rare key gap")?
                .checked_add(1)
                .ok_or_else(|| codec_err("rare key gap overflow"))?;
            cur_key = cur_key
                .checked_add(gap)
                .ok_or_else(|| codec_err("rare site_key overflow"))?;
            keys.push(cur_key);
        }
    } else {
        return Err(codec_err("invalid rare key delta mode"));
    }
    Ok(keys)
}

pub(super) fn pack_bitplane(
    entries: &[RareSiteEntry],
    total_carriers: usize,
    select: impl Fn(&RareSiteEntry) -> &[u8],
) -> (u8, Vec<u8>) {
    let mut packed = vec![0_u8; bit_bytes(total_carriers)];
    let mut any_true = false;
    let mut any_false = false;
    let mut g = 0_usize;
    for entry in entries {
        let plane = select(entry);
        for rank in 0..entry.carrier_count() {
            if get_bit(plane, rank) {
                any_true = true;
                if let Some(byte) = packed.get_mut(g / 8) {
                    *byte |= 1_u8 << (g % 8);
                }
            } else {
                any_false = true;
            }
            g += 1;
        }
    }
    if !any_true {
        (0, Vec::new())
    } else if !any_false {
        (1, Vec::new())
    } else {
        (2, packed)
    }
}

pub(super) fn pack_gq_plane(entries: &[RareSiteEntry], total_carriers: usize) -> (u8, Vec<u8>) {
    let mut packed = vec![0_u8; nibble_bytes(total_carriers)];
    let mut first_nib: Option<u8> = None;
    let mut all_same = true;
    let mut g = 0_usize;
    for entry in entries {
        for rank in 0..entry.carrier_count() {
            let nib = get_nibble(&entry.gq_nibbles, rank);
            match first_nib {
                None => first_nib = Some(nib),
                Some(f) if f != nib => all_same = false,
                Some(_) => {}
            }
            if let Some(byte) = packed.get_mut(g / 2) {
                *byte |= (nib & 0x0F) << ((g % 2) * 4);
            }
            g += 1;
        }
    }
    if all_same && total_carriers >= 3 {
        (1, vec![first_nib.unwrap_or(0)])
    } else {
        (0, packed)
    }
}

pub(super) fn read_bitplane<'a>(
    cur: &mut WireCursor<'a>,
    mode: u8,
    total_carriers: usize,
) -> Result<BitPlaneView<'a>, CoreError> {
    match mode {
        0 => Ok(BitPlaneView::AllFalse),
        1 => Ok(BitPlaneView::AllTrue),
        2 => {
            let raw = cur.read_slice(bit_bytes(total_carriers))?;
            if !padding_is_zero_bits(raw, total_carriers) {
                return Err(codec_err("non-zero padding bits in rare bitplane"));
            }
            Ok(BitPlaneView::Packed(raw))
        }
        _ => Err(codec_err("invalid rare bitplane mode")),
    }
}
