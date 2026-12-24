//! Columnar multi-site `RareMiniBlock` v2 encoder, decoder, and `32`-site checkpoint seeker.

use smallvec::SmallVec;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{COMMON_PLANE_THRESHOLD, CoreError};

use super::planes_v2::{
    BitPlaneView, CHECKPOINT_BYTES, CHECKPOINT_STRIDE, GqPlaneView, HEADER_BYTES, RAW_U16_K_LIMIT,
    decode_chunk_keys, encode_chunk_keys, pack_bitplane, pack_gq_plane, read_bitplane,
};
use super::{MAX_RARE_MINIBLOCK_BYTES, RareSiteEntry, nibble_bytes};
use crate::wire_ext::{codec_err, read_u16_gaps_count, read_varint_u16, write_u16_gaps_body};

#[derive(Clone, Copy)]
struct Checkpoint {
    first_key: u32,
    meta_off: usize,
    carrier_off: usize,
    rank_base: usize,
}

struct ParsedMiniBlock<'a> {
    site_count: usize,
    total_carriers: usize,
    checkpoints: &'a [u8],
    card2: &'a [u8],
    meta: &'a [u8],
    carriers: &'a [u8],
    hom_alt: BitPlaneView<'a>,
    phased: BitPlaneView<'a>,
    pass: BitPlaneView<'a>,
    gq: GqPlaneView<'a>,
}

fn card2_code(card2: &[u8], site_idx: usize) -> u8 {
    card2
        .get(site_idx / 4)
        .map_or(0, |b| (b >> ((site_idx % 4) * 2)) & 0x03)
}

fn decode_site_k(
    card2: &[u8],
    site_idx: usize,
    meta_cur: &mut WireCursor<'_>,
) -> Result<usize, CoreError> {
    let max_rare = usize::try_from(COMMON_PLANE_THRESHOLD).unwrap_or(usize::MAX);
    match card2_code(card2, site_idx) {
        0 => Ok(1),
        1 => Ok(2),
        2 => {
            let extra = meta_cur.read_u8()?;
            if extra > 12 {
                return Err(codec_err("invalid rare medium cardinality"));
            }
            Ok(3 + usize::from(extra))
        }
        _ => {
            let extra = usize::from(read_varint_u16(meta_cur, "rare large cardinality")?);
            let k = RAW_U16_K_LIMIT.saturating_add(extra);
            if k >= max_rare {
                return Err(codec_err("rare site k_stripe >= 512"));
            }
            Ok(k)
        }
    }
}

fn decode_site_carriers(
    k: usize,
    carrier_cur: &mut WireCursor<'_>,
) -> Result<SmallVec<[u16; 4]>, CoreError> {
    let mut out = SmallVec::<[u16; 4]>::with_capacity(k);
    if k < RAW_U16_K_LIMIT {
        let mut prev: Option<u16> = None;
        for _ in 0..k {
            let id = carrier_cur.read_u16()?;
            if prev.is_some_and(|p| id <= p) {
                return Err(codec_err("rare carriers must strictly increase"));
            }
            prev = Some(id);
            out.push(id);
        }
    } else {
        read_u16_gaps_count(carrier_cur, k, |id| out.push(id))?;
    }
    Ok(out)
}

fn skip_site_carriers(k: usize, carrier_cur: &mut WireCursor<'_>) -> Result<(), CoreError> {
    if k < RAW_U16_K_LIMIT {
        let _ = carrier_cur.read_slice(k * 2)?;
        Ok(())
    } else {
        read_u16_gaps_count(carrier_cur, k, |_| {})
    }
}

struct EncodedStreams {
    checkpoints: WireWriter,
    card2: Vec<u8>,
    meta: WireWriter,
    carriers: WireWriter,
}

fn encode_chunks(entries: &[RareSiteEntry]) -> Result<EncodedStreams, CoreError> {
    let num_chunks = entries.len().div_ceil(CHECKPOINT_STRIDE);
    let mut checkpoints = WireWriter::with_capacity(num_chunks * CHECKPOINT_BYTES);
    let mut card2 = vec![0_u8; entries.len().div_ceil(4)];
    let mut meta = WireWriter::new();
    let mut carriers = WireWriter::new();
    let mut rank_acc = 0_usize;

    for chunk_idx in 0..num_chunks {
        let start = chunk_idx * CHECKPOINT_STRIDE;
        let end = (start + CHECKPOINT_STRIDE).min(entries.len());
        let Some(chunk) = entries.get(start..end) else {
            break;
        };
        let first_key = chunk.first().map_or(0, RareSiteEntry::site_key);
        let meta_off = u16::try_from(meta.len())
            .map_err(|_| codec_err("rare mini-block metadata exceeds 64 KiB"))?;
        let carrier_off = u16::try_from(carriers.len())
            .map_err(|_| codec_err("rare mini-block carriers exceed 64 KiB"))?;
        let rank_base =
            u16::try_from(rank_acc).map_err(|_| codec_err("rare mini-block rank exceeds 64K"))?;
        checkpoints.write_u32(first_key);
        checkpoints.write_u16(meta_off);
        checkpoints.write_u16(carrier_off);
        checkpoints.write_u16(rank_base);

        encode_chunk_keys(chunk, &mut meta)?;

        for (offset_in_chunk, entry) in chunk.iter().enumerate() {
            let site_idx = start + offset_in_chunk;
            let k = entry.carrier_count();
            let code: u8 = match k {
                1 => 0,
                2 => 1,
                3..=15 => {
                    meta.write_u8(u8::try_from(k - 3).unwrap_or(0));
                    2
                }
                _ => {
                    meta.write_varint_u64(u64::try_from(k - RAW_U16_K_LIMIT).unwrap_or(0));
                    3
                }
            };
            if let Some(byte) = card2.get_mut(site_idx / 4) {
                *byte |= code << ((site_idx % 4) * 2);
            }
            if k < RAW_U16_K_LIMIT {
                let mut prev_c: Option<u16> = None;
                for &c in entry.carriers() {
                    if prev_c.is_some_and(|p| c <= p) {
                        return Err(codec_err("u16 carrier list is not strictly increasing"));
                    }
                    prev_c = Some(c);
                    carriers.write_u16(c);
                }
            } else {
                write_u16_gaps_body(&mut carriers, entry.carriers())?;
            }
            rank_acc += k;
        }
    }

    Ok(EncodedStreams {
        checkpoints,
        card2,
        meta,
        carriers,
    })
}

pub(super) fn encode_miniblock(entries: &[RareSiteEntry]) -> Result<Vec<u8>, CoreError> {
    if entries.is_empty() {
        return Ok(vec![0, 0]);
    }
    let site_count = u16::try_from(entries.len())
        .map_err(|_| codec_err("too many entries in rare mini-block"))?;
    let max_rare = usize::try_from(COMMON_PLANE_THRESHOLD).unwrap_or(usize::MAX);

    let mut total_carriers_usize = 0_usize;
    let mut prev_key: Option<u32> = None;
    for entry in entries {
        if prev_key.is_some_and(|p| entry.site_key() <= p) {
            return Err(codec_err("rare mini-block keys must strictly increase"));
        }
        prev_key = Some(entry.site_key());
        let k = entry.carrier_count();
        if k == 0 || k >= max_rare {
            return Err(codec_err("invalid rare site carrier count"));
        }
        total_carriers_usize = total_carriers_usize.saturating_add(k);
    }
    let total_carriers = u16::try_from(total_carriers_usize)
        .map_err(|_| codec_err("too many carriers in rare mini-block"))?;

    let streams = encode_chunks(entries)?;
    let (hom_mode, hom_bytes) = pack_bitplane(entries, total_carriers_usize, |e| &e.hom_alt);
    let (phased_mode, phased_bytes) = pack_bitplane(entries, total_carriers_usize, |e| &e.phased);
    let (pass_mode, pass_bytes) = pack_bitplane(entries, total_carriers_usize, |e| &e.pass);
    let (gq_mode, gq_bytes) = pack_gq_plane(entries, total_carriers_usize);
    let attr_flags = hom_mode | (phased_mode << 2) | (pass_mode << 4) | (gq_mode << 6);

    let meta_len = u16::try_from(streams.meta.len())
        .map_err(|_| codec_err("rare mini-block metadata exceeds 32 KiB"))?;
    let carriers_len = u16::try_from(streams.carriers.len())
        .map_err(|_| codec_err("rare mini-block carriers exceed 32 KiB"))?;

    let total_len = HEADER_BYTES
        + streams.checkpoints.len()
        + streams.card2.len()
        + streams.meta.len()
        + streams.carriers.len()
        + hom_bytes.len()
        + phased_bytes.len()
        + pass_bytes.len()
        + gq_bytes.len();
    if total_len >= MAX_RARE_MINIBLOCK_BYTES {
        return Err(codec_err(format!(
            "rare mini-block of {total_len} bytes violates < {MAX_RARE_MINIBLOCK_BYTES} limit"
        )));
    }

    let mut w = WireWriter::with_capacity(total_len);
    w.write_u16(site_count);
    w.write_u16(total_carriers);
    w.write_u16(meta_len);
    w.write_u16(carriers_len);
    w.write_u8(attr_flags);
    w.write_raw(streams.checkpoints.as_slice());
    w.write_raw(&streams.card2);
    w.write_raw(streams.meta.as_slice());
    w.write_raw(streams.carriers.as_slice());
    w.write_raw(&hom_bytes);
    w.write_raw(&phased_bytes);
    w.write_raw(&pass_bytes);
    w.write_raw(&gq_bytes);
    Ok(w.into_bytes())
}

fn read_checkpoint(checkpoints: &[u8], idx: usize) -> Result<Checkpoint, CoreError> {
    let start = idx
        .checked_mul(CHECKPOINT_BYTES)
        .ok_or_else(|| codec_err("bad rare checkpoint index"))?;
    let rec = checkpoints
        .get(start..start + CHECKPOINT_BYTES)
        .ok_or_else(|| codec_err("bad rare checkpoint slice"))?;
    let mut cur = WireCursor::new(rec);
    Ok(Checkpoint {
        first_key: cur.read_u32()?,
        meta_off: usize::from(cur.read_u16()?),
        carrier_off: usize::from(cur.read_u16()?),
        rank_base: usize::from(cur.read_u16()?),
    })
}

fn parse_miniblock(bytes: &[u8]) -> Result<Option<ParsedMiniBlock<'_>>, CoreError> {
    if bytes.len() >= MAX_RARE_MINIBLOCK_BYTES {
        return Err(codec_err("rare mini-block exceeds 32 KiB"));
    }
    let mut cur = WireCursor::new(bytes);
    let site_count = usize::from(cur.read_u16()?);
    if site_count == 0 {
        if !cur.is_eof() {
            return Err(codec_err("trailing payload in empty rare mini-block"));
        }
        return Ok(None);
    }
    let total_carriers = usize::from(cur.read_u16()?);
    if total_carriers < site_count {
        return Err(codec_err("rare mini-block total_carriers < site_count"));
    }
    let meta_len = usize::from(cur.read_u16()?);
    let carriers_len = usize::from(cur.read_u16()?);
    let attr_flags = cur.read_u8()?;
    if (attr_flags >> 6) > 1 {
        return Err(codec_err("invalid rare GQ plane mode"));
    }

    let num_chunks = site_count.div_ceil(CHECKPOINT_STRIDE);
    let checkpoints = cur.read_slice(num_chunks * CHECKPOINT_BYTES)?;
    let card2 = cur.read_slice(site_count.div_ceil(4))?;
    let rem_sites = site_count % 4;
    if rem_sites != 0 && card2.last().is_some_and(|b| (*b >> (rem_sites * 2)) != 0) {
        return Err(codec_err("non-zero padding bits in rare cardinality table"));
    }
    let meta = cur.read_slice(meta_len)?;
    let carriers = cur.read_slice(carriers_len)?;

    let hom_alt = read_bitplane(&mut cur, attr_flags & 0x03, total_carriers)?;
    let phased = read_bitplane(&mut cur, (attr_flags >> 2) & 0x03, total_carriers)?;
    let pass = read_bitplane(&mut cur, (attr_flags >> 4) & 0x03, total_carriers)?;
    let gq = if (attr_flags >> 6) == 1 {
        let nib = cur.read_u8()?;
        if nib > 15 || total_carriers < 3 {
            return Err(codec_err("invalid constant rare GQ nibble"));
        }
        GqPlaneView::Const(nib)
    } else {
        let raw = cur.read_slice(nibble_bytes(total_carriers))?;
        if total_carriers % 2 == 1 && raw.last().is_some_and(|b| (*b >> 4) != 0) {
            return Err(codec_err("non-zero padding nibble in rare GQ plane"));
        }
        GqPlaneView::Packed(raw)
    };

    if !cur.is_eof() {
        return Err(codec_err("trailing bytes in rare mini-block"));
    }
    let cp0 = read_checkpoint(checkpoints, 0)?;
    if cp0.meta_off != 0 || cp0.carrier_off != 0 || cp0.rank_base != 0 {
        return Err(codec_err("first rare checkpoint offsets must be zero"));
    }

    Ok(Some(ParsedMiniBlock {
        site_count,
        total_carriers,
        checkpoints,
        card2,
        meta,
        carriers,
        hom_alt,
        phased,
        pass,
        gq,
    }))
}

impl ParsedMiniBlock<'_> {
    fn build_entry(
        &self,
        site_key: u32,
        carriers: SmallVec<[u16; 4]>,
        rank: usize,
    ) -> RareSiteEntry {
        let k = carriers.len();
        RareSiteEntry {
            site_key,
            carriers,
            hom_alt: self.hom_alt.extract(rank, k),
            phased: self.phased.extract(rank, k),
            pass: self.pass.extract(rank, k),
            gq_nibbles: self.gq.extract(rank, k),
            legacy_gq: false,
        }
    }
}

pub(super) fn decode_miniblock(bytes: &[u8]) -> Result<Vec<RareSiteEntry>, CoreError> {
    let Some(parsed) = parse_miniblock(bytes)? else {
        return Ok(Vec::new());
    };
    let num_chunks = parsed.site_count.div_ceil(CHECKPOINT_STRIDE);
    let mut entries = Vec::with_capacity(parsed.site_count);
    let mut meta_cur = WireCursor::new(parsed.meta);
    let mut carrier_cur = WireCursor::new(parsed.carriers);
    let mut rank_acc = 0_usize;
    let mut prev_last_key: Option<u32> = None;

    for chunk_idx in 0..num_chunks {
        let cp = read_checkpoint(parsed.checkpoints, chunk_idx)?;
        if cp.meta_off != meta_cur.position()
            || cp.carrier_off != carrier_cur.position()
            || cp.rank_base != rank_acc
        {
            return Err(codec_err("rare checkpoint offset mismatch"));
        }
        if prev_last_key.is_some_and(|prev| cp.first_key <= prev) {
            return Err(codec_err("rare mini-block keys must strictly increase"));
        }
        let start = chunk_idx * CHECKPOINT_STRIDE;
        let chunk_sites = (parsed.site_count - start).min(CHECKPOINT_STRIDE);
        let keys = decode_chunk_keys(cp.first_key, chunk_sites, &mut meta_cur)?;
        let mut ks = SmallVec::<[usize; 32]>::with_capacity(chunk_sites);
        for offset_in_chunk in 0..chunk_sites {
            let k = decode_site_k(parsed.card2, start + offset_in_chunk, &mut meta_cur)?;
            ks.push(k);
        }
        for (&site_key, &k) in keys.iter().zip(ks.iter()) {
            if rank_acc.saturating_add(k) > parsed.total_carriers {
                return Err(codec_err("rare carrier count exceeds header total"));
            }
            let site_carriers = decode_site_carriers(k, &mut carrier_cur)?;
            entries.push(parsed.build_entry(site_key, site_carriers, rank_acc));
            rank_acc += k;
            prev_last_key = Some(site_key);
        }
    }

    if !meta_cur.is_eof() || !carrier_cur.is_eof() || rank_acc != parsed.total_carriers {
        return Err(codec_err("rare mini-block stream length mismatch"));
    }
    Ok(entries)
}

pub(super) fn lookup_in_miniblock(
    bytes: &[u8],
    target_key: u32,
) -> Result<Option<RareSiteEntry>, CoreError> {
    let Some(parsed) = parse_miniblock(bytes)? else {
        return Ok(None);
    };
    let num_chunks = parsed.site_count.div_ceil(CHECKPOINT_STRIDE);
    let cp0 = read_checkpoint(parsed.checkpoints, 0)?;
    if target_key < cp0.first_key {
        return Ok(None);
    }

    let (mut lo, mut hi) = (0_usize, num_chunks);
    while lo + 1 < hi {
        let mid = lo + (hi - lo) / 2;
        let cp = read_checkpoint(parsed.checkpoints, mid)?;
        if cp.first_key <= target_key {
            lo = mid;
        } else {
            hi = mid;
        }
    }

    let cp = read_checkpoint(parsed.checkpoints, lo)?;
    let (meta_end, carrier_end, rank_end) = if lo + 1 < num_chunks {
        let next = read_checkpoint(parsed.checkpoints, lo + 1)?;
        if next.first_key <= cp.first_key {
            return Err(codec_err("non-increasing rare checkpoints"));
        }
        (next.meta_off, next.carrier_off, next.rank_base)
    } else {
        (
            parsed.meta.len(),
            parsed.carriers.len(),
            parsed.total_carriers,
        )
    };

    let meta_slice = parsed
        .meta
        .get(cp.meta_off..meta_end)
        .ok_or_else(|| codec_err("rare checkpoint meta range out of bounds"))?;
    let carrier_slice = parsed
        .carriers
        .get(cp.carrier_off..carrier_end)
        .ok_or_else(|| codec_err("rare checkpoint carrier range out of bounds"))?;
    if cp.rank_base > rank_end || rank_end > parsed.total_carriers {
        return Err(codec_err("rare checkpoint rank range out of bounds"));
    }

    let start = lo * CHECKPOINT_STRIDE;
    let chunk_sites = (parsed.site_count - start).min(CHECKPOINT_STRIDE);
    let mut meta_cur = WireCursor::new(meta_slice);
    let keys = decode_chunk_keys(cp.first_key, chunk_sites, &mut meta_cur)?;
    let Ok(match_idx) = keys.binary_search(&target_key) else {
        return Ok(None);
    };

    let mut ks = SmallVec::<[usize; 32]>::with_capacity(chunk_sites);
    let mut chunk_carriers = 0_usize;
    for offset_in_chunk in 0..chunk_sites {
        let k = decode_site_k(parsed.card2, start + offset_in_chunk, &mut meta_cur)?;
        chunk_carriers = chunk_carriers.saturating_add(k);
        ks.push(k);
    }
    if !meta_cur.is_eof() || cp.rank_base.saturating_add(chunk_carriers) != rank_end {
        return Err(codec_err("rare chunk metadata mismatch"));
    }

    let mut carrier_cur = WireCursor::new(carrier_slice);
    let mut rank = cp.rank_base;
    for (idx, &k) in ks.iter().enumerate() {
        if idx == match_idx {
            let site_carriers = decode_site_carriers(k, &mut carrier_cur)?;
            return Ok(Some(parsed.build_entry(target_key, site_carriers, rank)));
        }
        skip_site_carriers(k, &mut carrier_cur)?;
        rank += k;
    }
    Ok(None)
}
