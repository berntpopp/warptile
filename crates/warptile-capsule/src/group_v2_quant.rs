//! Quantized Biobank call lanes and interval/ref-block `SoA` codecs for contig group v2.

use std::collections::HashMap;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CapsuleVariantRecord, ContigId,
    CoreError, LocusAnchor, MissingQuality, OneCopy, RefBlockAttrs, ReferenceBlockInterval,
    SpanningDeletionInterval, SubthresholdWitness,
};

use crate::format::CapsuleMode;
use crate::quantize::{PackedQuality, QuantizedCall};
use crate::quantized_source::{QuantizedSource, decode_sources, encode_sources};
use crate::record_codec::decode_ploidy;
use crate::wire_ext::{
    get_bytes, get_delta, get_len, get_span_genotype, get_uid, get_varint_u16, get_varint_u32,
    put_bytes, put_delta, put_len, put_span_genotype, put_uid,
};

const QFLAG_ALL_LPL_ZERO: u8 = 0x01;
const QFLAG_LPL_FITS_U8: u8 = 0x02;
const QFLAG_HAS_VAF_EXCEPTIONS: u8 = 0x04;
/// A nibble lane of `MissingQuality` bits follows the depth lane.
const QFLAG_HAS_MISSING: u8 = 0x08;
/// The lanes are followed by the [`QuantizedSource`]s of some records.
const QFLAG_HAS_SOURCES: u8 = 0x10;
const QFLAG_KNOWN_MASK: u8 = QFLAG_ALL_LPL_ZERO
    | QFLAG_LPL_FITS_U8
    | QFLAG_HAS_VAF_EXCEPTIONS
    | QFLAG_HAS_MISSING
    | QFLAG_HAS_SOURCES;

/// Reconstructs scaled `vaf` (`0..=65535`) from quantized `ad_alt` and `dp`.
#[must_use]
pub(crate) fn vaf_from_ad_dp(ad: u8, dp: u8) -> u16 {
    if dp == 0 {
        return 0;
    }
    let ad_clamped = ad.min(dp);
    let scaled = (u64::from(ad_clamped) * 65_535 + u64::from(dp) / 2) / u64::from(dp);
    u16::try_from(scaled).unwrap_or(u16::MAX)
}

fn estimate_ad_from_vaf(vaf: u16, dp: u8) -> u8 {
    if dp == 0 || vaf == 0 {
        return 0;
    }
    let est = (u64::from(vaf) * u64::from(dp) + 32_767) / 65_535;
    u8::try_from(est.min(u64::from(dp))).unwrap_or(dp)
}

/// Packs 4-bit nibbles (`0..=15`) two per byte (low nibble = even index, high nibble = odd).
pub(crate) fn pack_nibbles(values: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(values.len().div_ceil(2));
    let mut iter = values.iter().copied();
    while let Some(lo) = iter.next() {
        let hi = iter.next().unwrap_or(0);
        out.push((lo & 0x0F) | ((hi & 0x0F) << 4));
    }
    out
}

/// Unpacks `count` 4-bit nibbles, rejecting non-zero trailing padding bits.
pub(crate) fn unpack_nibbles(bytes: &[u8], count: usize) -> Result<Vec<u8>, CoreError> {
    let expected_len = count.div_ceil(2);
    if bytes.len() != expected_len {
        return Err(CoreError::Codec(format!(
            "nibble lane length {} does not match {count} items",
            bytes.len()
        )));
    }
    let mut out = Vec::with_capacity(count);
    for (idx, &byte) in bytes.iter().enumerate() {
        out.push(byte & 0x0F);
        let hi = byte >> 4;
        if idx.saturating_mul(2).saturating_add(1) < count {
            out.push(hi);
        } else if hi != 0 {
            return Err(CoreError::Codec(
                "non-zero padding nibble in group v2 lane".to_owned(),
            ));
        }
    }
    Ok(out)
}

/// Packs 2-bit [`CallabilityBand`] values four per byte (LSB-first).
pub(crate) fn pack_bands(blocks: &[&ReferenceBlockInterval]) -> Vec<u8> {
    let mut out = Vec::with_capacity(blocks.len().div_ceil(4));
    for chunk in blocks.chunks(4) {
        let mut byte = 0_u8;
        for (shift_idx, block) in chunk.iter().enumerate() {
            let shift = u32::try_from(shift_idx).unwrap_or(0) * 2;
            byte |= (block.band as u8 & 0x03) << shift;
        }
        out.push(byte);
    }
    out
}

/// Unpacks `count` 2-bit [`CallabilityBand`] values, rejecting non-zero padding bits.
pub(crate) fn unpack_bands(bytes: &[u8], count: usize) -> Result<Vec<CallabilityBand>, CoreError> {
    let expected_len = count.div_ceil(4);
    if bytes.len() != expected_len {
        return Err(CoreError::Codec(format!(
            "ref-block band lane length {} does not match {count} blocks",
            bytes.len()
        )));
    }
    let mut out = Vec::with_capacity(count);
    for (byte_idx, &byte) in bytes.iter().enumerate() {
        let base = byte_idx.saturating_mul(4);
        for sub in 0_usize..4 {
            let shift = u32::try_from(sub).unwrap_or(0) * 2;
            let bits = (byte >> shift) & 0x03;
            if base.saturating_add(sub) < count {
                out.push(CallabilityBand::from_bits(bits));
            } else if bits != 0 {
                return Err(CoreError::Codec(
                    "non-zero padding bits in ref-block band lane".to_owned(),
                ));
            }
        }
    }
    Ok(out)
}

/// Representative `(min_dp, min_gq)` band floor used when expanding band-only quantized ref blocks.
#[must_use]
pub(crate) const fn band_floor_dp_gq(band: CallabilityBand) -> (u32, u8) {
    match band {
        CallabilityBand::Band0Uncallable => (0, 0),
        CallabilityBand::Band1Low => (1, 1),
        CallabilityBand::Band2Medium => (1, 20),
        CallabilityBand::Band3HighPass => (1, 30),
    }
}

/// Encodes `QuantizedBiobank` per-record quality lanes in columnar `SoA` layout.
pub(crate) fn encode_quantized_lanes(
    w: &mut WireWriter,
    records: &[&CapsuleVariantRecord],
) -> Result<(), CoreError> {
    let n = records.len();
    let mut gt_lane = Vec::with_capacity(n);
    let mut gq_bins = Vec::with_capacity(n);
    let mut dp_lane = Vec::with_capacity(n);
    let mut ad_alt_lane = Vec::with_capacity(n);
    let mut lpl_lo = Vec::with_capacity(n);
    let mut lpl_hi = Vec::with_capacity(n);
    let mut missing_lane = Vec::with_capacity(n);
    let mut vaf_exceptions: Vec<(usize, u16)> = Vec::new();
    let mut sources: Vec<(usize, QuantizedSource)> = Vec::new();
    let mut all_lpl_zero = true;
    let mut all_lpl_u8 = true;

    for (idx, rec) in records.iter().enumerate() {
        let pq = PackedQuality::from_record(rec);
        sources.extend(QuantizedSource::of(rec, pq).map(|source| (idx, source)));
        let wire = pq.to_bytes();
        gt_lane.push(wire[6]);
        gq_bins.push(pq.gq_bin);
        dp_lane.push(pq.dp);
        missing_lane.push(pq.missing.bits());
        let ad_est = estimate_ad_from_vaf(pq.vaf, pq.dp);
        ad_alt_lane.push(ad_est);
        if vaf_from_ad_dp(ad_est, pq.dp) != pq.vaf {
            vaf_exceptions.push((idx, pq.vaf));
        }
        if pq.lpl != 0 {
            all_lpl_zero = false;
        }
        if pq.lpl > u16::from(u8::MAX) {
            all_lpl_u8 = false;
        }
        let [lo, hi] = pq.lpl.to_le_bytes();
        lpl_lo.push(lo);
        lpl_hi.push(hi);
    }

    let mut qflags = 0_u8;
    if all_lpl_zero {
        qflags |= QFLAG_ALL_LPL_ZERO;
    } else if all_lpl_u8 {
        qflags |= QFLAG_LPL_FITS_U8;
    }
    if !vaf_exceptions.is_empty() {
        qflags |= QFLAG_HAS_VAF_EXCEPTIONS;
    }
    let has_missing = missing_lane.iter().any(|&m| m != 0);
    if has_missing {
        qflags |= QFLAG_HAS_MISSING;
    }
    if !sources.is_empty() {
        qflags |= QFLAG_HAS_SOURCES;
    }
    w.write_u8(qflags);
    w.write_raw(&gt_lane);
    w.write_raw(&pack_nibbles(&gq_bins));
    w.write_raw(&dp_lane);
    if has_missing {
        w.write_raw(&pack_nibbles(&missing_lane));
    }
    w.write_raw(&ad_alt_lane);
    if !vaf_exceptions.is_empty() {
        put_len(w, vaf_exceptions.len())?;
        let mut prev_idx = 0_usize;
        for (idx, exact_vaf) in vaf_exceptions {
            put_len(w, idx.saturating_sub(prev_idx))?;
            w.write_u16(exact_vaf);
            prev_idx = idx;
        }
    }
    if !all_lpl_zero {
        w.write_raw(&lpl_lo);
        if !all_lpl_u8 {
            w.write_raw(&lpl_hi);
        }
    }
    if !sources.is_empty() {
        encode_sources(w, &sources)?;
    }
    Ok(())
}

/// Decodes `QuantizedBiobank` `SoA` lanes and zips them into [`QuantizedCall`] records.
pub(crate) fn decode_quantized_lanes(
    cur: &mut WireCursor<'_>,
    identities: Vec<(AlleleUid, LocusAnchor, AllelePayload, AlleleFlags)>,
) -> Result<Vec<QuantizedCall>, CoreError> {
    let n = identities.len();
    let qflags = cur.read_u8()?;
    if qflags & !QFLAG_KNOWN_MASK != 0 {
        return Err(CoreError::Codec(format!(
            "unknown quantized lane flags {qflags:#04x}"
        )));
    }
    let gt_lane = cur.read_slice(n)?;
    let gq_bins = unpack_nibbles(cur.read_slice(n.div_ceil(2))?, n)?;
    let dp_lane = cur.read_slice(n)?;
    let missing_lane = if qflags & QFLAG_HAS_MISSING != 0 {
        unpack_nibbles(cur.read_slice(n.div_ceil(2))?, n)?
    } else {
        Vec::new()
    };
    let ad_alt_lane = cur.read_slice(n)?;
    let mut vaf_lane = Vec::with_capacity(n);
    for (&ad, &dp) in ad_alt_lane.iter().zip(dp_lane.iter()) {
        vaf_lane.push(vaf_from_ad_dp(ad, dp));
    }
    if qflags & QFLAG_HAS_VAF_EXCEPTIONS != 0 {
        let exc_count = get_len(cur, 3)?;
        let mut idx = 0_usize;
        for i in 0..exc_count {
            let delta = get_len(cur, 0)?;
            idx = idx.checked_add(delta).ok_or(CoreError::IntegerOverflow {
                context: "quantized VAF exception index",
            })?;
            if i > 0 && delta == 0 {
                return Err(CoreError::Codec(
                    "duplicate quantized VAF exception index".to_owned(),
                ));
            }
            let exact_vaf = cur.read_u16()?;
            let slot = vaf_lane.get_mut(idx).ok_or_else(|| {
                CoreError::Codec(format!("quantized VAF exception index {idx} out of range"))
            })?;
            *slot = exact_vaf;
        }
    }
    let all_lpl_zero = qflags & QFLAG_ALL_LPL_ZERO != 0;
    let lpl_fits_u8 = qflags & QFLAG_LPL_FITS_U8 != 0;
    let (lpl_lo, lpl_hi) = if all_lpl_zero {
        (&[][..], &[][..])
    } else if lpl_fits_u8 {
        (cur.read_slice(n)?, &[][..])
    } else {
        (cur.read_slice(n)?, cur.read_slice(n)?)
    };

    let mut out = Vec::with_capacity(n);
    for (i, (allele_uid, anchor, payload, flags)) in identities.into_iter().enumerate() {
        let gq_bin = gq_bins.get(i).copied().unwrap_or(0);
        let dp = dp_lane.get(i).copied().unwrap_or(0);
        let vaf = vaf_lane.get(i).copied().unwrap_or(0);
        let [v0, v1] = vaf.to_le_bytes();
        let l0 = if all_lpl_zero {
            0
        } else {
            lpl_lo.get(i).copied().unwrap_or(0)
        };
        let l1 = if all_lpl_zero || lpl_fits_u8 {
            0
        } else {
            lpl_hi.get(i).copied().unwrap_or(0)
        };
        let gt_byte = gt_lane.get(i).copied().unwrap_or(0);
        let missing = missing_lane.get(i).copied().unwrap_or(0);
        let q0 = ((gq_bin & 0x0F) << 4) | missing;
        let quality = PackedQuality::from_bytes([q0, dp, v0, v1, l0, l1, gt_byte])?;
        out.push(QuantizedCall {
            allele_uid,
            anchor,
            payload,
            flags,
            quality,
            source: None,
        });
    }
    if qflags & QFLAG_HAS_SOURCES != 0 {
        decode_sources(cur, &mut out)?;
    }
    Ok(out)
}

/// Encodes reference blocks in `SoA` layout (band-only in `QuantizedBiobank`, full in `LosslessClinical`).
pub(crate) fn encode_ref_blocks_v2(
    w: &mut WireWriter,
    blocks: &[&ReferenceBlockInterval],
    mode: CapsuleMode,
    unsigned_deltas: bool,
) -> Result<(), CoreError> {
    if blocks.is_empty() {
        return Ok(());
    }
    let mut starts = WireWriter::new();
    let mut lens = WireWriter::new();
    let mut prev = 0_u32;
    for block in blocks {
        if unsigned_deltas {
            starts.write_varint_u64(u64::from(block.start_0based.saturating_sub(prev)));
            lens.write_varint_u64(u64::from(
                block.end_0based_excl.saturating_sub(block.start_0based),
            ));
        } else {
            put_delta(&mut starts, prev, block.start_0based);
            put_delta(&mut lens, block.start_0based, block.end_0based_excl);
        }
        prev = block.end_0based_excl;
    }
    put_bytes(w, starts.as_slice())?;
    put_bytes(w, lens.as_slice())?;
    w.write_raw(&pack_bands(blocks));
    if matches!(mode, CapsuleMode::LosslessClinical) {
        let mut dps = WireWriter::new();
        let mut gqs = Vec::with_capacity(blocks.len());
        for block in blocks {
            dps.write_varint_u64(u64::from(block.min_dp));
            gqs.push(block.min_gq);
        }
        put_bytes(w, dps.as_slice())?;
        w.write_raw(&gqs);
    }
    Ok(())
}

/// Packs block attributes: bits `0..=2` missing quality, `3..=4` ploidy (`0` = unset, else
/// copies + 1), `5` evidence only at source records, `6` phased, `7` called copy written first.
pub(crate) const fn ref_attr_byte(attrs: RefBlockAttrs) -> u8 {
    let ploidy = match attrs.ploidy {
        None => 0,
        Some(p) => p.copy_count() + 1,
    };
    attrs.missing.bits()
        | (ploidy << 3)
        | ((attrs.sites_only as u8) << 5)
        | ((attrs.phased as u8) << 6)
        | ((attrs.called_first as u8) << 7)
}

fn decode_ref_attr(byte: u8) -> Result<RefBlockAttrs, CoreError> {
    let ploidy = match (byte >> 3) & 0x03 {
        0 => None,
        copies => Some(decode_ploidy(copies - 1)?),
    };
    Ok(RefBlockAttrs {
        missing: MissingQuality::from_bits_truncate(byte & 0x07),
        ploidy,
        sites_only: byte & 0x20 != 0,
        phased: byte & 0x40 != 0,
        called_first: byte & 0x80 != 0,
        listed: false,
        one_copy: OneCopy::Unknown,
    })
}

/// Writes one byte if all values are equal, else one per block.
fn put_block_lane(w: &mut WireWriter, mut lane: Vec<u8>) -> Result<(), CoreError> {
    if lane.windows(2).all(|p| p.first() == p.last()) {
        lane.truncate(1);
    }
    put_bytes(w, &lane)
}

/// Passes each block and its value of a lane written by [`put_block_lane`] to `apply`.
fn read_block_lane(
    cur: &mut WireCursor<'_>,
    blocks: &mut [ReferenceBlockInterval],
    apply: impl Fn(&mut RefBlockAttrs, u8) -> Result<(), CoreError>,
) -> Result<(), CoreError> {
    let lane = get_bytes(cur)?;
    if lane.len() != 1 && lane.len() != blocks.len() {
        return Err(CoreError::Codec(
            "ref-block attribute lane length mismatch".to_owned(),
        ));
    }
    for (block, &byte) in blocks.iter_mut().zip(lane.iter().cycle()) {
        apply(&mut block.attrs, byte)?;
    }
    Ok(())
}

/// Writes the attribute lane that follows the block lanes when the group flags it.
pub(crate) fn encode_ref_attrs(
    w: &mut WireWriter,
    blocks: &[&ReferenceBlockInterval],
) -> Result<(), CoreError> {
    put_block_lane(w, blocks.iter().map(|b| ref_attr_byte(b.attrs)).collect())
}

/// Applies a lane written by [`encode_ref_attrs`].
pub(crate) fn decode_ref_attrs(
    cur: &mut WireCursor<'_>,
    blocks: &mut [ReferenceBlockInterval],
) -> Result<(), CoreError> {
    read_block_lane(cur, blocks, |attrs, byte| {
        *attrs = decode_ref_attr(byte)?;
        Ok(())
    })
}

/// Writes, when the group flags it, which blocks are made of listed calls (bit `0`) and how their
/// one-copy genotypes are written (bits `1..=2`).
pub(crate) fn encode_ref_marks(
    w: &mut WireWriter,
    blocks: &[&ReferenceBlockInterval],
) -> Result<(), CoreError> {
    let mark = |attrs: RefBlockAttrs| u8::from(attrs.listed) | ((attrs.one_copy as u8) << 1);
    put_block_lane(w, blocks.iter().map(|b| mark(b.attrs)).collect())
}

/// Applies a lane written by [`encode_ref_marks`].
pub(crate) fn decode_ref_marks(
    cur: &mut WireCursor<'_>,
    blocks: &mut [ReferenceBlockInterval],
) -> Result<(), CoreError> {
    read_block_lane(cur, blocks, |attrs, byte| {
        attrs.listed = byte & 1 != 0;
        attrs.one_copy = match byte >> 1 {
            0 => OneCopy::Unknown,
            1 => OneCopy::Haploid,
            2 => OneCopy::Half,
            _ => {
                return Err(CoreError::Codec(format!(
                    "invalid call mark {byte:#04x} of a ref block"
                )));
            }
        };
        Ok(())
    })
}

/// Decodes reference blocks encoded by [`encode_ref_blocks_v2`].
pub(crate) fn decode_ref_blocks_v2(
    cur: &mut WireCursor<'_>,
    contig: ContigId,
    n: usize,
    mode: CapsuleMode,
    unsigned_deltas: bool,
) -> Result<Vec<ReferenceBlockInterval>, CoreError> {
    if n == 0 {
        return Ok(Vec::new());
    }
    let mut starts = WireCursor::new(get_bytes(cur)?);
    let mut lens = WireCursor::new(get_bytes(cur)?);
    let bands = unpack_bands(cur.read_slice(n.div_ceil(4))?, n)?;
    let (mut dps, gqs) = if matches!(mode, CapsuleMode::LosslessClinical) {
        (Some(WireCursor::new(get_bytes(cur)?)), cur.read_slice(n)?)
    } else {
        (None, &[][..])
    };
    let mut out = Vec::with_capacity(n);
    let mut prev = 0_u32;
    for (i, band) in bands.into_iter().enumerate() {
        let (start, end) = if unsigned_deltas {
            let s_delta = get_varint_u32(&mut starts)?;
            let start = prev
                .checked_add(s_delta)
                .ok_or(CoreError::IntegerOverflow {
                    context: "ref block start coordinate",
                })?;
            let len = get_varint_u32(&mut lens)?;
            let end = start.checked_add(len).ok_or(CoreError::IntegerOverflow {
                context: "ref block end coordinate",
            })?;
            (start, end)
        } else {
            let start = get_delta(&mut starts, prev)?;
            let end = get_delta(&mut lens, start)?;
            (start, end)
        };
        let (min_dp, min_gq) = match dps.as_mut() {
            Some(dp_cur) => (get_varint_u32(dp_cur)?, gqs.get(i).copied().unwrap_or(0)),
            None => band_floor_dp_gq(band),
        };
        out.push(ReferenceBlockInterval {
            contig,
            start_0based: start,
            end_0based_excl: end,
            band,
            min_dp,
            min_gq,
            attrs: warptile_core::RefBlockAttrs::default(),
        });
        prev = end;
    }
    if !(starts.is_eof() && lens.is_eof() && dps.as_ref().is_none_or(WireCursor::is_eof)) {
        return Err(CoreError::Codec(
            "trailing bytes in ref-block SoA lanes".to_owned(),
        ));
    }
    Ok(out)
}

fn put_uid_ref(w: &mut WireWriter, uid: AlleleUid, index: &HashMap<AlleleUid, u64>) {
    if let Some(&idx) = index.get(&uid) {
        w.write_varint_u64(idx);
    } else {
        w.write_varint_u64(0);
        put_uid(w, uid);
    }
}

fn get_uid_ref(cur: &mut WireCursor<'_>, uids: &[AlleleUid]) -> Result<AlleleUid, CoreError> {
    match cur.read_varint_u64()?.checked_sub(1) {
        Some(idx) => usize::try_from(idx)
            .ok()
            .and_then(|i| uids.get(i))
            .copied()
            .ok_or_else(|| {
                CoreError::Codec(format!(
                    "allele UID back-reference index {idx} out of range"
                ))
            }),
        None => get_uid(cur),
    }
}

/// Encodes spanning deletions and sub-threshold witnesses.
pub(crate) fn encode_spanning_and_witnesses(
    w: &mut WireWriter,
    spanning: &[&SpanningDeletionInterval],
    witnesses: &[&SubthresholdWitness],
    uids: &HashMap<AlleleUid, u64>,
) {
    let mut prev = 0_u32;
    for span in spanning {
        put_delta(w, prev, span.start_0based);
        put_delta(w, span.start_0based, span.end_0based_excl);
        put_span_genotype(w, span);
        put_uid_ref(w, span.origin_allele, uids);
        prev = span.start_0based;
    }
    prev = 0;
    for wit in witnesses {
        put_uid_ref(w, wit.allele_uid, uids);
        put_delta(w, prev, wit.pos_0based);
        w.write_varint_u64(u64::from(wit.ad_alt));
        w.write_varint_u64(u64::from(wit.dp));
        w.write_varint_u64(u64::from(wit.vaf_bps));
        prev = wit.pos_0based;
    }
}

/// Decodes spanning deletions and sub-threshold witnesses.
pub(crate) fn decode_spanning_and_witnesses(
    cur: &mut WireCursor<'_>,
    contig: ContigId,
    n_spans: usize,
    n_witnesses: usize,
    uids: &[AlleleUid],
) -> Result<(Vec<SpanningDeletionInterval>, Vec<SubthresholdWitness>), CoreError> {
    let mut spanning = Vec::with_capacity(n_spans.min(cur.remaining()));
    let mut prev = 0_u32;
    for _ in 0..n_spans {
        let start = get_delta(cur, prev)?;
        let end = get_delta(cur, start)?;
        let (is_hom, called_ploidy) = get_span_genotype(cur)?;
        let origin_allele = get_uid_ref(cur, uids)?;
        spanning.push(SpanningDeletionInterval {
            contig,
            start_0based: start,
            end_0based_excl: end,
            is_hom,
            origin_allele,
            called_ploidy,
        });
        prev = start;
    }
    let mut witnesses = Vec::with_capacity(n_witnesses.min(cur.remaining()));
    prev = 0;
    for _ in 0..n_witnesses {
        let allele_uid = get_uid_ref(cur, uids)?;
        let pos = get_delta(cur, prev)?;
        witnesses.push(SubthresholdWitness {
            allele_uid,
            contig,
            pos_0based: pos,
            ad_alt: get_varint_u16(cur)?,
            dp: get_varint_u16(cur)?,
            vaf_bps: get_varint_u16(cur)?,
        });
        prev = pos;
    }
    Ok((spanning, witnesses))
}

#[cfg(test)]
mod tests {
    use super::{estimate_ad_from_vaf, vaf_from_ad_dp};

    #[test]
    fn ad_vaf_round_trip_is_exact_for_all_u8_depths() {
        for dp in 1_u8..=255 {
            for ad in 0_u8..=dp {
                let vaf = vaf_from_ad_dp(ad, dp);
                let recovered_ad = estimate_ad_from_vaf(vaf, dp);
                assert_eq!(recovered_ad, ad, "dp={dp} ad={ad} vaf={vaf}");
                assert_eq!(vaf_from_ad_dp(recovered_ad, dp), vaf);
            }
        }
    }
}
