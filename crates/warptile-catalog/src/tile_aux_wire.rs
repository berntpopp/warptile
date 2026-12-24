//! Binary v2 and byte-shuffled columnar v3 wire codecs for [`TileAuxData`].

use serde::{Deserialize, Serialize};
use warptile_codec::filters::{byte_shuffle, byte_unshuffle};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{AlleleUid, CoreError, ModalitySlot};

use super::{ExactCallAttrMap, TileAuxData};
use crate::facts::{CallFact, StarFact};
use crate::frame::{json_err, len_u32};

/// Versioned v3 header flag bit indicating `byte_shuffle` on fixed-width `u16`/`u32` lanes.
const AUX_V3_FLAG_BYTE_SHUFFLE: u8 = 0x01;

/// Rare tail sections serialized compactly alongside binary `exact_call_attrs` + `band0_intervals`.
#[derive(Debug, Serialize)]
struct AuxTailSections<'a> {
    zero_dosage_calls: &'a [CallFact],
    star_facts: &'a [StarFact],
    extra_somatic: &'a [CallFact],
}

#[derive(Debug, Deserialize)]
struct OwnedAuxTailSections {
    zero_dosage_calls: Vec<CallFact>,
    star_facts: Vec<StarFact>,
    extra_somatic: Vec<CallFact>,
}

fn write_tail(aux: &TileAuxData, w: &mut WireWriter) -> Result<(), CoreError> {
    let has_tail = !aux.zero_dosage_calls.is_empty()
        || !aux.star_facts.is_empty()
        || !aux.extra_somatic.is_empty();
    if has_tail {
        let tail = serde_json::to_vec(&AuxTailSections {
            zero_dosage_calls: &aux.zero_dosage_calls,
            star_facts: &aux.star_facts,
            extra_somatic: &aux.extra_somatic,
        })
        .map_err(|e| json_err(&e))?;
        w.write_u32(len_u32(tail.len(), "aux tail length")?);
        w.write_raw(&tail);
    } else {
        w.write_u32(0);
    }
    Ok(())
}

fn read_tail(cur: &mut WireCursor<'_>) -> Result<OwnedAuxTailSections, CoreError> {
    let tail_len = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "aux tail length",
    })?;
    if tail_len == 0 {
        return Ok(OwnedAuxTailSections {
            zero_dosage_calls: Vec::new(),
            star_facts: Vec::new(),
            extra_somatic: Vec::new(),
        });
    }
    let tail_bytes = cur.read_slice(tail_len)?;
    serde_json::from_slice(tail_bytes).map_err(|e| json_err(&e))
}

pub(super) fn encode_binary_v3(aux: &TileAuxData) -> Result<Vec<u8>, CoreError> {
    let total_calls: usize = aux.exact_call_attrs.values().map(Vec::len).sum();
    let mut raw_deltas = Vec::with_capacity(total_calls.saturating_mul(2));
    let mut gq_lane = Vec::with_capacity(total_calls);
    let mut hom_lane = Vec::with_capacity(total_calls);

    let mut w = WireWriter::with_capacity(
        aux.exact_call_attrs
            .len()
            .saturating_mul(72)
            .saturating_add(total_calls.saturating_mul(4))
            .saturating_add(aux.band0_intervals.len().saturating_mul(11))
            .saturating_add(256),
    );
    w.write_u8(AUX_V3_FLAG_BYTE_SHUFFLE);
    w.write_u32(len_u32(aux.exact_call_attrs.len(), "aux group count")?);
    w.write_u32(len_u32(total_calls, "aux total call count")?);
    for (&(modality, allele_uid), entries) in &aux.exact_call_attrs {
        w.write_u8(modality.as_u8());
        w.write_raw(&allele_uid.to_bytes());
        w.write_u32(len_u32(entries.len(), "aux group entry count")?);
        let mut prev_local = 0_u16;
        for (idx, &(local, gq, hom)) in entries.iter().enumerate() {
            let delta = if idx == 0 {
                local
            } else {
                local.saturating_sub(prev_local)
            };
            raw_deltas.extend_from_slice(&delta.to_le_bytes());
            gq_lane.push(gq);
            hom_lane.push(u8::from(hom));
            prev_local = local;
        }
    }
    w.write_raw(&byte_shuffle(&raw_deltas, 2)?);
    w.write_raw(&gq_lane);
    w.write_raw(&hom_lane);

    encode_band0_v3(&aux.band0_intervals, &mut w)?;
    write_tail(aux, &mut w)?;
    Ok(w.into_bytes())
}

pub(super) fn encode_band0_v3(
    band0_intervals: &[(ModalitySlot, u16, u32, u32)],
    w: &mut WireWriter,
) -> Result<(), CoreError> {
    let b0_count = band0_intervals.len();
    w.write_u32(len_u32(b0_count, "aux band0 count")?);
    let mut b0_mods = Vec::with_capacity(b0_count);
    let mut b0_locals = Vec::with_capacity(b0_count.saturating_mul(2));
    let mut b0_starts = Vec::with_capacity(b0_count.saturating_mul(4));
    let mut b0_ends = Vec::with_capacity(b0_count.saturating_mul(4));
    for &(modality, local, start, end) in band0_intervals {
        b0_mods.push(modality.as_u8());
        b0_locals.extend_from_slice(&local.to_le_bytes());
        b0_starts.extend_from_slice(&start.to_le_bytes());
        b0_ends.extend_from_slice(&end.to_le_bytes());
    }
    w.write_raw(&b0_mods);
    w.write_raw(&byte_shuffle(&b0_locals, 2)?);
    w.write_raw(&byte_shuffle(&b0_starts, 4)?);
    w.write_raw(&byte_shuffle(&b0_ends, 4)?);
    Ok(())
}

pub(super) fn decode_band0_v3(
    cur: &mut WireCursor<'_>,
    shuffled: bool,
) -> Result<Vec<(ModalitySlot, u16, u32, u32)>, CoreError> {
    let band0_count = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "aux band0 count",
    })?;
    let b0_mods = cur.read_slice(band0_count)?;
    let b0_locals_raw = cur.read_slice(band0_count.checked_mul(2).ok_or(
        CoreError::IntegerOverflow {
            context: "aux band0 locals bytes",
        },
    )?)?;
    let b0_starts_raw = cur.read_slice(band0_count.checked_mul(4).ok_or(
        CoreError::IntegerOverflow {
            context: "aux band0 starts bytes",
        },
    )?)?;
    let b0_ends_raw = cur.read_slice(band0_count.checked_mul(4).ok_or(
        CoreError::IntegerOverflow {
            context: "aux band0 ends bytes",
        },
    )?)?;
    let (unshuf_l, unshuf_s, unshuf_e);
    let (b0_l, b0_s, b0_e) = if shuffled {
        unshuf_l = byte_unshuffle(b0_locals_raw, 2)?;
        unshuf_s = byte_unshuffle(b0_starts_raw, 4)?;
        unshuf_e = byte_unshuffle(b0_ends_raw, 4)?;
        (
            unshuf_l.as_slice(),
            unshuf_s.as_slice(),
            unshuf_e.as_slice(),
        )
    } else {
        (b0_locals_raw, b0_starts_raw, b0_ends_raw)
    };
    let mut band0_intervals = Vec::with_capacity(band0_count);
    for i in 0..band0_count {
        let modality = ModalitySlot::from_u8(b0_mods.get(i).copied().unwrap_or(0))?;
        let l_off = i.saturating_mul(2);
        let local = u16::from_le_bytes([
            b0_l.get(l_off).copied().unwrap_or(0),
            b0_l.get(l_off + 1).copied().unwrap_or(0),
        ]);
        let p_off = i.saturating_mul(4);
        let start = u32::from_le_bytes([
            b0_s.get(p_off).copied().unwrap_or(0),
            b0_s.get(p_off + 1).copied().unwrap_or(0),
            b0_s.get(p_off + 2).copied().unwrap_or(0),
            b0_s.get(p_off + 3).copied().unwrap_or(0),
        ]);
        let end = u32::from_le_bytes([
            b0_e.get(p_off).copied().unwrap_or(0),
            b0_e.get(p_off + 1).copied().unwrap_or(0),
            b0_e.get(p_off + 2).copied().unwrap_or(0),
            b0_e.get(p_off + 3).copied().unwrap_or(0),
        ]);
        band0_intervals.push((modality, local, start, end));
    }
    Ok(band0_intervals)
}

pub(super) fn decode_binary_v3(bytes: &[u8]) -> Result<TileAuxData, CoreError> {
    let mut cur = WireCursor::new(bytes);
    let flags = cur.read_u8()?;
    if flags & !AUX_V3_FLAG_BYTE_SHUFFLE != 0 {
        return Err(CoreError::Codec(format!(
            "unknown TileAuxData v3 flags {flags:#04x}"
        )));
    }
    let shuffled = (flags & AUX_V3_FLAG_BYTE_SHUFFLE) != 0;
    let group_count = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "aux group count",
    })?;
    let total_calls = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "aux total call count",
    })?;
    let mut headers = Vec::with_capacity(group_count.min(cur.remaining() / AlleleUid::WIRE_LEN));
    let mut sum_counts = 0_usize;
    for _ in 0..group_count {
        let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
        let uid_raw = cur.read_array::<{ AlleleUid::WIRE_LEN }>()?;
        let allele_uid = AlleleUid::from_bytes(uid_raw)?;
        let count = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
            context: "aux entry count",
        })?;
        sum_counts = sum_counts
            .checked_add(count)
            .ok_or(CoreError::IntegerOverflow {
                context: "aux entry count sum",
            })?;
        headers.push((modality, allele_uid, count));
    }
    if sum_counts != total_calls {
        return Err(CoreError::Codec(format!(
            "TileAuxData v3 call count mismatch: header sum {sum_counts} != total {total_calls}"
        )));
    }
    let delta_raw_len = total_calls
        .checked_mul(2)
        .ok_or(CoreError::IntegerOverflow {
            context: "aux delta byte length",
        })?;
    let delta_slice = cur.read_slice(delta_raw_len)?;
    let unshuffled_deltas;
    let delta_bytes = if shuffled {
        unshuffled_deltas = byte_unshuffle(delta_slice, 2)?;
        unshuffled_deltas.as_slice()
    } else {
        delta_slice
    };
    let gq_slice = cur.read_slice(total_calls)?;
    let hom_slice = cur.read_slice(total_calls)?;

    let mut exact_call_attrs = ExactCallAttrMap::new();
    let mut call_off = 0_usize;
    for (modality, allele_uid, count) in headers {
        let mut entries = Vec::with_capacity(count);
        let mut prev_local = 0_u16;
        for idx in 0..count {
            let d_off = call_off.saturating_mul(2);
            let lo = delta_bytes.get(d_off).copied().unwrap_or(0);
            let hi = delta_bytes
                .get(d_off.saturating_add(1))
                .copied()
                .unwrap_or(0);
            let delta = u16::from_le_bytes([lo, hi]);
            let local = if idx == 0 {
                delta
            } else {
                prev_local
                    .checked_add(delta)
                    .ok_or(CoreError::IntegerOverflow {
                        context: "aux local_id decode",
                    })?
            };
            let gq = gq_slice.get(call_off).copied().unwrap_or(0);
            let hom = hom_slice.get(call_off).copied().unwrap_or(0) != 0;
            entries.push((local, gq, hom));
            prev_local = local;
            call_off = call_off.saturating_add(1);
        }
        exact_call_attrs.insert((modality, allele_uid), entries);
    }

    let band0_intervals = decode_band0_v3(&mut cur, shuffled)?;
    let tail = read_tail(&mut cur)?;
    if !cur.is_eof() {
        return Err(CoreError::Codec(format!(
            "{} trailing bytes in TileAuxData v3 payload",
            cur.remaining()
        )));
    }
    Ok(TileAuxData {
        exact_call_attrs,
        zero_dosage_calls: tail.zero_dosage_calls,
        band0_intervals,
        star_facts: tail.star_facts,
        extra_somatic: tail.extra_somatic,
        zero_gq: std::collections::BTreeMap::new(),
    })
}

pub(super) fn decode_binary_v2(bytes: &[u8]) -> Result<TileAuxData, CoreError> {
    let mut cur = WireCursor::new(bytes);
    let group_count = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "aux group count",
    })?;
    let mut exact_call_attrs = ExactCallAttrMap::new();
    for _ in 0..group_count {
        let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
        let uid_raw = cur.read_array::<{ AlleleUid::WIRE_LEN }>()?;
        let allele_uid = AlleleUid::from_bytes(uid_raw)?;
        let count = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
            context: "aux entry count",
        })?;
        let mut entries = Vec::with_capacity(count.min(cur.remaining()));
        let mut prev_local = 0_u16;
        for idx in 0..count {
            let delta_u64 = cur.read_varint_u64()?;
            let delta = u16::try_from(delta_u64).map_err(|_| CoreError::IntegerOverflow {
                context: "aux local_id delta",
            })?;
            let local = if idx == 0 {
                delta
            } else {
                prev_local
                    .checked_add(delta)
                    .ok_or(CoreError::IntegerOverflow {
                        context: "aux local_id decode",
                    })?
            };
            let gq = cur.read_u8()?;
            let hom = cur.read_u8()? != 0;
            entries.push((local, gq, hom));
            prev_local = local;
        }
        exact_call_attrs.insert((modality, allele_uid), entries);
    }
    let band0_count = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "aux band0 count",
    })?;
    let mut band0_intervals = Vec::with_capacity(band0_count.min(cur.remaining()));
    for _ in 0..band0_count {
        let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
        let local = cur.read_u16()?;
        let start = cur.read_u32()?;
        let end = cur.read_u32()?;
        band0_intervals.push((modality, local, start, end));
    }
    let tail = read_tail(&mut cur)?;
    if !cur.is_eof() {
        return Err(CoreError::Codec(format!(
            "{} trailing bytes in TileAuxData v2 payload",
            cur.remaining()
        )));
    }
    Ok(TileAuxData {
        exact_call_attrs,
        zero_dosage_calls: tail.zero_dosage_calls,
        band0_intervals,
        star_facts: tail.star_facts,
        extra_somatic: tail.extra_somatic,
        zero_gq: std::collections::BTreeMap::new(),
    })
}
