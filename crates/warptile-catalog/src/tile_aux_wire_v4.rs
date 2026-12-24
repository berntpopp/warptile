//! Compact binary v4 wire codec (`WAUX\x04`) for [`TileAuxData`].
//!
//! Improvements over `WAUX\x03`:
//! - Per-group `exact_call_attrs` flags byte:
//!   - `GROUP_FLAG_CONST_GQ = 0x01`: emits 1 scalar byte instead of `n` bytes when every entry in
//!     the group shares the same `gq` (e.g., all `99`).
//!   - `GROUP_FLAG_ALL_HOM_FALSE = 0x02`: omits the `hom` bitset completely when all entries have
//!     `hom == false`.
//!   - `GROUP_FLAG_ALL_HOM_TRUE = 0x04`: omits the `hom` bitset completely when all entries have
//!     `hom == true`.
//!   - Mixed `hom` groups pack 1 bit per entry (`ceil(n / 8)` bytes, LSB-first) instead of 1 byte
//!     per entry.
//! - Dictionary-deduplicated byte-shuffled binary encoding for `star_facts` (eliminating the
//!   `serde_json` tail completely for tiles with spanning deletions).
//! - Byte-shuffled `u16` `local_id` delta lane and `band0_intervals` lanes.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_codec::filters::{byte_shuffle, byte_unshuffle};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{AlleleUid, CoreError, GlobalSubjectId, ModalitySlot};

use super::wire::{decode_band0_v3, encode_band0_v3};
use super::{ExactCallAttrMap, TileAuxData};
use crate::facts::{CallFact, StarFact};
use crate::frame::{json_err, len_u32};

/// Global v4 header flag bit indicating `byte_shuffle` on fixed-width multi-byte lanes.
const AUX_V4_FLAG_BYTE_SHUFFLE: u8 = 0x01;

/// Global v4 header flag bit: the calls with a given `GQ` of `0` follow the rare tail.
const AUX_V4_FLAG_ZERO_GQ: u8 = 0x02;

/// Per-group flag: every entry in the group has the same `gq` (1 scalar byte stored in header).
const GROUP_FLAG_CONST_GQ: u8 = 0x01;
/// Per-group flag: every entry in the group has `hom == false` (0 bytes in `hom` lane).
const GROUP_FLAG_ALL_HOM_FALSE: u8 = 0x02;
/// Per-group flag: every entry in the group has `hom == true` (0 bytes in `hom` lane).
const GROUP_FLAG_ALL_HOM_TRUE: u8 = 0x04;
/// Bitmask of all valid per-group flags.
const GROUP_KNOWN_FLAGS: u8 =
    GROUP_FLAG_CONST_GQ | GROUP_FLAG_ALL_HOM_FALSE | GROUP_FLAG_ALL_HOM_TRUE;

#[derive(Debug, Serialize)]
struct AuxV4RareTail<'a> {
    zero_dosage_calls: &'a [CallFact],
    extra_somatic: &'a [CallFact],
}

#[derive(Debug, Deserialize)]
struct OwnedAuxV4RareTail {
    zero_dosage_calls: Vec<CallFact>,
    extra_somatic: Vec<CallFact>,
}

type ZeroGqMap = BTreeMap<(ModalitySlot, AlleleUid), Vec<u16>>;

struct GroupHeaderV4 {
    modality: ModalitySlot,
    allele_uid: AlleleUid,
    count: usize,
    flags: u8,
    const_gq: u8,
}

fn classify_group(entries: &[(u16, u8, bool)]) -> (u8, u8) {
    let Some(&(_, first_gq, first_hom)) = entries.first() else {
        return (GROUP_FLAG_ALL_HOM_FALSE, 0);
    };
    let mut const_gq = true;
    let mut all_same_hom = true;
    for &(_, gq, hom) in entries.iter().skip(1) {
        if gq != first_gq {
            const_gq = false;
        }
        if hom != first_hom {
            all_same_hom = false;
        }
        if !const_gq && !all_same_hom {
            break;
        }
    }
    let mut flags = 0_u8;
    if const_gq {
        flags |= GROUP_FLAG_CONST_GQ;
    }
    if all_same_hom {
        flags |= if first_hom {
            GROUP_FLAG_ALL_HOM_TRUE
        } else {
            GROUP_FLAG_ALL_HOM_FALSE
        };
    }
    (flags, first_gq)
}

fn encode_star_facts_v4(stars: &[StarFact], w: &mut WireWriter) -> Result<(), CoreError> {
    w.write_u32(len_u32(stars.len(), "aux v4 star_facts count")?);
    if stars.is_empty() {
        return Ok(());
    }
    let mut dict_map: BTreeMap<AlleleUid, u32> = BTreeMap::new();
    let mut dict_vec: Vec<AlleleUid> = Vec::new();
    let mut subjects = Vec::with_capacity(stars.len().saturating_mul(8));
    let mut mods_hom = Vec::with_capacity(stars.len());
    let mut start_coords = Vec::with_capacity(stars.len().saturating_mul(4));
    let mut end_coords = Vec::with_capacity(stars.len().saturating_mul(4));
    let mut origin_idxs = Vec::with_capacity(stars.len().saturating_mul(4));

    for star in stars {
        let origin_idx = if let Some(&idx) = dict_map.get(&star.origin_allele) {
            idx
        } else {
            let idx = len_u32(dict_vec.len(), "aux v4 star origin dict length")?;
            dict_vec.push(star.origin_allele);
            dict_map.insert(star.origin_allele, idx);
            idx
        };
        subjects.extend_from_slice(&star.subject.0.to_le_bytes());
        // Bits 3 to 5: one more than the called ploidy, or 0 without one, as in earlier tiles.
        let ploidy = star.called_ploidy.map_or(0, |c| c.min(2).saturating_add(1));
        let mh = (star.modality.as_u8() & 0x07) | ploidy << 3 | (u8::from(star.is_hom) << 7);
        mods_hom.push(mh);
        start_coords.extend_from_slice(&star.start_0based.to_le_bytes());
        end_coords.extend_from_slice(&star.end_0based_excl.to_le_bytes());
        origin_idxs.extend_from_slice(&origin_idx.to_le_bytes());
    }

    w.write_u32(len_u32(dict_vec.len(), "aux v4 star origin dict count")?);
    for uid in &dict_vec {
        w.write_raw(&uid.to_bytes());
    }
    w.write_raw(&byte_shuffle(&subjects, 8)?);
    w.write_raw(&mods_hom);
    w.write_raw(&byte_shuffle(&start_coords, 4)?);
    w.write_raw(&byte_shuffle(&end_coords, 4)?);
    w.write_raw(&byte_shuffle(&origin_idxs, 4)?);
    Ok(())
}

fn decode_star_facts_v4(
    cur: &mut WireCursor<'_>,
    shuffled: bool,
) -> Result<Vec<StarFact>, CoreError> {
    let star_count = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "aux v4 star_facts count",
    })?;
    if star_count == 0 {
        return Ok(Vec::new());
    }
    let dict_count = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "aux v4 star origin dict count",
    })?;
    // Counts come from the file: allocate no more than the remaining bytes can hold.
    let mut dict = Vec::with_capacity(dict_count.min(cur.remaining() / AlleleUid::WIRE_LEN));
    for _ in 0..dict_count {
        let raw = cur.read_array::<{ AlleleUid::WIRE_LEN }>()?;
        dict.push(AlleleUid::from_bytes(raw)?);
    }

    let subj_bytes_len = star_count
        .checked_mul(8)
        .ok_or(CoreError::IntegerOverflow {
            context: "aux v4 star subjects bytes",
        })?;
    let u32_bytes_len = star_count
        .checked_mul(4)
        .ok_or(CoreError::IntegerOverflow {
            context: "aux v4 star u32 lane bytes",
        })?;
    let raw_subj = cur.read_slice(subj_bytes_len)?;
    let mods_hom = cur.read_slice(star_count)?;
    let raw_starts = cur.read_slice(u32_bytes_len)?;
    let raw_ends = cur.read_slice(u32_bytes_len)?;
    let raw_origins = cur.read_slice(u32_bytes_len)?;

    let (unshuf_subj, unshuf_starts, unshuf_ends, unshuf_origins);
    let (subj_b, starts_b, ends_b, origins_b) = if shuffled {
        unshuf_subj = byte_unshuffle(raw_subj, 8)?;
        unshuf_starts = byte_unshuffle(raw_starts, 4)?;
        unshuf_ends = byte_unshuffle(raw_ends, 4)?;
        unshuf_origins = byte_unshuffle(raw_origins, 4)?;
        (
            unshuf_subj.as_slice(),
            unshuf_starts.as_slice(),
            unshuf_ends.as_slice(),
            unshuf_origins.as_slice(),
        )
    } else {
        (raw_subj, raw_starts, raw_ends, raw_origins)
    };

    let mut out = Vec::with_capacity(star_count);
    for i in 0..star_count {
        let s_off = i.saturating_mul(8);
        let subj_arr: [u8; 8] = subj_b
            .get(s_off..s_off.saturating_add(8))
            .and_then(|s| s.try_into().ok())
            .ok_or_else(|| CoreError::Codec("truncated aux v4 star subject".to_owned()))?;
        let subject = GlobalSubjectId(u64::from_le_bytes(subj_arr));

        let mh = mods_hom.get(i).copied().unwrap_or(0);
        let ploidy = (mh >> 3) & 0x0f;
        if ploidy > 3 {
            return Err(CoreError::Codec(format!(
                "invalid aux v4 star modality/hom byte {mh:#04x}"
            )));
        }
        let modality = ModalitySlot::from_u8(mh & 0x07)?;
        let is_hom = (mh & 0x80) != 0;

        let p_off = i.saturating_mul(4);
        let read_u32_lane = |lane: &[u8]| -> Result<u32, CoreError> {
            let arr: [u8; 4] = lane
                .get(p_off..p_off.saturating_add(4))
                .and_then(|s| s.try_into().ok())
                .ok_or_else(|| CoreError::Codec("truncated aux v4 star u32 lane".to_owned()))?;
            Ok(u32::from_le_bytes(arr))
        };
        let start_0based = read_u32_lane(starts_b)?;
        let end_0based_excl = read_u32_lane(ends_b)?;
        let origin_idx =
            usize::try_from(read_u32_lane(origins_b)?).map_err(|_| CoreError::IntegerOverflow {
                context: "aux v4 star origin index",
            })?;
        let &origin_allele = dict.get(origin_idx).ok_or_else(|| {
            CoreError::Codec(format!(
                "aux v4 star origin index {origin_idx} out of bounds {}",
                dict.len()
            ))
        })?;
        out.push(StarFact {
            subject,
            modality,
            start_0based,
            end_0based_excl,
            is_hom,
            origin_allele,
            written_first: false,
            called_ploidy: ploidy.checked_sub(1),
        });
    }
    Ok(out)
}

fn write_rare_tail_v4(aux: &TileAuxData, w: &mut WireWriter) -> Result<(), CoreError> {
    if aux.zero_dosage_calls.is_empty() && aux.extra_somatic.is_empty() {
        w.write_u32(0);
        return Ok(());
    }
    let tail = serde_json::to_vec(&AuxV4RareTail {
        zero_dosage_calls: &aux.zero_dosage_calls,
        extra_somatic: &aux.extra_somatic,
    })
    .map_err(|e| json_err(&e))?;
    w.write_u32(len_u32(tail.len(), "aux v4 rare tail length")?);
    w.write_raw(&tail);
    Ok(())
}

fn read_rare_tail_v4(cur: &mut WireCursor<'_>) -> Result<OwnedAuxV4RareTail, CoreError> {
    let tail_len = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "aux v4 rare tail length",
    })?;
    if tail_len == 0 {
        return Ok(OwnedAuxV4RareTail {
            zero_dosage_calls: Vec::new(),
            extra_somatic: Vec::new(),
        });
    }
    let tail_bytes = cur.read_slice(tail_len)?;
    serde_json::from_slice(tail_bytes).map_err(|e| json_err(&e))
}

pub(super) fn encode_binary_v4(aux: &TileAuxData) -> Result<Vec<u8>, CoreError> {
    let total_calls: usize = aux.exact_call_attrs.values().map(Vec::len).sum();
    let mut raw_deltas = Vec::with_capacity(total_calls.saturating_mul(2));
    let mut gq_lane = Vec::new();
    let mut hom_bits = Vec::new();

    let mut w = WireWriter::with_capacity(
        aux.exact_call_attrs
            .len()
            .saturating_mul(72)
            .saturating_add(total_calls.saturating_mul(2))
            .saturating_add(aux.band0_intervals.len().saturating_mul(11))
            .saturating_add(aux.star_facts.len().saturating_mul(22))
            .saturating_add(256),
    );
    let has_zero_gq = !aux.zero_gq.is_empty();
    w.write_u8(AUX_V4_FLAG_BYTE_SHUFFLE | (u8::from(has_zero_gq) * AUX_V4_FLAG_ZERO_GQ));
    w.write_u32(len_u32(aux.exact_call_attrs.len(), "aux v4 group count")?);
    w.write_u32(len_u32(total_calls, "aux v4 total call count")?);

    for (&(modality, allele_uid), entries) in &aux.exact_call_attrs {
        let (gflags, const_gq) = classify_group(entries);
        w.write_u8(modality.as_u8());
        w.write_raw(&allele_uid.to_bytes());
        w.write_u32(len_u32(entries.len(), "aux v4 group entry count")?);
        w.write_u8(gflags);
        if gflags & GROUP_FLAG_CONST_GQ != 0 {
            w.write_u8(const_gq);
        }

        let need_gq = gflags & GROUP_FLAG_CONST_GQ == 0;
        let need_hom_bits = gflags & (GROUP_FLAG_ALL_HOM_FALSE | GROUP_FLAG_ALL_HOM_TRUE) == 0;
        let hom_base = hom_bits.len();
        if need_hom_bits {
            hom_bits.resize(hom_base.saturating_add(entries.len().div_ceil(8)), 0);
        }

        let mut prev_local = 0_u16;
        for (idx, &(local, gq, hom)) in entries.iter().enumerate() {
            let delta = if idx == 0 {
                local
            } else {
                local.saturating_sub(prev_local)
            };
            raw_deltas.extend_from_slice(&delta.to_le_bytes());
            if need_gq {
                gq_lane.push(gq);
            }
            if need_hom_bits && hom {
                let byte_idx = hom_base.saturating_add(idx / 8);
                if let Some(slot) = hom_bits.get_mut(byte_idx) {
                    *slot |= 1_u8 << (idx % 8);
                }
            }
            prev_local = local;
        }
    }

    w.write_raw(&byte_shuffle(&raw_deltas, 2)?);
    w.write_u32(len_u32(gq_lane.len(), "aux v4 gq lane length")?);
    w.write_raw(&gq_lane);
    w.write_u32(len_u32(hom_bits.len(), "aux v4 hom bitset length")?);
    w.write_raw(&hom_bits);

    encode_band0_v3(&aux.band0_intervals, &mut w)?;
    encode_star_facts_v4(&aux.star_facts, &mut w)?;
    write_rare_tail_v4(aux, &mut w)?;
    if has_zero_gq {
        write_zero_gq(&aux.zero_gq, &mut w)?;
    }
    Ok(w.into_bytes())
}

/// Local ids per modality and allele: `u32` count of lists, then per list the modality, the allele,
/// a `u32` count and the ascending `u16` ids.
fn write_zero_gq(lists: &ZeroGqMap, w: &mut WireWriter) -> Result<(), CoreError> {
    w.write_u32(len_u32(lists.len(), "aux v4 zero GQ lists")?);
    for ((modality, allele_uid), locals) in lists {
        w.write_u8(modality.as_u8());
        w.write_raw(&allele_uid.to_bytes());
        w.write_u32(len_u32(locals.len(), "aux v4 zero GQ calls")?);
        for local in locals {
            w.write_u16(*local);
        }
    }
    Ok(())
}

fn read_zero_gq(cur: &mut WireCursor<'_>) -> Result<ZeroGqMap, CoreError> {
    let mut out = ZeroGqMap::new();
    for _ in 0..cur.read_u32()? {
        let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
        let allele_uid = AlleleUid::from_bytes(cur.read_array::<{ AlleleUid::WIRE_LEN }>()?)?;
        let count = cur.read_u32()?;
        let mut locals = Vec::new();
        for _ in 0..count {
            locals.push(cur.read_u16()?);
        }
        if locals.is_empty() || !locals.is_sorted_by(|a, b| a < b) {
            return Err(CoreError::Codec(
                "TileAuxData v4 zero GQ calls are empty or not ascending".to_owned(),
            ));
        }
        out.insert((modality, allele_uid), locals);
    }
    Ok(out)
}

struct DecodedGroupHeadersV4 {
    headers: Vec<GroupHeaderV4>,
    expected_gq_len: usize,
    expected_hom_bytes: usize,
}

fn decode_group_headers_v4(
    cur: &mut WireCursor<'_>,
    group_count: usize,
    total_calls: usize,
) -> Result<DecodedGroupHeadersV4, CoreError> {
    let mut headers = Vec::with_capacity(group_count.min(cur.remaining() / AlleleUid::WIRE_LEN));
    let mut sum_counts = 0_usize;
    let mut expected_gq_len = 0_usize;
    let mut expected_hom_bytes = 0_usize;
    for _ in 0..group_count {
        let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
        let uid_raw = cur.read_array::<{ AlleleUid::WIRE_LEN }>()?;
        let allele_uid = AlleleUid::from_bytes(uid_raw)?;
        let count = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
            context: "aux v4 entry count",
        })?;
        let gflags = cur.read_u8()?;
        if gflags & !GROUP_KNOWN_FLAGS != 0 {
            return Err(CoreError::Codec(format!(
                "unknown TileAuxData v4 group flags {gflags:#04x}"
            )));
        }
        if (gflags & GROUP_FLAG_ALL_HOM_FALSE != 0) && (gflags & GROUP_FLAG_ALL_HOM_TRUE != 0) {
            return Err(CoreError::Codec(
                "contradictory TileAuxData v4 hom flags".to_owned(),
            ));
        }
        let const_gq = if gflags & GROUP_FLAG_CONST_GQ != 0 {
            cur.read_u8()?
        } else {
            expected_gq_len =
                expected_gq_len
                    .checked_add(count)
                    .ok_or(CoreError::IntegerOverflow {
                        context: "aux v4 gq lane length",
                    })?;
            0
        };
        if gflags & (GROUP_FLAG_ALL_HOM_FALSE | GROUP_FLAG_ALL_HOM_TRUE) == 0 {
            expected_hom_bytes = expected_hom_bytes.checked_add(count.div_ceil(8)).ok_or(
                CoreError::IntegerOverflow {
                    context: "aux v4 hom bitset length",
                },
            )?;
        }
        sum_counts = sum_counts
            .checked_add(count)
            .ok_or(CoreError::IntegerOverflow {
                context: "aux v4 entry count sum",
            })?;
        headers.push(GroupHeaderV4 {
            modality,
            allele_uid,
            count,
            flags: gflags,
            const_gq,
        });
    }
    if sum_counts != total_calls {
        return Err(CoreError::Codec(format!(
            "TileAuxData v4 call count mismatch: header sum {sum_counts} != total {total_calls}"
        )));
    }
    Ok(DecodedGroupHeadersV4 {
        headers,
        expected_gq_len,
        expected_hom_bytes,
    })
}

fn decode_exact_call_attrs_v4(
    headers: Vec<GroupHeaderV4>,
    delta_bytes: &[u8],
    gq_slice: &[u8],
    hom_slice: &[u8],
) -> Result<ExactCallAttrMap, CoreError> {
    let mut exact_call_attrs = ExactCallAttrMap::new();
    let mut call_off = 0_usize;
    let mut gq_off = 0_usize;
    let mut hom_byte_off = 0_usize;

    for hdr in headers {
        let mut entries = Vec::with_capacity(hdr.count);
        let const_gq = (hdr.flags & GROUP_FLAG_CONST_GQ) != 0;
        let all_hom_false = (hdr.flags & GROUP_FLAG_ALL_HOM_FALSE) != 0;
        let all_hom_true = (hdr.flags & GROUP_FLAG_ALL_HOM_TRUE) != 0;
        let mut prev_local = 0_u16;

        for idx in 0..hdr.count {
            let d_off = call_off.saturating_mul(2);
            let delta = u16::from_le_bytes([
                delta_bytes.get(d_off).copied().unwrap_or(0),
                delta_bytes
                    .get(d_off.saturating_add(1))
                    .copied()
                    .unwrap_or(0),
            ]);
            let local = if idx == 0 {
                delta
            } else {
                prev_local
                    .checked_add(delta)
                    .ok_or(CoreError::IntegerOverflow {
                        context: "aux v4 local_id decode",
                    })?
            };
            let gq = if const_gq {
                hdr.const_gq
            } else {
                let v = gq_slice.get(gq_off).copied().unwrap_or(0);
                gq_off = gq_off.saturating_add(1);
                v
            };
            let hom = if all_hom_false {
                false
            } else if all_hom_true {
                true
            } else {
                let byte = hom_slice
                    .get(hom_byte_off.saturating_add(idx / 8))
                    .copied()
                    .unwrap_or(0);
                ((byte >> (idx % 8)) & 1) != 0
            };
            entries.push((local, gq, hom));
            prev_local = local;
            call_off = call_off.saturating_add(1);
        }
        if !all_hom_false && !all_hom_true {
            hom_byte_off = hom_byte_off.saturating_add(hdr.count.div_ceil(8));
        }
        exact_call_attrs.insert((hdr.modality, hdr.allele_uid), entries);
    }
    Ok(exact_call_attrs)
}

pub(super) fn decode_binary_v4(bytes: &[u8]) -> Result<TileAuxData, CoreError> {
    let mut cur = WireCursor::new(bytes);
    let flags = cur.read_u8()?;
    if flags & !(AUX_V4_FLAG_BYTE_SHUFFLE | AUX_V4_FLAG_ZERO_GQ) != 0 {
        return Err(CoreError::Codec(format!(
            "unknown TileAuxData v4 flags {flags:#04x}"
        )));
    }
    let shuffled = (flags & AUX_V4_FLAG_BYTE_SHUFFLE) != 0;
    let group_count = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "aux v4 group count",
    })?;
    let total_calls = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "aux v4 total call count",
    })?;

    let decoded_hdrs = decode_group_headers_v4(&mut cur, group_count, total_calls)?;
    let delta_raw_len = total_calls
        .checked_mul(2)
        .ok_or(CoreError::IntegerOverflow {
            context: "aux v4 delta byte length",
        })?;
    let delta_slice = cur.read_slice(delta_raw_len)?;
    let unshuffled_deltas;
    let delta_bytes = if shuffled {
        unshuffled_deltas = byte_unshuffle(delta_slice, 2)?;
        unshuffled_deltas.as_slice()
    } else {
        delta_slice
    };

    let gq_len = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "aux v4 gq lane length",
    })?;
    if gq_len != decoded_hdrs.expected_gq_len {
        return Err(CoreError::Codec(format!(
            "TileAuxData v4 gq lane length {gq_len} != expected {}",
            decoded_hdrs.expected_gq_len
        )));
    }
    let gq_slice = cur.read_slice(gq_len)?;

    let hom_len = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "aux v4 hom bitset length",
    })?;
    if hom_len != decoded_hdrs.expected_hom_bytes {
        return Err(CoreError::Codec(format!(
            "TileAuxData v4 hom bitset length {hom_len} != expected {}",
            decoded_hdrs.expected_hom_bytes
        )));
    }
    let hom_slice = cur.read_slice(hom_len)?;

    let exact_call_attrs =
        decode_exact_call_attrs_v4(decoded_hdrs.headers, delta_bytes, gq_slice, hom_slice)?;
    let band0_intervals = decode_band0_v3(&mut cur, shuffled)?;
    let star_facts = decode_star_facts_v4(&mut cur, shuffled)?;
    let tail = read_rare_tail_v4(&mut cur)?;
    let zero_gq = if flags & AUX_V4_FLAG_ZERO_GQ != 0 {
        read_zero_gq(&mut cur)?
    } else {
        ZeroGqMap::new()
    };
    if !cur.is_eof() {
        return Err(CoreError::Codec(format!(
            "{} trailing bytes in TileAuxData v4 payload",
            cur.remaining()
        )));
    }
    Ok(TileAuxData {
        exact_call_attrs,
        zero_dosage_calls: tail.zero_dosage_calls,
        band0_intervals,
        star_facts,
        extra_somatic: tail.extra_somatic,
        zero_gq,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn oversized_counts_are_wire_errors_not_allocations() {
        // Flags, then u32::MAX groups or star-origin alleles in a payload of a few bytes.
        let mut groups = vec![0_u8];
        groups.extend_from_slice(&u32::MAX.to_le_bytes());
        groups.extend_from_slice(&[0; 4]);
        assert!(decode_binary_v4(&groups).is_err());
        let mut stars = Vec::new();
        stars.extend_from_slice(&u32::MAX.to_le_bytes());
        stars.extend_from_slice(&u32::MAX.to_le_bytes());
        assert!(decode_star_facts_v4(&mut WireCursor::new(&stars), false).is_err());
    }
}
