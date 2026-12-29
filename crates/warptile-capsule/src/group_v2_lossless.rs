//! Lossless Clinical columnar `SoA` record call lanes for contig group v2.

#[path = "group_v2_lossless_tags.rs"]
pub(crate) mod tags;

use std::collections::HashMap;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CapsuleVariantRecord, CoreError, GenotypeCall,
    LocusAnchor, LogHeteroplasmy, LogMicroVaf, PhaseInfo,
};

use self::tags::{ColumnarExtTagsReader, encode_columnar_ext_tags, encode_rowwise_ext_tags};
use crate::decode_limit::{DecodeBudget, fits_columnar_ext_tags};
use crate::group::GroupInput;
use crate::record_codec::{
    decode_partition, decode_ploidy, get_gt, get_local_alleles, get_phase, missing_from_presence,
    missing_presence_bits, partition_byte, put_gt, put_local_alleles, put_phase,
};
use crate::shared_tags::SharedTags;
use crate::wire_ext::{
    get_bytes, get_ext_tags, get_len, get_str, get_str_list, get_varint_u16, get_varint_u32,
    put_bytes, put_len, put_str, put_str_list,
};

pub(crate) const LFLAG_UNIFORM_PARTITION: u8 = 0x01;
pub(crate) const LFLAG_ALL_DEFAULT_PHASE: u8 = 0x02;
pub(crate) const LFLAG_SINGLE_FILTER: u8 = 0x04;
pub(crate) const LFLAG_UNIFORM_PRESENCE: u8 = 0x08;
pub(crate) const LFLAG_UNIFORM_SOURCE_ALT: u8 = 0x10;
/// Bit-9 `ext_tags` lane uses typed columnar + interned-key + deduplicated `INFO` encoding (#50).
pub(crate) const LFLAG_COLUMNAR_EXT_TAGS: u8 = 0x20;
pub(crate) const LFLAG_KNOWN_MASK: u8 = LFLAG_UNIFORM_PARTITION
    | LFLAG_ALL_DEFAULT_PHASE
    | LFLAG_SINGLE_FILTER
    | LFLAG_UNIFORM_PRESENCE
    | LFLAG_UNIFORM_SOURCE_ALT
    | LFLAG_COLUMNAR_EXT_TAGS;

const FAST_GT_ESCAPE: u8 = 0xFF;

fn fast_allele_code(allele: Option<u16>) -> Option<u8> {
    match allele {
        None => Some(0),
        Some(0) => Some(1),
        Some(1) => Some(2),
        Some(2) => Some(3),
        Some(3) => Some(4),
        Some(_) => None,
    }
}

const fn decode_fast_allele(code: u8) -> Option<u16> {
    match code {
        1 => Some(0),
        2 => Some(1),
        3 => Some(2),
        4 => Some(3),
        _ => None,
    }
}

fn encode_fast_gt(gt: &GenotypeCall) -> Option<u8> {
    match gt.alleles.as_slice() {
        [a, b] => {
            let ca = fast_allele_code(*a)?;
            let cb = fast_allele_code(*b)?;
            let base = ca * 5 + cb;
            Some(if gt.phased { 25 + base } else { base })
        }
        [a] => {
            let ca = fast_allele_code(*a)?;
            Some(if gt.phased { 55 + ca } else { 50 + ca })
        }
        [] => Some(if gt.phased { 61 } else { 60 }),
        _ => None,
    }
}

pub(crate) fn decode_fast_gt(
    code: u8,
    ext: &mut WireCursor<'_>,
) -> Result<GenotypeCall, CoreError> {
    match code {
        0..=24 => Ok(GenotypeCall {
            alleles: vec![decode_fast_allele(code / 5), decode_fast_allele(code % 5)],
            phased: false,
        }),
        25..=49 => {
            let c = code - 25;
            Ok(GenotypeCall {
                alleles: vec![decode_fast_allele(c / 5), decode_fast_allele(c % 5)],
                phased: true,
            })
        }
        50..=54 => Ok(GenotypeCall {
            alleles: vec![decode_fast_allele(code - 50)],
            phased: false,
        }),
        55..=59 => Ok(GenotypeCall {
            alleles: vec![decode_fast_allele(code - 55)],
            phased: true,
        }),
        60 => Ok(GenotypeCall {
            alleles: Vec::new(),
            phased: false,
        }),
        61 => Ok(GenotypeCall {
            alleles: Vec::new(),
            phased: true,
        }),
        FAST_GT_ESCAPE => get_gt(ext),
        other => Err(CoreError::Codec(format!("invalid fast GT code {other}"))),
    }
}

/// Returns `Some` only when shared tags are present and non-empty (`count > 0`).
fn non_empty_shared<'a>(slot: Option<&Option<SharedTags<'a>>>) -> Option<SharedTags<'a>> {
    slot.copied().flatten().filter(|s| s.count > 0)
}

/// `shared` tells that the record has tags besides its own.
fn record_presence(rec: &CapsuleVariantRecord, shared: bool) -> u16 {
    u16::from(rec.alt_depth.is_some())
        | (u16::from(rec.somatic_vaf.is_some()) << 1)
        | (u16::from(rec.heteroplasmy.is_some()) << 2)
        | (u16::from(rec.local_alleles.is_some()) << 3)
        | (u16::from(rec.record_id.is_some()) << 4)
        | (u16::from(rec.qual.is_some()) << 5)
        | (u16::from(rec.m5mc.is_some()) << 6)
        | (u16::from(rec.m5hmc.is_some()) << 7)
        | (u16::from(rec.ploidy_override.is_some()) << 8)
        | (u16::from(shared || !rec.ext_tags.is_empty()) << 9)
        | missing_presence_bits(rec.missing, 10)
}

pub(crate) fn check_presence(mask: u16) -> Result<u16, CoreError> {
    if mask >> 12 != 0 {
        return Err(CoreError::Codec(format!(
            "invalid lossless presence mask {mask:#x}"
        )));
    }
    Ok(mask)
}

fn phase_kind(phase: &PhaseInfo) -> u8 {
    if phase.phase_set.is_none() && phase.psl.is_empty() && phase.pso.is_empty() {
        u8::from(phase.phased)
    } else {
        2
    }
}

/// Encodes `LosslessClinical` per-record fields in columnar `SoA` layout (100% lossless).
#[allow(clippy::too_many_lines)]
pub(crate) fn encode_lossless_lanes(
    w: &mut WireWriter,
    input: &GroupInput<'_>,
) -> Result<(), CoreError> {
    let records = input.records.as_slice();
    let Some(first) = records.first() else {
        return Ok(());
    };
    let n = records.len();
    let first_part = partition_byte(first.partition);
    let uniform_part = records
        .iter()
        .all(|r| partition_byte(r.partition) == first_part);
    let all_default_phase = records.iter().all(|r| phase_kind(&r.phase) == 0);
    let first_src_alt = first.source_alt_index;
    let uniform_src_alt = records.iter().all(|r| r.source_alt_index == first_src_alt);
    let mut shared = input.shared.iter();
    let presence: Vec<u16> = records
        .iter()
        .map(|r| record_presence(r, non_empty_shared(shared.next()).is_some()))
        .collect();
    let first_presence = presence.first().copied().unwrap_or(0);
    let uniform_presence = presence.iter().all(|&p| p == first_presence);

    let mut filter_table: Vec<&[String]> = Vec::new();
    let mut filter_map: HashMap<&[String], u64> = HashMap::new();
    let mut filter_indices = Vec::with_capacity(n);
    for rec in records {
        let slice = rec.filter.as_slice();
        let idx = if let Some(&existing) = filter_map.get(slice) {
            existing
        } else {
            let next = crate::wire_ext::len_u64(filter_table.len())?;
            filter_table.push(slice);
            filter_map.insert(slice, next);
            next
        };
        filter_indices.push(idx);
    }
    let single_filter = filter_table.len() <= 1;

    let mut lflags = 0_u8;
    if uniform_part {
        lflags |= LFLAG_UNIFORM_PARTITION;
    }
    if all_default_phase {
        lflags |= LFLAG_ALL_DEFAULT_PHASE;
    }
    if single_filter {
        lflags |= LFLAG_SINGLE_FILTER;
    }
    if uniform_presence {
        lflags |= LFLAG_UNIFORM_PRESENCE;
    }
    if uniform_src_alt {
        lflags |= LFLAG_UNIFORM_SOURCE_ALT;
    }

    let mut body = WireWriter::new();
    if uniform_part {
        body.write_u8(first_part);
    } else {
        for rec in records {
            body.write_u8(partition_byte(rec.partition));
        }
    }

    let mut gt_fast = Vec::with_capacity(n);
    let mut gt_ext = WireWriter::new();
    for rec in records {
        if let Some(code) = encode_fast_gt(&rec.gt) {
            gt_fast.push(code);
        } else {
            gt_fast.push(FAST_GT_ESCAPE);
            put_gt(&mut gt_ext, &rec.gt)?;
        }
    }
    body.write_raw(&gt_fast);
    put_bytes(&mut body, gt_ext.as_slice())?;

    if !all_default_phase {
        let mut p_kinds = Vec::with_capacity(n);
        let mut p_ext = WireWriter::new();
        for rec in records {
            let k = phase_kind(&rec.phase);
            p_kinds.push(k);
            if k == 2 {
                put_phase(&mut p_ext, &rec.phase)?;
            }
        }
        body.write_raw(&p_kinds);
        put_bytes(&mut body, p_ext.as_slice())?;
    }

    put_len(&mut body, filter_table.len())?;
    for flt in &filter_table {
        put_str_list(&mut body, flt)?;
    }
    if !single_filter {
        let mut flt_w = WireWriter::new();
        for idx in filter_indices {
            flt_w.write_varint_u64(idx);
        }
        put_bytes(&mut body, flt_w.as_slice())?;
    }

    let mut gq_lane = Vec::with_capacity(n);
    let mut dp_w = WireWriter::new();
    for rec in records {
        gq_lane.push(rec.gq);
        dp_w.write_varint_u64(u64::from(rec.dp));
    }
    body.write_raw(&gq_lane);
    put_bytes(&mut body, dp_w.as_slice())?;

    if uniform_src_alt {
        body.write_varint_u64(u64::from(first_src_alt));
    } else {
        let mut sa_w = WireWriter::new();
        for rec in records {
            sa_w.write_varint_u64(u64::from(rec.source_alt_index));
        }
        put_bytes(&mut body, sa_w.as_slice())?;
    }

    let mut union_mask = 0_u16;
    if uniform_presence {
        union_mask = first_presence;
        body.write_varint_u64(u64::from(first_presence));
    } else {
        let mut pr_w = WireWriter::new();
        for mask in presence {
            union_mask |= mask;
            pr_w.write_varint_u64(u64::from(mask));
        }
        put_bytes(&mut body, pr_w.as_slice())?;
    }

    encode_optional_lanes(&mut body, input, union_mask)?;
    if union_mask & (1 << 9) != 0 {
        let mut col_buf = WireWriter::new();
        let col_charged = encode_columnar_ext_tags(&mut col_buf, records, &input.shared)?;
        let payload_lb = w
            .len()
            .saturating_add(1)
            .saturating_add(body.len())
            .saturating_add(col_buf.len());
        if fits_columnar_ext_tags(input, payload_lb, col_charged) {
            lflags |= LFLAG_COLUMNAR_EXT_TAGS;
            w.write_u8(lflags);
            w.write_raw(body.as_slice());
            w.write_raw(col_buf.as_slice());
        } else {
            w.write_u8(lflags);
            w.write_raw(body.as_slice());
            encode_rowwise_ext_tags(w, records, &input.shared)?;
        }
    } else {
        w.write_u8(lflags);
        w.write_raw(body.as_slice());
    }
    Ok(())
}

fn encode_optional_lanes(
    w: &mut WireWriter,
    input: &GroupInput<'_>,
    union_mask: u16,
) -> Result<(), CoreError> {
    let records = input.records.as_slice();
    if union_mask & (1 << 0) != 0 {
        let mut sub = WireWriter::new();
        for rec in records {
            if let Some(ad) = rec.alt_depth {
                sub.write_varint_u64(u64::from(ad));
            }
        }
        put_bytes(w, sub.as_slice())?;
    }
    if union_mask & (1 << 1) != 0 {
        let mut sub = Vec::new();
        for rec in records {
            if let Some(v) = rec.somatic_vaf {
                sub.push(v.0);
            }
        }
        put_bytes(w, &sub)?;
    }
    if union_mask & (1 << 2) != 0 {
        let mut sub = Vec::new();
        for rec in records {
            if let Some(h) = rec.heteroplasmy {
                sub.push(h.0);
            }
        }
        put_bytes(w, &sub)?;
    }
    if union_mask & (1 << 3) != 0 {
        let mut sub = WireWriter::new();
        for rec in records {
            if let Some(la) = &rec.local_alleles {
                put_local_alleles(&mut sub, la)?;
            }
        }
        put_bytes(w, sub.as_slice())?;
    }
    if union_mask & (1 << 4) != 0 {
        let mut sub = WireWriter::new();
        for rec in records {
            if let Some(id) = &rec.record_id {
                put_str(&mut sub, id)?;
            }
        }
        put_bytes(w, sub.as_slice())?;
    }
    if union_mask & (1 << 5) != 0 {
        let mut sub = WireWriter::new();
        for rec in records {
            if let Some(q) = rec.qual {
                sub.write_f32(q);
            }
        }
        put_bytes(w, sub.as_slice())?;
    }
    if union_mask & (1 << 6) != 0 {
        let mut sub = Vec::new();
        for rec in records {
            if let Some(m) = rec.m5mc {
                sub.push(m);
            }
        }
        put_bytes(w, &sub)?;
    }
    if union_mask & (1 << 7) != 0 {
        let mut sub = Vec::new();
        for rec in records {
            if let Some(m) = rec.m5hmc {
                sub.push(m);
            }
        }
        put_bytes(w, &sub)?;
    }
    if union_mask & (1 << 8) != 0 {
        let mut sub = Vec::new();
        for rec in records {
            if let Some(p) = rec.ploidy_override {
                sub.push(p.copy_count());
            }
        }
        put_bytes(w, &sub)?;
    }
    Ok(())
}

/// Decodes `LosslessClinical` `SoA` lanes and zips them into full [`CapsuleVariantRecord`]s.
#[allow(clippy::too_many_lines)]
pub(crate) fn decode_lossless_lanes(
    cur: &mut WireCursor<'_>,
    identities: Vec<(AlleleUid, LocusAnchor, AllelePayload, AlleleFlags)>,
    budget: &mut DecodeBudget,
) -> Result<Vec<CapsuleVariantRecord>, CoreError> {
    let n = identities.len();
    let lflags = cur.read_u8()?;
    if lflags & !LFLAG_KNOWN_MASK != 0 {
        return Err(CoreError::Codec(format!(
            "unknown lossless lane flags {lflags:#04x}"
        )));
    }
    let uniform_part = if lflags & LFLAG_UNIFORM_PARTITION != 0 {
        Some(decode_partition(cur.read_u8()?)?)
    } else {
        None
    };
    let part_bytes = if uniform_part.is_none() {
        cur.read_slice(n)?
    } else {
        &[]
    };

    let gt_fast = cur.read_slice(n)?;
    let mut gt_ext = WireCursor::new(get_bytes(cur)?);

    let (phase_kinds, mut phase_ext) = if lflags & LFLAG_ALL_DEFAULT_PHASE != 0 {
        (&[][..], WireCursor::new(&[]))
    } else {
        (cur.read_slice(n)?, WireCursor::new(get_bytes(cur)?))
    };

    let n_filters = get_len(cur, 1)?;
    let mut filter_table = Vec::with_capacity(n_filters);
    for _ in 0..n_filters {
        filter_table.push(get_str_list(cur)?);
    }
    let mut filter_idx_cur = if lflags & LFLAG_SINGLE_FILTER != 0 {
        None
    } else {
        Some(WireCursor::new(get_bytes(cur)?))
    };

    let gq_lane = cur.read_slice(n)?;
    let mut dp_cur = WireCursor::new(get_bytes(cur)?);

    let (uniform_src_alt, mut src_alt_cur) = if lflags & LFLAG_UNIFORM_SOURCE_ALT != 0 {
        (Some(get_varint_u16(cur)?), None)
    } else {
        (None, Some(WireCursor::new(get_bytes(cur)?)))
    };

    let mut presences = Vec::with_capacity(n);
    let mut union_mask = 0_u16;
    if lflags & LFLAG_UNIFORM_PRESENCE != 0 {
        let mask = check_presence(get_varint_u16(cur)?)?;
        union_mask = mask;
        presences.resize(n, mask);
    } else {
        let mut pr_cur = WireCursor::new(get_bytes(cur)?);
        for _ in 0..n {
            let mask = check_presence(get_varint_u16(&mut pr_cur)?)?;
            union_mask |= mask;
            presences.push(mask);
        }
        if !pr_cur.is_eof() {
            return Err(CoreError::Codec(
                "trailing bytes in presence lane".to_owned(),
            ));
        }
    }

    let mut opt_cursors: [WireCursor<'_>; 10] = std::array::from_fn(|_| WireCursor::new(&[]));
    for (bit, slot) in opt_cursors.iter_mut().enumerate() {
        if union_mask & (1_u16 << bit) != 0 {
            *slot = WireCursor::new(get_bytes(cur)?);
        }
    }
    let columnar_tags = lflags & LFLAG_COLUMNAR_EXT_TAGS != 0 && union_mask & (1 << 9) != 0;
    let mut col_tags_reader = if columnar_tags {
        let lane = opt_cursors[9].read_slice(opt_cursors[9].remaining())?;
        Some(ColumnarExtTagsReader::open(lane, budget)?)
    } else {
        None
    };

    let mut out = Vec::with_capacity(n);
    for (i, (allele_uid, anchor, payload, flags)) in identities.into_iter().enumerate() {
        let partition = match uniform_part {
            Some(p) => p,
            None => decode_partition(part_bytes.get(i).copied().unwrap_or(0))?,
        };
        let gt = decode_fast_gt(gt_fast.get(i).copied().unwrap_or(0), &mut gt_ext)?;
        let phase = if lflags & LFLAG_ALL_DEFAULT_PHASE != 0 {
            PhaseInfo::default()
        } else {
            match phase_kinds.get(i).copied().unwrap_or(0) {
                0 => PhaseInfo::default(),
                1 => PhaseInfo {
                    phased: true,
                    ..PhaseInfo::default()
                },
                2 => get_phase(&mut phase_ext)?,
                other => {
                    return Err(CoreError::Codec(format!("invalid phase kind {other}")));
                }
            }
        };
        let flt_idx = match filter_idx_cur.as_mut() {
            Some(c) => {
                usize::try_from(c.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
                    context: "filter table index (usize)",
                })?
            }
            None => 0,
        };
        let shared_filter = filter_table
            .get(flt_idx)
            .ok_or_else(|| CoreError::Codec(format!("filter index {flt_idx} out of range")))?;
        budget.charge_filter(shared_filter)?;
        let filter = shared_filter.clone();
        let gq = gq_lane.get(i).copied().unwrap_or(0);
        let dp = get_varint_u32(&mut dp_cur)?;
        let source_alt_index = match uniform_src_alt {
            Some(v) => v,
            None => match src_alt_cur.as_mut() {
                Some(c) => get_varint_u16(c)?,
                None => 0,
            },
        };
        let mask = presences.get(i).copied().unwrap_or(0);
        let has = |bit: u16| mask & (1 << bit) != 0;
        let alt_depth = if has(0) {
            Some(get_varint_u32(&mut opt_cursors[0])?)
        } else {
            None
        };
        let somatic_vaf = if has(1) {
            Some(LogMicroVaf(opt_cursors[1].read_u8()?))
        } else {
            None
        };
        let heteroplasmy = if has(2) {
            Some(LogHeteroplasmy(opt_cursors[2].read_u8()?))
        } else {
            None
        };
        let local_alleles = if has(3) {
            Some(get_local_alleles(&mut opt_cursors[3])?)
        } else {
            None
        };
        let record_id = if has(4) {
            Some(get_str(&mut opt_cursors[4])?)
        } else {
            None
        };
        let qual = if has(5) {
            Some(opt_cursors[5].read_f32()?)
        } else {
            None
        };
        let methyl_c = if has(6) {
            Some(opt_cursors[6].read_u8()?)
        } else {
            None
        };
        let hydroxy_mc = if has(7) {
            Some(opt_cursors[7].read_u8()?)
        } else {
            None
        };
        let ploidy_override = if has(8) {
            Some(decode_ploidy(opt_cursors[8].read_u8()?)?)
        } else {
            None
        };
        let ext_tags = if has(9) {
            if let Some(reader) = col_tags_reader.as_mut() {
                reader.next_record(budget)?
            } else {
                get_ext_tags(&mut opt_cursors[9])?
            }
        } else {
            Vec::new()
        };
        out.push(CapsuleVariantRecord {
            allele_uid,
            anchor,
            payload,
            flags,
            partition,
            gt,
            phase,
            filter,
            gq,
            dp,
            alt_depth,
            somatic_vaf,
            heteroplasmy,
            local_alleles,
            source_alt_index,
            record_id,
            qual,
            m5mc: methyl_c,
            m5hmc: hydroxy_mc,
            ploidy_override,
            missing: missing_from_presence(mask, 10),
            ext_tags,
        });
    }

    let sub_eof = gt_ext.is_eof()
        && phase_ext.is_eof()
        && filter_idx_cur.as_ref().is_none_or(WireCursor::is_eof)
        && dp_cur.is_eof()
        && src_alt_cur.as_ref().is_none_or(WireCursor::is_eof)
        && opt_cursors.iter().all(WireCursor::is_eof)
        && col_tags_reader
            .as_ref()
            .is_none_or(ColumnarExtTagsReader::is_eof);
    if !sub_eof {
        return Err(CoreError::Codec(
            "trailing bytes in lossless SoA lanes".to_owned(),
        ));
    }
    Ok(out)
}
