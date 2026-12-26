//! Columnar Structure-of-Arrays (`SoA`) contig-group payload codec (`GROUP_VERSION_V2 = 2`).
//!
//! Compared to v1 (`group.rs`), v2 separates every field into homogeneous columnar lanes so both
//! per-capsule Zstd and outer `.blob` v2 shared-dictionary Zstd exploit cross-record correlation:
//!
//! - Unsigned varint delta-coded positions (falling back to `ZigZag` only for unsorted input),
//! - 4-bit packed allele-kind nibbles (`2` per byte),
//! - Omitted constant columns (single coordinate system, canonical UIDs, uniform flags/partition/
//!   filter/presence/source-ALT, default phase, all-zero `LPL`),
//! - Exact `ad_alt_u8` + sparse exception reconstruction of `PackedQuality.vaf`,
//! - Band-only `SoA` `ref_blocks` (unsigned start/len varints + 2-bit packed bands) in
//!   `QuantizedBiobank` mode and full `SoA` `ref_blocks` in `LosslessClinical` mode.

use std::collections::HashMap;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, ContigId, CoordSystemDigest, CoreError, LocusAnchor,
};

use crate::decode_limit::DecodeBudget;
use crate::format::CapsuleMode;
use crate::group::{DecodedGroup, GroupInput, GroupRecords, table_ref};
use crate::group_v2_lossless::{decode_lossless_lanes, encode_lossless_lanes};
use crate::group_v2_quant::{
    decode_quantized_lanes, decode_ref_attrs, decode_ref_blocks_v2, decode_ref_marks,
    decode_spanning_and_witnesses, encode_quantized_lanes, encode_ref_attrs, encode_ref_blocks_v2,
    encode_ref_marks, encode_spanning_and_witnesses, pack_nibbles, ref_attr_byte, unpack_nibbles,
};
use crate::group_v2_reads::{lossless_reads, quantized_reads};
use crate::reads::CallReads;
use crate::record_codec::{
    TAG_GRAPH_SNARL, TAG_LINEAR_INDEL, TAG_LINEAR_OTHER, TAG_REGION_REPEAT, decode_payload,
    encode_payload, payload_snv_code, snv_bases,
};
use crate::uid_cache::{compute_allele_uid_cached, is_canonical_uid_cached};
use crate::wire_ext::{
    get_bytes, get_delta, get_len, get_uid, get_varint_u16, get_varint_u32, len_u64, put_bytes,
    put_delta, put_len, put_uid,
};

/// Contig-group payload format version 2 (Columnar `SoA`).
pub(crate) const GROUP_VERSION_V2: u8 = 2;

const GFLAG_POS_UNSIGNED: u8 = 0x01;
const GFLAG_SINGLE_COORD: u8 = 0x02;
const GFLAG_HAS_EXPLICIT_UIDS: u8 = 0x04;
const GFLAG_UNIFORM_FLAGS: u8 = 0x08;
const GFLAG_REF_UNSIGNED: u8 = 0x10;
/// A ref-block attribute lane (missing quality, ploidy, evidence scope) follows the block lanes.
const GFLAG_REF_ATTRS: u8 = 0x20;
/// A lane follows that marks reference blocks made of listed calls or of one-copy calls.
const GFLAG_REF_MARKS: u8 = 0x40;
const GFLAG_KNOWN_MASK: u8 = GFLAG_POS_UNSIGNED
    | GFLAG_SINGLE_COORD
    | GFLAG_HAS_EXPLICIT_UIDS
    | GFLAG_UNIFORM_FLAGS
    | GFLAG_REF_UNSIGNED
    | GFLAG_REF_ATTRS
    | GFLAG_REF_MARKS;

const fn mode_byte(mode: CapsuleMode) -> u8 {
    match mode {
        CapsuleMode::LosslessClinical => 0,
        CapsuleMode::QuantizedBiobank => 1,
    }
}

fn record_pos_and_code(rec: &warptile_core::CapsuleVariantRecord) -> (u32, u8) {
    match &rec.anchor {
        LocusAnchor::Linear {
            pos_0based,
            ref_len,
            ..
        } => {
            let code = match (payload_snv_code(&rec.payload), &rec.payload) {
                (Some(c), _) if *ref_len == 1 => c,
                (_, AllelePayload::LinearAlt { .. }) => TAG_LINEAR_INDEL,
                _ => TAG_LINEAR_OTHER,
            };
            (*pos_0based, code)
        }
        LocusAnchor::RegionRepeat { start_0based, .. } => (*start_0based, TAG_REGION_REPEAT),
        LocusAnchor::GraphSnarl { .. } => (0, TAG_GRAPH_SNARL),
    }
}

#[derive(Default)]
struct Tables<'a> {
    coords: Vec<CoordSystemDigest>,
    coord_idx: HashMap<CoordSystemDigest, u64>,
    payloads: Vec<&'a AllelePayload>,
    payload_idx: HashMap<&'a AllelePayload, u64>,
}

impl<'a> Tables<'a> {
    fn coord(&mut self, digest: CoordSystemDigest) -> Result<u64, CoreError> {
        if let Some(&idx) = self.coord_idx.get(&digest) {
            return Ok(idx);
        }
        let idx = len_u64(self.coords.len())?;
        self.coords.push(digest);
        self.coord_idx.insert(digest, idx);
        Ok(idx)
    }

    fn payload(&mut self, payload: &'a AllelePayload) -> Result<u64, CoreError> {
        if let Some(&idx) = self.payload_idx.get(payload) {
            return Ok(idx);
        }
        let idx = len_u64(self.payloads.len())?;
        self.payloads.push(payload);
        self.payload_idx.insert(payload, idx);
        Ok(idx)
    }
}

fn is_ref_blocks_non_overlapping(blocks: &[&warptile_core::ReferenceBlockInterval]) -> bool {
    let mut prev_end = 0_u32;
    for block in blocks {
        if block.start_0based < prev_end || block.end_0based_excl < block.start_0based {
            return false;
        }
        prev_end = block.end_0based_excl;
    }
    true
}

/// Encodes one contig group's plaintext payload using columnar `SoA` `group v2`.
#[allow(clippy::too_many_lines)]
pub(crate) fn encode_group_v2(
    input: &GroupInput<'_>,
    mode: CapsuleMode,
) -> Result<Vec<u8>, CoreError> {
    let n_records = input.records.len();
    let mut tables = Tables::default();
    let mut positions = Vec::with_capacity(n_records);
    let mut kinds = Vec::with_capacity(n_records);
    let mut coord_indices = Vec::with_capacity(n_records);
    let mut anchor_ext = WireWriter::new();
    let mut payload_indices = WireWriter::new();
    let mut explicit_uids: Vec<(usize, AlleleUid)> = Vec::new();
    let mut pos_unsigned = true;
    let mut prev_pos = 0_u32;

    for (idx, rec) in input.records.iter().enumerate() {
        let (pos, code) = record_pos_and_code(rec);
        if pos < prev_pos {
            pos_unsigned = false;
        }
        prev_pos = pos;
        positions.push(pos);
        kinds.push(code);
        coord_indices.push(tables.coord(rec.allele_uid.coord_system)?);
        match &rec.anchor {
            LocusAnchor::Linear { ref_len, .. } if code >= TAG_LINEAR_INDEL => {
                anchor_ext.write_varint_u64(u64::from(*ref_len));
            }
            LocusAnchor::RegionRepeat {
                start_0based,
                end_0based,
                motif_digest,
                ..
            } => {
                put_delta(&mut anchor_ext, *start_0based, *end_0based);
                anchor_ext.write_raw(motif_digest);
            }
            LocusAnchor::GraphSnarl {
                start_node_id,
                start_orient_rev,
                end_node_id,
                end_orient_rev,
            } => {
                anchor_ext.write_varint_u64(*start_node_id);
                anchor_ext.write_varint_u64(*end_node_id);
                anchor_ext.write_u8(u8::from(*start_orient_rev) | (u8::from(*end_orient_rev) << 1));
            }
            LocusAnchor::Linear { .. } => {}
        }
        if code >= TAG_LINEAR_INDEL {
            payload_indices.write_varint_u64(tables.payload(&rec.payload)?);
        }
        if !is_canonical_uid_cached(rec.allele_uid, &rec.anchor, &rec.payload) {
            explicit_uids.push((idx, rec.allele_uid));
        }
    }

    let single_coord = tables.coords.len() <= 1;
    let uniform_flags = input
        .records
        .first()
        .is_none_or(|first| input.records.iter().all(|r| r.flags == first.flags));
    let ref_unsigned = is_ref_blocks_non_overlapping(&input.ref_blocks);

    let mut gflags = 0_u8;
    if pos_unsigned {
        gflags |= GFLAG_POS_UNSIGNED;
    }
    if single_coord {
        gflags |= GFLAG_SINGLE_COORD;
    }
    if !explicit_uids.is_empty() {
        gflags |= GFLAG_HAS_EXPLICIT_UIDS;
    }
    if uniform_flags {
        gflags |= GFLAG_UNIFORM_FLAGS;
    }
    if ref_unsigned {
        gflags |= GFLAG_REF_UNSIGNED;
    }
    let has_ref_attrs = input.ref_blocks.iter().any(|b| ref_attr_byte(b.attrs) != 0);
    if has_ref_attrs {
        gflags |= GFLAG_REF_ATTRS;
    }
    let has_marks = input
        .ref_blocks
        .iter()
        .any(|b| b.attrs.listed || !b.attrs.one_copy.is_unknown());
    if has_marks {
        gflags |= GFLAG_REF_MARKS;
    }

    let mut w = WireWriter::new();
    w.write_u8(GROUP_VERSION_V2);
    w.write_u8(mode_byte(mode));
    w.write_u8(gflags);
    put_len(&mut w, n_records)?;
    put_len(&mut w, input.ref_blocks.len())?;
    put_len(&mut w, input.spanning.len())?;
    put_len(&mut w, input.witnesses.len())?;

    put_len(&mut w, tables.coords.len())?;
    for coord in &tables.coords {
        w.write_raw(&coord.0);
    }
    put_len(&mut w, tables.payloads.len())?;
    for payload in &tables.payloads {
        encode_payload(&mut w, payload)?;
    }

    if n_records > 0 {
        let mut pos_w = WireWriter::new();
        let mut prev = 0_u32;
        for &pos in &positions {
            if pos_unsigned {
                pos_w.write_varint_u64(u64::from(pos.saturating_sub(prev)));
            } else {
                put_delta(&mut pos_w, prev, pos);
            }
            prev = pos;
        }
        put_bytes(&mut w, pos_w.as_slice())?;
        w.write_raw(&pack_nibbles(&kinds));
        put_bytes(&mut w, anchor_ext.as_slice())?;
        put_bytes(&mut w, payload_indices.as_slice())?;
        if !single_coord {
            let mut coord_w = WireWriter::new();
            for idx in coord_indices {
                coord_w.write_varint_u64(idx);
            }
            put_bytes(&mut w, coord_w.as_slice())?;
        }
        if uniform_flags {
            let bits = input.records.first().map_or(0, |r| r.flags.bits());
            w.write_varint_u64(u64::from(bits));
        } else {
            let mut flg_w = WireWriter::new();
            for rec in &input.records {
                flg_w.write_varint_u64(u64::from(rec.flags.bits()));
            }
            put_bytes(&mut w, flg_w.as_slice())?;
        }
        if !explicit_uids.is_empty() {
            put_len(&mut w, explicit_uids.len())?;
            let mut prev_idx = 0_usize;
            for (idx, uid) in explicit_uids {
                put_len(&mut w, idx.saturating_sub(prev_idx))?;
                put_uid(&mut w, uid);
                prev_idx = idx;
            }
        }
        match mode {
            CapsuleMode::LosslessClinical => encode_lossless_lanes(&mut w, &input.records)?,
            CapsuleMode::QuantizedBiobank => {
                encode_quantized_lanes(&mut w, &input.records, &positions)?;
            }
        }
    }

    encode_ref_blocks_v2(&mut w, &input.ref_blocks, mode, ref_unsigned)?;
    if has_ref_attrs {
        encode_ref_attrs(&mut w, &input.ref_blocks)?;
    }
    if has_marks {
        encode_ref_marks(&mut w, &input.ref_blocks)?;
    }
    if !input.spanning.is_empty() || !input.witnesses.is_empty() {
        let mut uid_index: HashMap<AlleleUid, u64> = HashMap::with_capacity(n_records);
        for (idx, rec) in (1_u64..).zip(input.records.iter()) {
            uid_index.entry(rec.allele_uid).or_insert(idx);
        }
        encode_spanning_and_witnesses(&mut w, &input.spanning, &input.witnesses, &uid_index);
    }
    Ok(w.into_bytes())
}

/// What precedes the lanes of a group.
pub(crate) struct GroupHead {
    gflags: u8,
    pub(crate) n_records: usize,
    n_blocks: usize,
    n_spans: usize,
    n_witnesses: usize,
    coords: Vec<CoordSystemDigest>,
    payloads: Vec<AllelePayload>,
}

/// Allele, anchor, payload and flags of a record.
pub(crate) type Identity = (AlleleUid, LocusAnchor, AllelePayload, AlleleFlags);

pub(crate) fn decode_head<'b>(
    bytes: &'b [u8],
    mode: CapsuleMode,
    budget: &mut DecodeBudget,
) -> Result<(GroupHead, WireCursor<'b>), CoreError> {
    let mut cur = WireCursor::new(bytes);
    if cur.read_u8()? != GROUP_VERSION_V2 {
        return Err(CoreError::Codec(
            "unsupported contig group v2 version".to_owned(),
        ));
    }
    if cur.read_u8()? != mode_byte(mode) {
        return Err(CoreError::Codec("contig group mode mismatch".to_owned()));
    }
    let gflags = cur.read_u8()?;
    if gflags & !GFLAG_KNOWN_MASK != 0 {
        return Err(CoreError::Codec(format!(
            "unknown contig group v2 flags {gflags:#04x}"
        )));
    }

    let n_records = get_len(&mut cur, 0)?;
    let n_blocks = get_len(&mut cur, 0)?;
    let n_spans = get_len(&mut cur, 0)?;
    let n_witnesses = get_len(&mut cur, 0)?;
    budget.charge_counts(n_records, n_blocks, n_spans, n_witnesses)?;

    let n_coords = get_len(&mut cur, 24)?;
    let mut coords = Vec::with_capacity(n_coords);
    for _ in 0..n_coords {
        coords.push(CoordSystemDigest(cur.read_array::<24>()?));
    }
    let n_payloads = get_len(&mut cur, 1)?;
    let mut payloads = Vec::with_capacity(n_payloads);
    for _ in 0..n_payloads {
        payloads.push(decode_payload(&mut cur)?);
    }

    let head = GroupHead {
        gflags,
        n_records,
        n_blocks,
        n_spans,
        n_witnesses,
        coords,
        payloads,
    };
    Ok((head, cur))
}

/// Decodes the identity lanes, which a group without records lacks. Calls `each`
/// with the index and identity of every record but those of positions that are not `wanted`, and
/// returns the positions of all.
#[allow(clippy::too_many_lines)]
pub(crate) fn decode_identities(
    cur: &mut WireCursor<'_>,
    contig: ContigId,
    head: &GroupHead,
    budget: &mut DecodeBudget,
    wanted: impl Fn(u32) -> bool,
    mut each: impl FnMut(usize, Identity),
) -> Result<Vec<u32>, CoreError> {
    let n_records = head.n_records;
    let mut positions = Vec::with_capacity(n_records);
    let pos_unsigned = head.gflags & GFLAG_POS_UNSIGNED != 0;
    let single_coord = head.gflags & GFLAG_SINGLE_COORD != 0;
    let has_explicit_uids = head.gflags & GFLAG_HAS_EXPLICIT_UIDS != 0;
    let uniform_flags = head.gflags & GFLAG_UNIFORM_FLAGS != 0;
    let mut pos_cur = WireCursor::new(get_bytes(cur)?);
    let kinds = unpack_nibbles(cur.read_slice(n_records.div_ceil(2))?, n_records)?;
    let mut anchor_ext = WireCursor::new(get_bytes(cur)?);
    let mut payload_idx_cur = WireCursor::new(get_bytes(cur)?);
    let mut coord_idx_cur = if single_coord {
        None
    } else {
        Some(WireCursor::new(get_bytes(cur)?))
    };
    let (uniform_flag_val, mut flag_cur) = if uniform_flags {
        (
            Some(AlleleFlags::from_bits_retain(get_varint_u16(cur)?)),
            None,
        )
    } else {
        (None, Some(WireCursor::new(get_bytes(cur)?)))
    };
    let mut explicit_uids: Vec<(usize, AlleleUid)> = Vec::new();
    if has_explicit_uids {
        let n_exp = get_len(cur, AlleleUid::WIRE_LEN + 1)?;
        explicit_uids.reserve(n_exp);
        let mut idx = 0_usize;
        for i in 0..n_exp {
            let delta = get_len(cur, 0)?;
            idx = idx.checked_add(delta).ok_or(CoreError::IntegerOverflow {
                context: "explicit UID record index",
            })?;
            if i > 0 && delta == 0 {
                return Err(CoreError::Codec(
                    "duplicate explicit UID record index".to_owned(),
                ));
            }
            if idx >= n_records {
                return Err(CoreError::Codec(format!(
                    "explicit UID index {idx} out of range for {n_records} records"
                )));
            }
            explicit_uids.push((idx, get_uid(cur)?));
        }
    }

    let mut exp_iter = explicit_uids.into_iter().peekable();
    let mut prev_pos = 0_u32;
    for (rec_idx, code) in kinds.into_iter().enumerate() {
        let pos = if pos_unsigned {
            let delta = get_varint_u32(&mut pos_cur)?;
            prev_pos
                .checked_add(delta)
                .ok_or(CoreError::IntegerOverflow {
                    context: "record position coordinate",
                })?
        } else {
            get_delta(&mut pos_cur, prev_pos)?
        };
        prev_pos = pos;
        positions.push(pos);

        let coord_i = match coord_idx_cur.as_mut() {
            Some(c) => c.read_varint_u64()?,
            None => 0,
        };
        let coord = *table_ref(&head.coords, coord_i, "coordinate system")?;
        let anchor = match code {
            TAG_REGION_REPEAT => LocusAnchor::RegionRepeat {
                contig,
                start_0based: pos,
                end_0based: get_delta(&mut anchor_ext, pos)?,
                motif_digest: anchor_ext.read_array::<8>()?,
            },
            TAG_GRAPH_SNARL => {
                let start_node_id = anchor_ext.read_varint_u64()?;
                let end_node_id = anchor_ext.read_varint_u64()?;
                let orient = anchor_ext.read_u8()?;
                if orient & !0x03 != 0 {
                    return Err(CoreError::Codec(format!(
                        "invalid graph snarl orient bits {orient:#04x}"
                    )));
                }
                LocusAnchor::GraphSnarl {
                    start_node_id,
                    start_orient_rev: orient & 1 != 0,
                    end_node_id,
                    end_orient_rev: orient & 2 != 0,
                }
            }
            TAG_LINEAR_INDEL | TAG_LINEAR_OTHER => LocusAnchor::Linear {
                contig,
                pos_0based: pos,
                ref_len: get_varint_u32(&mut anchor_ext)?,
            },
            _ => LocusAnchor::Linear {
                contig,
                pos_0based: pos,
                ref_len: 1,
            },
        };
        let payload_idx = if code >= TAG_LINEAR_INDEL {
            payload_idx_cur.read_varint_u64()?
        } else {
            0
        };
        let flags = match uniform_flag_val {
            Some(f) => f,
            None => match flag_cur.as_mut() {
                Some(c) => AlleleFlags::from_bits_retain(get_varint_u16(c)?),
                None => AlleleFlags::empty(),
            },
        };
        let explicit = exp_iter.next_if(|(explicit, _)| *explicit == rec_idx);
        if explicit.is_none() && code != TAG_GRAPH_SNARL && !wanted(pos) {
            continue;
        }
        let payload = if code >= TAG_LINEAR_INDEL {
            let shared = table_ref(&head.payloads, payload_idx, "allele payload")?;
            budget.charge_payload(shared)?;
            shared.clone()
        } else {
            let (r, a) = snv_bases(code).ok_or_else(|| CoreError::Codec("bad SNV code".into()))?;
            AllelePayload::LinearAlt {
                ref_bases: vec![r],
                alt_bases: vec![a],
            }
        };
        let uid = match explicit {
            Some((_, uid)) => uid,
            None => compute_allele_uid_cached(coord, &anchor, &payload),
        };
        each(rec_idx, (uid, anchor, payload, flags));
    }

    let id_eof = pos_cur.is_eof()
        && anchor_ext.is_eof()
        && payload_idx_cur.is_eof()
        && coord_idx_cur.as_ref().is_none_or(WireCursor::is_eof)
        && flag_cur.as_ref().is_none_or(WireCursor::is_eof)
        && exp_iter.next().is_none();
    if !id_eof {
        return Err(CoreError::Codec(
            "trailing bytes in group v2 identity lanes".to_owned(),
        ));
    }
    Ok(positions)
}

/// The reads of the records at the ascending positions `wanted`, among others, without decoding
/// anything else, and the number of records.
pub(crate) fn decode_reads_v2(
    bytes: &[u8],
    contig: ContigId,
    mode: CapsuleMode,
    wanted: &[u32],
    budget: &mut DecodeBudget,
) -> Result<(Vec<(AlleleUid, CallReads)>, usize), CoreError> {
    let (head, mut cur) = decode_head(bytes, mode, budget)?;
    let mut found = Vec::new();
    if head.n_records > 0 {
        let is_wanted = |pos| wanted.binary_search(&pos).is_ok();
        let each = |idx, (uid, ..): Identity| found.push((idx, uid));
        decode_identities(&mut cur, contig, &head, budget, is_wanted, each)?;
    }
    if found.is_empty() {
        return Ok((Vec::new(), head.n_records));
    }
    let reads = match mode {
        CapsuleMode::LosslessClinical => lossless_reads(&mut cur, head.n_records, &found)?,
        CapsuleMode::QuantizedBiobank => quantized_reads(&mut cur, head.n_records, &found)?,
    };
    Ok((reads, head.n_records))
}

/// Decodes one contig group's plaintext payload encoded by [`encode_group_v2`].
pub(crate) fn decode_group_v2(
    bytes: &[u8],
    contig: ContigId,
    mode: CapsuleMode,
    budget: &mut DecodeBudget,
) -> Result<DecodedGroup, CoreError> {
    let (head, mut cur) = decode_head(bytes, mode, budget)?;
    let GroupHead {
        gflags,
        n_records,
        n_blocks,
        n_spans,
        n_witnesses,
        ..
    } = head;
    let ref_unsigned = gflags & GFLAG_REF_UNSIGNED != 0;
    let records = if n_records == 0 {
        match mode {
            CapsuleMode::LosslessClinical => GroupRecords::Lossless(Vec::new()),
            CapsuleMode::QuantizedBiobank => GroupRecords::Quantized(Vec::new()),
        }
    } else {
        let mut identities = Vec::with_capacity(n_records);
        let each = |_, identity| identities.push(identity);
        let positions = decode_identities(&mut cur, contig, &head, budget, |_| true, each)?;
        match mode {
            CapsuleMode::LosslessClinical => {
                GroupRecords::Lossless(decode_lossless_lanes(&mut cur, identities, budget)?)
            }
            CapsuleMode::QuantizedBiobank => GroupRecords::Quantized(decode_quantized_lanes(
                &mut cur, identities, &positions, budget,
            )?),
        }
    };

    let mut ref_blocks = decode_ref_blocks_v2(&mut cur, contig, n_blocks, mode, ref_unsigned)?;
    if gflags & GFLAG_REF_ATTRS != 0 {
        decode_ref_attrs(&mut cur, &mut ref_blocks)?;
    }
    if gflags & GFLAG_REF_MARKS != 0 {
        decode_ref_marks(&mut cur, &mut ref_blocks)?;
    }
    let (spanning, witnesses) = if n_spans == 0 && n_witnesses == 0 {
        (Vec::new(), Vec::new())
    } else {
        let uids: Vec<AlleleUid> = match &records {
            GroupRecords::Lossless(r) => r.iter().map(|x| x.allele_uid).collect(),
            GroupRecords::Quantized(q) => q.iter().map(|x| x.allele_uid).collect(),
        };
        decode_spanning_and_witnesses(&mut cur, contig, n_spans, n_witnesses, &uids)?
    };
    if !cur.is_eof() {
        return Err(CoreError::Codec(
            "trailing bytes in contig group v2".to_owned(),
        ));
    }
    Ok(DecodedGroup {
        records,
        ref_blocks,
        spanning,
        witnesses,
    })
}
