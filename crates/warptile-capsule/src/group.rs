//! Uncompressed contig-group payload codec (the plaintext inside each seekable Zstd frame).
//!
//! Layout:
//!
//! 1. `u8` version, `u8` mode, varint counts (records, ref blocks, spanning, witnesses).
//! 2. Coordinate-system digest table (24 bytes each) and allele payload dictionary.
//! 3. Three length-prefixed columnar record streams: `ZigZag` LEB128 delta `1-Mbp` block
//!    indices, 3-byte `AlleleSnvCodec` tags, and per-record bodies.
//! 4. Delta-coded reference blocks, spanning deletions, and witnesses (allele UIDs are
//!    back-referenced to group records when possible).

use std::collections::HashMap;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CapsuleVariantRecord, ContigId,
    CoordSystemDigest, CoreError, GenotypeCall, LocusAnchor, PartitionKind, PhaseInfo,
    ReferenceBlockInterval, SpanningDeletionInterval, SubthresholdWitness,
};

use crate::decode_limit::DecodeBudget;
use crate::format::CapsuleMode;
use crate::group_v2::{GROUP_VERSION_V2, decode_group_v2, encode_group_v2};
use crate::quantize::{PACKED_QUALITY_BYTES, PackedQuality, QuantizedCall};
use crate::record_codec::{
    SNV_OFFSET_BITS, TAG_GRAPH_SNARL, TAG_LINEAR_INDEL, TAG_LINEAR_OTHER, TAG_REGION_REPEAT,
    decode_lossless_fields, decode_payload, encode_lossless_fields, encode_payload, pack_tag,
    payload_snv_code, snv_bases, unpack_tag,
};
use crate::shared_tags::SharedTags;
use crate::uid_cache::{compute_allele_uid_cached, is_canonical_uid_cached};
use crate::wire_ext::{
    get_bool, get_bytes, get_delta, get_len, get_span_genotype, get_uid, get_varint_u16,
    get_varint_u32, put_bytes, put_delta, put_len, put_span_genotype, put_uid,
};

const GROUP_VERSION_V1: u8 = 1;
const OFFSET_MASK: u32 = (1 << SNV_OFFSET_BITS) - 1;

/// Borrowed view of everything stored in one contig group.
#[derive(Debug, Default)]
pub(crate) struct GroupInput<'a> {
    pub records: Vec<&'a CapsuleVariantRecord>,
    pub ref_blocks: Vec<&'a ReferenceBlockInterval>,
    pub spanning: Vec<&'a SpanningDeletionInterval>,
    pub witnesses: Vec<&'a SubthresholdWitness>,
    /// Quality of each record as it was stored before, or empty.
    pub packed: Vec<PackedQuality>,
    /// Tags of each record besides its own, or empty. Only lossless `group v2` stores them.
    pub shared: Vec<Option<SharedTags<'a>>>,
}

impl GroupInput<'_> {
    /// Returns `true` if [`Self::split_off_half`] would leave entries on both sides.
    pub(crate) fn is_divisible(&self) -> bool {
        self.records.len() > 1
            || self.ref_blocks.len() > 1
            || self.spanning.len() > 1
            || self.witnesses.len() > 1
    }

    /// Moves the second half of every list into a new group, preserving order.
    pub(crate) fn split_off_half(&mut self) -> Self {
        fn half<T>(list: &mut Vec<T>) -> Vec<T> {
            list.split_off(list.len().div_ceil(2))
        }
        Self {
            records: half(&mut self.records),
            ref_blocks: half(&mut self.ref_blocks),
            spanning: half(&mut self.spanning),
            witnesses: half(&mut self.witnesses),
            packed: half(&mut self.packed),
            shared: half(&mut self.shared),
        }
    }
}

/// Decoded record column of a group.
#[derive(Debug)]
pub(crate) enum GroupRecords {
    Lossless(Vec<CapsuleVariantRecord>),
    Quantized(Vec<QuantizedCall>),
}

/// Fully decoded contig group.
#[derive(Debug)]
pub(crate) struct DecodedGroup {
    pub records: GroupRecords,
    pub ref_blocks: Vec<ReferenceBlockInterval>,
    pub spanning: Vec<SpanningDeletionInterval>,
    pub witnesses: Vec<SubthresholdWitness>,
}

const fn mode_byte(mode: CapsuleMode) -> u8 {
    match mode {
        CapsuleMode::LosslessClinical => 0,
        CapsuleMode::QuantizedBiobank => 1,
    }
}

/// Interning tables shared by all records of a group.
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
        let idx = crate::wire_ext::len_u64(self.coords.len())?;
        self.coords.push(digest);
        self.coord_idx.insert(digest, idx);
        Ok(idx)
    }

    fn payload(&mut self, payload: &'a AllelePayload) -> Result<u64, CoreError> {
        if let Some(&idx) = self.payload_idx.get(payload) {
            return Ok(idx);
        }
        let idx = crate::wire_ext::len_u64(self.payloads.len())?;
        self.payloads.push(payload);
        self.payload_idx.insert(payload, idx);
        Ok(idx)
    }
}

/// Columnar record streams.
#[derive(Default)]
struct Streams {
    blocks: WireWriter,
    tags: WireWriter,
    body: WireWriter,
    prev_block: u32,
}

fn encode_record<'a>(
    rec: &'a CapsuleVariantRecord,
    mode: CapsuleMode,
    tables: &mut Tables<'a>,
    s: &mut Streams,
) -> Result<(), CoreError> {
    let (pos, code) = match &rec.anchor {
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
    };
    let block = pos >> SNV_OFFSET_BITS;
    put_delta(&mut s.blocks, s.prev_block, block);
    s.prev_block = block;
    s.tags.write_raw(&pack_tag(pos & OFFSET_MASK, code));

    let b = &mut s.body;
    b.write_varint_u64(tables.coord(rec.allele_uid.coord_system)?);
    match &rec.anchor {
        LocusAnchor::Linear { ref_len, .. } if code >= TAG_LINEAR_INDEL => {
            b.write_varint_u64(u64::from(*ref_len));
        }
        LocusAnchor::RegionRepeat {
            start_0based,
            end_0based,
            motif_digest,
            ..
        } => {
            put_delta(b, *start_0based, *end_0based);
            b.write_raw(motif_digest);
        }
        LocusAnchor::GraphSnarl {
            start_node_id,
            start_orient_rev,
            end_node_id,
            end_orient_rev,
        } => {
            b.write_varint_u64(*start_node_id);
            b.write_varint_u64(*end_node_id);
            b.write_u8(u8::from(*start_orient_rev) | (u8::from(*end_orient_rev) << 1));
        }
        LocusAnchor::Linear { .. } => {}
    }
    if code >= TAG_LINEAR_INDEL {
        b.write_varint_u64(tables.payload(&rec.payload)?);
    }
    if is_canonical_uid_cached(rec.allele_uid, &rec.anchor, &rec.payload) {
        b.write_u8(0);
    } else {
        b.write_u8(1);
        put_uid(b, rec.allele_uid);
    }
    b.write_varint_u64(u64::from(rec.flags.bits()));
    match mode {
        CapsuleMode::LosslessClinical => encode_lossless_fields(b, rec),
        CapsuleMode::QuantizedBiobank => {
            b.write_raw(&PackedQuality::from_record(rec).to_bytes());
            Ok(())
        }
    }
}

/// Encodes one contig group's plaintext payload using columnar `SoA` `group v2`.
pub(crate) fn encode_group(
    input: &GroupInput<'_>,
    mode: CapsuleMode,
) -> Result<Vec<u8>, CoreError> {
    encode_group_v2(input, mode)
}

/// Encodes one contig group's plaintext payload using legacy `group v1`.
pub(crate) fn encode_group_v1(
    input: &GroupInput<'_>,
    mode: CapsuleMode,
) -> Result<Vec<u8>, CoreError> {
    if input
        .ref_blocks
        .iter()
        .any(|b| b.attrs != warptile_core::RefBlockAttrs::default())
    {
        return Err(CoreError::Codec(
            "group v1 cannot store reference-block attributes; write group v2".to_owned(),
        ));
    }
    if !input.shared.is_empty() {
        return Err(CoreError::Codec(
            "group v1 cannot store shared tags; write group v2".to_owned(),
        ));
    }
    let mut tables = Tables::default();
    let mut streams = Streams::default();
    for rec in &input.records {
        encode_record(rec, mode, &mut tables, &mut streams)?;
    }
    let mut w = WireWriter::new();
    w.write_u8(GROUP_VERSION_V1);
    w.write_u8(mode_byte(mode));
    put_len(&mut w, input.records.len())?;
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
    put_bytes(&mut w, streams.blocks.as_slice())?;
    put_bytes(&mut w, streams.tags.as_slice())?;
    put_bytes(&mut w, streams.body.as_slice())?;

    let mut uid_index: HashMap<AlleleUid, u64> = HashMap::new();
    for (idx, rec) in (1_u64..).zip(input.records.iter()) {
        uid_index.entry(rec.allele_uid).or_insert(idx);
    }
    encode_intervals(&mut w, input, &uid_index);
    Ok(w.into_bytes())
}

fn put_uid_ref(w: &mut WireWriter, uid: AlleleUid, index: &HashMap<AlleleUid, u64>) {
    if let Some(&idx) = index.get(&uid) {
        w.write_varint_u64(idx);
    } else {
        w.write_varint_u64(0);
        put_uid(w, uid);
    }
}

fn encode_intervals(w: &mut WireWriter, input: &GroupInput<'_>, uids: &HashMap<AlleleUid, u64>) {
    let mut prev = 0_u32;
    for block in &input.ref_blocks {
        put_delta(w, prev, block.start_0based);
        put_delta(w, block.start_0based, block.end_0based_excl);
        w.write_u8(block.band as u8);
        w.write_varint_u64(u64::from(block.min_dp));
        w.write_u8(block.min_gq);
        prev = block.end_0based_excl;
    }
    prev = 0;
    for span in &input.spanning {
        put_delta(w, prev, span.start_0based);
        put_delta(w, span.start_0based, span.end_0based_excl);
        put_span_genotype(w, span);
        put_uid_ref(w, span.origin_allele, uids);
        prev = span.start_0based;
    }
    prev = 0;
    for wit in &input.witnesses {
        put_uid_ref(w, wit.allele_uid, uids);
        put_delta(w, prev, wit.pos_0based);
        w.write_varint_u64(u64::from(wit.ad_alt));
        w.write_varint_u64(u64::from(wit.dp));
        w.write_varint_u64(u64::from(wit.vaf_bps));
        prev = wit.pos_0based;
    }
}

/// Decoder state shared across records.
struct RecordDecoder<'a> {
    contig: ContigId,
    coords: Vec<CoordSystemDigest>,
    payloads: Vec<AllelePayload>,
    blocks: WireCursor<'a>,
    tags: WireCursor<'a>,
    body: WireCursor<'a>,
    prev_block: u32,
    budget: &'a mut DecodeBudget,
}

pub(crate) fn table_ref<'t, T>(table: &'t [T], idx: u64, what: &str) -> Result<&'t T, CoreError> {
    usize::try_from(idx)
        .ok()
        .and_then(|i| table.get(i))
        .ok_or_else(|| CoreError::Codec(format!("{what} index {idx} out of range")))
}

impl RecordDecoder<'_> {
    fn identity(
        &mut self,
    ) -> Result<(AlleleUid, LocusAnchor, AllelePayload, AlleleFlags), CoreError> {
        let block = get_delta(&mut self.blocks, self.prev_block)?;
        self.prev_block = block;
        let (offset, code) = unpack_tag(self.tags.read_array::<3>()?);
        let pos = block
            .checked_shl(SNV_OFFSET_BITS)
            .filter(|v| v >> SNV_OFFSET_BITS == block)
            .ok_or(CoreError::IntegerOverflow {
                context: "SNV block coordinate",
            })?
            | offset;
        let b = &mut self.body;
        let coord = *table_ref(&self.coords, b.read_varint_u64()?, "coordinate system")?;
        let contig = self.contig;
        let anchor = match code {
            TAG_REGION_REPEAT => LocusAnchor::RegionRepeat {
                contig,
                start_0based: pos,
                end_0based: get_delta(b, pos)?,
                motif_digest: b.read_array::<8>()?,
            },
            TAG_GRAPH_SNARL => {
                let start_node_id = b.read_varint_u64()?;
                let end_node_id = b.read_varint_u64()?;
                let orient = b.read_u8()?;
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
                ref_len: get_varint_u32(b)?,
            },
            _ => LocusAnchor::Linear {
                contig,
                pos_0based: pos,
                ref_len: 1,
            },
        };
        let payload = if code >= TAG_LINEAR_INDEL {
            let shared = table_ref(&self.payloads, b.read_varint_u64()?, "allele payload")?;
            self.budget.charge_payload(shared)?;
            shared.clone()
        } else {
            let (r, a) = snv_bases(code).ok_or_else(|| CoreError::Codec("bad SNV code".into()))?;
            AllelePayload::LinearAlt {
                ref_bases: vec![r],
                alt_bases: vec![a],
            }
        };
        let uid = if get_bool(b)? {
            get_uid(b)?
        } else {
            compute_allele_uid_cached(coord, &anchor, &payload)
        };
        let flags = AlleleFlags::from_bits_retain(get_varint_u16(b)?);
        Ok((uid, anchor, payload, flags))
    }

    fn lossless(&mut self) -> Result<CapsuleVariantRecord, CoreError> {
        let (allele_uid, anchor, payload, flags) = self.identity()?;
        let mut rec = CapsuleVariantRecord {
            allele_uid,
            anchor,
            payload,
            flags,
            partition: PartitionKind::GermlineDiploid,
            gt: GenotypeCall::hom_ref(false),
            phase: PhaseInfo::default(),
            filter: Vec::new(),
            gq: 0,
            dp: 0,
            alt_depth: None,
            somatic_vaf: None,
            heteroplasmy: None,
            local_alleles: None,
            source_alt_index: 0,
            record_id: None,
            qual: None,
            m5mc: None,
            m5hmc: None,
            ploidy_override: None,
            missing: warptile_core::MissingQuality::empty(),
            ext_tags: Vec::new(),
        };
        decode_lossless_fields(&mut self.body, &mut rec)?;
        Ok(rec)
    }

    fn quantized(&mut self) -> Result<QuantizedCall, CoreError> {
        let (allele_uid, anchor, payload, flags) = self.identity()?;
        let packed = self.body.read_array::<PACKED_QUALITY_BYTES>()?;
        Ok(QuantizedCall {
            allele_uid,
            anchor,
            payload,
            flags,
            quality: PackedQuality::from_bytes(packed)?,
            source: None,
            phase_set: None,
        })
    }
}

/// Decodes one contig group's plaintext payload (supports both legacy v1 and columnar `SoA` v2).
pub(crate) fn decode_group(
    bytes: &[u8],
    contig: ContigId,
    mode: CapsuleMode,
    budget: &mut DecodeBudget,
) -> Result<DecodedGroup, CoreError> {
    budget.begin_group(bytes.len());
    let Some(&version) = bytes.first() else {
        return Err(CoreError::WireEof {
            needed: 1,
            remaining: 0,
        });
    };
    match version {
        GROUP_VERSION_V1 => decode_group_v1(bytes, contig, mode, budget),
        GROUP_VERSION_V2 => decode_group_v2(bytes, contig, mode, budget),
        _ => Err(CoreError::Codec(
            "unsupported contig group version".to_owned(),
        )),
    }
}

fn decode_group_v1(
    bytes: &[u8],
    contig: ContigId,
    mode: CapsuleMode,
    budget: &mut DecodeBudget,
) -> Result<DecodedGroup, CoreError> {
    let mut cur = WireCursor::new(bytes);
    if cur.read_u8()? != GROUP_VERSION_V1 {
        return Err(CoreError::Codec(
            "unsupported contig group version".to_owned(),
        ));
    }
    if cur.read_u8()? != mode_byte(mode) {
        return Err(CoreError::Codec("contig group mode mismatch".to_owned()));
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
    let blocks_bytes = get_bytes(&mut cur)?;
    let tags_bytes = get_bytes(&mut cur)?;
    let body_bytes = get_bytes(&mut cur)?;
    let expected_tags_len = n_records.checked_mul(3).ok_or(CoreError::IntegerOverflow {
        context: "record tag stream length",
    })?;
    if tags_bytes.len() != expected_tags_len {
        return Err(CoreError::Codec(format!(
            "record tag stream length {} does not match {n_records} records",
            tags_bytes.len()
        )));
    }
    let mut dec = RecordDecoder {
        contig,
        coords,
        payloads,
        blocks: WireCursor::new(blocks_bytes),
        tags: WireCursor::new(tags_bytes),
        body: WireCursor::new(body_bytes),
        prev_block: 0,
        budget,
    };
    let records = match mode {
        CapsuleMode::LosslessClinical => GroupRecords::Lossless(
            (0..n_records)
                .map(|_| dec.lossless())
                .collect::<Result<_, _>>()?,
        ),
        CapsuleMode::QuantizedBiobank => GroupRecords::Quantized(
            (0..n_records)
                .map(|_| dec.quantized())
                .collect::<Result<_, _>>()?,
        ),
    };
    if !(dec.blocks.is_eof() && dec.tags.is_eof() && dec.body.is_eof()) {
        return Err(CoreError::Codec(
            "trailing bytes in record streams".to_owned(),
        ));
    }
    let uids: Vec<AlleleUid> = match &records {
        GroupRecords::Lossless(r) => r.iter().map(|x| x.allele_uid).collect(),
        GroupRecords::Quantized(q) => q.iter().map(|x| x.allele_uid).collect(),
    };
    let ref_blocks = decode_ref_blocks(&mut cur, contig, n_blocks)?;
    let spanning = decode_spanning(&mut cur, contig, n_spans, &uids)?;
    let witnesses = decode_witnesses(&mut cur, contig, n_witnesses, &uids)?;
    if !cur.is_eof() {
        return Err(CoreError::Codec(
            "trailing bytes in contig group".to_owned(),
        ));
    }
    Ok(DecodedGroup {
        records,
        ref_blocks,
        spanning,
        witnesses,
    })
}

fn get_uid_ref(cur: &mut WireCursor<'_>, uids: &[AlleleUid]) -> Result<AlleleUid, CoreError> {
    match cur.read_varint_u64()?.checked_sub(1) {
        Some(idx) => table_ref(uids, idx, "allele UID back-reference").copied(),
        None => get_uid(cur),
    }
}

fn decode_ref_blocks(
    cur: &mut WireCursor<'_>,
    contig: ContigId,
    n: usize,
) -> Result<Vec<ReferenceBlockInterval>, CoreError> {
    let mut out = Vec::with_capacity(n.min(cur.remaining()));
    let mut prev = 0_u32;
    for _ in 0..n {
        let start = get_delta(cur, prev)?;
        let end = get_delta(cur, start)?;
        let band_raw = cur.read_u8()?;
        if band_raw > 3 {
            return Err(CoreError::Codec(format!(
                "invalid callability band {band_raw}"
            )));
        }
        out.push(ReferenceBlockInterval {
            contig,
            start_0based: start,
            end_0based_excl: end,
            band: CallabilityBand::from_bits(band_raw),
            min_dp: get_varint_u32(cur)?,
            min_gq: cur.read_u8()?,
            attrs: warptile_core::RefBlockAttrs::default(),
        });
        prev = end;
    }
    Ok(out)
}

fn decode_spanning(
    cur: &mut WireCursor<'_>,
    contig: ContigId,
    n: usize,
    uids: &[AlleleUid],
) -> Result<Vec<SpanningDeletionInterval>, CoreError> {
    let mut out = Vec::with_capacity(n.min(cur.remaining()));
    let mut prev = 0_u32;
    for _ in 0..n {
        let start = get_delta(cur, prev)?;
        let end = get_delta(cur, start)?;
        let (is_hom, called_ploidy) = get_span_genotype(cur)?;
        let origin_allele = get_uid_ref(cur, uids)?;
        out.push(SpanningDeletionInterval {
            contig,
            start_0based: start,
            end_0based_excl: end,
            is_hom,
            origin_allele,
            called_ploidy,
        });
        prev = start;
    }
    Ok(out)
}

fn decode_witnesses(
    cur: &mut WireCursor<'_>,
    contig: ContigId,
    n: usize,
    uids: &[AlleleUid],
) -> Result<Vec<SubthresholdWitness>, CoreError> {
    let mut out = Vec::with_capacity(n.min(cur.remaining()));
    let mut prev = 0_u32;
    for _ in 0..n {
        let allele_uid = get_uid_ref(cur, uids)?;
        let pos = get_delta(cur, prev)?;
        out.push(SubthresholdWitness {
            allele_uid,
            contig,
            pos_0based: pos,
            ad_alt: get_varint_u16(cur)?,
            dp: get_varint_u16(cur)?,
            vaf_bps: get_varint_u16(cur)?,
        });
        prev = pos;
    }
    Ok(out)
}
