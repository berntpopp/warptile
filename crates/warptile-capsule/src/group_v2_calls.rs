//! The lanes of contig group v2 with the genotype and phase of calls, which are decoded alone for
//! [`crate::WarpCapsuleReader::read_stored_calls`].

use warptile_core::wire::WireCursor;
use warptile_core::{
    AlleleUid, CapsuleVariantRecord, ContigId, CoreError, ExtTagValue, GenotypeCall, LocusAnchor,
    PartitionKind, PhaseInfo,
};

use crate::decode_limit::DecodeBudget;
use crate::format::CapsuleMode;
use crate::group::{GroupRecords, decode_group};
use crate::group_v2::{GROUP_VERSION_V2, Identity, decode_head, decode_identities};
use crate::group_v2_lossless::tags::ColumnarExtTagsReader;
use crate::group_v2_lossless::{
    LFLAG_ALL_DEFAULT_PHASE, LFLAG_COLUMNAR_EXT_TAGS, LFLAG_KNOWN_MASK, LFLAG_SINGLE_FILTER,
    LFLAG_UNIFORM_PARTITION, LFLAG_UNIFORM_PRESENCE, LFLAG_UNIFORM_SOURCE_ALT, check_presence,
    decode_fast_gt,
};
use crate::group_v2_quant::{
    QFLAG_ALL_LPL_ZERO, QFLAG_HAS_MISSING, QFLAG_HAS_PHASE_SETS, QFLAG_HAS_SOURCES,
    QFLAG_HAS_VAF_EXCEPTIONS, QFLAG_KNOWN_MASK, QFLAG_LPL_FITS_U8,
};
use crate::quantize::genotype_of_byte;
use crate::quantized_phase::{decode_phase_sets, is_phase_tag};
use crate::quantized_source::{is_source_tag, read_sources};
use crate::record_codec::get_phase;
use crate::wire_ext::{
    get_bytes, get_ext_tags, get_len, get_str_list, get_varint_u16, skip_ext_tags,
};

/// Presence bit of the lane with `ext_tags`.
const EXT_TAGS_BIT: u16 = 9;

/// Genotype and phase of a record, without its qualities.
#[derive(Debug, Clone, PartialEq)]
pub struct StoredCall {
    /// Allele of the record.
    pub allele_uid: AlleleUid,
    /// Its position.
    pub anchor: LocusAnchor,
    /// One-based index of the allele in the source `ALT`, `0` if not known.
    pub source_alt_index: u16,
    /// Genotype with the allele indices of the source line.
    pub gt: GenotypeCall,
    /// Phase set.
    pub phase: PhaseInfo,
    /// The `ext_tags` about the source line and the phase.
    pub tags: Vec<(String, ExtTagValue)>,
}

impl StoredCall {
    fn of_record(record: CapsuleVariantRecord) -> Self {
        let mut call = Self {
            allele_uid: record.allele_uid,
            anchor: record.anchor,
            source_alt_index: record.source_alt_index,
            gt: record.gt,
            phase: record.phase,
            tags: record.ext_tags,
        };
        call.keep_tags();
        call
    }

    fn keep_tags(&mut self) {
        self.tags
            .retain(|(key, _)| is_source_tag(key) || is_phase_tag(key));
    }
}

/// A record whose other lanes are to be decoded.
struct Found {
    index: usize,
    allele_uid: AlleleUid,
    anchor: LocusAnchor,
}

impl Found {
    fn call(self, source_alt_index: u16, gt: GenotypeCall) -> StoredCall {
        StoredCall {
            allele_uid: self.allele_uid,
            anchor: self.anchor,
            source_alt_index,
            gt,
            phase: PhaseInfo::default(),
            tags: Vec::new(),
        }
    }
}

/// The calls of the records at the ascending positions `wanted`, among others, and the number of
/// records.
pub(crate) fn decode_calls(
    bytes: &[u8],
    contig: ContigId,
    mode: CapsuleMode,
    wanted: &[u32],
    budget: &mut DecodeBudget,
) -> Result<(Vec<StoredCall>, usize), CoreError> {
    if bytes.first() == Some(&GROUP_VERSION_V2) {
        budget.begin_group(bytes.len());
        return decode_calls_v2(bytes, contig, mode, wanted, budget);
    }
    let calls: Vec<StoredCall> = match decode_group(bytes, contig, mode, budget)?.records {
        GroupRecords::Lossless(records) => records.into_iter().map(StoredCall::of_record).collect(),
        GroupRecords::Quantized(calls) => {
            // The partition is not part of the result.
            let record = calls
                .iter()
                .map(|c| c.to_record(PartitionKind::GermlineDiploid));
            record.map(StoredCall::of_record).collect()
        }
    };
    let n_records = calls.len();
    Ok((calls, n_records))
}

/// The calls of the records at the ascending positions `wanted`, among others, without decoding
/// anything else, and the number of records.
fn decode_calls_v2(
    bytes: &[u8],
    contig: ContigId,
    mode: CapsuleMode,
    wanted: &[u32],
    budget: &mut DecodeBudget,
) -> Result<(Vec<StoredCall>, usize), CoreError> {
    let (head, mut cur) = decode_head(bytes, mode, budget)?;
    if head.n_records == 0 {
        return Ok((Vec::new(), 0));
    }
    let mut found = Vec::new();
    let is_wanted = |pos| wanted.binary_search(&pos).is_ok();
    let each = |index, (allele_uid, anchor, ..): Identity| {
        found.push(Found {
            index,
            allele_uid,
            anchor,
        });
    };
    let positions = decode_identities(&mut cur, contig, &head, budget, is_wanted, each)?;
    if found.is_empty() {
        return Ok((Vec::new(), head.n_records));
    }
    let calls = match mode {
        CapsuleMode::LosslessClinical => lossless_calls(&mut cur, head.n_records, found, budget)?,
        CapsuleMode::QuantizedBiobank => quantized_calls(&mut cur, &positions, found, budget)?,
    };
    Ok((calls, head.n_records))
}

/// The calls `found`, in ascending order, among `n` quantized records at `positions`.
fn quantized_calls(
    cur: &mut WireCursor<'_>,
    positions: &[u32],
    found: Vec<Found>,
    budget: &mut DecodeBudget,
) -> Result<Vec<StoredCall>, CoreError> {
    let n = positions.len();
    let qflags = cur.read_u8()?;
    if qflags & !QFLAG_KNOWN_MASK != 0 {
        return Err(CoreError::Codec(format!(
            "unknown quantized lane flags {qflags:#04x}"
        )));
    }
    let is_set = |flag| qflags & flag != 0;
    let gt_bytes = cur.read_slice(n)?;
    let mut indices = Vec::with_capacity(found.len());
    let mut out = Vec::with_capacity(found.len());
    for found in found {
        let byte = gt_bytes.get(found.index).copied().unwrap_or(0);
        let gt = genotype_of_byte(byte)?;
        indices.push(found.index);
        let mut call = found.call(1, gt);
        call.phase.phased = call.gt.phased;
        out.push(call);
    }
    if !is_set(QFLAG_HAS_SOURCES) && !is_set(QFLAG_HAS_PHASE_SETS) {
        return Ok(out);
    }

    // Qualities and depths.
    cur.read_slice(n.div_ceil(2))?;
    cur.read_slice(n)?;
    if is_set(QFLAG_HAS_MISSING) {
        cur.read_slice(n.div_ceil(2))?;
    }
    cur.read_slice(n)?;
    if is_set(QFLAG_HAS_VAF_EXCEPTIONS) {
        for _ in 0..get_len(cur, 3)? {
            cur.read_varint_u64()?;
            cur.read_u16()?;
        }
    }
    if !is_set(QFLAG_ALL_LPL_ZERO) {
        cur.read_slice(n)?;
        if !is_set(QFLAG_LPL_FITS_U8) {
            cur.read_slice(n)?;
        }
    }
    let place = |index: usize| indices.binary_search(&index).ok();
    if is_set(QFLAG_HAS_SOURCES) {
        read_sources(
            cur,
            n,
            |index| place(index).is_some(),
            |index, source| {
                if let Some(call) = place(index).and_then(|at| out.get_mut(at)) {
                    call.source_alt_index = source.source_alt_index;
                    call.gt = source.gt;
                    call.tags = source.tags;
                }
            },
        )?;
    }
    if is_set(QFLAG_HAS_PHASE_SETS) {
        let is_wanted = |index| place(index).is_some();
        decode_phase_sets(cur, gt_bytes, positions, budget, is_wanted, |index, set| {
            if let Some(call) = place(index).and_then(|at| out.get_mut(at)) {
                set.add_to(&mut call.phase, &mut call.tags);
            }
        })?;
    }
    Ok(out)
}

/// The calls `found`, in ascending order, among `n` lossless records.
#[allow(clippy::too_many_lines)]
fn lossless_calls(
    cur: &mut WireCursor<'_>,
    n: usize,
    found: Vec<Found>,
    budget: &mut DecodeBudget,
) -> Result<Vec<StoredCall>, CoreError> {
    let lflags = cur.read_u8()?;
    if lflags & !LFLAG_KNOWN_MASK != 0 {
        return Err(CoreError::Codec(format!(
            "unknown lossless lane flags {lflags:#04x}"
        )));
    }
    let is_set = |flag| lflags & flag != 0;
    cur.read_slice(if is_set(LFLAG_UNIFORM_PARTITION) {
        1
    } else {
        n
    })?;
    let gt_codes = cur.read_slice(n)?;
    let mut long_gts = WireCursor::new(get_bytes(cur)?);
    let mut phase_kinds = &[][..];
    let mut phases = WireCursor::new(&[]);
    if !is_set(LFLAG_ALL_DEFAULT_PHASE) {
        phase_kinds = cur.read_slice(n)?;
        phases = WireCursor::new(get_bytes(cur)?);
    }
    for _ in 0..get_len(cur, 1)? {
        get_str_list(cur)?;
    }
    if !is_set(LFLAG_SINGLE_FILTER) {
        get_bytes(cur)?;
    }
    // Genotype qualities and depths.
    cur.read_slice(n)?;
    get_bytes(cur)?;
    let mut source_alt = 0;
    let mut source_alts = None;
    if is_set(LFLAG_UNIFORM_SOURCE_ALT) {
        source_alt = get_varint_u16(cur)?;
    } else {
        source_alts = Some(WireCursor::new(get_bytes(cur)?));
    }
    let mut presence = 0;
    let mut presences = None;
    let mut any_presence = 0;
    if is_set(LFLAG_UNIFORM_PRESENCE) {
        presence = check_presence(get_varint_u16(cur)?)?;
        any_presence = presence;
    } else {
        let lane = get_bytes(cur)?;
        let mut all = WireCursor::new(lane);
        for _ in 0..n {
            any_presence |= check_presence(get_varint_u16(&mut all)?)?;
        }
        presences = Some(WireCursor::new(lane));
    }
    // Only lanes that some record needs are there.
    let mut tags_slice: &[u8] = &[];
    for bit in 0..=EXT_TAGS_BIT {
        if any_presence & (1 << bit) != 0 {
            tags_slice = get_bytes(cur)?;
        }
    }
    let mut tags = WireCursor::new(tags_slice);
    let mut col_tags = if is_set(LFLAG_COLUMNAR_EXT_TAGS) && any_presence & (1 << EXT_TAGS_BIT) != 0
    {
        Some(ColumnarExtTagsReader::open(tags_slice, budget)?)
    } else {
        None
    };

    let mut out = Vec::with_capacity(found.len());
    let mut found = found.into_iter().peekable();
    for index in 0..n {
        if found.peek().is_none() {
            break;
        }
        let gt = decode_fast_gt(gt_codes.get(index).copied().unwrap_or(0), &mut long_gts)?;
        let phase = match phase_kinds.get(index).copied().unwrap_or(0) {
            0 => PhaseInfo::default(),
            1 => PhaseInfo {
                phased: true,
                ..PhaseInfo::default()
            },
            2 => get_phase(&mut phases)?,
            other => return Err(CoreError::Codec(format!("invalid phase kind {other}"))),
        };
        if let Some(lane) = &mut source_alts {
            source_alt = get_varint_u16(lane)?;
        }
        if let Some(lane) = &mut presences {
            presence = get_varint_u16(lane)?;
        }
        let has_tags = presence & (1 << EXT_TAGS_BIT) != 0;
        let Some(found) = found.next_if(|f| f.index == index) else {
            if has_tags {
                if let Some(reader) = col_tags.as_mut() {
                    reader.skip_record()?;
                } else {
                    skip_ext_tags(&mut tags)?;
                }
            }
            continue;
        };
        let mut call = found.call(source_alt, gt);
        call.phase = phase;
        if has_tags {
            call.tags = if let Some(reader) = col_tags.as_mut() {
                reader.next_record(budget)?
            } else {
                get_ext_tags(&mut tags)?
            };
            call.keep_tags();
        }
        out.push(call);
    }
    Ok(out)
}
