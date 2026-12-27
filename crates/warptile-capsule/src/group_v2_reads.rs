//! The lanes of contig group v2 with the read depths of calls, which are decoded alone for
//! [`crate::WarpCapsuleReader::read_call_reads`].

use warptile_core::wire::WireCursor;
use warptile_core::{AlleleUid, ContigId, CoreError, LocusAnchor, MissingQuality};

use crate::decode_limit::DecodeBudget;
use crate::format::CapsuleMode;
use crate::group::{GroupRecords, decode_group};
use crate::group_v2::{GROUP_VERSION_V2, Identity, anchor_pos, decode_head, decode_identities};
use crate::group_v2_lossless::{
    LFLAG_ALL_DEFAULT_PHASE, LFLAG_KNOWN_MASK, LFLAG_SINGLE_FILTER, LFLAG_UNIFORM_PARTITION,
    LFLAG_UNIFORM_PRESENCE, LFLAG_UNIFORM_SOURCE_ALT, check_presence,
};
use crate::group_v2_quant::{
    QFLAG_HAS_MISSING, QFLAG_HAS_VAF_EXCEPTIONS, QFLAG_KNOWN_MASK, unpack_nibbles, vaf_from_ad_dp,
};
use crate::quantize::PackedQuality;
use crate::reads::{CallReads, StoredReads};
use crate::record_codec::missing_from_presence;
use crate::wire_ext::{get_bytes, get_len, get_str_list, get_varint_u16, get_varint_u32};

/// The records of a group that somebody asks for.
#[derive(Clone, Copy)]
pub(crate) struct Wanted<'w> {
    /// Positions, ascending. One repeats for each allele that is asked for there.
    pub(crate) positions: &'w [u32],
    /// Whether to name the allele of every record, and not only where a position leaves a choice.
    pub(crate) all_alleles: bool,
}

/// Index of a record with its allele, if that is needed.
type Found = (usize, Option<AlleleUid>);

/// The reads of the records that are `wanted`, among others, and the number of all records.
pub(crate) fn decode_reads(
    bytes: &[u8],
    contig: ContigId,
    mode: CapsuleMode,
    wanted: Wanted<'_>,
    budget: &mut DecodeBudget,
) -> Result<(Vec<StoredReads>, usize), CoreError> {
    if bytes.first() == Some(&GROUP_VERSION_V2) {
        budget.begin_group(bytes.len());
        return decode_reads_v2(bytes, contig, mode, wanted, budget);
    }
    let of = |anchor: &LocusAnchor, uid, reads| StoredReads {
        pos_0based: anchor_pos(anchor),
        allele_uid: Some(uid),
        reads,
    };
    let reads: Vec<_> = match decode_group(bytes, contig, mode, budget)?.records {
        GroupRecords::Lossless(records) => {
            let all = records.iter();
            all.map(|r| of(&r.anchor, r.allele_uid, CallReads::of_record(r)))
                .collect()
        }
        GroupRecords::Quantized(calls) => {
            let all = calls.iter();
            all.map(|c| of(&c.anchor, c.allele_uid, CallReads::of_quality(c.quality)))
                .collect()
        }
    };
    let n_records = reads.len();
    Ok((reads, n_records))
}

fn decode_reads_v2(
    bytes: &[u8],
    contig: ContigId,
    mode: CapsuleMode,
    wanted: Wanted<'_>,
    budget: &mut DecodeBudget,
) -> Result<(Vec<StoredReads>, usize), CoreError> {
    let (head, mut cur) = decode_head(bytes, mode, budget)?;
    let n = head.n_records;
    if n == 0 {
        return Ok((Vec::new(), 0));
    }
    let mut again = cur.clone();
    // Alleles that the group names itself are listed whatever is wanted.
    let mut found: Vec<Found> = Vec::new();
    let each = |idx, (uid, ..): Identity| found.push((idx, Some(uid)));
    let positions = decode_identities(&mut cur, contig, &head, budget, |_| false, each)?;
    let (alone, ambiguous) = split_wanted(&positions, wanted);
    if !ambiguous.is_empty() {
        // An allele takes a hash, and most positions have only one record.
        found.clear();
        let is_wanted = |pos| ambiguous.binary_search(&pos).is_ok();
        let each = |idx, (uid, ..): Identity| found.push((idx, Some(uid)));
        decode_identities(&mut again, contig, &head, budget, is_wanted, each)?;
    }
    found.extend(alone.into_iter().map(|idx| (idx, None)));
    found.sort_by_key(|(idx, _)| *idx);
    found.dedup_by_key(|(idx, _)| *idx);
    if found.is_empty() {
        return Ok((Vec::new(), n));
    }
    let reads = match mode {
        CapsuleMode::LosslessClinical => lossless_reads(&mut cur, n, &found)?,
        CapsuleMode::QuantizedBiobank => quantized_reads(&mut cur, n, &found)?,
    };
    let reads = found.iter().zip(reads).filter_map(|(&(idx, uid), reads)| {
        Some(StoredReads {
            pos_0based: *positions.get(idx)?,
            allele_uid: uid,
            reads,
        })
    });
    Ok((reads.collect(), n))
}

/// The records that are the only one at a position with one wanted allele, and all other wanted
/// positions.
fn split_wanted(positions: &[u32], wanted: Wanted<'_>) -> (Vec<usize>, Vec<u32>) {
    if wanted.all_alleles || !positions.is_sorted() {
        let mut ambiguous = wanted.positions.to_vec();
        ambiguous.dedup();
        return (Vec::new(), ambiguous);
    }
    // Other chunks of the contig have the rest.
    let first = positions.first().copied().unwrap_or(0);
    let last = positions.last().copied().unwrap_or(0);
    let wanted = wanted.positions;
    let from = wanted.partition_point(|pos| *pos < first);
    let to = wanted.partition_point(|pos| *pos <= last);
    let wanted = wanted.get(from..to).unwrap_or_default();
    let (mut alone, mut ambiguous) = (Vec::with_capacity(wanted.len()), Vec::new());
    let mut records = positions.iter().copied().enumerate().peekable();
    for same in wanted.chunk_by(|a, b| a == b) {
        let Some(&pos) = same.first() else {
            continue;
        };
        while records.next_if(|(_, at)| *at < pos).is_some() {}
        let first = records.next_if(|(_, at)| *at == pos);
        let second = records.next_if(|(_, at)| *at == pos);
        match (first, second) {
            (Some((idx, _)), None) if same.len() == 1 => alone.push(idx),
            (Some(_), _) => ambiguous.push(pos),
            (None, _) => {}
        }
    }
    (alone, ambiguous)
}

/// Lanes of quantized calls, one value per record. `missing` is empty if nothing is.
pub(crate) struct QualityLanes<'b> {
    pub qflags: u8,
    pub gt: &'b [u8],
    pub gq_bins: Vec<u8>,
    pub dp: &'b [u8],
    pub missing: Vec<u8>,
    pub vaf: Vec<u16>,
}

pub(crate) fn decode_quality_lanes<'b>(
    cur: &mut WireCursor<'b>,
    n: usize,
) -> Result<QualityLanes<'b>, CoreError> {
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
    Ok(QualityLanes {
        qflags,
        gt: gt_lane,
        gq_bins,
        dp: dp_lane,
        missing: missing_lane,
        vaf: vaf_lane,
    })
}

/// The reads of the records `found`, given by ascending index, among `n` quantized ones.
fn quantized_reads(
    cur: &mut WireCursor<'_>,
    n: usize,
    found: &[Found],
) -> Result<Vec<CallReads>, CoreError> {
    let lanes = decode_quality_lanes(cur, n)?;
    let missing = |idx| lanes.missing.get(idx).copied().unwrap_or(0);
    let reads = found.iter().map(|&(idx, _)| {
        CallReads::of_quality(PackedQuality {
            gq_bin: 0,
            dp: lanes.dp.get(idx).copied().unwrap_or(0),
            vaf: lanes.vaf.get(idx).copied().unwrap_or(0),
            lpl: 0,
            gt_code: 0,
            phased: false,
            pass: false,
            other_alt: false,
            missing: MissingQuality::from_bits_truncate(missing(idx)),
        })
    });
    Ok(reads.collect())
}

/// The reads of the records `found`, given by ascending index, among `n` lossless ones.
fn lossless_reads(
    cur: &mut WireCursor<'_>,
    n: usize,
    found: &[Found],
) -> Result<Vec<CallReads>, CoreError> {
    let lflags = cur.read_u8()?;
    if lflags & !LFLAG_KNOWN_MASK != 0 {
        return Err(CoreError::Codec(format!(
            "unknown lossless lane flags {lflags:#04x}"
        )));
    }
    let is_set = |flag| lflags & flag != 0;
    // Partitions, genotypes, phases, filters and genotype qualities.
    cur.read_slice(if is_set(LFLAG_UNIFORM_PARTITION) {
        1
    } else {
        n
    })?;
    cur.read_slice(n)?;
    get_bytes(cur)?;
    if !is_set(LFLAG_ALL_DEFAULT_PHASE) {
        cur.read_slice(n)?;
        get_bytes(cur)?;
    }
    for _ in 0..get_len(cur, 1)? {
        get_str_list(cur)?;
    }
    if !is_set(LFLAG_SINGLE_FILTER) {
        get_bytes(cur)?;
    }
    cur.read_slice(n)?;
    let mut depths = WireCursor::new(get_bytes(cur)?);
    if is_set(LFLAG_UNIFORM_SOURCE_ALT) {
        get_varint_u16(cur)?;
    } else {
        get_bytes(cur)?;
    }
    let mut presences = None;
    let uniform = if is_set(LFLAG_UNIFORM_PRESENCE) {
        check_presence(get_varint_u16(cur)?)?
    } else {
        presences = Some(WireCursor::new(get_bytes(cur)?));
        0
    };
    // The lane of `AD` is the first of the optional ones, and only there if a record has it.
    let mut alleles: Option<WireCursor<'_>> = None;
    let mut out = Vec::with_capacity(found.len());
    let end = found.last().map_or(0, |(last, _)| last.saturating_add(1));
    let mut found = found.iter().peekable();
    for idx in 0..n.min(end) {
        let presence = match &mut presences {
            Some(lane) => check_presence(get_varint_u16(lane)?)?,
            None => uniform,
        };
        let depth = get_varint_u32(&mut depths)?;
        let allele = if presence & 1 != 0 {
            let lane = match &mut alleles {
                Some(lane) => lane,
                None => alleles.insert(WireCursor::new(get_bytes(cur)?)),
            };
            Some(get_varint_u32(lane)?)
        } else {
            None
        };
        if found.next_if(|(wanted, _)| *wanted == idx).is_some() {
            let missing = missing_from_presence(presence, 10);
            let depth = (!missing.contains(MissingQuality::DP)).then_some(depth);
            out.push(CallReads::of_counts(depth, allele));
        }
    }
    Ok(out)
}
