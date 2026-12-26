//! The lanes of contig group v2 with the read depths of calls, which are decoded alone for
//! [`crate::WarpCapsuleReader::read_call_reads`].

use warptile_core::wire::WireCursor;
use warptile_core::{AlleleUid, ContigId, CoreError, MissingQuality};

use crate::decode_limit::DecodeBudget;
use crate::format::CapsuleMode;
use crate::group::{GroupRecords, decode_group};
use crate::group_v2::{GROUP_VERSION_V2, decode_reads_v2};
use crate::group_v2_lossless::{
    LFLAG_ALL_DEFAULT_PHASE, LFLAG_KNOWN_MASK, LFLAG_SINGLE_FILTER, LFLAG_UNIFORM_PARTITION,
    LFLAG_UNIFORM_PRESENCE, LFLAG_UNIFORM_SOURCE_ALT, check_presence,
};
use crate::group_v2_quant::{
    QFLAG_HAS_MISSING, QFLAG_HAS_VAF_EXCEPTIONS, QFLAG_KNOWN_MASK, unpack_nibbles, vaf_from_ad_dp,
};
use crate::quantize::PackedQuality;
use crate::reads::CallReads;
use crate::record_codec::missing_from_presence;
use crate::wire_ext::{get_bytes, get_len, get_str_list, get_varint_u16, get_varint_u32};

/// The reads of the records at the ascending positions `wanted`, among others, and the number of
/// records.
pub(crate) fn decode_reads(
    bytes: &[u8],
    contig: ContigId,
    mode: CapsuleMode,
    wanted: &[u32],
    budget: &mut DecodeBudget,
) -> Result<(Vec<(AlleleUid, CallReads)>, usize), CoreError> {
    if bytes.first() == Some(&GROUP_VERSION_V2) {
        budget.begin_group(bytes.len());
        return decode_reads_v2(bytes, contig, mode, wanted, budget);
    }
    let reads: Vec<_> = match decode_group(bytes, contig, mode, budget)?.records {
        GroupRecords::Lossless(records) => {
            let all = records.iter();
            all.map(|r| (r.allele_uid, CallReads::of_record(r)))
                .collect()
        }
        GroupRecords::Quantized(calls) => {
            let all = calls.iter();
            all.map(|c| (c.allele_uid, CallReads::of_quality(c.quality)))
                .collect()
        }
    };
    let n_records = reads.len();
    Ok((reads, n_records))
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
pub(crate) fn quantized_reads(
    cur: &mut WireCursor<'_>,
    n: usize,
    found: &[(usize, AlleleUid)],
) -> Result<Vec<(AlleleUid, CallReads)>, CoreError> {
    let lanes = decode_quality_lanes(cur, n)?;
    let missing = |idx| lanes.missing.get(idx).copied().unwrap_or(0);
    let reads = found.iter().filter_map(|&(idx, uid)| {
        let quality = PackedQuality {
            gq_bin: 0,
            dp: *lanes.dp.get(idx)?,
            vaf: *lanes.vaf.get(idx)?,
            lpl: 0,
            gt_code: 0,
            phased: false,
            pass: false,
            other_alt: false,
            missing: MissingQuality::from_bits_truncate(missing(idx)),
        };
        Some((uid, CallReads::of_quality(quality)))
    });
    Ok(reads.collect())
}

/// The reads of the records `found`, given by ascending index, among `n` lossless ones.
pub(crate) fn lossless_reads(
    cur: &mut WireCursor<'_>,
    n: usize,
    found: &[(usize, AlleleUid)],
) -> Result<Vec<(AlleleUid, CallReads)>, CoreError> {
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
    let mut found = found.iter().peekable();
    for idx in 0..n {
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
        if let Some((_, uid)) = found.next_if(|(wanted, _)| *wanted == idx) {
            let is_missing = missing_from_presence(presence, 10).contains(MissingQuality::DP);
            let depth = Some(depth).filter(|_| !is_missing);
            out.push((*uid, CallReads::of_counts(depth, allele)));
        }
    }
    Ok(out)
}
