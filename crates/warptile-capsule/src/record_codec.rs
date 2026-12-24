//! Compact per-record field codecs: allele payload dictionary entries, `AlleleSnvCodec`
//! 3-byte tags, and lossless clinical `FORMAT` fields.

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AllelePayload, CapsuleVariantRecord, CoreError, GenotypeCall, LocalAlleleProjection,
    LogHeteroplasmy, LogMicroVaf, MissingQuality, OrientedNodeStep, PartitionKind, PhaseInfo,
    PloidyException, SvClaim,
};

use crate::wire_ext::{
    get_bool, get_bytes, get_ext_tags, get_len, get_str, get_str_list, get_u16_list, get_u32_list,
    get_varint_u16, get_varint_u32, put_bytes, put_ext_tags, put_len, put_str, put_str_list,
    put_u16_list, put_u32_list,
};

/// Width of the `AlleleSnvCodec` block-local offset field in bits (`1 Mbp` blocks).
pub const SNV_OFFSET_BITS: u32 = 20;
/// Escape tag: linear anchor with a non-SNV `LinearAlt` payload (indel/MNV/symbolic).
pub const TAG_LINEAR_INDEL: u8 = 12;
/// Escape tag: linear anchor with a non-`LinearAlt` payload (novel seq, SV claim, walk).
pub const TAG_LINEAR_OTHER: u8 = 13;
/// Escape tag: region-anchored repeat locus.
pub const TAG_REGION_REPEAT: u8 = 14;
/// Escape tag: pangenome graph snarl anchor.
pub const TAG_GRAPH_SNARL: u8 = 15;

const BASES: [u8; 4] = *b"ACGT";

fn base_rank(base: u8) -> Option<u8> {
    match base {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// Returns the 4-bit SNV pair code (`0..12`) for a `ref -> alt` base substitution.
#[must_use]
pub fn snv_code(ref_base: u8, alt_base: u8) -> Option<u8> {
    let r = base_rank(ref_base)?;
    let a = base_rank(alt_base)?;
    if r == a {
        return None;
    }
    let alt_slot = if a > r { a - 1 } else { a };
    Some(r * 3 + alt_slot)
}

/// Inverts [`snv_code`] into `(ref_base, alt_base)`.
#[must_use]
pub fn snv_bases(code: u8) -> Option<(u8, u8)> {
    if code >= 12 {
        return None;
    }
    let r = code / 3;
    let slot = code % 3;
    let a = if slot >= r { slot + 1 } else { slot };
    Some((*BASES.get(usize::from(r))?, *BASES.get(usize::from(a))?))
}

/// Returns the SNV code if `payload` is a single-base `ACGT` substitution.
#[must_use]
pub fn payload_snv_code(payload: &AllelePayload) -> Option<u8> {
    match payload {
        AllelePayload::LinearAlt {
            ref_bases,
            alt_bases,
        } => match (ref_bases.as_slice(), alt_bases.as_slice()) {
            ([r], [a]) => snv_code(*r, *a),
            _ => None,
        },
        _ => None,
    }
}

/// Packs a 3-byte `AlleleSnvCodec` tag (`20-bit offset | 4-bit code`).
#[must_use]
pub fn pack_tag(offset: u32, code: u8) -> [u8; 3] {
    let packed = ((offset & 0x000F_FFFF) << 4) | u32::from(code & 0x0F);
    let [b0, b1, b2, _] = packed.to_le_bytes();
    [b0, b1, b2]
}

/// Unpacks a 3-byte tag into `(offset, code)`.
#[must_use]
pub fn unpack_tag(tag: [u8; 3]) -> (u32, u8) {
    let [b0, b1, b2] = tag;
    let packed = u32::from_le_bytes([b0, b1, b2, 0]);
    let code = u8::try_from(packed & 0x0F).unwrap_or(0);
    (packed >> 4, code)
}

/// Serializes one allele payload dictionary entry.
///
/// # Errors
/// Returns [`CoreError::IntegerOverflow`] if a length cannot be framed.
pub fn encode_payload(w: &mut WireWriter, payload: &AllelePayload) -> Result<(), CoreError> {
    match payload {
        AllelePayload::LinearAlt {
            ref_bases,
            alt_bases,
        } => {
            w.write_u8(1);
            put_bytes(w, ref_bases)?;
            put_bytes(w, alt_bases)?;
        }
        AllelePayload::GraphWalk { steps } => {
            w.write_u8(2);
            put_len(w, steps.len())?;
            for step in steps {
                w.write_varint_u64(step.node_id);
                w.write_u8(u8::from(step.reverse));
            }
        }
        AllelePayload::NovelAssemblySeq {
            seq_vrs_digest,
            length_bp,
            inline_preview,
        } => {
            w.write_u8(3);
            w.write_raw(seq_vrs_digest);
            w.write_varint_u64(u64::from(*length_bp));
            put_bytes(w, inline_preview)?;
        }
        AllelePayload::StructuralClaim {
            claim,
            sv_cluster_id,
            length_bp,
        } => {
            w.write_u8(4);
            w.write_u8(*claim as u8);
            w.write_u64(*sv_cluster_id);
            w.write_i32(*length_bp);
        }
        AllelePayload::RepeatDiplotype {
            repeat_unit_counts,
            star_allele_tag,
        } => {
            w.write_u8(5);
            put_u16_list(w, repeat_unit_counts)?;
            match star_allele_tag {
                Some(tag) => {
                    w.write_u8(1);
                    put_str(w, tag)?;
                }
                None => w.write_u8(0),
            }
        }
    }
    Ok(())
}

/// Decodes one allele payload dictionary entry.
///
/// # Errors
/// Returns [`CoreError::WireEof`] or [`CoreError::Codec`] on malformed input.
pub fn decode_payload(cur: &mut WireCursor<'_>) -> Result<AllelePayload, CoreError> {
    let kind = cur.read_u8()?;
    let payload = match kind {
        1 => AllelePayload::LinearAlt {
            ref_bases: get_bytes(cur)?.to_vec(),
            alt_bases: get_bytes(cur)?.to_vec(),
        },
        2 => {
            let n = get_len(cur, 2)?;
            let mut steps = Vec::with_capacity(n);
            for _ in 0..n {
                let node_id = cur.read_varint_u64()?;
                let reverse = get_bool(cur)?;
                steps.push(OrientedNodeStep { node_id, reverse });
            }
            AllelePayload::GraphWalk { steps }
        }
        3 => AllelePayload::NovelAssemblySeq {
            seq_vrs_digest: cur.read_array::<24>()?,
            length_bp: get_varint_u32(cur)?,
            inline_preview: get_bytes(cur)?.to_vec(),
        },
        4 => {
            let claim = match cur.read_u8()? {
                1 => SvClaim::Abundance,
                2 => SvClaim::Junction,
                3 => SvClaim::AbundanceAndJunction,
                other => return Err(CoreError::Codec(format!("invalid SV claim {other}"))),
            };
            AllelePayload::StructuralClaim {
                claim,
                sv_cluster_id: cur.read_u64()?,
                length_bp: cur.read_i32()?,
            }
        }
        5 => {
            let repeat_unit_counts = get_u16_list(cur)?;
            let star_allele_tag = if get_bool(cur)? {
                Some(get_str(cur)?)
            } else {
                None
            };
            AllelePayload::RepeatDiplotype {
                repeat_unit_counts,
                star_allele_tag,
            }
        }
        other => {
            return Err(CoreError::Codec(format!(
                "invalid allele payload kind {other}"
            )));
        }
    };
    Ok(payload)
}

/// Decodes a partition byte.
///
/// # Errors
/// Returns [`CoreError::Codec`] for unknown discriminants.
pub fn decode_partition(byte: u8) -> Result<PartitionKind, CoreError> {
    match byte {
        0 => Ok(PartitionKind::GermlineDiploid),
        1 => Ok(PartitionKind::SomaticDisjoint),
        other => Err(CoreError::Codec(format!("invalid partition {other}"))),
    }
}

/// Encodes a partition as one byte.
#[must_use]
pub const fn partition_byte(partition: PartitionKind) -> u8 {
    match partition {
        PartitionKind::GermlineDiploid => 0,
        PartitionKind::SomaticDisjoint => 1,
    }
}

pub(crate) fn put_gt(w: &mut WireWriter, gt: &GenotypeCall) -> Result<(), CoreError> {
    put_len(w, gt.alleles.len())?;
    for allele in &gt.alleles {
        w.write_varint_u64(allele.map_or(0, |a| u64::from(a) + 1));
    }
    w.write_u8(u8::from(gt.phased));
    Ok(())
}

pub(crate) fn get_gt(cur: &mut WireCursor<'_>) -> Result<GenotypeCall, CoreError> {
    let n = get_len(cur, 1)?;
    let mut alleles = Vec::with_capacity(n);
    for _ in 0..n {
        let raw = get_varint_u32(cur)?;
        alleles.push(match raw.checked_sub(1) {
            Some(a) => Some(u16::try_from(a).map_err(|_| CoreError::IntegerOverflow {
                context: "GT allele index (u16)",
            })?),
            None => None,
        });
    }
    let phased = get_bool(cur)?;
    Ok(GenotypeCall { alleles, phased })
}

pub(crate) fn put_phase(w: &mut WireWriter, phase: &PhaseInfo) -> Result<(), CoreError> {
    w.write_u8(u8::from(phase.phased) | (u8::from(phase.phase_set.is_some()) << 1));
    if let Some(ps) = phase.phase_set {
        w.write_varint_u64(u64::from(ps));
    }
    put_u32_list(w, &phase.psl)?;
    put_u32_list(w, &phase.pso)
}

pub(crate) fn get_phase(cur: &mut WireCursor<'_>) -> Result<PhaseInfo, CoreError> {
    let bits = cur.read_u8()?;
    if bits & !0x03 != 0 {
        return Err(CoreError::Codec(format!("invalid phase bits {bits:#04x}")));
    }
    let phase_set = if bits & 0x02 != 0 {
        Some(get_varint_u32(cur)?)
    } else {
        None
    };
    Ok(PhaseInfo {
        phased: bits & 0x01 != 0,
        phase_set,
        psl: get_u32_list(cur)?,
        pso: get_u32_list(cur)?,
    })
}

pub(crate) fn put_local_alleles(
    w: &mut WireWriter,
    la: &LocalAlleleProjection,
) -> Result<(), CoreError> {
    put_u16_list(w, &la.laa)?;
    put_u32_list(w, &la.lad)?;
    put_u16_list(w, &la.lpl)?;
    put_len(w, la.residual_pl.len())?;
    for &(idx, val) in &la.residual_pl {
        w.write_varint_u64(u64::from(idx));
        w.write_varint_u64(u64::from(val));
    }
    Ok(())
}

pub(crate) fn get_local_alleles(
    cur: &mut WireCursor<'_>,
) -> Result<LocalAlleleProjection, CoreError> {
    let laa = get_u16_list(cur)?;
    let lad = get_u32_list(cur)?;
    let lpl = get_u16_list(cur)?;
    let n = get_len(cur, 2)?;
    let mut residual_pl = Vec::with_capacity(n);
    for _ in 0..n {
        residual_pl.push((get_varint_u16(cur)?, get_varint_u16(cur)?));
    }
    Ok(LocalAlleleProjection {
        laa,
        lad,
        lpl,
        residual_pl,
    })
}

pub(crate) fn decode_ploidy(byte: u8) -> Result<PloidyException, CoreError> {
    match byte {
        0 => Ok(PloidyException::ZeroCopy),
        1 => Ok(PloidyException::Haploid),
        2 => Ok(PloidyException::Diploid),
        other => Err(CoreError::Codec(format!(
            "invalid ploidy exception {other}"
        ))),
    }
}

/// Presence-mask bits `shift` (`GQ` missing) and `shift + 1` (`DP` missing). They are zero in
/// files written before missing values were recorded, which decode to "reported".
pub(crate) fn missing_presence_bits(missing: MissingQuality, shift: u16) -> u16 {
    (u16::from(missing.contains(MissingQuality::GQ)) << shift)
        | (u16::from(missing.contains(MissingQuality::DP)) << (shift + 1))
}

/// Inverse of [`missing_presence_bits`].
pub(crate) fn missing_from_presence(presence: u16, shift: u16) -> MissingQuality {
    let mut out = MissingQuality::empty();
    out.set(MissingQuality::GQ, presence & (1 << shift) != 0);
    out.set(MissingQuality::DP, presence & (1 << (shift + 1)) != 0);
    out
}

/// Lossless clinical fields of a record (everything except allele identity and flags).
pub(crate) type LosslessFields = CapsuleVariantRecord;

/// Writes every lossless clinical field of `rec` except identity (`uid`/anchor/payload/flags).
///
/// # Errors
/// Returns [`CoreError::IntegerOverflow`] if a length cannot be framed.
pub fn encode_lossless_fields(
    w: &mut WireWriter,
    rec: &CapsuleVariantRecord,
) -> Result<(), CoreError> {
    w.write_u8(partition_byte(rec.partition));
    put_gt(w, &rec.gt)?;
    put_phase(w, &rec.phase)?;
    put_str_list(w, &rec.filter)?;
    w.write_u8(rec.gq);
    w.write_varint_u64(u64::from(rec.dp));
    let presence: u16 = u16::from(rec.alt_depth.is_some())
        | (u16::from(rec.somatic_vaf.is_some()) << 1)
        | (u16::from(rec.heteroplasmy.is_some()) << 2)
        | (u16::from(rec.local_alleles.is_some()) << 3)
        | (u16::from(rec.record_id.is_some()) << 4)
        | (u16::from(rec.qual.is_some()) << 5)
        | (u16::from(rec.m5mc.is_some()) << 6)
        | (u16::from(rec.m5hmc.is_some()) << 7)
        | (u16::from(rec.ploidy_override.is_some()) << 8)
        | missing_presence_bits(rec.missing, 9);
    w.write_varint_u64(u64::from(presence));
    if let Some(ad) = rec.alt_depth {
        w.write_varint_u64(u64::from(ad));
    }
    if let Some(v) = rec.somatic_vaf {
        w.write_u8(v.0);
    }
    if let Some(h) = rec.heteroplasmy {
        w.write_u8(h.0);
    }
    if let Some(la) = &rec.local_alleles {
        put_local_alleles(w, la)?;
    }
    if let Some(id) = &rec.record_id {
        put_str(w, id)?;
    }
    if let Some(q) = rec.qual {
        w.write_f32(q);
    }
    if let Some(m) = rec.m5mc {
        w.write_u8(m);
    }
    if let Some(m) = rec.m5hmc {
        w.write_u8(m);
    }
    if let Some(p) = rec.ploidy_override {
        w.write_u8(p.copy_count());
    }
    w.write_varint_u64(u64::from(rec.source_alt_index));
    put_ext_tags(w, &rec.ext_tags)
}

/// Reads lossless clinical fields into `rec` (identity fields must already be populated).
///
/// # Errors
/// Returns [`CoreError::WireEof`] or [`CoreError::Codec`] on malformed input.
pub fn decode_lossless_fields(
    cur: &mut WireCursor<'_>,
    rec: &mut LosslessFields,
) -> Result<(), CoreError> {
    rec.partition = decode_partition(cur.read_u8()?)?;
    rec.gt = get_gt(cur)?;
    rec.phase = get_phase(cur)?;
    rec.filter = get_str_list(cur)?;
    rec.gq = cur.read_u8()?;
    rec.dp = get_varint_u32(cur)?;
    let presence = get_varint_u16(cur)?;
    if presence >> 11 != 0 {
        return Err(CoreError::Codec(format!(
            "invalid presence mask {presence:#x}"
        )));
    }
    let has = |bit: u16| presence & (1 << bit) != 0;
    rec.alt_depth = if has(0) {
        Some(get_varint_u32(cur)?)
    } else {
        None
    };
    rec.somatic_vaf = if has(1) {
        Some(LogMicroVaf(cur.read_u8()?))
    } else {
        None
    };
    rec.heteroplasmy = if has(2) {
        Some(LogHeteroplasmy(cur.read_u8()?))
    } else {
        None
    };
    rec.local_alleles = if has(3) {
        Some(get_local_alleles(cur)?)
    } else {
        None
    };
    rec.record_id = if has(4) { Some(get_str(cur)?) } else { None };
    rec.qual = if has(5) { Some(cur.read_f32()?) } else { None };
    rec.m5mc = if has(6) { Some(cur.read_u8()?) } else { None };
    rec.m5hmc = if has(7) { Some(cur.read_u8()?) } else { None };
    rec.ploidy_override = if has(8) {
        Some(decode_ploidy(cur.read_u8()?)?)
    } else {
        None
    };
    rec.missing = missing_from_presence(presence, 9);
    rec.source_alt_index = get_varint_u16(cur)?;
    rec.ext_tags = get_ext_tags(cur)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{pack_tag, snv_bases, snv_code, unpack_tag};

    #[test]
    fn snv_codes_cover_twelve_pairs() {
        let mut seen = std::collections::BTreeSet::new();
        for r in *b"ACGT" {
            for a in *b"ACGT" {
                if let Some(code) = snv_code(r, a) {
                    assert_eq!(snv_bases(code), Some((r, a)));
                    seen.insert(code);
                }
            }
        }
        assert_eq!(seen.len(), 12);
        assert_eq!(unpack_tag(pack_tag(0xF_FFFF, 15)), (0xF_FFFF, 15));
    }
}
