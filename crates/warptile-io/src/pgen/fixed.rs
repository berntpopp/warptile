//! PLINK 2 `.pgen` fixed-width modes (`0x02` hardcalls, `0x03` hardcalls + 16-bit dosages) and
//! variable-width (`0x10`) dosage track (`vrtype` bits `0x20`/`0x40`/`0x60`) encoders and decoders.

use std::io::Write;

use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use super::{
    PGEN_MAGIC, PGEN_MAX_SAMPLE_CT, PGEN_MAX_VARIANT_CT, PgenGenotype, PgenHeader, PgenIndex,
    encode::encode_pgen_genotypes,
    reader::{decode_dense_genovec_sparse, decode_difflist_body, slice_variant_record},
};

/// PLINK 2 fixed-width variant-major hardcall storage mode (`0x02`).
pub const PGEN_MODE_FIXED_HARDCALL: u8 = 0x02;
/// PLINK 2 fixed-width variant-major hardcall + 16-bit dosage storage mode (`0x03`).
pub const PGEN_MODE_FIXED_DOSAGE: u8 = 0x03;
/// Fixed-point dosage scale used by PLINK 2 (`1 / 16,384` per unit, `0..=32,768` -> `0.0..=2.0`).
pub const PGEN_DOSAGE_SCALE: f64 = 16_384.0;
/// Sentinel `u16` encoding a missing dosage in PLINK 2 `.pgen`.
pub const PGEN_DOSAGE_MISSING_U16: u16 = u16::MAX;
/// Maximum valid quantized dosage (`32,768` = `2.0`).
pub const PGEN_DOSAGE_MAX_U16: u16 = 32_768;

/// `vrtype` dosage mode bits (`bits 5..=6`): dense 16-bit dosages for all samples.
pub const PGEN_VRTYPE_DOSAGE_DENSE: u8 = 0x20;
/// `vrtype` dosage mode bits (`bits 5..=6`): sparse `(sample_id, u16)` dosage deltas.
pub const PGEN_VRTYPE_DOSAGE_SPARSE: u8 = 0x40;
/// `vrtype` dosage mode bits (`bits 5..=6`): present-bitmask + 16-bit dosages.
pub const PGEN_VRTYPE_DOSAGE_PRESENT: u8 = 0x60;

/// Quantizes a dosage in `[0.0, 2.0]` to PLINK 2 `u16` (`0..=32768`, `u16::MAX` for missing).
#[must_use]
pub fn encode_pgen_dosage_u16(dosage: Option<f64>) -> u16 {
    let Some(d) = dosage.filter(|v| v.is_finite()) else {
        return PGEN_DOSAGE_MISSING_U16;
    };
    let clamped = d.clamp(0.0, 2.0);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let raw = (clamped * PGEN_DOSAGE_SCALE).round() as u32;
    u16::try_from(raw.min(u32::from(PGEN_DOSAGE_MAX_U16))).unwrap_or(PGEN_DOSAGE_MAX_U16)
}

/// Decodes a PLINK 2 `u16` dosage (`0..=32768` -> `Some(0.0..=2.0)`, `u16::MAX` -> `None`).
///
/// # Errors
/// Returns [`CoreError::Codec`] for values in `32769..65535`.
pub fn decode_pgen_dosage_u16(raw: u16) -> Result<Option<f64>, CoreError> {
    if raw == PGEN_DOSAGE_MISSING_U16 {
        return Ok(None);
    }
    if raw > PGEN_DOSAGE_MAX_U16 {
        return Err(CoreError::Codec(format!(
            "invalid PGEN 16-bit dosage value {raw} (expected 0..={PGEN_DOSAGE_MAX_U16} or {PGEN_DOSAGE_MISSING_U16})"
        )));
    }
    Ok(Some(f64::from(raw) / PGEN_DOSAGE_SCALE))
}

/// Parses a fixed-width PLINK 2 `.pgen` header (mode `0x02` or `0x03`).
pub(super) fn parse_fixed_pgen_header(
    _bytes: &[u8],
    mode: u8,
    variant_ct: u32,
    sample_ct: u32,
    header_flags: u8,
    mut cur: WireCursor<'_>,
) -> Result<PgenHeader, CoreError> {
    let v_usize = usize::try_from(variant_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN fixed variant_ct",
    })?;
    let n_usize = usize::try_from(sample_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN fixed sample_ct",
    })?;
    // Mode 0x02/0x03 may carry an explicit nonref bitarray when bits 6..7 == 3 (0xC0).
    if (header_flags >> 6) == 3 {
        let _ = cur.read_slice(v_usize.div_ceil(8))?;
    }
    let body_start = cur.position();
    let remaining = cur.remaining();
    let hardcall_bytes = n_usize.div_ceil(4);
    let dosage_bytes = n_usize.checked_mul(2).ok_or(CoreError::IntegerOverflow {
        context: "PGEN fixed dosage bytes",
    })?;
    let expected_hard_only =
        v_usize
            .checked_mul(hardcall_bytes)
            .ok_or(CoreError::IntegerOverflow {
                context: "PGEN fixed body length",
            })?;
    let per_var_with_dosage =
        hardcall_bytes
            .checked_add(dosage_bytes)
            .ok_or(CoreError::IntegerOverflow {
                context: "PGEN fixed record length",
            })?;
    let expected_with_dosage =
        v_usize
            .checked_mul(per_var_with_dosage)
            .ok_or(CoreError::IntegerOverflow {
                context: "PGEN fixed dosage body length",
            })?;

    let (has_fixed_dosages, rec_len) = if mode == PGEN_MODE_FIXED_DOSAGE
        && v_usize > 0
        && remaining == expected_with_dosage
    {
        (true, per_var_with_dosage)
    } else if remaining == expected_hard_only {
        (false, hardcall_bytes)
    } else if remaining < expected_hard_only {
        return Err(CoreError::WireEof {
            needed: expected_hard_only,
            remaining,
        });
    } else {
        return Err(CoreError::Codec(format!(
            "PGEN mode {mode:#04x} body length mismatch: got {remaining} bytes, expected {expected_hard_only}{}",
            if mode == PGEN_MODE_FIXED_DOSAGE {
                format!(" or {expected_with_dosage}")
            } else {
                String::new()
            }
        )));
    };

    let rec_len_u32 = u32::try_from(rec_len).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN fixed record length (u32)",
    })?;
    let mut variant_offsets = Vec::with_capacity(v_usize);
    let mut running = u64::try_from(body_start).unwrap_or(0);
    for _ in 0..v_usize {
        variant_offsets.push(running);
        running =
            running
                .checked_add(u64::from(rec_len_u32))
                .ok_or(CoreError::IntegerOverflow {
                    context: "PGEN fixed variant offset",
                })?;
    }
    let vrtype = if has_fixed_dosages {
        PGEN_VRTYPE_DOSAGE_DENSE
    } else {
        0
    };
    Ok(PgenHeader {
        storage_mode: mode,
        has_fixed_dosages,
        variant_ct,
        sample_ct,
        header_flags,
        vrec_len_byte_ct: 4,
        block_offsets: if v_usize == 0 {
            Vec::new()
        } else {
            vec![u64::try_from(body_start).unwrap_or(0)]
        },
        variant_types: vec![vrtype; v_usize],
        variant_lengths: vec![rec_len_u32; v_usize],
        variant_offsets,
    })
}

/// Writes a PLINK 2 mode `0x02` fixed-width hardcall `.pgen` stream.
///
/// # Errors
/// Returns [`CoreError::Codec`], [`CoreError::IntegerOverflow`], or [`CoreError::Storage`].
pub fn write_pgen_fixed_0x02<W: Write>(
    mut writer: W,
    sample_ct: u32,
    variants: &[Vec<PgenGenotype>],
) -> Result<(), CoreError> {
    validate_counts(variants.len(), sample_ct)?;
    let variant_ct = u32::try_from(variants.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN variant_ct",
    })?;
    let mut header = WireWriter::with_capacity(12);
    header.write_raw(&PGEN_MAGIC);
    header.write_u8(PGEN_MODE_FIXED_HARDCALL);
    header.write_u32(variant_ct);
    header.write_u32(sample_ct);
    header.write_u8(0x40); // REF known
    write_all(&mut writer, header.as_slice())?;
    for row in variants {
        let packed = pack_2bit_genotypes(row, sample_ct)?;
        write_all(&mut writer, &packed)?;
    }
    Ok(())
}

/// Writes a PLINK 2 mode `0x03` fixed-width hardcall + 16-bit dosage `.pgen` stream.
///
/// # Errors
/// Returns [`CoreError::Codec`], [`CoreError::IntegerOverflow`], or [`CoreError::Storage`].
pub fn write_pgen_dosage_0x03<W: Write>(
    mut writer: W,
    sample_ct: u32,
    variants: &[Vec<Option<f64>>],
) -> Result<(), CoreError> {
    validate_counts(variants.len(), sample_ct)?;
    let variant_ct = u32::try_from(variants.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN variant_ct",
    })?;
    let mut header = WireWriter::with_capacity(12);
    header.write_raw(&PGEN_MAGIC);
    header.write_u8(PGEN_MODE_FIXED_DOSAGE);
    header.write_u32(variant_ct);
    header.write_u32(sample_ct);
    header.write_u8(0x40);
    write_all(&mut writer, header.as_slice())?;
    for row in variants {
        let hardcalls: Vec<PgenGenotype> = row.iter().copied().map(dosage_to_hardcall).collect();
        let packed = pack_2bit_genotypes(&hardcalls, sample_ct)?;
        write_all(&mut writer, &packed)?;
        let mut ds_buf = WireWriter::with_capacity(row.len().saturating_mul(2));
        for &ds in row {
            ds_buf.write_u16(encode_pgen_dosage_u16(ds));
        }
        write_all(&mut writer, ds_buf.as_slice())?;
    }
    Ok(())
}

/// Writes a PLINK 2 mode `0x10` variable-width `.pgen` stream with sparse (`0x40`) or dense
/// (`0x20`) 16-bit dosage tracks appended to each variant record.
///
/// # Errors
/// Returns [`CoreError::Codec`], [`CoreError::IntegerOverflow`], or [`CoreError::Storage`].
pub fn write_pgen_dosage_0x10<W: Write>(
    mut writer: W,
    sample_ct: u32,
    variants: &[Vec<Option<f64>>],
) -> Result<(), CoreError> {
    validate_counts(variants.len(), sample_ct)?;
    let n_usize = usize::try_from(sample_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN sample_ct",
    })?;
    let mut index = PgenIndex::new(sample_ct)?;
    let mut body = Vec::new();
    for row in variants {
        if row.len() != n_usize {
            return Err(CoreError::Codec(format!(
                "PGEN dosage row length {} mismatches sample_ct {sample_ct}",
                row.len()
            )));
        }
        let hardcalls: Vec<PgenGenotype> = row.iter().copied().map(dosage_to_hardcall).collect();
        let (base_vrtype, mut rec) = encode_pgen_genotypes(&hardcalls)?;

        let mut sparse_deltas: Vec<(u32, u16)> = Vec::new();
        for (idx, (&ds, &hc)) in row.iter().zip(&hardcalls).enumerate() {
            let q = encode_pgen_dosage_u16(ds);
            let hc_q = match hc {
                PgenGenotype::HomRef => 0_u16,
                PgenGenotype::Het => 16_384_u16,
                PgenGenotype::HomAlt => PGEN_DOSAGE_MAX_U16,
                PgenGenotype::Missing => PGEN_DOSAGE_MISSING_U16,
            };
            if q != hc_q {
                sparse_deltas.push((u32::try_from(idx).unwrap_or(u32::MAX), q));
            }
        }

        let vrtype = if sparse_deltas.is_empty() {
            base_vrtype
        } else if sparse_deltas.len().saturating_mul(4) < n_usize {
            let mut dw = WireWriter::new();
            dw.write_varint_u64(u64::try_from(sparse_deltas.len()).unwrap_or(u64::MAX));
            let mut prev = 0_u32;
            for &(sid, _) in &sparse_deltas {
                dw.write_varint_u64(u64::from(sid.saturating_sub(prev)));
                prev = sid.saturating_add(1);
            }
            for &(_, q) in &sparse_deltas {
                dw.write_u16(q);
            }
            rec.extend_from_slice(dw.as_slice());
            base_vrtype | PGEN_VRTYPE_DOSAGE_SPARSE
        } else {
            let mut dw = WireWriter::with_capacity(n_usize.saturating_mul(2));
            for &ds in row {
                dw.write_u16(encode_pgen_dosage_u16(ds));
            }
            rec.extend_from_slice(dw.as_slice());
            base_vrtype | PGEN_VRTYPE_DOSAGE_DENSE
        };

        index.push(vrtype, rec.len())?;
        body.extend_from_slice(&rec);
    }
    write_all(&mut writer, &index.header()?)?;
    write_all(&mut writer, &body)
}

/// Decodes continuous imputed dosages (`Some(0.0..=2.0)` or `None` for missing) for one variant
/// across PLINK 2 `.pgen` modes `0x02`, `0x03`, and `0x10` (hardcall-only and dosage tracks
/// `0x20`/`0x40`/`0x60`).
///
/// # Errors
/// Returns [`CoreError::Codec`], [`CoreError::WireEof`], or [`CoreError::NotFound`] on invalid
/// indices or malformed records.
pub fn decode_pgen_variant_imputed_dosages(
    bytes: &[u8],
    header: &PgenHeader,
    variant_idx: usize,
) -> Result<Vec<Option<f64>>, CoreError> {
    let vrtype = header
        .variant_types
        .get(variant_idx)
        .copied()
        .ok_or_else(|| CoreError::NotFound(format!("PGEN variant {variant_idx}")))?;
    let rec = slice_variant_record(bytes, header, variant_idx)?;
    let n = usize::try_from(header.sample_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN sample_ct",
    })?;
    let base_vrtype = vrtype & 0x07;
    let dosage_mode = vrtype & 0x60;

    // 1. Decode base hardcalls and locate the byte offset where optional dosage track starts.
    let (hardcalls, mut cur) = decode_hardcall_prefix(rec, header.sample_ct, base_vrtype)?;
    // Skip optional unphased/phased het bitvector (vrtype & 0x10) if present before dosage track.
    if (vrtype & 0x10) != 0 {
        let het_ct = hardcalls
            .iter()
            .filter(|&&g| g == PgenGenotype::Het)
            .count();
        let _ = cur.read_slice(het_ct.div_ceil(8))?;
        if (vrtype & 0x08) != 0 {
            let _ = cur.read_slice(het_ct.div_ceil(8))?;
        }
    }

    let mut out: Vec<Option<f64>> = hardcalls
        .iter()
        .map(|g| g.dosage().map(f64::from))
        .collect();

    match dosage_mode {
        0 => {
            if cur.remaining() != 0 {
                return Err(CoreError::Codec(format!(
                    "trailing {} bytes in hardcall-only PGEN record",
                    cur.remaining()
                )));
            }
            Ok(out)
        }
        PGEN_VRTYPE_DOSAGE_DENSE => decode_dense_dosages(&mut cur, &mut out, n),
        PGEN_VRTYPE_DOSAGE_SPARSE => decode_sparse_dosages(&mut cur, &mut out, n),
        PGEN_VRTYPE_DOSAGE_PRESENT => decode_present_dosages(&mut cur, &mut out, n),
        _ => Err(CoreError::Codec(format!(
            "unsupported PGEN dosage mode {dosage_mode:#04x}"
        ))),
    }
}

fn decode_dense_dosages(
    cur: &mut WireCursor<'_>,
    out: &mut [Option<f64>],
    n: usize,
) -> Result<Vec<Option<f64>>, CoreError> {
    for slot in out.iter_mut().take(n) {
        *slot = decode_pgen_dosage_u16(cur.read_u16()?)?;
    }
    if !cur.is_eof() {
        return Err(CoreError::Codec(
            "trailing bytes after PGEN dense dosage track".to_owned(),
        ));
    }
    Ok(out.to_vec())
}

fn decode_sparse_dosages(
    cur: &mut WireCursor<'_>,
    out: &mut [Option<f64>],
    n: usize,
) -> Result<Vec<Option<f64>>, CoreError> {
    let count =
        usize::try_from(cur.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
            context: "PGEN sparse dosage count",
        })?;
    if count > n {
        return Err(CoreError::Codec(format!(
            "PGEN sparse dosage count {count} exceeds sample_ct {n}"
        )));
    }
    let mut ids = Vec::with_capacity(count);
    let mut next = 0_u32;
    for _ in 0..count {
        let delta =
            u32::try_from(cur.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
                context: "PGEN sparse dosage delta",
            })?;
        let sid = next.checked_add(delta).ok_or(CoreError::IntegerOverflow {
            context: "PGEN sparse dosage sample_id",
        })?;
        ids.push(sid);
        next = sid.saturating_add(1);
    }
    for sid in ids {
        let val = decode_pgen_dosage_u16(cur.read_u16()?)?;
        let idx = usize::try_from(sid).map_err(|_| CoreError::IntegerOverflow {
            context: "PGEN sparse dosage idx",
        })?;
        let slot = out.get_mut(idx).ok_or_else(|| {
            CoreError::Codec(format!("PGEN dosage sample_id {sid} out of bounds"))
        })?;
        *slot = val;
    }
    if !cur.is_eof() {
        return Err(CoreError::Codec(
            "trailing bytes after PGEN sparse dosage track".to_owned(),
        ));
    }
    Ok(out.to_vec())
}

fn decode_present_dosages(
    cur: &mut WireCursor<'_>,
    out: &mut [Option<f64>],
    n: usize,
) -> Result<Vec<Option<f64>>, CoreError> {
    let mask = cur.read_slice(n.div_ceil(8))?;
    for (idx, slot) in out.iter_mut().enumerate().take(n) {
        let present = mask
            .get(idx / 8)
            .is_some_and(|&b| ((b >> (idx % 8)) & 1) != 0);
        if present {
            *slot = decode_pgen_dosage_u16(cur.read_u16()?)?;
        }
    }
    if !cur.is_eof() {
        return Err(CoreError::Codec(
            "trailing bytes after PGEN present-mask dosage track".to_owned(),
        ));
    }
    Ok(out.to_vec())
}

fn decode_hardcall_prefix(
    rec: &[u8],
    sample_ct: u32,
    base_vrtype: u8,
) -> Result<(Vec<PgenGenotype>, WireCursor<'_>), CoreError> {
    let n = usize::try_from(sample_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN sample_ct",
    })?;
    match base_vrtype {
        0 => {
            let hc_bytes = n.div_ceil(4);
            let mut cur = WireCursor::new(rec);
            let slice = cur.read_slice(hc_bytes)?;
            let (maj, excs) = decode_dense_genovec_sparse(slice, sample_ct)?;
            let mut out = vec![maj; n];
            for (sid, g) in excs {
                if let Ok(i) = usize::try_from(sid)
                    && let Some(slot) = out.get_mut(i)
                {
                    *slot = g;
                }
            }
            Ok((out, cur))
        }
        5 => Ok((vec![PgenGenotype::HomRef; n], WireCursor::new(rec))),
        4 | 6 | 7 => {
            let majority = PgenGenotype::from_code(base_vrtype.saturating_sub(4));
            let mut cur = WireCursor::new(rec);
            let raw_len = cur.read_varint_u64()?;
            let exc_len = usize::try_from(raw_len).map_err(|_| CoreError::IntegerOverflow {
                context: "PGEN difflist len",
            })?;
            let excs = if exc_len == 0 {
                Vec::new()
            } else {
                decode_difflist_body(&mut cur, sample_ct, majority, exc_len, true)?
            };
            let mut out = vec![majority; n];
            for (sid, g) in excs {
                if let Ok(i) = usize::try_from(sid)
                    && let Some(slot) = out.get_mut(i)
                {
                    *slot = g;
                }
            }
            Ok((out, cur))
        }
        other => Err(CoreError::Codec(format!(
            "unsupported PGEN base vrtype {other}"
        ))),
    }
}

pub(crate) fn dosage_to_hardcall(dosage: Option<f64>) -> PgenGenotype {
    match dosage.filter(|v| v.is_finite()) {
        None => PgenGenotype::Missing,
        Some(d) if d < 0.5 => PgenGenotype::HomRef,
        Some(d) if d < 1.5 => PgenGenotype::Het,
        Some(_) => PgenGenotype::HomAlt,
    }
}

fn pack_2bit_genotypes(row: &[PgenGenotype], sample_ct: u32) -> Result<Vec<u8>, CoreError> {
    let n = usize::try_from(sample_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN sample_ct",
    })?;
    if row.len() != n {
        return Err(CoreError::Codec(format!(
            "PGEN hardcall row length {} mismatches sample_ct {sample_ct}",
            row.len()
        )));
    }
    Ok(row
        .chunks(4)
        .map(|quad| {
            quad.iter()
                .rev()
                .fold(0_u8, |byte, &g| (byte << 2) | (g as u8))
        })
        .collect())
}

fn validate_counts(variant_ct: usize, sample_ct: u32) -> Result<(), CoreError> {
    let v = u32::try_from(variant_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN variant_ct",
    })?;
    if v > PGEN_MAX_VARIANT_CT {
        return Err(CoreError::Codec(format!(
            "PGEN variant_ct {v} exceeds maximum {PGEN_MAX_VARIANT_CT}"
        )));
    }
    if sample_ct > PGEN_MAX_SAMPLE_CT || (v > 0 && sample_ct == 0) {
        return Err(CoreError::Codec(format!(
            "invalid PGEN sample_ct {sample_ct}"
        )));
    }
    Ok(())
}

fn write_all<W: Write>(writer: &mut W, bytes: &[u8]) -> Result<(), CoreError> {
    writer
        .write_all(bytes)
        .map_err(|e| CoreError::Storage(format!("write PGEN: {e}")))
}
