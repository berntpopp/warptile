//! PLINK 2 `.pgen` fixed-width modes (`0x02` hardcalls, `0x03` hardcalls + 16-bit dosages) and
//! variable-width (`0x10`) main tracks (`vrtype & 0x07` in `{0, 1, 2, 3, 4, 6, 7}`), phase tracks
//! (`0x10`), and dosage tracks (`0x20` sparse difflist, `0x40` dense, `0x60` present bitarray)
//! matching upstream `chrchang/plink-ng` `pgen_spec.tex`.

use std::io::Write;

use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

pub use super::dosage::{
    PGEN_DOSAGE_MAX_U16, PGEN_DOSAGE_MISSING_U16, PGEN_DOSAGE_SCALE, PGEN_VRTYPE_DOSAGE_DENSE,
    PGEN_VRTYPE_DOSAGE_PRESENT, PGEN_VRTYPE_DOSAGE_SPARSE, decode_pgen_dosage_u16,
    encode_pgen_dosage_u16,
};
use super::dosage::{
    decode_dense_dosages, decode_present_dosages, decode_sparse_dosages, dosage_to_hardcall,
    encode_difflist_sample_ids, skip_phase_track,
};
use super::encode::encode_pgen_genotypes;
use super::reader::{
    decode_dense_genovec_sparse, decode_difflist_body, decode_difflist_entries,
    slice_variant_record,
};
use super::{
    PGEN_MAGIC, PGEN_MAX_SAMPLE_CT, PGEN_MAX_VARIANT_CT, PGEN_VARIANTS_PER_BLOCK, PgenGenotype,
    PgenHeader, PgenIndex,
};

/// PLINK 2 fixed-width variant-major hardcall storage mode (`0x02`).
pub const PGEN_MODE_FIXED_HARDCALL: u8 = 0x02;
/// PLINK 2 fixed-width variant-major hardcall + 16-bit dosage storage mode (`0x03`).
pub const PGEN_MODE_FIXED_DOSAGE: u8 = 0x03;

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
    header.write_u8(0x40);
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

/// Writes a PLINK 2 mode `0x10` variable-width `.pgen` stream with spec-exact sparse difflist
/// (`0x20`) or unconditional dense (`0x40`) 16-bit dosage tracks appended to each variant record.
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
        } else if sparse_deltas.len() <= n_usize / 8 {
            let ids: Vec<u32> = sparse_deltas.iter().map(|&(id, _)| id).collect();
            let mut dw = WireWriter::new();
            encode_difflist_sample_ids(&mut dw, sample_ct, &ids)?;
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

/// Decodes hardcalls and continuous imputed dosages (`Some(0.0..=2.0)` or `None` for missing) for
/// one variant across PLINK 2 `.pgen` modes `0x02`, `0x03`, and `0x10` (main tracks `0`, `1`,
/// LD `2`/`3`, sparse `4`/`6`/`7`; phase track `0x10`; dosage tracks `0x20`/`0x40`/`0x60`).
///
/// # Errors
/// Returns [`CoreError::Codec`], [`CoreError::WireEof`], or [`CoreError::NotFound`] on invalid
/// indices, unsupported `0x08`/`0x80` aux tracks, or malformed records.
pub fn decode_pgen_variant_imputed_dosages(
    bytes: &[u8],
    header: &PgenHeader,
    variant_idx: usize,
) -> Result<Vec<Option<f64>>, CoreError> {
    let (_hc, dosages) = decode_pgen_variant_with_state(bytes, header, variant_idx, None)?;
    Ok(dosages)
}

/// Decodes `(hardcalls, dosages)` for `variant_idx`, reusing `prev_non_ld` when scanning
/// sequentially so LD-compressed (`vrtype 2`/`3`) variants decode in O(difflist) time.
pub(super) fn decode_pgen_variant_with_state(
    bytes: &[u8],
    header: &PgenHeader,
    variant_idx: usize,
    prev_non_ld: Option<&[PgenGenotype]>,
) -> Result<(Vec<PgenGenotype>, Vec<Option<f64>>), CoreError> {
    let vrtype = header
        .variant_types
        .get(variant_idx)
        .copied()
        .ok_or_else(|| CoreError::NotFound(format!("PGEN variant {variant_idx}")))?;
    if (vrtype & 0x08) != 0 {
        return Err(CoreError::Codec(format!(
            "PGEN variant {variant_idx} has unsupported multiallelic patch track (vrtype {vrtype:#04x})"
        )));
    }
    if (vrtype & 0x80) != 0 {
        return Err(CoreError::Codec(format!(
            "PGEN variant {variant_idx} has unsupported phased dosage track (vrtype {vrtype:#04x})"
        )));
    }
    let rec = slice_variant_record(bytes, header, variant_idx)?;
    let base_vrtype = vrtype & 0x07;

    let owned_ref;
    let ld_ref: Option<&[PgenGenotype]> = if base_vrtype == 2 || base_vrtype == 3 {
        if let Some(prev) = prev_non_ld {
            Some(prev)
        } else {
            owned_ref = resolve_prev_non_ld_hardcalls(bytes, header, variant_idx)?;
            Some(owned_ref.as_slice())
        }
    } else {
        None
    };

    decode_pgen_record_slice(rec, header.sample_ct, vrtype, ld_ref)
}

/// Decodes one raw PLINK 2 `.pgen` variant record slice (already framed by length) into
/// `(hardcalls, continuous_dosages)` for streaming file-backed PGEN ingestion.
///
/// Supports main tracks `0`/`1`/LD `2`/`3`/sparse `4`/`5`/`6`/`7`, phase skip (`0x10`), and
/// dosage tracks `0x20` (sparse difflist), `0x40` (dense), `0x60` (present bitarray).
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::WireEof`] on malformed or unsupported tracks.
pub(crate) fn decode_pgen_record_slice(
    rec: &[u8],
    sample_ct: u32,
    vrtype: u8,
    ld_ref: Option<&[PgenGenotype]>,
) -> Result<(Vec<PgenGenotype>, Vec<Option<f64>>), CoreError> {
    if (vrtype & 0x08) != 0 {
        return Err(CoreError::Codec(format!(
            "PGEN variant has unsupported multiallelic patch track (vrtype {vrtype:#04x})"
        )));
    }
    if (vrtype & 0x80) != 0 {
        return Err(CoreError::Codec(format!(
            "PGEN variant has unsupported phased dosage track (vrtype {vrtype:#04x})"
        )));
    }
    let n = usize::try_from(sample_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN sample_ct",
    })?;
    let base_vrtype = vrtype & 0x07;
    let dosage_mode = vrtype & 0x60;

    let (hardcalls, mut cur) = decode_hardcall_prefix(rec, sample_ct, base_vrtype, ld_ref)?;
    if (vrtype & 0x10) != 0 {
        skip_phase_track(&mut cur, &hardcalls)?;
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
            Ok((hardcalls, out))
        }
        PGEN_VRTYPE_DOSAGE_DENSE => {
            decode_dense_dosages(&mut cur, &mut out, n)?;
            Ok((hardcalls, out))
        }
        PGEN_VRTYPE_DOSAGE_SPARSE => {
            decode_sparse_dosages(&mut cur, sample_ct, &mut out, n)?;
            Ok((hardcalls, out))
        }
        PGEN_VRTYPE_DOSAGE_PRESENT => {
            decode_present_dosages(&mut cur, &mut out, n)?;
            Ok((hardcalls, out))
        }
        _ => Err(CoreError::Codec(format!(
            "unsupported PGEN dosage mode {dosage_mode:#04x}"
        ))),
    }
}

fn resolve_prev_non_ld_hardcalls(
    bytes: &[u8],
    header: &PgenHeader,
    variant_idx: usize,
) -> Result<Vec<PgenGenotype>, CoreError> {
    let block_start = (variant_idx / PGEN_VARIANTS_PER_BLOCK) * PGEN_VARIANTS_PER_BLOCK;
    let mut scan = variant_idx;
    while scan > block_start {
        scan -= 1;
        let vt = header.variant_types.get(scan).copied().unwrap_or(0) & 0x07;
        if vt != 2 && vt != 3 {
            let rec = slice_variant_record(bytes, header, scan)?;
            let (hc, _) = decode_hardcall_prefix(rec, header.sample_ct, vt, None)?;
            return Ok(hc);
        }
    }
    Err(CoreError::Codec(format!(
        "PGEN LD-compressed variant {variant_idx} has no preceding non-LD reference variant in block"
    )))
}

fn decode_hardcall_prefix<'a>(
    rec: &'a [u8],
    sample_ct: u32,
    base_vrtype: u8,
    prev_non_ld: Option<&[PgenGenotype]>,
) -> Result<(Vec<PgenGenotype>, WireCursor<'a>), CoreError> {
    let n = usize::try_from(sample_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN sample_ct",
    })?;
    let mut cur = WireCursor::new(rec);
    match base_vrtype {
        0 => {
            let slice = cur.read_slice(n.div_ceil(4))?;
            let (maj, excs) = decode_dense_genovec_sparse(slice, sample_ct)?;
            let mut out = vec![maj; n];
            apply_geno_exceptions(&mut out, &excs, sample_ct)?;
            Ok((out, cur))
        }
        1 => {
            let cat = cur.read_u8()?;
            let (low_g, high_g) = match cat {
                1 => (PgenGenotype::HomRef, PgenGenotype::Het),
                2 => (PgenGenotype::HomRef, PgenGenotype::HomAlt),
                3 => (PgenGenotype::HomRef, PgenGenotype::Missing),
                5 => (PgenGenotype::Het, PgenGenotype::HomAlt),
                6 => (PgenGenotype::Het, PgenGenotype::Missing),
                9 => (PgenGenotype::HomAlt, PgenGenotype::Missing),
                other => {
                    return Err(CoreError::Codec(format!(
                        "invalid PGEN vrtype 1 category byte {other} (expected 1, 2, 3, 5, 6, or 9)"
                    )));
                }
            };
            let bits = cur.read_slice(n.div_ceil(8))?;
            let mut out = Vec::with_capacity(n);
            for i in 0..n {
                let b = bits.get(i / 8).copied().unwrap_or(0);
                let g = if ((b >> (i % 8)) & 1) == 0 {
                    low_g
                } else {
                    high_g
                };
                out.push(g);
            }
            let exc_len = usize::try_from(cur.read_varint_u64()?).map_err(|_| {
                CoreError::IntegerOverflow {
                    context: "PGEN vrtype 1 difflist length",
                }
            })?;
            if exc_len > 0 {
                let excs = decode_difflist_entries(&mut cur, sample_ct, exc_len, None, true)?;
                apply_geno_exceptions(&mut out, &excs, sample_ct)?;
            }
            Ok((out, cur))
        }
        2 | 3 => {
            let prev = prev_non_ld.ok_or_else(|| {
                CoreError::Codec("PGEN LD-compressed record missing reference genotypes".to_owned())
            })?;
            // Per upstream pgen_spec.tex / pgenlib: patch difflist entries onto prev_non_ld FIRST,
            // then invert HomRef (0) <-> HomAlt (2) for vrtype 3 AFTER patching.
            let mut out = prev.to_vec();
            let exc_len = usize::try_from(cur.read_varint_u64()?).map_err(|_| {
                CoreError::IntegerOverflow {
                    context: "PGEN LD difflist length",
                }
            })?;
            if exc_len > 0 {
                let excs = decode_difflist_entries(&mut cur, sample_ct, exc_len, None, true)?;
                apply_geno_exceptions(&mut out, &excs, sample_ct)?;
            }
            if base_vrtype == 3 {
                for g in &mut out {
                    *g = match *g {
                        PgenGenotype::HomRef => PgenGenotype::HomAlt,
                        PgenGenotype::HomAlt => PgenGenotype::HomRef,
                        other => other,
                    };
                }
            }
            Ok((out, cur))
        }
        5 => Ok((vec![PgenGenotype::HomRef; n], cur)),
        4 | 6 | 7 => {
            let maj = PgenGenotype::from_code(base_vrtype.saturating_sub(4));
            let exc_len = usize::try_from(cur.read_varint_u64()?).map_err(|_| {
                CoreError::IntegerOverflow {
                    context: "PGEN difflist length",
                }
            })?;
            let mut out = vec![maj; n];
            if exc_len > 0 {
                let excs = decode_difflist_body(&mut cur, sample_ct, maj, exc_len, true)?;
                apply_geno_exceptions(&mut out, &excs, sample_ct)?;
            }
            Ok((out, cur))
        }
        other => Err(CoreError::Codec(format!(
            "unsupported PGEN base vrtype {other}"
        ))),
    }
}

fn apply_geno_exceptions(
    out: &mut [PgenGenotype],
    excs: &[(u32, PgenGenotype)],
    sample_ct: u32,
) -> Result<(), CoreError> {
    for &(sid, g) in excs {
        let idx = usize::try_from(sid).map_err(|_| CoreError::IntegerOverflow {
            context: "PGEN sample_id",
        })?;
        let slot = out.get_mut(idx).ok_or_else(|| {
            CoreError::Codec(format!(
                "PGEN sample_id {sid} out of bounds for sample_ct {sample_ct}"
            ))
        })?;
        *slot = g;
    }
    Ok(())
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

fn pack_2bit_genotypes(genos: &[PgenGenotype], sample_ct: u32) -> Result<Vec<u8>, CoreError> {
    let n = usize::try_from(sample_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN sample_ct",
    })?;
    if genos.len() != n {
        return Err(CoreError::Codec(format!(
            "PGEN row length {} mismatches sample_ct {sample_ct}",
            genos.len()
        )));
    }
    let mut buf = vec![0_u8; n.div_ceil(4)];
    for (idx, &g) in genos.iter().enumerate() {
        if let Some(slot) = buf.get_mut(idx / 4) {
            let shift = u32::try_from((idx % 4).saturating_mul(2)).unwrap_or(0);
            *slot |= ((g as u8) & 0x03) << shift;
        }
    }
    Ok(buf)
}

fn write_all<W: Write>(writer: &mut W, bytes: &[u8]) -> Result<(), CoreError> {
    writer
        .write_all(bytes)
        .map_err(|e| CoreError::Storage(format!("write PGEN: {e}")))
}

#[cfg(test)]
#[path = "fixed_tests.rs"]
mod tests;
