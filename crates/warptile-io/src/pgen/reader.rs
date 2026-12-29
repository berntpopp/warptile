//! Bounded, DoS-hardened parser for PLINK 2 mode `0x10` `.pgen` headers and `vrtype`
//! `{0, 4, 6, 7}` records matching C++ `pgenlib` (`PgfiInitPhase1`, `ParseDifflistHeader`,
//! `PgrValidate`).

use warptile_core::CoreError;
use warptile_core::wire::WireCursor;

use super::fixed::{PGEN_MODE_FIXED_DOSAGE, PGEN_MODE_FIXED_HARDCALL, parse_fixed_pgen_header};
use super::{
    PGEN_DIFFLIST_GROUP_SIZE, PGEN_MAGIC, PGEN_MAX_DIFFLIST_DIVISOR, PGEN_MAX_SAMPLE_CT,
    PGEN_MAX_VARIANT_CT, PGEN_MODE_VARIABLE, PGEN_VARIANTS_PER_BLOCK, PgenGenotype, PgenHeader,
    sample_id_byte_width,
};

/// Upper bound on dense per-variant dosage `Vec` allocation (`64M` samples); larger cohorts must
/// use [`decode_pgen_variant_sparse`].
const MAX_DENSE_DOSAGE_SAMPLES: u32 = 64 * 1024 * 1024;

/// Parses and validates a PLINK 2 mode `0x10` `.pgen` header, block offsets, types, and exact
/// per-variant byte offsets.
///
/// Validates `variant_ct`, `sample_ct`, and minimum wire bytes against `bytes.len()` **before**
/// performing any `Vec::with_capacity` allocation so forged headers cannot trigger OOM or
/// capacity-overflow aborts.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::WireEof`] on invalid magic, mode, or bounds.
pub fn parse_pgen_header(bytes: &[u8]) -> Result<PgenHeader, CoreError> {
    let mut cur = WireCursor::new(bytes);
    let (mode, variant_ct, sample_ct, header_flags) = read_and_validate_fixed_prefix(&mut cur)?;
    if mode == PGEN_MODE_FIXED_HARDCALL || mode == PGEN_MODE_FIXED_DOSAGE {
        return parse_fixed_pgen_header(bytes, mode, variant_ct, sample_ct, header_flags, cur);
    }
    let vrec_len_byte_ct = (header_flags & 0x03).saturating_add(1);
    let is_8bit_vrtype = (header_flags & 0x0C) != 0;

    let v_usize = usize::try_from(variant_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN variant_ct",
    })?;
    let block_ct = v_usize.div_ceil(PGEN_VARIANTS_PER_BLOCK);
    ensure_header_body_remaining(&cur, v_usize, block_ct, vrec_len_byte_ct, is_8bit_vrtype)?;

    let mut block_offsets = Vec::with_capacity(block_ct);
    for _ in 0..block_ct {
        block_offsets.push(cur.read_u64()?);
    }

    let (variant_types, variant_lengths) = read_interleaved_vblock_tables(
        &mut cur,
        v_usize,
        block_ct,
        vrec_len_byte_ct,
        is_8bit_vrtype,
    )?;

    let variant_offsets = compute_and_verify_variant_offsets(
        bytes.len(),
        cur.position(),
        &block_offsets,
        &variant_lengths,
    )?;

    Ok(PgenHeader {
        storage_mode: mode,
        has_fixed_dosages: false,
        variant_ct,
        sample_ct,
        header_flags,
        vrec_len_byte_ct,
        block_offsets,
        variant_types,
        variant_lengths,
        variant_offsets,
    })
}

fn read_and_validate_fixed_prefix(
    cur: &mut WireCursor<'_>,
) -> Result<(u8, u32, u32, u8), CoreError> {
    let magic = cur.read_array::<2>()?;
    if magic != PGEN_MAGIC {
        return Err(CoreError::Codec(format!(
            "invalid PGEN magic {magic:02x?}, expected {PGEN_MAGIC:02x?}"
        )));
    }
    let mode = cur.read_u8()?;
    if mode != PGEN_MODE_VARIABLE
        && mode != PGEN_MODE_FIXED_HARDCALL
        && mode != PGEN_MODE_FIXED_DOSAGE
    {
        return Err(CoreError::Codec(format!(
            "unsupported PGEN mode {mode:#04x}, expected 0x02, 0x03, or {PGEN_MODE_VARIABLE:#04x}"
        )));
    }
    let variant_ct = cur.read_u32()?;
    let sample_ct = cur.read_u32()?;
    if variant_ct > PGEN_MAX_VARIANT_CT {
        return Err(CoreError::Codec(format!(
            "PGEN variant_ct {variant_ct} exceeds maximum {PGEN_MAX_VARIANT_CT}"
        )));
    }
    if sample_ct > PGEN_MAX_SAMPLE_CT || (variant_ct > 0 && sample_ct == 0) {
        return Err(CoreError::Codec(format!(
            "invalid PGEN sample_ct {sample_ct} (must be in 1..={PGEN_MAX_SAMPLE_CT})"
        )));
    }
    let header_flags = cur.read_u8()?;
    if mode == PGEN_MODE_VARIABLE
        && ((header_flags & 0x0F) >= 8
            || ((header_flags >> 4) & 0x03) != 0
            || (header_flags >> 6) == 3)
    {
        return Err(CoreError::Codec(format!(
            "unsupported PGEN header_ctrl byte {header_flags:#04x}"
        )));
    }
    Ok((mode, variant_ct, sample_ct, header_flags))
}

fn ensure_header_body_remaining(
    cur: &WireCursor<'_>,
    v_usize: usize,
    block_ct: usize,
    vrec_len_byte_ct: u8,
    is_8bit_vrtype: bool,
) -> Result<(), CoreError> {
    let block_table_bytes = block_ct.checked_mul(8).ok_or(CoreError::IntegerOverflow {
        context: "PGEN block offset table",
    })?;
    let vrtype_bytes = if is_8bit_vrtype {
        v_usize
    } else {
        v_usize.div_ceil(2)
    };
    let len_table_bytes =
        v_usize
            .checked_mul(usize::from(vrec_len_byte_ct))
            .ok_or(CoreError::IntegerOverflow {
                context: "PGEN record length table",
            })?;
    let needed_header_body = block_table_bytes
        .checked_add(vrtype_bytes)
        .and_then(|x| x.checked_add(len_table_bytes))
        .ok_or(CoreError::IntegerOverflow {
            context: "PGEN total header bytes",
        })?;
    if needed_header_body > cur.remaining() {
        return Err(CoreError::WireEof {
            needed: needed_header_body,
            remaining: cur.remaining(),
        });
    }
    Ok(())
}

fn read_interleaved_vblock_tables(
    cur: &mut WireCursor<'_>,
    v_usize: usize,
    block_ct: usize,
    vrec_len_byte_ct: u8,
    is_8bit_vrtype: bool,
) -> Result<(Vec<u8>, Vec<u32>), CoreError> {
    let mut variant_types = Vec::with_capacity(v_usize);
    let mut variant_lengths = Vec::with_capacity(v_usize);
    for block_idx in 0..block_ct {
        let block_start = block_idx.saturating_mul(PGEN_VARIANTS_PER_BLOCK);
        let block_v_ct = (v_usize.saturating_sub(block_start)).min(PGEN_VARIANTS_PER_BLOCK);
        if is_8bit_vrtype {
            for _ in 0..block_v_ct {
                variant_types.push(cur.read_u8()?);
            }
        } else {
            let packed = cur.read_slice(block_v_ct.div_ceil(2))?;
            if block_v_ct % 2 == 1
                && let Some(&last_byte) = packed.last()
                && (last_byte >> 4) != 0
            {
                return Err(CoreError::Codec(
                    "nonzero trailing nibble in PGEN vrtype header byte".to_owned(),
                ));
            }
            for local_idx in 0..block_v_ct {
                let byte = packed.get(local_idx / 2).copied().unwrap_or(0);
                let vrtype = if local_idx % 2 == 0 {
                    byte & 0x0F
                } else {
                    byte >> 4
                };
                variant_types.push(vrtype);
            }
        }
        for _ in 0..block_v_ct {
            variant_lengths.push(read_le_u32_n(cur, vrec_len_byte_ct)?);
        }
    }
    Ok((variant_types, variant_lengths))
}

fn compute_and_verify_variant_offsets(
    total_file_bytes: usize,
    header_end_pos: usize,
    block_offsets: &[u64],
    variant_lengths: &[u32],
) -> Result<Vec<u64>, CoreError> {
    let mut variant_offsets = Vec::with_capacity(variant_lengths.len());
    let mut running_offset = u64::try_from(header_end_pos).unwrap_or(0);
    for (idx, &vlen) in variant_lengths.iter().enumerate() {
        if idx % PGEN_VARIANTS_PER_BLOCK == 0 {
            let expected = block_offsets.get(idx / PGEN_VARIANTS_PER_BLOCK).copied();
            if expected != Some(running_offset) {
                return Err(CoreError::Codec(format!(
                    "PGEN block offset mismatch at variant {idx}: header={expected:?}, actual={running_offset}"
                )));
            }
        }
        variant_offsets.push(running_offset);
        running_offset =
            running_offset
                .checked_add(u64::from(vlen))
                .ok_or(CoreError::IntegerOverflow {
                    context: "PGEN running variant offset",
                })?;
    }
    if running_offset > u64::try_from(total_file_bytes).unwrap_or(u64::MAX) {
        return Err(CoreError::WireEof {
            needed: usize::try_from(running_offset).unwrap_or(usize::MAX),
            remaining: total_file_bytes,
        });
    }
    Ok(variant_offsets)
}

/// Decodes one variant record (`vrtype = 0` dense `genovec` or `vrtype = {4, 6, 7}` sparse
/// `difflist`) into `(majority_genotype, sorted_exceptions)`.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::WireEof`] on out-of-range index, illegal `vrtype`,
/// or corrupt/truncated record bytes.
pub fn decode_pgen_variant_sparse(
    bytes: &[u8],
    header: &PgenHeader,
    variant_idx: usize,
) -> Result<(PgenGenotype, Vec<(u32, PgenGenotype)>), CoreError> {
    if header.sample_ct > PGEN_MAX_SAMPLE_CT {
        return Err(CoreError::Codec(format!(
            "PGEN header sample_ct {} exceeds maximum {PGEN_MAX_SAMPLE_CT}",
            header.sample_ct
        )));
    }
    let vrtype = header
        .variant_types
        .get(variant_idx)
        .copied()
        .ok_or_else(|| CoreError::NotFound(format!("PGEN variant {variant_idx}")))?;
    let base_vrtype = vrtype & 0x07;
    let has_aux = (vrtype & 0x78) != 0;
    let rec_slice = slice_variant_record(bytes, header, variant_idx)?;

    match base_vrtype {
        0 => {
            let hc_len = usize::try_from(header.sample_ct)
                .map_err(|_| CoreError::IntegerOverflow {
                    context: "PGEN sample_ct",
                })?
                .div_ceil(4);
            let slice = if has_aux {
                rec_slice.get(..hc_len).ok_or(CoreError::WireEof {
                    needed: hc_len,
                    remaining: rec_slice.len(),
                })?
            } else {
                rec_slice
            };
            decode_dense_genovec_sparse(slice, header.sample_ct)
        }
        5 => {
            if !has_aux && !rec_slice.is_empty() {
                return Err(CoreError::Codec(format!(
                    "illegal non-empty PGEN vrtype 5 record ({} bytes; Het cannot use difflist)",
                    rec_slice.len()
                )));
            }
            Ok((PgenGenotype::HomRef, Vec::new()))
        }
        4 | 6 | 7 => {
            let majority = PgenGenotype::from_code(base_vrtype.saturating_sub(4));
            let mut cur = WireCursor::new(rec_slice);
            let raw_exc_len = cur.read_varint_u64()?;
            if raw_exc_len == 0 {
                if !has_aux && cur.remaining() != 0 {
                    return Err(CoreError::Codec(
                        "extra trailing bytes after empty PGEN difflist".to_owned(),
                    ));
                }
                return Ok((majority, Vec::new()));
            }
            let max_exc = u64::from(header.sample_ct / PGEN_MAX_DIFFLIST_DIVISOR);
            if raw_exc_len > max_exc {
                return Err(CoreError::Codec(format!(
                    "PGEN difflist length {raw_exc_len} exceeds sample_ct/8 ({max_exc})"
                )));
            }
            let exc_len = usize::try_from(raw_exc_len).map_err(|_| CoreError::IntegerOverflow {
                context: "PGEN difflist length",
            })?;
            let exceptions =
                decode_difflist_body(&mut cur, header.sample_ct, majority, exc_len, has_aux)?;
            Ok((majority, exceptions))
        }
        other => Err(CoreError::Codec(format!(
            "unsupported PGEN vrtype {other} (expected 0 or sparse difflist 4, 6, 7)"
        ))),
    }
}

pub(super) fn slice_variant_record<'a>(
    bytes: &'a [u8],
    header: &PgenHeader,
    variant_idx: usize,
) -> Result<&'a [u8], CoreError> {
    let offset = usize::try_from(
        header
            .variant_offsets
            .get(variant_idx)
            .copied()
            .unwrap_or(0),
    )
    .map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN variant offset",
    })?;
    let len = usize::try_from(
        header
            .variant_lengths
            .get(variant_idx)
            .copied()
            .unwrap_or(0),
    )
    .map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN variant length",
    })?;
    let end = offset.checked_add(len).ok_or(CoreError::IntegerOverflow {
        context: "PGEN variant end offset",
    })?;
    bytes.get(offset..end).ok_or(CoreError::WireEof {
        needed: end,
        remaining: bytes.len(),
    })
}

/// Decodes exact per-sample dosages (`Some(0..=2)` or `None` for missing) for one variant.
///
/// # Errors
/// Propagates [`decode_pgen_variant_sparse`] errors or rejects unbounded dense allocations.
pub fn decode_pgen_variant_dosages(
    bytes: &[u8],
    header: &PgenHeader,
    variant_idx: usize,
) -> Result<Vec<Option<u8>>, CoreError> {
    if header.sample_ct > MAX_DENSE_DOSAGE_SAMPLES {
        return Err(CoreError::Codec(format!(
            "PGEN sample_ct {} exceeds dense dosage cap ({MAX_DENSE_DOSAGE_SAMPLES}); use decode_pgen_variant_sparse",
            header.sample_ct
        )));
    }
    let (majority, exceptions) = decode_pgen_variant_sparse(bytes, header, variant_idx)?;
    let n = usize::try_from(header.sample_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN sample_ct",
    })?;
    let mut dosages = vec![majority.dosage(); n];
    for (sample_id, geno) in exceptions {
        let idx = usize::try_from(sample_id).map_err(|_| CoreError::IntegerOverflow {
            context: "PGEN sample_id",
        })?;
        let slot = dosages.get_mut(idx).ok_or_else(|| {
            CoreError::Codec(format!(
                "PGEN decoded sample_id {sample_id} out of bounds for sample_ct {}",
                header.sample_ct
            ))
        })?;
        *slot = geno.dosage();
    }
    Ok(dosages)
}

pub(super) fn decode_dense_genovec_sparse(
    rec_slice: &[u8],
    sample_ct: u32,
) -> Result<(PgenGenotype, Vec<(u32, PgenGenotype)>), CoreError> {
    let n_samples = usize::try_from(sample_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN dense sample_ct",
    })?;
    let expected_bytes = n_samples.div_ceil(4);
    if rec_slice.len() != expected_bytes {
        return Err(CoreError::Codec(format!(
            "PGEN vrtype 0 length mismatch: expected {expected_bytes} bytes for {sample_ct} samples, got {}",
            rec_slice.len()
        )));
    }
    verify_zero_trailing_2bit_slots(rec_slice, n_samples, "vrtype 0 genovec")?;

    let mut exceptions = Vec::new();
    for sid in 0..n_samples {
        let byte = rec_slice.get(sid / 4).copied().unwrap_or(0);
        let shift = u32::try_from((sid % 4).saturating_mul(2)).unwrap_or(0);
        let geno = PgenGenotype::from_code((byte >> shift) & 0x03);
        if geno != PgenGenotype::HomRef {
            let sid_u32 = u32::try_from(sid).unwrap_or(u32::MAX);
            exceptions.push((sid_u32, geno));
        }
    }
    Ok((PgenGenotype::HomRef, exceptions))
}

pub(super) fn decode_difflist_body(
    cur: &mut WireCursor<'_>,
    sample_ct: u32,
    majority: PgenGenotype,
    exc_len: usize,
    allow_trailing: bool,
) -> Result<Vec<(u32, PgenGenotype)>, CoreError> {
    decode_difflist_entries(cur, sample_ct, exc_len, Some(majority), allow_trailing)
}

pub(super) fn decode_difflist_entries(
    cur: &mut WireCursor<'_>,
    sample_ct: u32,
    exc_len: usize,
    reject_majority: Option<PgenGenotype>,
    allow_trailing: bool,
) -> Result<Vec<(u32, PgenGenotype)>, CoreError> {
    let (group_first_ids, group_byte_lens, packed_genos) =
        read_difflist_prefix_tables(cur, sample_ct, exc_len)?;

    let mut exceptions = Vec::with_capacity(exc_len);
    let mut global_idx: usize = 0;
    let mut prev_sample_id: Option<u32> = None;
    for (g, &first_id) in group_first_ids.iter().enumerate() {
        if let Some(prev) = prev_sample_id
            && first_id <= prev
        {
            return Err(CoreError::Codec(format!(
                "PGEN difflist group {g} first_id {first_id} not strictly greater than previous {prev}"
            )));
        }
        let count_in_group = (exc_len.saturating_sub(global_idx)).min(PGEN_DIFFLIST_GROUP_SIZE);
        let group_start_pos = cur.position();
        let mut current_id = first_id;
        for local_i in 0..count_in_group {
            if local_i > 0 {
                let raw_delta = cur.read_varint_u64()?;
                if raw_delta == 0 {
                    return Err(CoreError::Codec(
                        "PGEN difflist sample ID delta cannot be zero".to_owned(),
                    ));
                }
                let delta = u32::try_from(raw_delta).map_err(|_| CoreError::IntegerOverflow {
                    context: "PGEN sample delta",
                })?;
                current_id = current_id
                    .checked_add(delta)
                    .ok_or(CoreError::IntegerOverflow {
                        context: "PGEN sample id",
                    })?;
            }
            if current_id >= sample_ct {
                return Err(CoreError::Codec(format!(
                    "PGEN difflist sample_id {current_id} out of bounds for sample_ct {sample_ct}"
                )));
            }
            let geno_byte = packed_genos.get(global_idx / 4).copied().unwrap_or(0);
            let shift = u32::try_from((global_idx % 4).saturating_mul(2)).unwrap_or(0);
            let geno = PgenGenotype::from_code((geno_byte >> shift) & 0x03);
            if let Some(majority) = reject_majority
                && geno == majority
            {
                return Err(CoreError::Codec(format!(
                    "PGEN difflist entry at sample {current_id} equals background majority {majority:?}"
                )));
            }
            exceptions.push((current_id, geno));
            prev_sample_id = Some(current_id);
            global_idx = global_idx.saturating_add(1);
        }
        if let Some(&expected_len) = group_byte_lens.get(g) {
            let actual_len = cur.position().saturating_sub(group_start_pos);
            if actual_len != expected_len {
                return Err(CoreError::Codec(format!(
                    "PGEN difflist group {g} delta byte length mismatch: expected {expected_len}, actual {actual_len}"
                )));
            }
        }
    }
    if !allow_trailing && cur.remaining() != 0 {
        return Err(CoreError::Codec(format!(
            "extra {} trailing byte(s) in PGEN difflist record",
            cur.remaining()
        )));
    }
    Ok(exceptions)
}

type DifflistPrefix<'a> = (Vec<u32>, Vec<usize>, &'a [u8]);

fn read_difflist_prefix_tables<'a>(
    cur: &mut WireCursor<'a>,
    sample_ct: u32,
    exc_len: usize,
) -> Result<DifflistPrefix<'a>, CoreError> {
    let group_ct = exc_len.div_ceil(PGEN_DIFFLIST_GROUP_SIZE);
    let id_bytes = sample_id_byte_width(sample_ct);
    let first_ids_bytes =
        group_ct
            .checked_mul(usize::from(id_bytes))
            .ok_or(CoreError::IntegerOverflow {
                context: "PGEN difflist first_ids bytes",
            })?;
    let extra_len_bytes = group_ct.saturating_sub(1);
    let packed_geno_bytes = exc_len.div_ceil(4);
    let min_delta_bytes = exc_len.saturating_sub(group_ct);
    let min_needed = first_ids_bytes
        .checked_add(extra_len_bytes)
        .and_then(|x| x.checked_add(packed_geno_bytes))
        .and_then(|x| x.checked_add(min_delta_bytes))
        .ok_or(CoreError::IntegerOverflow {
            context: "PGEN difflist body bytes",
        })?;
    if min_needed > cur.remaining() {
        return Err(CoreError::WireEof {
            needed: min_needed,
            remaining: cur.remaining(),
        });
    }

    let mut group_first_ids = Vec::with_capacity(group_ct);
    for _ in 0..group_ct {
        group_first_ids.push(read_le_u32_n(cur, id_bytes)?);
    }

    let base_group_delta_bytes = PGEN_DIFFLIST_GROUP_SIZE.saturating_sub(1);
    let mut group_byte_lens = Vec::with_capacity(extra_len_bytes);
    for _ in 0..extra_len_bytes {
        let extra = usize::from(cur.read_u8()?);
        group_byte_lens.push(base_group_delta_bytes.saturating_add(extra));
    }

    let packed_genos = cur.read_slice(packed_geno_bytes)?;
    verify_zero_trailing_2bit_slots(packed_genos, exc_len, "difflist raregeno")?;
    Ok((group_first_ids, group_byte_lens, packed_genos))
}

fn verify_zero_trailing_2bit_slots(
    packed: &[u8],
    count: usize,
    label: &str,
) -> Result<(), CoreError> {
    let rem = count % 4;
    if rem != 0
        && let Some(&last_byte) = packed.last()
    {
        let shift = u32::try_from(rem.saturating_mul(2)).unwrap_or(0);
        if (last_byte >> shift) != 0 {
            return Err(CoreError::Codec(format!(
                "nonzero trailing bits in PGEN {label} byte"
            )));
        }
    }
    Ok(())
}

pub(super) fn read_le_u32_n(cur: &mut WireCursor<'_>, byte_ct: u8) -> Result<u32, CoreError> {
    let take = usize::from(byte_ct.clamp(1, 4));
    let slice = cur.read_slice(take)?;
    let mut buf = [0_u8; 4];
    if let Some(dst) = buf.get_mut(..take) {
        dst.copy_from_slice(slice);
    }
    Ok(u32::from_le_bytes(buf))
}
