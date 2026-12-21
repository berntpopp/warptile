//! Verification parser for PLINK 2 mode `0x10` `.pgen` headers and sparse `difflist` records.

use warptile_core::CoreError;
use warptile_core::wire::WireCursor;

use super::{
    PGEN_DIFFLIST_GROUP_SIZE, PGEN_MAGIC, PGEN_MODE_VARIABLE, PGEN_VARIANTS_PER_BLOCK,
    PgenGenotype, PgenHeader, sample_id_byte_width,
};

/// Parses and validates a PLINK 2 mode `0x10` `.pgen` header, block offsets, types, and exact
/// per-variant byte offsets.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::WireEof`] on invalid magic, mode, or bounds.
pub fn parse_pgen_header(bytes: &[u8]) -> Result<PgenHeader, CoreError> {
    let mut cur = WireCursor::new(bytes);
    let magic = cur.read_array::<2>()?;
    if magic != PGEN_MAGIC {
        return Err(CoreError::Codec(format!(
            "invalid PGEN magic {magic:02x?}, expected {PGEN_MAGIC:02x?}"
        )));
    }
    let mode = cur.read_u8()?;
    if mode != PGEN_MODE_VARIABLE {
        return Err(CoreError::Codec(format!(
            "unsupported PGEN mode {mode:#04x}, expected {PGEN_MODE_VARIABLE:#04x}"
        )));
    }
    let variant_ct = cur.read_u32()?;
    let sample_ct = cur.read_u32()?;
    let header_flags = cur.read_u8()?;
    let vrec_len_byte_ct = (header_flags & 0x03).saturating_add(1);
    let is_8bit_vrtype = (header_flags & 0x0C) != 0;

    let v_usize = usize::try_from(variant_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN variant_ct",
    })?;
    let block_ct = v_usize.div_ceil(PGEN_VARIANTS_PER_BLOCK);
    let mut block_offsets = Vec::with_capacity(block_ct);
    for _ in 0..block_ct {
        block_offsets.push(cur.read_u64()?);
    }

    let mut variant_types = Vec::with_capacity(v_usize);
    if is_8bit_vrtype {
        for _ in 0..v_usize {
            variant_types.push(cur.read_u8()?);
        }
    } else {
        let packed = cur.read_slice(v_usize.div_ceil(2))?;
        for idx in 0..v_usize {
            let byte = packed.get(idx / 2).copied().unwrap_or(0);
            let vrtype = if idx % 2 == 0 { byte & 0x0F } else { byte >> 4 };
            variant_types.push(vrtype);
        }
    }

    let mut variant_lengths = Vec::with_capacity(v_usize);
    for _ in 0..v_usize {
        variant_lengths.push(read_le_u32_n(&mut cur, vrec_len_byte_ct)?);
    }

    let mut variant_offsets = Vec::with_capacity(v_usize);
    let mut running_offset = u64::try_from(cur.position()).unwrap_or(0);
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
        running_offset = running_offset.saturating_add(u64::from(vlen));
    }
    if running_offset > u64::try_from(bytes.len()).unwrap_or(u64::MAX) {
        return Err(CoreError::WireEof {
            needed: usize::try_from(running_offset).unwrap_or(usize::MAX),
            remaining: bytes.len(),
        });
    }
    Ok(PgenHeader {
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

/// Decodes one sparse `difflist` variant record without materializing all `N` samples, returning
/// `(majority_genotype, sorted_exceptions)`.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::WireEof`] on out-of-range index or corrupt data.
pub fn decode_pgen_variant_sparse(
    bytes: &[u8],
    header: &PgenHeader,
    variant_idx: usize,
) -> Result<(PgenGenotype, Vec<(u32, PgenGenotype)>), CoreError> {
    let vrtype = header
        .variant_types
        .get(variant_idx)
        .copied()
        .ok_or_else(|| CoreError::NotFound(format!("PGEN variant {variant_idx}")))?;
    if !(4..=7).contains(&vrtype) {
        return Err(CoreError::Codec(format!(
            "unsupported PGEN vrtype {vrtype} (expected sparse difflist 4..=7)"
        )));
    }
    let majority = PgenGenotype::from_code(vrtype.saturating_sub(4));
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
    let rec_slice = bytes
        .get(offset..offset.saturating_add(len))
        .ok_or(CoreError::WireEof {
            needed: offset.saturating_add(len),
            remaining: bytes.len(),
        })?;

    let mut cur = WireCursor::new(rec_slice);
    let exc_len =
        usize::try_from(cur.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
            context: "PGEN difflist length",
        })?;
    if exc_len == 0 {
        return Ok((majority, Vec::new()));
    }
    let exceptions = decode_difflist_body(&mut cur, header.sample_ct, exc_len)?;
    Ok((majority, exceptions))
}

/// Decodes exact per-sample dosages (`Some(0..=2)` or `None` for missing) for one variant.
///
/// # Errors
/// Propagates [`decode_pgen_variant_sparse`] errors.
pub fn decode_pgen_variant_dosages(
    bytes: &[u8],
    header: &PgenHeader,
    variant_idx: usize,
) -> Result<Vec<Option<u8>>, CoreError> {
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

fn decode_difflist_body(
    cur: &mut WireCursor<'_>,
    sample_ct: u32,
    exc_len: usize,
) -> Result<Vec<(u32, PgenGenotype)>, CoreError> {
    let group_ct = exc_len.div_ceil(PGEN_DIFFLIST_GROUP_SIZE);
    let id_bytes = sample_id_byte_width(sample_ct);
    let mut group_first_ids = Vec::with_capacity(group_ct);
    for _ in 0..group_ct {
        group_first_ids.push(read_le_u32_n(cur, id_bytes)?);
    }
    let mut group_byte_lens = Vec::with_capacity(group_ct.saturating_sub(1));
    for _ in 0..group_ct.saturating_sub(1) {
        let g_len =
            usize::try_from(cur.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
                context: "PGEN difflist group length",
            })?;
        group_byte_lens.push(g_len);
    }
    let packed_genos = cur.read_slice(exc_len.div_ceil(4))?;

    let mut exceptions = Vec::with_capacity(exc_len);
    let mut global_idx: usize = 0;
    for (g, &first_id) in group_first_ids.iter().enumerate() {
        let count_in_group = (exc_len.saturating_sub(global_idx)).min(PGEN_DIFFLIST_GROUP_SIZE);
        let group_start_pos = cur.position();
        let mut current_id = first_id;
        for local_i in 0..count_in_group {
            if local_i > 0 {
                let delta = u32::try_from(cur.read_varint_u64()?).map_err(|_| {
                    CoreError::IntegerOverflow {
                        context: "PGEN sample delta",
                    }
                })?;
                current_id = current_id
                    .checked_add(delta)
                    .ok_or(CoreError::IntegerOverflow {
                        context: "PGEN sample id",
                    })?;
            }
            let geno_byte = packed_genos.get(global_idx / 4).copied().unwrap_or(0);
            let shift = u32::try_from((global_idx % 4).saturating_mul(2)).unwrap_or(0);
            let geno = PgenGenotype::from_code((geno_byte >> shift) & 0x03);
            exceptions.push((current_id, geno));
            global_idx = global_idx.saturating_add(1);
        }
        if let Some(&expected_len) = group_byte_lens.get(g) {
            let actual_len = cur.position().saturating_sub(group_start_pos);
            if actual_len != expected_len {
                return Err(CoreError::Codec(format!(
                    "PGEN difflist group {g} length mismatch: expected {expected_len}, actual {actual_len}"
                )));
            }
        }
    }
    Ok(exceptions)
}

fn read_le_u32_n(cur: &mut WireCursor<'_>, byte_ct: u8) -> Result<u32, CoreError> {
    let take = usize::from(byte_ct.clamp(1, 4));
    let slice = cur.read_slice(take)?;
    let mut buf = [0_u8; 4];
    if let Some(dst) = buf.get_mut(..take) {
        dst.copy_from_slice(slice);
    }
    Ok(u32::from_le_bytes(buf))
}
