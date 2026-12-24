//! Spec-exact C++ `pgenlib` variant record encoders (`vrtype = 0` dense 2-bit `genovec` and
//! `vrtype = {4, 6, 7}` sparse `difflist` records).
//!
//! Matches `chrchang/plink-ng` `pgenlib_write.cc` (`SaveLdDifflist`, `PwcAppendBiallelicGenovecMain`,
//! `PwcFinish`) and `pgenlib_read.cc` (`ParseDifflistHeader`, `PgrValidate`) byte-for-byte.

use warptile_core::CoreError;
use warptile_core::wire::WireWriter;

use super::{PGEN_DIFFLIST_GROUP_SIZE, PGEN_MAX_DIFFLIST_DIVISOR, PgenGenotype, PgenVariantRecord};

/// Encodes one [`PgenVariantRecord`] into `(vrtype, payload_bytes)` using only valid PLINK 2
/// biallelic hardcall `vrtype` codes (`0`, `4`, `6`, `7` — never `5` with a difflist payload).
///
/// Emits `vrtype = 0` dense 2-bit `genovec` whenever `sample_ct < 8`, `L > sample_ct / 8`, or no
/// valid majority genotype among `{HomRef (4), HomAlt (6), Missing (7)}` achieves `L <= sample_ct / 8`.
pub(super) fn encode_pgen_variant_record(
    sample_ct: u32,
    var: &PgenVariantRecord,
) -> Result<(u8, Vec<u8>), CoreError> {
    let exceptions = var.collect_sorted_exceptions(sample_ct)?;
    let max_difflist_len =
        usize::try_from(sample_ct / PGEN_MAX_DIFFLIST_DIVISOR).unwrap_or(usize::MAX);

    if sample_ct >= PGEN_MAX_DIFFLIST_DIVISOR {
        if let Some(vrtype) = var.majority_genotype.difflist_vrtype()
            && exceptions.len() <= max_difflist_len
        {
            let payload = encode_difflist_record(sample_ct, &exceptions)?;
            return Ok((vrtype, payload));
        }

        // Check whether another valid difflist majority among {HomRef, HomAlt, Missing} has
        // `<= sample_ct / 8` exceptions (e.g., `chrY` in a >50% female cohort where `Missing`
        // is the true majority, or when caller set `majority_genotype = Het`).
        if let Some((alt_majority, alt_vrtype)) =
            choose_sparse_majority(sample_ct, var.majority_genotype, &exceptions)
        {
            let rebuilt = rebuild_exceptions_for_majority(
                sample_ct,
                var.majority_genotype,
                alt_majority,
                &exceptions,
            );
            if rebuilt.len() <= max_difflist_len {
                let payload = encode_difflist_record(sample_ct, &rebuilt)?;
                return Ok((alt_vrtype, payload));
            }
        }
    }

    let payload = encode_dense_genovec(sample_ct, var.majority_genotype, &exceptions)?;
    Ok((0, payload))
}

/// Encodes one genotype per sample into `(vrtype, payload_bytes)`, choosing the same sparse or
/// dense form as [`encode_pgen_variant_record`].
///
/// # Errors
/// Returns [`CoreError::IntegerOverflow`] when the sample count exceeds `u32`.
pub fn encode_pgen_genotypes(genotypes: &[PgenGenotype]) -> Result<(u8, Vec<u8>), CoreError> {
    let sample_ct = u32::try_from(genotypes.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN sample_ct (u32)",
    })?;
    if let Some((majority, vrtype)) = [
        PgenGenotype::HomRef,
        PgenGenotype::HomAlt,
        PgenGenotype::Missing,
    ]
    .into_iter()
    .filter_map(|g| Some((g, g.difflist_vrtype()?)))
    .find(|&(g, _)| {
        let exceptions = genotypes.iter().filter(|&&x| x != g).count();
        sample_ct >= PGEN_MAX_DIFFLIST_DIVISOR
            && u32::try_from(exceptions).is_ok_and(|n| n <= sample_ct / PGEN_MAX_DIFFLIST_DIVISOR)
    }) {
        let exceptions: Vec<(u32, PgenGenotype)> = (0_u32..)
            .zip(genotypes)
            .filter(|&(_, &g)| g != majority)
            .map(|(i, &g)| (i, g))
            .collect();
        return Ok((vrtype, encode_difflist_record(sample_ct, &exceptions)?));
    }
    let dense = genotypes
        .chunks(4)
        .map(|quad| {
            quad.iter()
                .rev()
                .fold(0_u8, |byte, &g| (byte << 2) | (g as u8))
        })
        .collect();
    Ok((0, dense))
}

fn choose_sparse_majority(
    sample_ct: u32,
    base_majority: PgenGenotype,
    exceptions: &[(u32, PgenGenotype)],
) -> Option<(PgenGenotype, u8)> {
    let mut counts = [0_u32; 4];
    for &(_, g) in exceptions {
        if let Some(slot) = counts.get_mut(usize::from(g as u8)) {
            *slot = slot.saturating_add(1);
        }
    }
    let exc_total = u32::try_from(exceptions.len()).unwrap_or(u32::MAX);
    if let Some(base_slot) = counts.get_mut(usize::from(base_majority as u8)) {
        *base_slot = sample_ct.saturating_sub(exc_total);
    }

    let max_diff = sample_ct / PGEN_MAX_DIFFLIST_DIVISOR;
    let candidates = [
        (PgenGenotype::HomRef, 4_u8),
        (PgenGenotype::HomAlt, 6_u8),
        (PgenGenotype::Missing, 7_u8),
    ];
    let mut best: Option<(PgenGenotype, u8, u32)> = None;
    for (geno, vrtype) in candidates {
        let count = counts.get(usize::from(geno as u8)).copied().unwrap_or(0);
        let diff_ct = sample_ct.saturating_sub(count);
        if diff_ct <= max_diff {
            match best {
                Some((_, _, prev_count)) if count <= prev_count => {}
                _ => best = Some((geno, vrtype, count)),
            }
        }
    }
    best.map(|(g, vr, _)| (g, vr))
}

fn rebuild_exceptions_for_majority(
    sample_ct: u32,
    old_majority: PgenGenotype,
    new_majority: PgenGenotype,
    exceptions: &[(u32, PgenGenotype)],
) -> Vec<(u32, PgenGenotype)> {
    let mut out = Vec::new();
    let mut exc_iter = exceptions.iter().copied().peekable();
    for sid in 0..sample_ct {
        let geno = if let Some(&(esid, eg)) = exc_iter.peek()
            && esid == sid
        {
            let _ = exc_iter.next();
            eg
        } else {
            old_majority
        };
        if geno != new_majority {
            out.push((sid, geno));
        }
    }
    out
}

/// Encodes a `vrtype = 0` uncompressed 2-bit `genovec` (`ceil(sample_ct / 4)` bytes) with trailing
/// unused bits in the final byte strictly zeroed per `PgrValidate`.
pub(super) fn encode_dense_genovec(
    sample_ct: u32,
    majority: PgenGenotype,
    exceptions: &[(u32, PgenGenotype)],
) -> Result<Vec<u8>, CoreError> {
    let n_samples = usize::try_from(sample_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN dense sample_ct",
    })?;
    let byte_len = n_samples.div_ceil(4);
    let mut packed = vec![0_u8; byte_len];

    let maj_code = majority as u8;
    if maj_code != 0 {
        for sid in 0..n_samples {
            if let Some(slot) = packed.get_mut(sid / 4) {
                let shift = u32::try_from((sid % 4).saturating_mul(2)).unwrap_or(0);
                *slot |= (maj_code & 0x03) << shift;
            }
        }
    }

    for &(sample_idx, geno) in exceptions {
        let sid = usize::try_from(sample_idx).map_err(|_| CoreError::IntegerOverflow {
            context: "PGEN sample_idx",
        })?;
        let slot = packed.get_mut(sid / 4).ok_or_else(|| {
            CoreError::Codec(format!(
                "PGEN sample_idx {sample_idx} out of bounds for sample_ct {sample_ct}"
            ))
        })?;
        let shift = u32::try_from((sid % 4).saturating_mul(2)).unwrap_or(0);
        *slot = (*slot & !(0x03_u8 << shift)) | (((geno as u8) & 0x03) << shift);
    }
    Ok(packed)
}

/// Encodes a C++ `pgenlib` (`SaveLdDifflist` / `pgen_spec.tex`) sparse difflist record:
///
/// 1. `vint(L)` (`0 <= L <= sample_ct / 8`; `0x00` alone when `L == 0`)
/// 2. `first_ids`: `G = ceil(L / 64)` little-endian group anchor sample IDs, each
///    `BytesToRepresentNzU32(sample_ct)` bytes wide
/// 3. `extra_byte_cts`: `G - 1` single `u8` values equal to `group_delta_byte_len - 63`
/// 4. `raregeno`: `ceil(L / 4)` bytes of packed 2-bit exception genotypes (trailing bits zeroed)
/// 5. `group_deltas`: `L - G` base-128 varints of `sample_id[k] - sample_id[k - 1]` (`>= 1`)
pub(super) fn encode_difflist_record(
    sample_ct: u32,
    exceptions: &[(u32, PgenGenotype)],
) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    let exc_len = u64::try_from(exceptions.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN difflist count",
    })?;
    w.write_varint_u64(exc_len);
    if exceptions.is_empty() {
        return Ok(w.into_bytes());
    }

    let id_bytes = sample_id_byte_width(sample_ct);
    let chunks: Vec<&[(u32, PgenGenotype)]> = exceptions.chunks(PGEN_DIFFLIST_GROUP_SIZE).collect();
    for chunk in &chunks {
        let first_id = chunk.first().map_or(0, |&(id, _)| id);
        write_le_u32_n(&mut w, first_id, id_bytes);
    }

    let mut group_deltas: Vec<Vec<u8>> = Vec::with_capacity(chunks.len());
    for chunk in &chunks {
        let mut gw = WireWriter::new();
        let mut prev_id = chunk.first().map_or(0, |&(id, _)| id);
        for &(id, _) in chunk.iter().skip(1) {
            if id <= prev_id {
                return Err(CoreError::Codec(format!(
                    "PGEN difflist sample IDs must be strictly ascending ({prev_id} -> {id})"
                )));
            }
            let delta = id - prev_id;
            gw.write_varint_u64(u64::from(delta));
            prev_id = id;
        }
        group_deltas.push(gw.into_bytes());
    }

    let min_full_group_bytes = PGEN_DIFFLIST_GROUP_SIZE.saturating_sub(1);
    for delta_buf in group_deltas
        .iter()
        .take(group_deltas.len().saturating_sub(1))
    {
        let extra = delta_buf
            .len()
            .checked_sub(min_full_group_bytes)
            .and_then(|d| u8::try_from(d).ok())
            .ok_or_else(|| {
                CoreError::Codec(format!(
                    "PGEN difflist group delta byte length {} out of range [63, 318]",
                    delta_buf.len()
                ))
            })?;
        w.write_u8(extra);
    }

    let mut packed_genos = vec![0_u8; exceptions.len().div_ceil(4)];
    for (idx, &(_, geno)) in exceptions.iter().enumerate() {
        if let Some(slot) = packed_genos.get_mut(idx / 4) {
            let shift = u32::try_from((idx % 4).saturating_mul(2)).unwrap_or(0);
            *slot |= ((geno as u8) & 0x03) << shift;
        }
    }
    w.write_raw(&packed_genos);
    for delta_buf in &group_deltas {
        w.write_raw(delta_buf);
    }
    Ok(w.into_bytes())
}

/// C++ `plink2` `BytesToRepresentNzU32(raw_sample_ct)`: number of bytes required to represent
/// `sample_ct` itself (`sample_ct == 256` -> `2`, `sample_ct == 65_536` -> `3`).
pub(super) const fn sample_id_byte_width(sample_ct: u32) -> u8 {
    u32_byte_width(if sample_ct == 0 { 1 } else { sample_ct })
}

pub(super) const fn u32_byte_width(val: u32) -> u8 {
    if val <= 0xFF {
        1
    } else if val <= 0xFFFF {
        2
    } else if val <= 0xFF_FFFF {
        3
    } else {
        4
    }
}

pub(super) fn write_le_u32_n(w: &mut WireWriter, val: u32, byte_ct: u8) {
    let bytes = val.to_le_bytes();
    let take = usize::from(byte_ct.clamp(1, 4));
    if let Some(slice) = bytes.get(..take) {
        w.write_raw(slice);
    }
}
