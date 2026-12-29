//! Wire decompression and legacy/shuffled sparse/dense allele decoders for [`super::DosageColumn`].

use std::io::Read as _;

use warptile_core::wire::WireCursor;
use warptile_core::{CoreError, LocalSubjectId};

use super::{DosageEntry, INIT_DECOMPRESS_CAP, MAX_DOSAGE_RAW_BYTES};
use crate::wirefmt::{read_count, to_usize};

pub(super) fn decode_sparse_legacy(
    cur: &mut WireCursor<'_>,
    has_gp: bool,
) -> Result<Vec<DosageEntry>, CoreError> {
    let min_elem = if has_gp { 4 } else { 3 };
    let count = read_count(cur, min_elem, "dosage sparse entry count")?;
    let mut entries = Vec::with_capacity(count);
    for _ in 0..count {
        let local = LocalSubjectId(cur.read_u16()?);
        let ds_q100 = cur.read_u8()?;
        let gp_q255 = if has_gp {
            match cur.read_u8()? {
                0 => None,
                1 => Some(cur.read_array::<3>()?),
                other => {
                    return Err(CoreError::Codec(format!(
                        "invalid dosage gp_present flag {other}"
                    )));
                }
            }
        } else {
            None
        };
        entries.push(DosageEntry {
            local,
            ds_q100,
            gp_q255,
        });
    }
    Ok(entries)
}

pub(super) fn decode_sparse_shuffled(
    cur: &mut WireCursor<'_>,
    has_gp: bool,
) -> Result<Vec<DosageEntry>, CoreError> {
    let count = read_count(cur, 3, "dosage sparse entry count")?;
    let locals_len = count.checked_mul(2).ok_or(CoreError::IntegerOverflow {
        context: "dosage locals bytes",
    })?;
    let locals = warptile_codec::byte_unshuffle(cur.read_slice(locals_len)?, 2)?;
    let ds_bytes = cur.read_slice(count)?;
    let (mask, gp_bytes) = if has_gp {
        let mask_slice = cur.read_slice(count.div_ceil(8))?;
        let rem = count % 8;
        if rem != 0 && mask_slice.last().is_some_and(|&b| (b >> rem) != 0) {
            return Err(CoreError::Codec(
                "non-zero padding bits in dosage GP presence mask".to_owned(),
            ));
        }
        let present: usize = mask_slice
            .iter()
            .map(|&b| usize::try_from(b.count_ones()).unwrap_or(0))
            .sum();
        let gp_len = present.checked_mul(3).ok_or(CoreError::IntegerOverflow {
            context: "dosage sparse GP bytes",
        })?;
        let unshuffled = warptile_codec::byte_unshuffle(cur.read_slice(gp_len)?, 3)?;
        (Some(mask_slice), unshuffled)
    } else {
        (None, Vec::new())
    };
    let (gp_pairs, _) = gp_bytes.as_chunks::<3>();
    let mut gp_iter = gp_pairs.iter();
    let (loc_pairs, _) = locals.as_chunks::<2>();
    let mut entries = Vec::with_capacity(count);
    for (idx, (&loc_arr, &ds_q100)) in loc_pairs.iter().zip(ds_bytes.iter()).enumerate() {
        let local = LocalSubjectId(u16::from_le_bytes(loc_arr));
        let gp_q255 = if let Some(m) = mask
            && m.get(idx / 8)
                .is_some_and(|&byte| ((byte >> (idx % 8)) & 1) == 1)
        {
            let triple = gp_iter
                .next()
                .copied()
                .ok_or_else(|| CoreError::Codec("truncated dosage GP stream".to_owned()))?;
            Some(triple)
        } else {
            None
        };
        entries.push(DosageEntry {
            local,
            ds_q100,
            gp_q255,
        });
    }
    Ok(entries)
}

type DenseDosageDecoded = (Vec<u8>, Option<Vec<[u8; 3]>>);

pub(super) fn decode_dense_legacy(
    cur: &mut WireCursor<'_>,
    has_gp: bool,
) -> Result<DenseDosageDecoded, CoreError> {
    let min_elem = if has_gp { 4 } else { 1 };
    let count = read_count(cur, min_elem, "dosage dense subject count")?;
    let ds_q100 = cur.read_slice(count)?.to_vec();
    let gp_q255 = if has_gp {
        let mut gps = Vec::with_capacity(count);
        for _ in 0..count {
            gps.push(cur.read_array::<3>()?);
        }
        Some(gps)
    } else {
        None
    };
    Ok((ds_q100, gp_q255))
}

pub(super) fn decode_dense_shuffled(
    cur: &mut WireCursor<'_>,
    has_gp: bool,
) -> Result<DenseDosageDecoded, CoreError> {
    let min_elem = if has_gp { 4 } else { 1 };
    let count = read_count(cur, min_elem, "dosage dense subject count")?;
    let ds_q100 = cur.read_slice(count)?.to_vec();
    let gp_q255 = if has_gp {
        let gp_len = count.checked_mul(3).ok_or(CoreError::IntegerOverflow {
            context: "dosage dense GP bytes",
        })?;
        let unshuffled = warptile_codec::byte_unshuffle(cur.read_slice(gp_len)?, 3)?;
        let (triples, _) = unshuffled.as_chunks::<3>();
        Some(triples.to_vec())
    } else {
        None
    };
    Ok((ds_q100, gp_q255))
}

pub(super) fn decompress_bounded(
    compressed: &[u8],
    expected_raw_len: u32,
) -> Result<Vec<u8>, CoreError> {
    if expected_raw_len > MAX_DOSAGE_RAW_BYTES {
        return Err(CoreError::Codec(format!(
            "dosage column declared raw length {expected_raw_len} exceeds limit {MAX_DOSAGE_RAW_BYTES}"
        )));
    }
    let expected_usize = to_usize(expected_raw_len, "dosage raw length")?;
    let init_cap = compressed
        .len()
        .saturating_mul(4)
        .min(INIT_DECOMPRESS_CAP)
        .min(expected_usize);
    let decoder = zstd::stream::read::Decoder::new(compressed)
        .map_err(|e| CoreError::Codec(format!("dosage column zstd init failed: {e}")))?;
    let mut bounded = decoder.take(u64::from(expected_raw_len).saturating_add(1));
    let mut out = Vec::with_capacity(init_cap);
    bounded
        .read_to_end(&mut out)
        .map_err(|e| CoreError::Codec(format!("dosage column zstd decompress failed: {e}")))?;
    if out.len() != expected_usize {
        return Err(CoreError::Codec(format!(
            "dosage column raw length mismatch: expected {expected_usize}, got {}",
            out.len()
        )));
    }
    Ok(out)
}
