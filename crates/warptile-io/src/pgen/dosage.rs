//! PLINK 2 `.pgen` 16-bit dosage quantization, sparse difflist sample-ID codec (`0x20`),
//! dense/present dosage tracks (`0x40`/`0x60`), and haplotype phase track skipper (`0x10`).

use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use super::encode::{sample_id_byte_width, write_le_u32_n};
use super::reader::read_le_u32_n;
use super::{PGEN_DIFFLIST_GROUP_SIZE, PgenGenotype};

/// Fixed-point dosage scale used by PLINK 2 (`1 / 16,384` per unit, `0..=32,768` -> `0.0..=2.0`).
pub const PGEN_DOSAGE_SCALE: f64 = 16_384.0;
/// Sentinel `u16` encoding a missing dosage in PLINK 2 `.pgen`.
pub const PGEN_DOSAGE_MISSING_U16: u16 = u16::MAX;
/// Maximum valid quantized dosage (`32,768` = `2.0`).
pub const PGEN_DOSAGE_MAX_U16: u16 = 32_768;

/// `vrtype` dosage mode bits (`bits 5..=6`): sparse difflist `(sample_ids, u16)` dosages (`0x20`).
pub const PGEN_VRTYPE_DOSAGE_SPARSE: u8 = 0x20;
/// `vrtype` dosage mode bits (`bits 5..=6`): unconditional dense 16-bit dosages (`0x40`).
pub const PGEN_VRTYPE_DOSAGE_DENSE: u8 = 0x40;
/// `vrtype` dosage mode bits (`bits 5..=6`): present-bitarray + 16-bit dosages (`0x60`).
pub const PGEN_VRTYPE_DOSAGE_PRESENT: u8 = 0x60;

/// Quantizes a dosage in `[0.0, 2.0]` to PLINK 2 `u16` (`0..=32768`, `u16::MAX` for missing).
#[must_use]
pub fn encode_pgen_dosage_u16(dosage: Option<f64>) -> u16 {
    let Some(d) = dosage.filter(|v| v.is_finite()) else {
        return PGEN_DOSAGE_MISSING_U16;
    };
    let mut rem = (d.clamp(0.0, 2.0) * PGEN_DOSAGE_SCALE)
        .round()
        .clamp(0.0, f64::from(PGEN_DOSAGE_MAX_U16));
    let mut out = 0_u16;
    for shift in (0_u32..16).rev() {
        let bit = 1_u16 << shift;
        let step = f64::from(bit);
        if rem >= step {
            out |= bit;
            rem -= step;
        }
    }
    out.min(PGEN_DOSAGE_MAX_U16)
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

/// Skips a PLINK 2 haplotype phase track (`vrtype & 0x10`):
/// bit 0 is `explicit_phase_present`; bits `1..=het_ct` hold either phase values (`explicit == 0`)
/// or `is_phased` flags (`explicit == 1`, followed by `ceil(phased_ct / 8)` phase value bytes).
pub(super) fn skip_phase_track(
    cur: &mut WireCursor<'_>,
    hardcalls: &[PgenGenotype],
) -> Result<(), CoreError> {
    let het_ct = hardcalls
        .iter()
        .filter(|&&g| g == PgenGenotype::Het)
        .count();
    let first_bytes = het_ct.saturating_add(1).div_ceil(8);
    let first = cur.read_slice(first_bytes)?;
    let explicit = (first.first().copied().unwrap_or(0) & 1) != 0;
    if explicit {
        let mut phased_ct = 0_usize;
        for h in 0..het_ct {
            let bit_idx = h + 1;
            let byte = first.get(bit_idx / 8).copied().unwrap_or(0);
            if ((byte >> (bit_idx % 8)) & 1) != 0 {
                phased_ct += 1;
            }
        }
        let _ = cur.read_slice(phased_ct.div_ceil(8))?;
    }
    Ok(())
}

pub(super) fn decode_dense_dosages(
    cur: &mut WireCursor<'_>,
    out: &mut [Option<f64>],
    n: usize,
) -> Result<(), CoreError> {
    for slot in out.iter_mut().take(n) {
        *slot = decode_pgen_dosage_u16(cur.read_u16()?)?;
    }
    if !cur.is_eof() {
        return Err(CoreError::Codec(
            "trailing bytes after PGEN dense dosage track".to_owned(),
        ));
    }
    Ok(())
}

pub(super) fn decode_sparse_dosages(
    cur: &mut WireCursor<'_>,
    sample_ct: u32,
    out: &mut [Option<f64>],
    n: usize,
) -> Result<(), CoreError> {
    let count =
        usize::try_from(cur.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
            context: "PGEN sparse dosage count",
        })?;
    if count > n {
        return Err(CoreError::Codec(format!(
            "PGEN sparse dosage count {count} exceeds sample_ct {n}"
        )));
    }
    let ids = decode_difflist_sample_ids(cur, sample_ct, count)?;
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
    Ok(())
}

pub(super) fn decode_present_dosages(
    cur: &mut WireCursor<'_>,
    out: &mut [Option<f64>],
    n: usize,
) -> Result<(), CoreError> {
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
    Ok(())
}

/// Encodes a strictly ascending sample-ID list in PLINK 2 PGEN difflist format (`vint(L)` +
/// `G` group first IDs + `G-1` extra delta byte lengths + `L-G` varint deltas).
pub(super) fn encode_difflist_sample_ids(
    w: &mut WireWriter,
    sample_ct: u32,
    ids: &[u32],
) -> Result<(), CoreError> {
    let exc_len = u64::try_from(ids.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN dosage difflist length",
    })?;
    w.write_varint_u64(exc_len);
    if ids.is_empty() {
        return Ok(());
    }
    let id_bytes = sample_id_byte_width(sample_ct);
    let chunks: Vec<&[u32]> = ids.chunks(PGEN_DIFFLIST_GROUP_SIZE).collect();
    for chunk in &chunks {
        write_le_u32_n(w, chunk.first().copied().unwrap_or(0), id_bytes);
    }
    let mut group_deltas = Vec::with_capacity(chunks.len());
    for chunk in &chunks {
        let mut gw = WireWriter::new();
        let mut prev = chunk.first().copied().unwrap_or(0);
        for &id in chunk.iter().skip(1) {
            if id <= prev {
                return Err(CoreError::Codec(format!(
                    "PGEN dosage difflist sample IDs must be strictly ascending ({prev} -> {id})"
                )));
            }
            gw.write_varint_u64(u64::from(id - prev));
            prev = id;
        }
        group_deltas.push(gw.into_bytes());
    }
    let base_len = PGEN_DIFFLIST_GROUP_SIZE.saturating_sub(1);
    for buf in group_deltas
        .iter()
        .take(group_deltas.len().saturating_sub(1))
    {
        let extra = buf
            .len()
            .checked_sub(base_len)
            .and_then(|d| u8::try_from(d).ok())
            .ok_or_else(|| {
                CoreError::Codec(format!(
                    "PGEN dosage difflist group delta len {} out of range",
                    buf.len()
                ))
            })?;
        w.write_u8(extra);
    }
    for buf in &group_deltas {
        w.write_raw(buf);
    }
    Ok(())
}

/// Decodes a PLINK 2 PGEN difflist sample-ID sequence (no `raregeno` byte slice).
fn decode_difflist_sample_ids(
    cur: &mut WireCursor<'_>,
    sample_ct: u32,
    exc_len: usize,
) -> Result<Vec<u32>, CoreError> {
    if exc_len == 0 {
        return Ok(Vec::new());
    }
    let group_ct = exc_len.div_ceil(PGEN_DIFFLIST_GROUP_SIZE);
    let id_bytes = sample_id_byte_width(sample_ct);
    let extra_len_bytes = group_ct.saturating_sub(1);
    let min_needed = group_ct
        .checked_mul(usize::from(id_bytes))
        .and_then(|x| x.checked_add(extra_len_bytes))
        .and_then(|x| x.checked_add(exc_len.saturating_sub(group_ct)))
        .ok_or(CoreError::IntegerOverflow {
            context: "PGEN sparse dosage difflist bytes",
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
    let base_len = PGEN_DIFFLIST_GROUP_SIZE.saturating_sub(1);
    let mut group_byte_lens = Vec::with_capacity(extra_len_bytes);
    for _ in 0..extra_len_bytes {
        group_byte_lens.push(base_len.saturating_add(usize::from(cur.read_u8()?)));
    }
    let mut ids = Vec::with_capacity(exc_len);
    let mut prev_id: Option<u32> = None;
    for (g, &first_id) in group_first_ids.iter().enumerate() {
        if let Some(prev) = prev_id
            && first_id <= prev
        {
            return Err(CoreError::Codec(format!(
                "PGEN dosage difflist group {g} first_id {first_id} <= previous {prev}"
            )));
        }
        let count = exc_len
            .saturating_sub(ids.len())
            .min(PGEN_DIFFLIST_GROUP_SIZE);
        let start_pos = cur.position();
        let mut current = first_id;
        for local_i in 0..count {
            if local_i > 0 {
                let raw = cur.read_varint_u64()?;
                if raw == 0 {
                    return Err(CoreError::Codec(
                        "PGEN dosage difflist delta cannot be zero".to_owned(),
                    ));
                }
                let delta = u32::try_from(raw).map_err(|_| CoreError::IntegerOverflow {
                    context: "PGEN dosage difflist delta",
                })?;
                current = current
                    .checked_add(delta)
                    .ok_or(CoreError::IntegerOverflow {
                        context: "PGEN dosage difflist sample_id",
                    })?;
            }
            if current >= sample_ct {
                return Err(CoreError::Codec(format!(
                    "PGEN dosage difflist sample_id {current} >= sample_ct {sample_ct}"
                )));
            }
            ids.push(current);
            prev_id = Some(current);
        }
        if let Some(&expected_len) = group_byte_lens.get(g) {
            let actual_len = cur.position().saturating_sub(start_pos);
            if actual_len != expected_len {
                return Err(CoreError::Codec(format!(
                    "PGEN dosage difflist group {g} byte length mismatch: expected {expected_len}, actual {actual_len}"
                )));
            }
        }
    }
    Ok(ids)
}

pub(super) fn dosage_to_hardcall(ds: Option<f64>) -> PgenGenotype {
    match ds.filter(|v| v.is_finite()) {
        None => PgenGenotype::Missing,
        Some(v) if v < 0.5 => PgenGenotype::HomRef,
        Some(v) if v < 1.5 => PgenGenotype::Het,
        Some(_) => PgenGenotype::HomAlt,
    }
}
