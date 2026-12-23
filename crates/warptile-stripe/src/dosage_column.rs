//! Compact zero-copy-swappable detached imputed dosage (`DS`/`GP`) vertical sub-column.
//!
//! Stores per-`allele_idx` sparse or dense quantized dosages (`0..=200` encoding `[0.00, 2.00]`
//! at `0.01` resolution, `255` = missing) and optional 8-bit diploid genotype probabilities
//! (`[P(0/0), P(0/1), P(1/1)]` summing to `255`) in a Zstd-compressed, CRC32-verified wire
//! container prefixed by [`MAGIC_DOSAGE_COL_V1`].

use std::collections::BTreeMap;
use std::io::Read;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, FieldId, LocalSubjectId, STRIPE_WIDTH, SubjectStripeId, WindowId};

use crate::wirefmt::{
    expect_eof, finish_with_crc, len_u32, read_count, read_window, split_verified, to_usize,
    write_count, write_window,
};

/// Magic header for detached imputed dosage (`DS`/`GP`) sub-column files.
pub const MAGIC_DOSAGE_COL_V1: [u8; 8] = *b"WDSG\x01\x00\x00\x00";

/// Quantized dosage sentinel denoting a missing / uncallable dosage (`0..=200` are valid).
pub const DOSAGE_MISSING: u8 = 255;

/// Maximum valid quantized dosage value (`200` represents `DS = 2.00`).
pub const DOSAGE_MAX_Q100: u8 = 200;

/// Maximum uncompressed payload length permitted while decoding a [`DosageColumn`] (`128 MiB`).
const MAX_DOSAGE_RAW_BYTES: u32 = 128 * 1024 * 1024;

/// Initial capacity cap before bounded streaming Zstd decompression (`1 MiB`).
const INIT_DECOMPRESS_CAP: usize = 1024 * 1024;

/// Default Zstd compression level for detached dosage columns.
const DOSAGE_ZSTD_LEVEL: i32 = 3;

/// Sparse storage mode discriminant on wire.
const MODE_SPARSE: u8 = 0;

/// Dense storage mode discriminant on wire.
const MODE_DENSE: u8 = 1;

/// Converts a finite non-negative integer value in `0.0..=255.0` to `u8` without truncating casts.
fn rounded_f64_to_u8(rounded: f64) -> u8 {
    let mut out = 0u8;
    let mut rem = rounded.clamp(0.0, 255.0);
    for shift in (0u32..8).rev() {
        let bit = 1u8 << shift;
        let step = f64::from(bit);
        if rem >= step {
            out |= bit;
            rem -= step;
        }
    }
    out
}

/// Quantizes an imputed dosage in `[0.00, 2.00]` to `0..=200` (`0.01` precision).
///
/// Non-finite inputs (`NaN`, `±Inf`) encode as [`DOSAGE_MISSING`] (`255`). Finite inputs outside
/// `[0.0, 2.0]` are clamped into `[0.0, 2.0]` before rounding.
#[must_use]
pub fn encode_ds(ds: f64) -> u8 {
    if !ds.is_finite() {
        return DOSAGE_MISSING;
    }
    let scaled = (ds.clamp(0.0, 2.0) * 100.0).round();
    rounded_f64_to_u8(scaled).min(DOSAGE_MAX_Q100)
}

/// Decodes a quantized dosage byte back into `[0.00, 2.00]`, returning `None` for
/// [`DOSAGE_MISSING`] or any value above `200`.
#[must_use]
pub fn decode_ds(q: u8) -> Option<f64> {
    if q == DOSAGE_MISSING || q > DOSAGE_MAX_Q100 {
        return None;
    }
    Some(f64::from(q) / 100.0)
}

/// Quantizes diploid genotype probabilities `[P(0/0), P(0/1), P(1/1)]` into three `u8` values
/// guaranteed to sum to `255` using largest-remainder rounding.
///
/// Returns `None` if any element is non-finite or negative, or if their sum is not positive.
#[must_use]
pub fn encode_gp(gp: [f64; 3]) -> Option<[u8; 3]> {
    if !gp.iter().all(|v| v.is_finite() && *v >= 0.0) {
        return None;
    }
    let sum = gp[0] + gp[1] + gp[2];
    if !sum.is_finite() || sum <= 0.0 {
        return None;
    }
    let scaled = [
        (gp[0] / sum) * 255.0,
        (gp[1] / sum) * 255.0,
        (gp[2] / sum) * 255.0,
    ];
    let mut floors = [
        rounded_f64_to_u8(scaled[0].floor()),
        rounded_f64_to_u8(scaled[1].floor()),
        rounded_f64_to_u8(scaled[2].floor()),
    ];
    let mut rem_fracs = [
        (0usize, scaled[0] - f64::from(floors[0])),
        (1usize, scaled[1] - f64::from(floors[1])),
        (2usize, scaled[2] - f64::from(floors[2])),
    ];
    rem_fracs.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

    let floor_sum = u16::from(floors[0]) + u16::from(floors[1]) + u16::from(floors[2]);
    let deficit = 255u16.saturating_sub(floor_sum);
    for (idx, _) in rem_fracs.into_iter().take(usize::from(deficit)) {
        if let Some(slot) = floors.get_mut(idx) {
            *slot = slot.saturating_add(1);
        }
    }
    Some(floors)
}

/// Decodes quantized genotype probabilities `[P(0/0), P(0/1), P(1/1)]` back into `[0.0, 1.0]`.
#[must_use]
pub fn decode_gp(gp_q255: [u8; 3]) -> [f64; 3] {
    [
        f64::from(gp_q255[0]) / 255.0,
        f64::from(gp_q255[1]) / 255.0,
        f64::from(gp_q255[2]) / 255.0,
    ]
}

fn validate_ds_byte(ds_q100: u8) -> Result<(), CoreError> {
    if ds_q100 == DOSAGE_MISSING || ds_q100 <= DOSAGE_MAX_Q100 {
        Ok(())
    } else {
        Err(CoreError::Codec(format!(
            "invalid quantized dosage {ds_q100}: expected 0..={DOSAGE_MAX_Q100} or {DOSAGE_MISSING}"
        )))
    }
}

fn validate_gp_sum(gp: [u8; 3]) -> Result<(), CoreError> {
    let sum = u16::from(gp[0]) + u16::from(gp[1]) + u16::from(gp[2]);
    if sum != 255 {
        return Err(CoreError::Codec(format!(
            "quantized GP triple {gp:?} sums to {sum}, expected 255"
        )));
    }
    Ok(())
}

/// One subject's quantized imputed dosage (`DS`) and optional genotype probabilities (`GP`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DosageEntry {
    /// Subject slot within the stripe (`0..=65_535`).
    pub local: LocalSubjectId,
    /// Quantized dosage (`0..=200` for `[0.00, 2.00]`, or [`DOSAGE_MISSING`] = `255`).
    pub ds_q100: u8,
    /// Optional quantized diploid genotype probabilities `[P(0/0), P(0/1), P(1/1)]` summing to `255`.
    pub gp_q255: Option<[u8; 3]>,
}

/// Per-allele storage representation inside a [`DosageColumn`].
#[derive(Debug, Clone, PartialEq, Eq)]
enum AlleleDosageData {
    /// Sorted by `local` ascending with unique `LocalSubjectId` keys.
    Sparse(Vec<DosageEntry>),
    /// Dense stripe prefix (`0..ds_q100.len()`), optional aligned `gp_q255` (`[0, 0, 0]` = absent).
    Dense {
        ds_q100: Vec<u8>,
        gp_q255: Option<Vec<[u8; 3]>>,
    },
}

/// Detached vertical sub-column storing per-`allele_idx` quantized dosages (`DS`) and optional
/// genotype probabilities (`GP`) for one `(WindowId, SubjectStripeId, FieldId)`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DosageColumn {
    /// Genomic window covered by this column.
    pub window: WindowId,
    /// Subject stripe covered by this column.
    pub stripe: SubjectStripeId,
    /// Detached `FieldId` assigned to this dosage column.
    pub field_id: FieldId,
    /// Monotonic generation used for zero-copy column swaps.
    pub generation: u64,
    alleles: BTreeMap<u32, AlleleDosageData>,
}

impl DosageColumn {
    /// Creates an empty detached dosage column for `(window, stripe, field_id)`.
    #[must_use]
    pub const fn new(
        window: WindowId,
        stripe: SubjectStripeId,
        field_id: FieldId,
        generation: u64,
    ) -> Self {
        Self {
            window,
            stripe,
            field_id,
            generation,
            alleles: BTreeMap::new(),
        }
    }

    /// Quantizes an imputed dosage in `[0.00, 2.00]` to `0..=200` (`255` for non-finite inputs).
    #[must_use]
    pub fn encode_ds(ds: f64) -> u8 {
        encode_ds(ds)
    }

    /// Decodes a quantized dosage byte into `[0.00, 2.00]`, or `None` if missing.
    #[must_use]
    pub fn decode_ds(q: u8) -> Option<f64> {
        decode_ds(q)
    }

    /// Number of alleles populated in this column.
    #[must_use]
    pub fn allele_count(&self) -> usize {
        self.alleles.len()
    }

    /// Returns `true` if no alleles are stored.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.alleles.is_empty()
    }

    /// Inserts sparse [`DosageEntry`] values for `allele_idx` (sorted by `local`; later duplicates win).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if any `ds_q100` is outside `0..=200` / `255` or any `gp_q255`
    /// does not sum to `255`.
    pub fn insert_sparse(
        &mut self,
        allele_idx: u32,
        entries: Vec<DosageEntry>,
    ) -> Result<(), CoreError> {
        let mut by_local: BTreeMap<LocalSubjectId, DosageEntry> = BTreeMap::new();
        for entry in entries {
            validate_ds_byte(entry.ds_q100)?;
            if let Some(gp) = entry.gp_q255 {
                validate_gp_sum(gp)?;
            }
            by_local.insert(entry.local, entry);
        }
        self.alleles.insert(
            allele_idx,
            AlleleDosageData::Sparse(by_local.into_values().collect()),
        );
        Ok(())
    }

    /// Inserts dense quantized dosage/GP arrays for `allele_idx` indexed by `LocalSubjectId.0`.
    ///
    /// In `gp_q255`, entries for subjects with `ds_q100 == DOSAGE_MISSING` may be `[0, 0, 0]`;
    /// all other entries must sum to `255`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if lengths exceed `STRIPE_WIDTH`, `gp_q255` length mismatches
    /// `ds_q100`, or any dosage/GP value violates quantization invariants.
    pub fn insert_dense(
        &mut self,
        allele_idx: u32,
        ds_q100: Vec<u8>,
        gp_q255: Option<Vec<[u8; 3]>>,
    ) -> Result<(), CoreError> {
        let max_len = usize::try_from(STRIPE_WIDTH).map_err(|_| CoreError::IntegerOverflow {
            context: "STRIPE_WIDTH",
        })?;
        if ds_q100.len() > max_len {
            return Err(CoreError::Codec(format!(
                "dense dosage slice length {} exceeds stripe width {STRIPE_WIDTH}",
                ds_q100.len()
            )));
        }
        for &d in &ds_q100 {
            validate_ds_byte(d)?;
        }
        if let Some(gps) = &gp_q255 {
            if gps.len() != ds_q100.len() {
                return Err(CoreError::Codec(format!(
                    "dense GP length {} does not match dosage length {}",
                    gps.len(),
                    ds_q100.len()
                )));
            }
            for &gp in gps {
                if gp != [0, 0, 0] {
                    validate_gp_sum(gp)?;
                }
            }
        }
        self.alleles
            .insert(allele_idx, AlleleDosageData::Dense { ds_q100, gp_q255 });
        Ok(())
    }

    /// Returns the decoded imputed dosage in `[0.00, 2.00]` for `(allele_idx, local)`, or `None`
    /// if absent or encoded as [`DOSAGE_MISSING`].
    #[must_use]
    pub fn dosage_of(&self, allele_idx: u32, local: LocalSubjectId) -> Option<f64> {
        let data = self.alleles.get(&allele_idx)?;
        match data {
            AlleleDosageData::Sparse(entries) => {
                let idx = entries.binary_search_by_key(&local, |e| e.local).ok()?;
                entries.get(idx).and_then(|e| decode_ds(e.ds_q100))
            }
            AlleleDosageData::Dense { ds_q100, .. } => ds_q100
                .get(usize::from(local.0))
                .copied()
                .and_then(decode_ds),
        }
    }

    /// Returns the decoded diploid genotype probabilities `[P(0/0), P(0/1), P(1/1)]` for
    /// `(allele_idx, local)`, or `None` if absent or missing.
    #[must_use]
    pub fn gp_of(&self, allele_idx: u32, local: LocalSubjectId) -> Option<[f64; 3]> {
        let data = self.alleles.get(&allele_idx)?;
        match data {
            AlleleDosageData::Sparse(entries) => {
                let idx = entries.binary_search_by_key(&local, |e| e.local).ok()?;
                entries.get(idx).and_then(|e| e.gp_q255).map(decode_gp)
            }
            AlleleDosageData::Dense { ds_q100, gp_q255 } => {
                let pos = usize::from(local.0);
                let ds = *ds_q100.get(pos)?;
                if ds == DOSAGE_MISSING {
                    return None;
                }
                let gp = *gp_q255.as_ref()?.get(pos)?;
                if gp == [0, 0, 0] {
                    return None;
                }
                Some(decode_gp(gp))
            }
        }
    }

    /// Encodes the column as `MAGIC_DOSAGE_COL_V1 | raw_len: u32 | zstd(payload) | crc32: u32`.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] or [`CoreError::Codec`] on oversized or Zstd errors.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut raw = WireWriter::new();
        write_window(&mut raw, self.window);
        raw.write_u32(self.stripe.0);
        raw.write_u32(self.field_id.0);
        raw.write_u64(self.generation);
        write_count(&mut raw, self.alleles.len(), "dosage allele count")?;

        for (&allele_idx, data) in &self.alleles {
            raw.write_u32(allele_idx);
            match data {
                AlleleDosageData::Sparse(entries) => {
                    let has_gp = entries.iter().any(|e| e.gp_q255.is_some());
                    raw.write_u8(MODE_SPARSE);
                    raw.write_u8(u8::from(has_gp));
                    write_count(&mut raw, entries.len(), "dosage sparse entry count")?;
                    for entry in entries {
                        raw.write_u16(entry.local.0);
                        raw.write_u8(entry.ds_q100);
                        if has_gp {
                            match entry.gp_q255 {
                                Some(gp) => {
                                    raw.write_u8(1);
                                    raw.write_raw(&gp);
                                }
                                None => raw.write_u8(0),
                            }
                        }
                    }
                }
                AlleleDosageData::Dense { ds_q100, gp_q255 } => {
                    raw.write_u8(MODE_DENSE);
                    raw.write_u8(u8::from(gp_q255.is_some()));
                    write_count(&mut raw, ds_q100.len(), "dosage dense subject count")?;
                    raw.write_raw(ds_q100);
                    if let Some(gps) = gp_q255 {
                        for gp in gps {
                            raw.write_raw(gp);
                        }
                    }
                }
            }
        }

        let plain = raw.into_bytes();
        let raw_len = len_u32(plain.len(), "dosage raw payload length")?;
        if raw_len > MAX_DOSAGE_RAW_BYTES {
            return Err(CoreError::Codec(format!(
                "dosage column raw length {raw_len} exceeds limit {MAX_DOSAGE_RAW_BYTES}"
            )));
        }
        let compressed = zstd::bulk::compress(&plain, DOSAGE_ZSTD_LEVEL)
            .map_err(|e| CoreError::Codec(format!("dosage column zstd compress failed: {e}")))?;

        let mut frame = WireWriter::with_capacity(16 + compressed.len());
        frame.write_raw(&MAGIC_DOSAGE_COL_V1);
        frame.write_u32(raw_len);
        frame.write_raw(&compressed);
        Ok(finish_with_crc(frame))
    }

    /// Decodes and CRC32-verifies a [`DosageColumn`] written by [`Self::encode`].
    ///
    /// # Errors
    /// Returns checksum, magic, Zstd decompression, wire bounds, or validation errors.
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let verified = split_verified(bytes)?;
        let mut frame = WireCursor::new(verified);
        frame.expect_magic(MAGIC_DOSAGE_COL_V1)?;
        let raw_len = frame.read_u32()?;
        let compressed = frame.read_slice(frame.remaining())?;
        let plain = decompress_bounded(compressed, raw_len)?;

        let mut cur = WireCursor::new(&plain);
        let window = read_window(&mut cur)?;
        let stripe = SubjectStripeId(cur.read_u32()?);
        let field_id = FieldId(cur.read_u32()?);
        let generation = cur.read_u64()?;
        let allele_count = read_count(&mut cur, 10, "dosage allele count")?;

        let mut col = Self::new(window, stripe, field_id, generation);
        for _ in 0..allele_count {
            let allele_idx = cur.read_u32()?;
            let mode = cur.read_u8()?;
            let has_gp = match cur.read_u8()? {
                0 => false,
                1 => true,
                other => {
                    return Err(CoreError::Codec(format!(
                        "invalid dosage has_gp flag {other}"
                    )));
                }
            };
            match mode {
                MODE_SPARSE => {
                    let min_elem = if has_gp { 4 } else { 3 };
                    let count = read_count(&mut cur, min_elem, "dosage sparse entry count")?;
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
                    col.insert_sparse(allele_idx, entries)?;
                }
                MODE_DENSE => {
                    let min_elem = if has_gp { 4 } else { 1 };
                    let count = read_count(&mut cur, min_elem, "dosage dense subject count")?;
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
                    col.insert_dense(allele_idx, ds_q100, gp_q255)?;
                }
                other => {
                    return Err(CoreError::Codec(format!(
                        "invalid dosage storage mode {other}"
                    )));
                }
            }
        }
        expect_eof(&cur, "DosageColumn")?;
        Ok(col)
    }
}

fn decompress_bounded(compressed: &[u8], expected_raw_len: u32) -> Result<Vec<u8>, CoreError> {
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

#[cfg(test)]
mod tests {
    use super::*;
    use warptile_core::ContigId;

    type TestResult = Result<(), Box<dyn std::error::Error>>;

    #[test]
    fn encode_decode_ds_precision_and_missing_sentinel() {
        assert_eq!(DosageColumn::encode_ds(f64::NAN), DOSAGE_MISSING);
        assert_eq!(DosageColumn::encode_ds(f64::INFINITY), DOSAGE_MISSING);
        assert_eq!(DosageColumn::encode_ds(f64::NEG_INFINITY), DOSAGE_MISSING);
        assert_eq!(DosageColumn::decode_ds(DOSAGE_MISSING), None);
        assert_eq!(DosageColumn::decode_ds(201), None);
        assert_eq!(DosageColumn::encode_ds(-0.5), 0);
        assert_eq!(DosageColumn::encode_ds(2.5), 200);

        for step in 0u32..=2000 {
            let x = f64::from(step) / 1000.0;
            let q = DosageColumn::encode_ds(x);
            let Some(decoded) = DosageColumn::decode_ds(q) else {
                assert!(q <= DOSAGE_MAX_Q100, "unexpected missing sentinel for {x}");
                continue;
            };
            assert!(
                (decoded - x).abs() <= 0.005 + 1e-12,
                "precision bound violated for {x}: decoded={decoded}"
            );
        }
    }

    #[test]
    fn encode_decode_gp_sums_to_255() -> TestResult {
        let gp = encode_gp([0.333_333, 0.333_333, 0.333_334]).ok_or("gp encode failed")?;
        assert_eq!(u16::from(gp[0]) + u16::from(gp[1]) + u16::from(gp[2]), 255);
        let dec = decode_gp(gp);
        assert!((dec[0] + dec[1] + dec[2] - 1.0).abs() < 1e-12);
        assert!(encode_gp([-0.1, 0.5, 0.6]).is_none());
        assert!(encode_gp([0.0, 0.0, 0.0]).is_none());
        assert!(encode_gp([f64::NAN, 0.5, 0.5]).is_none());
        Ok(())
    }

    #[test]
    fn sparse_and_dense_dosage_column_roundtrip_and_crc_rejection() -> TestResult {
        let window = WindowId {
            contig: ContigId(1),
            window_idx: 3,
        };
        let stripe = SubjectStripeId(0);
        let field_id = FieldId(11);
        let mut col = DosageColumn::new(window, stripe, field_id, 42);

        let gp_het = encode_gp([0.05, 0.90, 0.05]).ok_or("gp encode failed")?;
        col.insert_sparse(
            7,
            vec![
                DosageEntry {
                    local: LocalSubjectId(10),
                    ds_q100: DosageColumn::encode_ds(1.0),
                    gp_q255: Some(gp_het),
                },
                DosageEntry {
                    local: LocalSubjectId(25),
                    ds_q100: DOSAGE_MISSING,
                    gp_q255: None,
                },
            ],
        )?;

        let gp_hom_ref = [255, 0, 0];
        let gp_hom_alt = [0, 0, 255];
        col.insert_dense(
            9,
            vec![
                DosageColumn::encode_ds(0.02),
                DOSAGE_MISSING,
                DosageColumn::encode_ds(1.98),
            ],
            Some(vec![gp_hom_ref, [0, 0, 0], gp_hom_alt]),
        )?;

        let encoded = col.encode()?;
        assert!(encoded.starts_with(&MAGIC_DOSAGE_COL_V1));
        let decoded = DosageColumn::decode(&encoded)?;
        assert_eq!(decoded, col);

        let ds10 = decoded
            .dosage_of(7, LocalSubjectId(10))
            .ok_or("missing ds10")?;
        assert!((ds10 - 1.0).abs() < 1e-12);
        let gp10 = decoded.gp_of(7, LocalSubjectId(10)).ok_or("missing gp10")?;
        assert!((gp10[1] - 0.90).abs() <= 1.0 / 255.0 + 1e-12);
        assert_eq!(decoded.dosage_of(7, LocalSubjectId(25)), None);
        assert_eq!(decoded.gp_of(7, LocalSubjectId(25)), None);
        assert_eq!(decoded.dosage_of(7, LocalSubjectId(99)), None);

        let ds_d0 = decoded
            .dosage_of(9, LocalSubjectId(0))
            .ok_or("missing dense 0")?;
        assert!((ds_d0 - 0.02).abs() < 1e-12);
        assert_eq!(decoded.dosage_of(9, LocalSubjectId(1)), None);
        assert_eq!(decoded.gp_of(9, LocalSubjectId(1)), None);
        let ds_d2 = decoded
            .dosage_of(9, LocalSubjectId(2))
            .ok_or("missing dense 2")?;
        assert!((ds_d2 - 1.98).abs() < 1e-12);
        let gp_d2 = decoded.gp_of(9, LocalSubjectId(2)).ok_or("missing gp d2")?;
        assert!((gp_d2[2] - 1.0).abs() < 1e-12);

        // Corrupt a payload byte and confirm CRC32 rejection.
        let mut corrupted = encoded;
        if let Some(byte) = corrupted.get_mut(10) {
            *byte ^= 0xFF;
        }
        let err = DosageColumn::decode(&corrupted);
        assert!(matches!(err, Err(CoreError::ChecksumMismatch { .. })));
        Ok(())
    }
}
