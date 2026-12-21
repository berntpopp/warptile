//! Quantized Biobank packing: `4b-GQ + 8b-DP + 16b-VAF + 16b-LPL` plus `GT`/phase/`PASS`.
//!
//! Wire layout of [`PackedQuality`] (7 bytes):
//!
//! | Byte | Content |
//! | --- | --- |
//! | `0` | high nibble: `GQ` bin (`0..=15`), low nibble: reserved (`0`) |
//! | `1` | saturating `DP` (`0..=255`) |
//! | `2..4` | `VAF` scaled to `0..=65535` (LE) |
//! | `4..6` | hom-ref `LPL` (`LPL[0]`, LE) |
//! | `6` | bits `0..4`: genotype code, bit `4`: phased, bit `5`: `PASS` |

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CapsuleVariantRecord, CoreError, GenotypeCall,
    LocusAnchor, PartitionKind, PhaseInfo,
};

/// Bytes of packed quality/likelihood fields (`GQ`, `DP`, `VAF`, `LPL`).
pub const QUALITY_BYTES: usize = 6;
/// Total packed bytes including the genotype/phase/`PASS` byte.
pub const PACKED_QUALITY_BYTES: usize = 7;

/// Lower bounds of the 16 `GQ` bins (aligned with the `20`/`30` callability thresholds).
pub const GQ_BIN_FLOORS: [u8; 16] = [0, 1, 3, 5, 8, 10, 13, 15, 20, 25, 30, 40, 50, 60, 80, 99];

/// Genotype code for an empty (zero-ploidy) call.
const GT_CODE_EMPTY: u8 = 12;
/// Genotype code for polyploid calls (decoded as missing diploid).
const GT_CODE_POLYPLOID: u8 = 13;
/// Filter label used when reconstructing non-passing quantized calls.
pub const QUANTIZED_FAIL_FILTER: &str = "FAIL";

/// Packed per-call quality, likelihood, genotype, phase, and filter state.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct PackedQuality {
    /// `GQ` bin index into [`GQ_BIN_FLOORS`] (`0..=15`).
    pub gq_bin: u8,
    /// Saturating read depth.
    pub dp: u8,
    /// Variant allele fraction scaled to `0..=65535`.
    pub vaf: u16,
    /// Hom-ref local genotype likelihood (`LPL[0]`).
    pub lpl: u16,
    /// Genotype code (`0..=8` diploid `x*3+y` over `{REF, ALT, missing}`, `9..=11` haploid,
    /// `12` empty, `13` polyploid).
    pub gt_code: u8,
    /// Whether the genotype is phased.
    pub phased: bool,
    /// Whether the call passed `FILTER`.
    pub pass: bool,
}

/// Returns the 1-based ALT index a single-allele record's `GT` refers to.
#[must_use]
pub fn record_alt_index(record: &CapsuleVariantRecord) -> u16 {
    let src = record.source_alt_index;
    if src >= 1 && record.gt.alleles.contains(&Some(src)) {
        src
    } else {
        1
    }
}

/// Returns `true` if the record's `FILTER` is empty or exactly `PASS`.
#[must_use]
pub fn record_passes(record: &CapsuleVariantRecord) -> bool {
    match record.filter.as_slice() {
        [] => true,
        [only] => only == "PASS",
        _ => false,
    }
}

/// Maps a `GQ` value to its 4-bit bin.
#[must_use]
pub fn gq_to_bin(gq: u8) -> u8 {
    let mut bin = 0_u8;
    for (idx, &floor) in (0_u8..).zip(GQ_BIN_FLOORS.iter()) {
        if gq >= floor {
            bin = idx;
        }
    }
    bin
}

/// Maps a 4-bit `GQ` bin to its representative (floor) value.
#[must_use]
pub fn bin_to_gq(bin: u8) -> u8 {
    GQ_BIN_FLOORS
        .get(usize::from(bin))
        .copied()
        .unwrap_or(GQ_BIN_FLOORS[15])
}

fn allele_class(allele: Option<u16>, alt: u16) -> u8 {
    match allele {
        Some(a) if a == alt => 1,
        Some(_) => 0,
        None => 2,
    }
}

fn class_allele(class: u8) -> Option<u16> {
    match class {
        0 => Some(0),
        1 => Some(1),
        _ => None,
    }
}

/// Encodes a genotype into a 4-bit code relative to ALT index `alt`.
#[must_use]
pub fn encode_gt_code(gt: &GenotypeCall, alt: u16) -> u8 {
    match gt.alleles.as_slice() {
        [] => GT_CODE_EMPTY,
        [a] => 9 + allele_class(*a, alt),
        [a, b] => allele_class(*a, alt) * 3 + allele_class(*b, alt),
        _ => GT_CODE_POLYPLOID,
    }
}

/// Decodes a 4-bit genotype code into single-allele-view alleles (`ALT == 1`).
#[must_use]
pub fn decode_gt_code(code: u8) -> Vec<Option<u16>> {
    match code {
        0..=8 => vec![class_allele(code / 3), class_allele(code % 3)],
        9..=11 => vec![class_allele(code - 9)],
        GT_CODE_EMPTY => Vec::new(),
        _ => vec![None, None],
    }
}

/// Computes the record's `VAF` from `alt_depth` (or `LAD`) over `DP`, scaled to `u16`.
fn record_vaf(record: &CapsuleVariantRecord) -> u16 {
    let alt_depth = record.alt_depth.or_else(|| {
        record
            .local_alleles
            .as_ref()
            .and_then(|la| la.lad.get(1).copied())
    });
    let (Some(ad), true) = (alt_depth, record.dp > 0) else {
        return 0;
    };
    let scaled =
        (u64::from(ad.min(record.dp)) * 65_535 + u64::from(record.dp) / 2) / u64::from(record.dp);
    u16::try_from(scaled).unwrap_or(u16::MAX)
}

impl PackedQuality {
    /// Quantizes the quality fields of a lossless record.
    #[must_use]
    pub fn from_record(record: &CapsuleVariantRecord) -> Self {
        let lpl = record
            .local_alleles
            .as_ref()
            .and_then(|la| la.lpl.first().copied())
            .unwrap_or(0);
        Self {
            gq_bin: gq_to_bin(record.gq),
            dp: u8::try_from(record.dp).unwrap_or(u8::MAX),
            vaf: record_vaf(record),
            lpl,
            gt_code: encode_gt_code(&record.gt, record_alt_index(record)),
            phased: record.gt.phased || record.phase.phased,
            pass: record_passes(record),
        }
    }

    /// Serializes into [`PACKED_QUALITY_BYTES`] bytes.
    #[must_use]
    pub fn to_bytes(self) -> [u8; PACKED_QUALITY_BYTES] {
        let [v0, v1] = self.vaf.to_le_bytes();
        let [l0, l1] = self.lpl.to_le_bytes();
        let gt_byte =
            (self.gt_code & 0x0F) | (u8::from(self.phased) << 4) | (u8::from(self.pass) << 5);
        [(self.gq_bin & 0x0F) << 4, self.dp, v0, v1, l0, l1, gt_byte]
    }

    /// Parses [`PACKED_QUALITY_BYTES`] bytes.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if reserved bits are set or the genotype code is invalid.
    pub fn from_bytes(bytes: [u8; PACKED_QUALITY_BYTES]) -> Result<Self, CoreError> {
        let [q0, dp, v0, v1, l0, l1, gt_byte] = bytes;
        if q0 & 0x0F != 0 || gt_byte & 0xC0 != 0 {
            return Err(CoreError::Codec("reserved quantized bits set".to_owned()));
        }
        let gt_code = gt_byte & 0x0F;
        if gt_code > GT_CODE_POLYPLOID {
            return Err(CoreError::Codec(format!(
                "invalid quantized genotype code {gt_code}"
            )));
        }
        Ok(Self {
            gq_bin: q0 >> 4,
            dp,
            vaf: u16::from_le_bytes([v0, v1]),
            lpl: u16::from_le_bytes([l0, l1]),
            gt_code,
            phased: gt_byte & 0x10 != 0,
            pass: gt_byte & 0x20 != 0,
        })
    }

    /// Returns the representative `GQ`.
    #[must_use]
    pub fn gq(self) -> u8 {
        bin_to_gq(self.gq_bin)
    }

    /// Returns the `VAF` as a fraction in `[0.0, 1.0]`.
    #[must_use]
    pub fn vaf_fraction(self) -> f64 {
        f64::from(self.vaf) / 65_535.0
    }

    /// Returns the decoded single-allele-view genotype.
    #[must_use]
    pub fn genotype(self) -> GenotypeCall {
        GenotypeCall {
            alleles: decode_gt_code(self.gt_code),
            phased: self.phased,
        }
    }
}

/// One Quantized Biobank call: full allele identity plus [`PackedQuality`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct QuantizedCall {
    /// Universal allele identifier.
    pub allele_uid: AlleleUid,
    /// Locus anchor.
    pub anchor: LocusAnchor,
    /// Canonical allele payload.
    pub payload: AllelePayload,
    /// Structural/phase flags.
    pub flags: AlleleFlags,
    /// Packed quality/genotype state.
    pub quality: PackedQuality,
}

impl QuantizedCall {
    /// Quantizes a lossless record.
    #[must_use]
    pub fn from_record(record: &CapsuleVariantRecord) -> Self {
        Self {
            allele_uid: record.allele_uid,
            anchor: record.anchor.clone(),
            payload: record.payload.clone(),
            flags: record.flags,
            quality: PackedQuality::from_record(record),
        }
    }

    /// Expands into a [`CapsuleVariantRecord`] with representative (lossy) values.
    #[must_use]
    pub fn to_record(&self, partition: PartitionKind) -> CapsuleVariantRecord {
        let q = self.quality;
        let dp = u32::from(q.dp);
        let alt_depth = (u64::from(q.vaf) * u64::from(dp) + 32_767) / 65_535;
        CapsuleVariantRecord {
            allele_uid: self.allele_uid,
            anchor: self.anchor.clone(),
            payload: self.payload.clone(),
            flags: self.flags,
            partition,
            gt: q.genotype(),
            phase: PhaseInfo {
                phased: q.phased,
                ..PhaseInfo::default()
            },
            filter: if q.pass {
                vec!["PASS".to_owned()]
            } else {
                vec![QUANTIZED_FAIL_FILTER.to_owned()]
            },
            gq: q.gq(),
            dp,
            alt_depth: Some(u32::try_from(alt_depth).unwrap_or(dp)),
            somatic_vaf: None,
            heteroplasmy: None,
            local_alleles: None,
            source_alt_index: 1,
            record_id: None,
            qual: None,
            m5mc: None,
            m5hmc: None,
            ploidy_override: None,
            ext_tags: Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{bin_to_gq, decode_gt_code, encode_gt_code, gq_to_bin};
    use warptile_core::GenotypeCall;

    #[test]
    fn gq_bins_preserve_band_thresholds() {
        assert_eq!(bin_to_gq(gq_to_bin(20)), 20);
        assert_eq!(bin_to_gq(gq_to_bin(30)), 30);
        assert_eq!(bin_to_gq(gq_to_bin(29)), 25);
        assert_eq!(bin_to_gq(gq_to_bin(255)), 99);
    }

    #[test]
    fn genotype_codes_round_trip_order() {
        let gt = GenotypeCall::diploid(Some(1), Some(0), true);
        assert_eq!(decode_gt_code(encode_gt_code(&gt, 1)), gt.alleles);
        let hap = GenotypeCall::haploid(Some(1));
        assert_eq!(decode_gt_code(encode_gt_code(&hap, 1)), hap.alleles);
    }
}
