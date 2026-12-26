//! Quantized Biobank packing: `4b-GQ + 8b-DP + 16b-VAF + 16b-LPL` plus `GT`/phase/`PASS`/`OTHER_ALT`.
//!
//! Wire layout of [`PackedQuality`] (7 bytes):
//!
//! | Byte | Content |
//! | --- | --- |
//! | `0` | high nibble: `GQ` bin (`0..=15`), low nibble: `MissingQuality` bits (`GQ`, `DP`, `AD`), bit `3` reserved |
//! | `1` | saturating `DP` (`0..=255`) |
//! | `2..4` | `VAF` scaled to `0..=65535` (LE) |
//! | `4..6` | hom-ref `LPL` (`LPL[0]`, LE) |
//! | `6` | bits `0..4`: genotype code, bit `4`: phased, bit `5`: `PASS`, bit `6`: `OTHER_ALT` |

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CapsuleVariantRecord, CoreError, GenotypeCall,
    LocusAnchor, MissingQuality, PartitionKind, PhaseInfo,
};

use crate::quantized_phase::CallPhaseSet;
use crate::quantized_source::QuantizedSource;

/// Bytes of packed quality/likelihood fields (`GQ`, `DP`, `VAF`, `LPL`).
pub const QUALITY_BYTES: usize = 6;
/// Total packed bytes including the genotype/phase/`PASS`/`OTHER_ALT` byte.
pub const PACKED_QUALITY_BYTES: usize = 7;

/// Bit `4` of the quantized genotype byte: genotype is phased (`|`).
pub const GT_FLAG_PHASED: u8 = 0x10;
/// Bit `5` of the quantized genotype byte: record passed `FILTER`.
pub const GT_FLAG_PASS: u8 = 0x20;
/// Bit `6` of the quantized genotype byte: another non-reference ALT allele is present on the
/// companion haplotype (e.g., heterozygous multi-allelic `1/2` or `2|1`).
pub const GT_FLAG_OTHER_ALT: u8 = 0x40;

/// Lower bounds of the 16 `GQ` bins (aligned with the `20`/`30` callability thresholds).
pub const GQ_BIN_FLOORS: [u8; 16] = [0, 1, 3, 5, 8, 10, 13, 15, 20, 25, 30, 40, 50, 60, 80, 99];

/// Genotype code for an empty (zero-ploidy) call.
const GT_CODE_EMPTY: u8 = 12;
/// Genotype code for polyploid calls (decoded as missing diploid).
const GT_CODE_POLYPLOID: u8 = 13;
/// Filter label used when reconstructing non-passing quantized calls.
pub const QUANTIZED_FAIL_FILTER: &str = "FAIL";

/// Packed per-call quality, likelihood, genotype, phase, filter, and multi-allelic state.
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
    /// Genotype code (`0..=8` diploid `x*3+y` over `{non-target, ALT, missing}`, `9..=11` haploid,
    /// `12` empty, `13` polyploid).
    pub gt_code: u8,
    /// Whether the genotype is phased.
    pub phased: bool,
    /// Whether the call passed `FILTER`.
    pub pass: bool,
    /// Whether a distinct secondary non-reference ALT allele (`!= alt` and `!= 0`) was called
    /// (preserving multi-allelic `1/2` calls instead of degrading to `1/0`).
    pub other_alt: bool,
    /// `GQ`, `DP`, and allele depth not reported by the source.
    pub missing: MissingQuality,
}

/// Returns the 1-based ALT index a capsule record's `GT` refers to (`max(source_alt_index, 1)`).
#[must_use]
pub fn record_alt_index(record: &CapsuleVariantRecord) -> u16 {
    record.source_alt_index.max(1)
}

/// Returns `true` if `gt` calls at least one non-reference ALT allele distinct from `alt`.
#[must_use]
pub fn has_secondary_alt(gt: &GenotypeCall, alt: u16) -> bool {
    gt.alleles
        .iter()
        .flatten()
        .any(|&allele| allele >= 1 && allele != alt)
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

/// Decodes a 4-bit genotype code into single-allele-view alleles (`ALT == 1`, `REF == 0`).
#[must_use]
pub fn decode_gt_code(code: u8) -> Vec<Option<u16>> {
    decode_gt_code_with_other_alt(code, false)
}

/// Decodes a 4-bit genotype code with the `OTHER_ALT` flag (`ALT == 1`, secondary `ALT == 2`).
#[must_use]
pub fn decode_gt_code_with_other_alt(code: u8, other_alt: bool) -> Vec<Option<u16>> {
    if !other_alt {
        return match code {
            0..=8 => vec![class_allele(code / 3), class_allele(code % 3)],
            9..=11 => vec![class_allele(code - 9)],
            GT_CODE_EMPTY => Vec::new(),
            _ => vec![None, None],
        };
    }
    match code {
        // Primary ALT + secondary ALT (`0|1` -> `2|1`, `1|0` -> `1|2`).
        1 => vec![Some(2), Some(1)],
        3 => vec![Some(1), Some(2)],
        // Missing + secondary ALT (`0/.` -> `2/.`, `./0` -> `./2`).
        2 => vec![Some(2), None],
        6 => vec![None, Some(2)],
        // Uncalled primary ALT with a secondary ALT present (`0/2`).
        0 => vec![Some(0), Some(2)],
        // Haploid secondary ALT (`2`).
        9 => vec![Some(2)],
        4..=5 | 7..=8 => vec![class_allele(code / 3), class_allele(code % 3)],
        10..=11 => vec![class_allele(code - 9)],
        GT_CODE_EMPTY => Vec::new(),
        _ => vec![None, None],
    }
}

fn record_alt_depth(record: &CapsuleVariantRecord) -> Option<u32> {
    record.alt_depth.or_else(|| {
        record
            .local_alleles
            .as_ref()
            .and_then(|la| la.lad.get(1).copied())
    })
}

/// Computes the record's `VAF` from `alt_depth` (or `LAD`) over `DP`, scaled to `u16`.
fn record_vaf(record: &CapsuleVariantRecord) -> u16 {
    let (Some(ad), true) = (record_alt_depth(record), record.dp > 0) else {
        return 0;
    };
    let scaled =
        (u64::from(ad.min(record.dp)) * 65_535 + u64::from(record.dp) / 2) / u64::from(record.dp);
    u16::try_from(scaled).unwrap_or(u16::MAX)
}

/// The genotype of the last byte of a packed call.
pub(crate) fn genotype_of_byte(byte: u8) -> Result<GenotypeCall, CoreError> {
    Ok(PackedQuality::from_bytes([0, 0, 0, 0, 0, 0, byte])?.genotype())
}

impl PackedQuality {
    /// Quantizes the quality fields of a lossless record.
    #[must_use]
    pub fn from_record(record: &CapsuleVariantRecord) -> Self {
        let alt = record_alt_index(record);
        let lpl = record
            .local_alleles
            .as_ref()
            .and_then(|la| la.lpl.first().copied())
            .unwrap_or(0);
        let mut missing = record.missing;
        // A depth above `DP` has no fraction that would give it back.
        let depth = record_alt_depth(record).filter(|&ad| ad <= record.dp);
        missing.set(MissingQuality::AD, depth.is_none());
        Self {
            gq_bin: gq_to_bin(record.gq),
            dp: u8::try_from(record.dp).unwrap_or(u8::MAX),
            vaf: record_vaf(record),
            lpl,
            gt_code: encode_gt_code(&record.gt, alt),
            phased: record.gt.phased,
            pass: record_passes(record),
            other_alt: has_secondary_alt(&record.gt, alt),
            missing,
        }
    }

    /// Serializes into [`PACKED_QUALITY_BYTES`] bytes.
    #[must_use]
    pub fn to_bytes(self) -> [u8; PACKED_QUALITY_BYTES] {
        let [v0, v1] = self.vaf.to_le_bytes();
        let [l0, l1] = self.lpl.to_le_bytes();
        let mut gt_byte = self.gt_code & 0x0F;
        if self.phased {
            gt_byte |= GT_FLAG_PHASED;
        }
        if self.pass {
            gt_byte |= GT_FLAG_PASS;
        }
        if self.other_alt {
            gt_byte |= GT_FLAG_OTHER_ALT;
        }
        let q0 = ((self.gq_bin & 0x0F) << 4) | (self.missing.bits() & 0x07);
        [q0, self.dp, v0, v1, l0, l1, gt_byte]
    }

    /// Parses [`PACKED_QUALITY_BYTES`] bytes.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if reserved bits are set or the genotype code is invalid.
    pub fn from_bytes(bytes: [u8; PACKED_QUALITY_BYTES]) -> Result<Self, CoreError> {
        let [q0, dp, v0, v1, l0, l1, gt_byte] = bytes;
        if q0 & 0x08 != 0 || gt_byte & 0x80 != 0 {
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
            phased: gt_byte & GT_FLAG_PHASED != 0,
            pass: gt_byte & GT_FLAG_PASS != 0,
            other_alt: gt_byte & GT_FLAG_OTHER_ALT != 0,
            missing: MissingQuality::from_bits_truncate(q0 & 0x07),
        })
    }

    /// Returns `true` if a distinct secondary non-reference ALT allele is present (`OTHER_ALT`).
    #[must_use]
    pub const fn has_other_alt(self) -> bool {
        self.other_alt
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

    /// Returns the decoded genotype (`ALT == 1`, and `Some(2)` on the companion haplotype when
    /// `other_alt` is set).
    #[must_use]
    pub fn genotype(self) -> GenotypeCall {
        GenotypeCall {
            alleles: decode_gt_code_with_other_alt(self.gt_code, self.other_alt),
            phased: self.phased,
        }
    }
}

/// One Quantized Biobank call: full allele identity plus [`PackedQuality`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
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
    /// Source line and alleles, where they are not the plain ones.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<Box<QuantizedSource>>,
    /// Phase set, if the call has one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phase_set: Option<Box<CallPhaseSet>>,
}

impl QuantizedCall {
    /// Quantizes a lossless record.
    #[must_use]
    pub fn from_record(record: &CapsuleVariantRecord) -> Self {
        let quality = PackedQuality::from_record(record);
        Self {
            allele_uid: record.allele_uid,
            anchor: record.anchor.clone(),
            payload: record.payload.clone(),
            flags: record.flags,
            quality,
            source: QuantizedSource::of(record, quality).map(Box::new),
            phase_set: CallPhaseSet::of(record, quality).map(Box::new),
        }
    }

    /// Returns `true` if the `OTHER_ALT` bit is set (heterozygous multi-allelic call such as `1/2`).
    #[must_use]
    pub const fn has_other_alt(&self) -> bool {
        self.quality.other_alt
    }

    /// Expands into a [`CapsuleVariantRecord`] with representative (lossy) values.
    #[must_use]
    pub fn to_record(&self, partition: PartitionKind) -> CapsuleVariantRecord {
        let q = self.quality;
        let dp = u32::from(q.dp);
        let alt_depth = (u64::from(q.vaf) * u64::from(dp) + 32_767) / 65_535;
        // Only the fraction of the depth is stored, which says nothing without a depth.
        let has_alt_depth = dp > 0 && !q.missing.contains(MissingQuality::AD);
        let source = self.source.as_deref();
        let mut record = CapsuleVariantRecord {
            allele_uid: self.allele_uid,
            anchor: self.anchor.clone(),
            payload: self.payload.clone(),
            flags: self.flags,
            partition,
            gt: source.map_or_else(|| q.genotype(), |s| s.gt.clone()),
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
            alt_depth: has_alt_depth.then(|| u32::try_from(alt_depth).unwrap_or(dp)),
            somatic_vaf: None,
            heteroplasmy: None,
            local_alleles: None,
            source_alt_index: source.map_or(1, |s| s.source_alt_index),
            record_id: None,
            qual: None,
            m5mc: None,
            m5hmc: None,
            ploidy_override: None,
            missing: q.missing - MissingQuality::AD,
            ext_tags: source.map(|s| s.tags.clone()).unwrap_or_default(),
        };
        if let Some(set) = &self.phase_set {
            set.add_to(&mut record.phase, &mut record.ext_tags);
        }
        record
    }
}

#[cfg(test)]
mod tests {
    use super::{
        GT_FLAG_OTHER_ALT, PackedQuality, bin_to_gq, decode_gt_code, decode_gt_code_with_other_alt,
        encode_gt_code, gq_to_bin, has_secondary_alt,
    };
    use warptile_core::{GenotypeCall, MissingQuality};

    #[test]
    fn gq_bins_preserve_band_thresholds() {
        assert_eq!(bin_to_gq(gq_to_bin(20)), 20);
        assert_eq!(bin_to_gq(gq_to_bin(30)), 30);
        assert_eq!(bin_to_gq(gq_to_bin(29)), 25);
        assert_eq!(bin_to_gq(gq_to_bin(255)), 99);
    }

    #[test]
    fn genotype_codes_and_other_alt_round_trip() {
        let gt = GenotypeCall::diploid(Some(1), Some(0), true);
        assert_eq!(decode_gt_code(encode_gt_code(&gt, 1)), gt.alleles);
        assert!(!has_secondary_alt(&gt, 1));

        let hap = GenotypeCall::haploid(Some(1));
        assert_eq!(decode_gt_code(encode_gt_code(&hap, 1)), hap.alleles);

        // Heterozygous multi-allelic `1/2` preserves secondary ALT (`Some(2)`) via OTHER_ALT.
        let biallelic_het = GenotypeCall::diploid(Some(1), Some(2), true);
        assert!(has_secondary_alt(&biallelic_het, 1));
        let code = encode_gt_code(&biallelic_het, 1);
        assert_eq!(
            decode_gt_code_with_other_alt(code, true),
            vec![Some(1), Some(2)]
        );
        let pq = PackedQuality {
            gq_bin: 10,
            dp: 30,
            vaf: 32_768,
            lpl: 99,
            gt_code: code,
            phased: true,
            pass: true,
            other_alt: true,
            missing: MissingQuality::empty(),
        };
        let wire = pq.to_bytes();
        assert_ne!(wire[6] & GT_FLAG_OTHER_ALT, 0);
        assert_eq!(PackedQuality::from_bytes(wire).ok(), Some(pq));
        assert_eq!(pq.genotype(), biallelic_het);
    }
}
