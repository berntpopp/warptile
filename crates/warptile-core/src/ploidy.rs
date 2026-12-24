//! Sex-chromosome `PAR`/`non-PAR` ploidy rules, heteroplasmy, and 4-band callability.

use serde::{Deserialize, Serialize};

/// Sex-chromosome karyotype used to compute expected locus ploidy.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum SexKaryotype {
    /// Typical female (`46,XX`).
    XX,
    /// Typical male (`46,XY`).
    XY,
    /// Turner syndrome (`45,X`).
    XO,
    /// Klinefelter syndrome (`47,XXY`).
    XXY,
    /// `47,XYY`.
    XYY,
    /// Unassigned or withheld karyotype (defaults to conservative diploid autosome/PAR).
    Unknown,
}

/// Ploidy classification of a contig.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ContigPloidyKind {
    /// Standard autosomal chromosome (expected ploidy `2`).
    Autosome,
    /// X chromosome with `PAR` and `non-PAR` regions.
    ChrX,
    /// Y chromosome with `PAR` and `non-PAR` regions.
    ChrY,
    /// Mitochondrial contig (effective haploid marker, heteroplasmy tracked separately).
    Mitochondrial,
}

/// Pseudoautosomal regions (`[start_0based, end_0based_excl)`) on `chrX` and `chrY`.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ParIntervals {
    /// Pseudoautosomal intervals on `chrX`.
    pub x_par: Vec<(u32, u32)>,
    /// Pseudoautosomal intervals on `chrY`.
    pub y_par: Vec<(u32, u32)>,
}

impl ParIntervals {
    /// Returns `GRCh38` `PAR1` and `PAR2` coordinates for `chrX` and `chrY`.
    #[must_use]
    pub fn grch38() -> Self {
        Self {
            x_par: vec![(10_000, 2_781_479), (155_701_382, 156_030_895)],
            y_par: vec![(10_000, 2_781_479), (56_887_902, 57_217_415)],
        }
    }

    /// Returns `GRCh37`/`hg19` `PAR1` and `PAR2` coordinates (0-based half-open).
    #[must_use]
    pub fn grch37() -> Self {
        Self {
            x_par: vec![(60_000, 2_699_520), (154_931_043, 155_260_560)],
            y_par: vec![(10_000, 2_649_520), (59_034_049, 59_363_566)],
        }
    }

    /// Returns `T2T-CHM13v2.0` `PAR1` and `PAR2` coordinates (0-based half-open).
    #[must_use]
    pub fn t2t_chm13v2() -> Self {
        Self {
            x_par: vec![(0, 2_394_410), (153_925_834, 154_259_566)],
            y_par: vec![(0, 2_458_320), (62_122_808, 62_460_029)],
        }
    }

    /// Returns `true` if `pos_0based` falls within `x_par`.
    #[must_use]
    pub fn is_x_par(&self, pos_0based: u32) -> bool {
        self.x_par
            .iter()
            .any(|&(s, e)| pos_0based >= s && pos_0based < e)
    }

    /// Returns `true` if `pos_0based` falls within `y_par`.
    #[must_use]
    pub fn is_y_par(&self, pos_0based: u32) -> bool {
        self.y_par
            .iter()
            .any(|&(s, e)| pos_0based >= s && pos_0based < e)
    }
}

/// Computes expected allele copy count (`0`, `1`, or `2`) for a subject at a locus.
#[must_use]
pub fn expected_ploidy(
    karyotype: SexKaryotype,
    kind: ContigPloidyKind,
    pos_0based: u32,
    par: &ParIntervals,
) -> u8 {
    match kind {
        ContigPloidyKind::Autosome => 2,
        ContigPloidyKind::Mitochondrial => 1,
        ContigPloidyKind::ChrX => {
            if par.is_x_par(pos_0based) {
                match karyotype {
                    SexKaryotype::XO => 1,
                    SexKaryotype::XX
                    | SexKaryotype::XY
                    | SexKaryotype::XXY
                    | SexKaryotype::XYY
                    | SexKaryotype::Unknown => 2,
                }
            } else {
                match karyotype {
                    SexKaryotype::XX | SexKaryotype::XXY | SexKaryotype::Unknown => 2,
                    SexKaryotype::XY | SexKaryotype::XO | SexKaryotype::XYY => 1,
                }
            }
        }
        ContigPloidyKind::ChrY => {
            if par.is_y_par(pos_0based) {
                // PAR regions are normally harmonized on chrX; non-XX subjects carry PAR on Y only
                // if explicitly represented. Return 0 for XX/XO, 1 for XY/XXY, 2 for XYY.
                match karyotype {
                    SexKaryotype::XX | SexKaryotype::XO | SexKaryotype::Unknown => 0,
                    SexKaryotype::XY | SexKaryotype::XXY => 1,
                    SexKaryotype::XYY => 2,
                }
            } else {
                match karyotype {
                    SexKaryotype::XX | SexKaryotype::XO | SexKaryotype::Unknown => 0,
                    SexKaryotype::XY | SexKaryotype::XXY => 1,
                    SexKaryotype::XYY => 2,
                }
            }
        }
    }
}

/// Explicit per-subject/per-locus ploidy override (CNV deletions/duplications or haploid `Flagger`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum PloidyException {
    /// Homozygous deletion / zero callable copies (`+0`).
    ZeroCopy = 0,
    /// Hemizygous or haploid assembly callable interval (`+1`).
    Haploid = 1,
    /// Diploid override (`+2`).
    Diploid = 2,
}

impl PloidyException {
    /// Returns the numeric allele copy count (`0`, `1`, or `2`).
    #[must_use]
    pub const fn copy_count(self) -> u8 {
        self as u8
    }
}

/// 1-byte log-scaled mitochondrial heteroplasmy fraction (`chrM`, `[0.01%, 100%]`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct LogHeteroplasmy(pub u8);

impl LogHeteroplasmy {
    /// Encodes a heteroplasmy fraction in `[0.0, 1.0]` (`0` = absent).
    #[must_use]
    pub fn from_fraction(fraction: f64) -> Self {
        if !fraction.is_finite() || fraction <= 0.0 {
            return Self(0);
        }
        let clamped = fraction.clamp(0.0001, 1.0);
        let norm = (clamped.log10() + 4.0) / 4.0;
        let scaled = (norm * 254.0).round() + 1.0;
        let bounded = scaled.clamp(1.0, 255.0);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let byte = bounded as u8;
        Self(byte)
    }

    /// Decodes the representative heteroplasmy fraction in `[0.0, 1.0]`.
    #[must_use]
    pub fn to_fraction(self) -> f64 {
        if self.0 == 0 {
            return 0.0;
        }
        let norm = f64::from(self.0.saturating_sub(1)) / 254.0;
        10_f64.powf(norm.mul_add(4.0, -4.0))
    }
}

/// 4-band reblocked `<*>` reference-interval callability quality tier (2 bits/band).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum CallabilityBand {
    /// Uncallable / no-call (`GQ == 0` or `DP < min_dp`).
    Band0Uncallable = 0,
    /// Low confidence (`1 <= GQ < 20`).
    Band1Low = 1,
    /// Medium confidence (`20 <= GQ < 30`).
    Band2Medium = 2,
    /// High-confidence reference pass (`GQ >= 30` and `DP >= min_dp`).
    Band3HighPass = 3,
}

impl CallabilityBand {
    /// Classifies `(gq, dp)` into one of four reblocked callability bands.
    #[must_use]
    pub const fn from_gq_dp(gq: u8, dp: u32, min_dp: u32) -> Self {
        if dp < min_dp || gq == 0 {
            Self::Band0Uncallable
        } else if gq < 20 {
            Self::Band1Low
        } else if gq < 30 {
            Self::Band2Medium
        } else {
            Self::Band3HighPass
        }
    }

    /// Classifies an explicitly **called** genotype, keeping missing quality distinct from zero.
    ///
    /// A called genotype is never [`Self::Band0Uncallable`]: missing `GQ` is full confidence in the
    /// caller, while a reported `GQ == 0` or `DP < min_dp` is [`Self::Band1Low`].
    #[must_use]
    pub const fn from_call(gq: Option<u8>, dp: Option<u32>, min_dp: u32) -> Self {
        if let Some(depth) = dp
            && depth < min_dp
        {
            return Self::Band1Low;
        }
        match gq {
            None => Self::Band3HighPass,
            Some(q) if q < 20 => Self::Band1Low,
            Some(q) if q < 30 => Self::Band2Medium,
            Some(_) => Self::Band3HighPass,
        }
    }

    /// Returns `true` if this band qualifies as `SampleRefPass` under `min_band`.
    #[must_use]
    pub const fn meets(self, min_band: Self) -> bool {
        (self as u8) >= (min_band as u8)
    }

    /// Converts a 2-bit discriminant (`0..=3`) back to a [`CallabilityBand`].
    #[must_use]
    pub const fn from_bits(bits: u8) -> Self {
        match bits & 0x03 {
            1 => Self::Band1Low,
            2 => Self::Band2Medium,
            3 => Self::Band3HighPass,
            _ => Self::Band0Uncallable,
        }
    }
}
