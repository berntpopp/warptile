//! Sex-chromosome `PAR`/`non-PAR` ploidy rules, heteroplasmy, and 4-band callability.

use serde::{Deserialize, Serialize};

use crate::ContigId;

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

/// Spellings of the human assemblies that have several common names, the canonical one first.
const ASSEMBLY_NAMES: [&[&str]; 2] = [
    &["GRCh38", "grch38", "hg38"],
    &["GRCh37", "grch37", "hg19", "b37"],
];

/// Lengths of `chr1` to `chr22`, `chrX`, `chrY` and `chrM`.
const GRCH38_LENGTHS: &[u32] = &[
    248_956_422,
    242_193_529,
    198_295_559,
    190_214_555,
    181_538_259,
    170_805_979,
    159_345_973,
    145_138_636,
    138_394_717,
    133_797_422,
    135_086_622,
    133_275_309,
    114_364_328,
    107_043_718,
    101_991_189,
    90_338_345,
    83_257_441,
    80_373_285,
    58_617_616,
    64_444_167,
    46_709_983,
    50_818_468,
    156_040_895,
    57_227_415,
    16_569,
];

/// Without `chrM`, which differs between `hg19` and `b37`.
const GRCH37_LENGTHS: &[u32] = &[
    249_250_621,
    243_199_373,
    198_022_430,
    191_154_276,
    180_915_260,
    171_115_067,
    159_138_663,
    146_364_022,
    141_213_431,
    135_534_747,
    135_006_516,
    133_851_895,
    115_169_878,
    107_349_540,
    102_531_392,
    90_354_753,
    81_195_210,
    78_077_248,
    59_128_983,
    63_025_520,
    48_129_895,
    51_304_566,
    155_270_560,
    59_373_566,
];

const CHM13_LENGTHS: &[u32] = &[
    248_387_328,
    242_696_752,
    201_105_948,
    193_574_945,
    182_045_439,
    172_126_628,
    160_567_428,
    146_259_331,
    150_617_247,
    134_758_134,
    135_127_769,
    133_324_548,
    113_566_686,
    101_161_492,
    99_753_195,
    96_330_374,
    84_276_897,
    80_542_538,
    61_707_364,
    66_210_255,
    45_090_682,
    51_324_926,
    154_259_566,
    62_460_029,
    16_569,
];

/// All spellings of the assembly `descriptor`, the canonical one first. Empty unless it is the plain
/// name of an assembly with several names; case does not matter.
#[must_use]
pub fn assembly_names(descriptor: &str) -> &'static [&'static str] {
    let is_known = |names: &&&[&str]| names.iter().any(|n| n.eq_ignore_ascii_case(descriptor));
    ASSEMBLY_NAMES.iter().find(is_known).copied().unwrap_or(&[])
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

    /// Regions of the human assembly that `descriptor` names, such as `GRCh38.p14`, `hg19` or
    /// `T2T-CHM13v2.0`. `None` for any other coordinate system.
    #[must_use]
    pub fn of_assembly(descriptor: &str) -> Option<Self> {
        let name = descriptor.to_ascii_lowercase();
        let is_one_of = |names: &[&str]| {
            names.iter().any(|known| {
                // `hg19` does not name `hg190`.
                name.strip_prefix(known)
                    .is_some_and(|rest| !rest.starts_with(|c: char| c.is_ascii_digit()))
            })
        };
        if is_one_of(&["grch38", "hg38", "hs38"]) {
            Some(Self::grch38())
        } else if is_one_of(&["grch37", "hg19", "hs37", "b37"]) {
            Some(Self::grch37())
        } else if is_one_of(&["t2t-chm13", "chm13", "hs1"]) {
            Some(Self::t2t_chm13v2())
        } else {
            None
        }
    }

    /// Length of a chromosome (`1..=25`) in the assembly with these regions, if it is a known one.
    #[must_use]
    pub fn contig_length(&self, contig: ContigId) -> Option<u32> {
        let lengths = if *self == Self::grch38() {
            GRCH38_LENGTHS
        } else if *self == Self::grch37() {
            GRCH37_LENGTHS
        } else if *self == Self::t2t_chm13v2() {
            CHM13_LENGTHS
        } else {
            return None;
        };
        let index = usize::from(contig.0).checked_sub(1)?;
        lengths.get(index).copied()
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
            // `PAR` positions on `chrY` are normally hard-masked and called on `chrX`, so the copy
            // count is the same inside and outside `PAR`. An unknown karyotype cannot be shown to
            // lack a `chrY`, so a call there counts as one copy instead of vanishing.
            match karyotype {
                SexKaryotype::XX | SexKaryotype::XO => 0,
                SexKaryotype::XY | SexKaryotype::XXY | SexKaryotype::Unknown => 1,
                SexKaryotype::XYY => 2,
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
    /// Not called (`./.` or no evidence at the position).
    Band0Uncallable = 0,
    /// Called with low confidence (`GQ < 20`, including `GQ == 0`, or `DP < min_dp`).
    Band1Low = 1,
    /// Medium confidence (`20 <= GQ < 30`).
    Band2Medium = 2,
    /// Called with `GQ >= 30` or without a reported `GQ`.
    Band3HighPass = 3,
}

impl CallabilityBand {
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
            Some(q) if q < 20 => Self::Band1Low,
            Some(q) if q < 30 => Self::Band2Medium,
            None | Some(_) => Self::Band3HighPass,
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
