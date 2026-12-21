//! `noodles` `VCF`/`BCF` field parsing and formatting helpers for `GT`, `PS`/`PSL`/`PSO`,
//! `LAA`/`LAD`/`LPL`, `M5mC`/`M5hmC`, heteroplasmy, and `ext_tags`.

use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
use noodles::vcf::variant::record_buf::info::field::value::Array as InfoArray;
use noodles::vcf::variant::record_buf::samples::Sample;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::samples::sample::value::Array as SampleArray;
use noodles::vcf::variant::record_buf::samples::sample::value::Genotype as NoodlesGenotype;
use noodles::vcf::variant::record_buf::samples::sample::value::genotype::Allele as NoodlesAllele;
use warptile_core::{CoreError, ExtTagValue, GenotypeCall, LocalAlleleProjection, PhaseInfo};

/// Prefix used in `ext_tags` to preserve `INFO` tags distinctly from `FORMAT` tags.
pub const INFO_EXT_PREFIX: &str = "INFO:";
/// Prefix used in `ext_tags` to preserve `FORMAT` tags distinctly from `INFO` tags.
pub const FORMAT_EXT_PREFIX: &str = "FORMAT:";

/// Standard `INFO` keys handled directly by Warptile core record fields.
pub const STANDARD_INFO_KEYS: &[&str] = &[
    "END", "DP", "SOMATIC", "M5mC", "M5MC", "M5hmC", "M5HMC", "SVLEN", "AF",
];

/// Standard `FORMAT` keys handled directly by Warptile core record fields.
pub const STANDARD_FORMAT_KEYS: &[&str] = &[
    "GT", "GQ", "DP", "MIN_DP", "AD", "PL", "LAA", "LAD", "LPL", "PS", "PSL", "PSO", "LEN", "M5mC",
    "M5MC", "M5hmC", "M5HMC", "VAF", "AF", "HF", "SOMATIC",
];

/// Parsed per-sample `FORMAT` fields from a single `VCF`/`BCF` record.
#[derive(Debug, Clone)]
pub struct ParsedSampleFields {
    /// Genotype call.
    pub gt: GenotypeCall,
    /// Extended `VCFv4.5` phasing metadata.
    pub phase: PhaseInfo,
    /// Genotype quality (`0..=255`).
    pub gq: u8,
    /// Read depth (`DP`).
    pub dp: u32,
    /// Minimum read depth (`MIN_DP`) for `GVCF` reference blocks.
    pub min_dp: Option<u32>,
    /// `VCFv4.5` reference block length (`FORMAT/LEN`).
    pub ref_block_len: Option<u32>,
    /// Global allelic depths (`AD`).
    pub ad: Vec<u32>,
    /// Global genotype likelihoods (`PL`).
    pub pl: Vec<u16>,
    /// Pre-projected `VCFv4.5` `LAA`.
    pub laa: Vec<u16>,
    /// Pre-projected `VCFv4.5` `LAD`.
    pub lad: Vec<u32>,
    /// Pre-projected `VCFv4.5` `LPL`.
    pub lpl: Vec<u16>,
    /// Whether the record explicitly carried `LAA`/`LAD`/`LPL`.
    pub has_local_fields: bool,
    /// Optional `M5mC` methylation byte.
    pub m5mc: Option<u8>,
    /// Optional `M5hmC` hydroxymethylation byte.
    pub m5hmc: Option<u8>,
    /// Explicit fractional `VAF`/`AF` when provided in `FORMAT`.
    pub vaf: Option<f64>,
    /// Explicit mitochondrial heteroplasmy fraction (`HF`/`AF`/`VAF`).
    pub heteroplasmy: Option<f64>,
    /// Whether `FORMAT/SOMATIC` flagged this sample call as somatic.
    pub somatic_flag: bool,
    /// Unknown vendor `FORMAT` tags captured as `FORMAT:<KEY>`.
    pub ext_tags: Vec<(String, ExtTagValue)>,
}

impl Default for ParsedSampleFields {
    fn default() -> Self {
        Self {
            gt: GenotypeCall {
                alleles: Vec::new(),
                phased: false,
            },
            phase: PhaseInfo::default(),
            gq: 0,
            dp: 0,
            min_dp: None,
            ref_block_len: None,
            ad: Vec::new(),
            pl: Vec::new(),
            laa: Vec::new(),
            lad: Vec::new(),
            lpl: Vec::new(),
            has_local_fields: false,
            m5mc: None,
            m5hmc: None,
            vaf: None,
            heteroplasmy: None,
            somatic_flag: false,
            ext_tags: Vec::new(),
        }
    }
}

impl ParsedSampleFields {
    /// Parses all recognized and vendor `FORMAT` fields from a `noodles` sample view.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if a genotype string or allele index is malformed.
    pub fn parse(sample: &Sample<'_>) -> Result<Self, CoreError> {
        let mut out = Self::default();
        for (key, opt_val) in sample.keys().as_ref().iter().zip(sample.values().iter()) {
            let Some(val) = opt_val.as_ref() else {
                continue;
            };
            out.apply_field(key.as_str(), val)?;
        }
        if out.gt.alleles.is_empty() {
            out.gt = GenotypeCall::diploid(None, None, false);
        }
        out.phase.phased =
            out.gt.phased || out.phase.phase_set.is_some() || !out.phase.psl.is_empty();
        Ok(out)
    }

    /// Resolves the `VCFv4.5` [`LocalAlleleProjection`] and per-allele `AD` for `alt_index_1based`.
    ///
    /// # Errors
    /// Propagates [`LocalAlleleProjection::derive_from_global`] validation errors.
    pub fn resolve_local_projection(
        &self,
        alt_index_1based: u16,
    ) -> Result<(Option<LocalAlleleProjection>, Option<u32>), CoreError> {
        if self.has_local_fields {
            let proj = LocalAlleleProjection {
                laa: self.laa.clone(),
                lad: self.lad.clone(),
                lpl: self.lpl.clone(),
                residual_pl: Vec::new(),
            };
            let alt_depth = proj
                .laa
                .iter()
                .position(|&idx| idx == alt_index_1based)
                .and_then(|pos| proj.lad.get(pos.saturating_add(1)).copied());
            return Ok((Some(proj), alt_depth));
        }
        if !self.ad.is_empty() || !self.pl.is_empty() {
            let proj = LocalAlleleProjection::derive_from_global(&self.gt, &self.ad, &self.pl)?;
            let alt_depth = self.ad.get(usize::from(alt_index_1based)).copied();
            return Ok((Some(proj), alt_depth));
        }
        Ok((None, None))
    }

    fn apply_field(&mut self, key: &str, val: &SampleValue) -> Result<(), CoreError> {
        match key {
            "GT" => self.gt = parse_gt_value(val)?,
            "GQ" => {
                if let Some(v) = sample_val_u32(val) {
                    self.gq = u8::try_from(v.min(u32::from(u8::MAX))).unwrap_or(u8::MAX);
                }
            }
            "DP" => {
                if let Some(v) = sample_val_u32(val) {
                    self.dp = v;
                }
            }
            "MIN_DP" => self.min_dp = sample_val_u32(val),
            "LEN" => self.ref_block_len = sample_val_u32(val),
            "AD" => self.ad = sample_val_u32_vec(val),
            "PL" => self.pl = sample_val_u16_vec(val),
            "LAA" => {
                self.laa = sample_val_u16_vec(val);
                self.has_local_fields = true;
            }
            "LAD" => {
                self.lad = sample_val_u32_vec(val);
                self.has_local_fields = true;
            }
            "LPL" => {
                self.lpl = sample_val_u16_vec(val);
                self.has_local_fields = true;
            }
            "PS" => self.phase.phase_set = sample_val_u32(val),
            "PSL" => self.phase.psl = sample_val_u32_vec(val),
            "PSO" => self.phase.pso = sample_val_u32_vec(val),
            "M5mC" | "M5MC" => self.m5mc = sample_val_mod_u8(val),
            "M5hmC" | "M5HMC" => self.m5hmc = sample_val_mod_u8(val),
            "VAF" | "AF" => self.vaf = sample_val_f64(val),
            "HF" => self.heteroplasmy = sample_val_f64(val),
            "SOMATIC" => {
                self.somatic_flag = sample_val_u32(val).is_none_or(|v| v != 0);
            }
            _ => {
                if let Some(ext) = sample_val_to_ext(val) {
                    self.ext_tags
                        .push((format!("{FORMAT_EXT_PREFIX}{key}"), ext));
                }
            }
        }
        Ok(())
    }
}

/// Parses a `noodles` `GT` sample value into a [`GenotypeCall`].
///
/// # Errors
/// Returns [`CoreError::Codec`] if the genotype cannot be parsed or an allele index exceeds `u16`.
pub fn parse_gt_value(val: &SampleValue) -> Result<GenotypeCall, CoreError> {
    match val {
        SampleValue::Genotype(gt) => noodles_gt_to_call(gt),
        SampleValue::String(text) => {
            let parsed: NoodlesGenotype = text
                .parse()
                .map_err(|e| CoreError::Codec(format!("invalid GT {text:?}: {e}")))?;
            noodles_gt_to_call(&parsed)
        }
        other => Err(CoreError::Codec(format!(
            "unexpected GT sample value: {other:?}"
        ))),
    }
}

fn noodles_gt_to_call(gt: &NoodlesGenotype) -> Result<GenotypeCall, CoreError> {
    let slice = gt.as_ref();
    let mut alleles = Vec::with_capacity(slice.len());
    for allele in slice {
        let mapped = match allele.position() {
            Some(pos) => Some(u16::try_from(pos).map_err(|_| CoreError::IntegerOverflow {
                context: "VCF GT allele index (u16)",
            })?),
            None => None,
        };
        alleles.push(mapped);
    }
    let phased = slice.len() >= 2 && slice.iter().skip(1).any(|a| a.phasing() == Phasing::Phased);
    Ok(GenotypeCall { alleles, phased })
}

/// Formats a [`GenotypeCall`] into a `noodles` [`NoodlesGenotype`].
#[must_use]
pub fn call_to_noodles_gt(gt: &GenotypeCall) -> NoodlesGenotype {
    let phasing = if gt.phased {
        Phasing::Phased
    } else {
        Phasing::Unphased
    };
    gt.alleles
        .iter()
        .enumerate()
        .map(|(idx, &opt)| {
            let p = if idx == 0 && gt.alleles.len() == 1 {
                Phasing::Phased
            } else {
                phasing
            };
            NoodlesAllele::new(opt.map(usize::from), p)
        })
        .collect()
}

/// Formats a [`GenotypeCall`] as a standard `VCF` genotype string (e.g., `"0/1"`, `"0|1"`).
#[must_use]
pub fn format_gt_string(gt: &GenotypeCall) -> String {
    if gt.alleles.is_empty() {
        return ".".to_owned();
    }
    let sep = if gt.phased { "|" } else { "/" };
    gt.alleles
        .iter()
        .map(|opt| opt.map_or_else(|| ".".to_owned(), |a| a.to_string()))
        .collect::<Vec<_>>()
        .join(sep)
}

/// Converts a `noodles` `INFO` field value to an [`ExtTagValue`].
#[must_use]
pub fn info_val_to_ext(val: &InfoValue) -> ExtTagValue {
    match val {
        InfoValue::Integer(n) => ExtTagValue::Int(i64::from(*n)),
        InfoValue::Float(f) => ExtTagValue::Float(f64::from(*f)),
        InfoValue::Flag => ExtTagValue::Flag,
        InfoValue::Character(c) => ExtTagValue::Str(c.to_string()),
        InfoValue::String(s) => ExtTagValue::Str(s.clone()),
        InfoValue::Array(arr) => match arr {
            InfoArray::Integer(xs) => {
                ExtTagValue::IntVec(xs.iter().flatten().map(|&n| i64::from(n)).collect())
            }
            InfoArray::Float(xs) => ExtTagValue::FloatVec(xs.iter().flatten().copied().collect()),
            InfoArray::Character(xs) => {
                let joined: Vec<String> = xs.iter().flatten().map(char::to_string).collect();
                ExtTagValue::Str(joined.join(","))
            }
            InfoArray::String(xs) => {
                let joined: Vec<&str> = xs.iter().flatten().map(String::as_str).collect();
                ExtTagValue::Str(joined.join(","))
            }
        },
    }
}

/// Converts an [`ExtTagValue`] back to a `noodles` `INFO` field value.
#[must_use]
pub fn ext_to_info_val(val: &ExtTagValue) -> InfoValue {
    match val {
        ExtTagValue::Int(n) => {
            InfoValue::Integer(i32::try_from(*n).unwrap_or_else(|_| clamp_i64_to_i32(*n)))
        }
        ExtTagValue::Float(f) => InfoValue::Float(f64_to_f32(*f)),
        ExtTagValue::Str(s) => InfoValue::String(s.clone()),
        ExtTagValue::Flag => InfoValue::Flag,
        ExtTagValue::IntVec(xs) => InfoValue::Array(InfoArray::Integer(
            xs.iter()
                .map(|&n| Some(i32::try_from(n).unwrap_or_else(|_| clamp_i64_to_i32(n))))
                .collect(),
        )),
        ExtTagValue::FloatVec(xs) => {
            InfoValue::Array(InfoArray::Float(xs.iter().copied().map(Some).collect()))
        }
    }
}

/// Converts a `noodles` `FORMAT` sample value to an [`ExtTagValue`].
#[must_use]
pub fn sample_val_to_ext(val: &SampleValue) -> Option<ExtTagValue> {
    Some(match val {
        SampleValue::Integer(n) => ExtTagValue::Int(i64::from(*n)),
        SampleValue::Float(f) => ExtTagValue::Float(f64::from(*f)),
        SampleValue::Character(c) => ExtTagValue::Str(c.to_string()),
        SampleValue::String(s) => ExtTagValue::Str(s.clone()),
        SampleValue::Genotype(_) => return None,
        SampleValue::Array(arr) => match arr {
            SampleArray::Integer(xs) => {
                ExtTagValue::IntVec(xs.iter().flatten().map(|&n| i64::from(n)).collect())
            }
            SampleArray::Float(xs) => ExtTagValue::FloatVec(xs.iter().flatten().copied().collect()),
            SampleArray::Character(xs) => {
                let joined: Vec<String> = xs.iter().flatten().map(char::to_string).collect();
                ExtTagValue::Str(joined.join(","))
            }
            SampleArray::String(xs) => {
                let joined: Vec<&str> = xs.iter().flatten().map(String::as_str).collect();
                ExtTagValue::Str(joined.join(","))
            }
        },
    })
}

/// Converts an [`ExtTagValue`] back to a `noodles` `FORMAT` sample value.
#[must_use]
pub fn ext_to_sample_val(val: &ExtTagValue) -> SampleValue {
    match val {
        ExtTagValue::Int(n) => {
            SampleValue::Integer(i32::try_from(*n).unwrap_or_else(|_| clamp_i64_to_i32(*n)))
        }
        ExtTagValue::Float(f) => SampleValue::Float(f64_to_f32(*f)),
        ExtTagValue::Str(s) => SampleValue::String(s.clone()),
        ExtTagValue::Flag => SampleValue::Integer(1),
        ExtTagValue::IntVec(xs) => SampleValue::Array(SampleArray::Integer(
            xs.iter()
                .map(|&n| Some(i32::try_from(n).unwrap_or_else(|_| clamp_i64_to_i32(n))))
                .collect(),
        )),
        ExtTagValue::FloatVec(xs) => {
            SampleValue::Array(SampleArray::Float(xs.iter().copied().map(Some).collect()))
        }
    }
}

/// Extracts an integer `INFO` value as `u32` (ignoring negative values).
#[must_use]
pub fn info_val_u32(val: &InfoValue) -> Option<u32> {
    match val {
        InfoValue::Integer(n) => u32::try_from(*n).ok(),
        InfoValue::Array(InfoArray::Integer(xs)) => xs
            .first()
            .and_then(|o| o.and_then(|n| u32::try_from(n).ok())),
        _ => None,
    }
}

/// Extracts an integer `INFO` value as `i32`.
#[must_use]
pub fn info_val_i32(val: &InfoValue) -> Option<i32> {
    match val {
        InfoValue::Integer(n) => Some(*n),
        InfoValue::Array(InfoArray::Integer(xs)) => xs.first().copied().flatten(),
        _ => None,
    }
}

/// Extracts a floating-point `INFO` value as `f64`.
#[must_use]
pub fn info_val_f64(val: &InfoValue) -> Option<f64> {
    match val {
        InfoValue::Float(f) => Some(f64::from(*f)),
        InfoValue::Array(InfoArray::Float(xs)) => xs.first().copied().flatten().map(f64::from),
        _ => None,
    }
}

/// Extracts a `VCFv4.5` methylation modification score (`0..=255`) from an `INFO` value.
#[must_use]
pub fn info_val_mod_u8(val: &InfoValue) -> Option<u8> {
    match val {
        InfoValue::Integer(n) => u8::try_from((*n).clamp(0, 255)).ok(),
        InfoValue::Float(f) => Some(fraction_to_u8(f64::from(*f))),
        InfoValue::Array(InfoArray::Integer(xs)) => xs
            .first()
            .copied()
            .flatten()
            .and_then(|n| u8::try_from(n.clamp(0, 255)).ok()),
        InfoValue::Array(InfoArray::Float(xs)) => xs
            .first()
            .copied()
            .flatten()
            .map(|f| fraction_to_u8(f64::from(f))),
        _ => None,
    }
}

/// Extracts a `u32` from a `FORMAT` sample value (including integer strings like `PS`).
#[must_use]
pub fn sample_val_u32(val: &SampleValue) -> Option<u32> {
    match val {
        SampleValue::Integer(n) => u32::try_from(*n).ok(),
        SampleValue::String(s) => s.parse::<u32>().ok(),
        SampleValue::Array(SampleArray::Integer(xs)) => xs
            .first()
            .and_then(|o| o.and_then(|n| u32::try_from(n).ok())),
        _ => None,
    }
}

/// Extracts a `Vec<u32>` from a `FORMAT` sample integer, string, or array value (e.g., `PSL`/`PSO`).
#[must_use]
pub fn sample_val_u32_vec(val: &SampleValue) -> Vec<u32> {
    match val {
        SampleValue::Integer(n) => u32::try_from(*n).into_iter().collect(),
        SampleValue::String(s) => s.parse::<u32>().into_iter().collect(),
        SampleValue::Array(SampleArray::Integer(xs)) => xs
            .iter()
            .map(|opt| opt.and_then(|n| u32::try_from(n).ok()).unwrap_or(0))
            .collect(),
        SampleValue::Array(SampleArray::String(xs)) => xs
            .iter()
            .filter_map(|opt| opt.as_deref().and_then(|s| s.parse::<u32>().ok()))
            .collect(),
        _ => Vec::new(),
    }
}

/// Extracts a `Vec<u16>` from a `FORMAT` sample integer or integer-array value.
#[must_use]
pub fn sample_val_u16_vec(val: &SampleValue) -> Vec<u16> {
    match val {
        SampleValue::Integer(n) => u16::try_from((*n).clamp(0, i32::from(u16::MAX)))
            .into_iter()
            .collect(),
        SampleValue::Array(SampleArray::Integer(xs)) => xs
            .iter()
            .map(|opt| {
                opt.and_then(|n| u16::try_from(n.clamp(0, i32::from(u16::MAX))).ok())
                    .unwrap_or(0)
            })
            .collect(),
        _ => Vec::new(),
    }
}

/// Extracts a `f64` from a `FORMAT` sample float or float-array value.
#[must_use]
pub fn sample_val_f64(val: &SampleValue) -> Option<f64> {
    match val {
        SampleValue::Float(f) => Some(f64::from(*f)),
        SampleValue::Array(SampleArray::Float(xs)) => xs.first().copied().flatten().map(f64::from),
        SampleValue::String(s) => s.parse::<f64>().ok(),
        _ => None,
    }
}

/// Extracts a `VCFv4.5` methylation modification byte (`0..=255`) from a `FORMAT` value.
#[must_use]
pub fn sample_val_mod_u8(val: &SampleValue) -> Option<u8> {
    match val {
        SampleValue::Integer(n) => u8::try_from((*n).clamp(0, 255)).ok(),
        SampleValue::Float(f) => Some(fraction_to_u8(f64::from(*f))),
        SampleValue::Array(SampleArray::Integer(xs)) => xs
            .first()
            .copied()
            .flatten()
            .and_then(|n| u8::try_from(n.clamp(0, 255)).ok()),
        SampleValue::Array(SampleArray::Float(xs)) => xs
            .first()
            .copied()
            .flatten()
            .map(|f| fraction_to_u8(f64::from(f))),
        _ => None,
    }
}

/// Converts a `[0.0, 1.0]` probability or `[0.0, 255.0]` score to `u8` without truncating casts.
#[must_use]
pub fn fraction_to_u8(val: f64) -> u8 {
    if !val.is_finite() || val <= 0.0 {
        return 0;
    }
    let scaled = if val <= 1.0 {
        (val * 255.0).round()
    } else {
        val.clamp(0.0, 255.0).round()
    };
    format!("{scaled:.0}").parse::<u8>().unwrap_or(u8::MAX)
}

/// Converts `f64` to `f32` via decimal round-trip without truncating `as` casts.
#[must_use]
pub fn f64_to_f32(val: f64) -> f32 {
    if !val.is_finite() {
        return 0.0;
    }
    format!("{val}").parse::<f32>().unwrap_or(0.0)
}

const fn clamp_i64_to_i32(n: i64) -> i32 {
    if n < 0 { i32::MIN } else { i32::MAX }
}
