//! Low-level `noodles` `INFO`/`FORMAT` value conversion helpers (`ExtTagValue`, numeric scalar
//! & array extractors, `SVCLAIM`, and truncation-free float conversions).

use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
use noodles::vcf::variant::record_buf::info::field::value::Array as InfoArray;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::samples::sample::value::Array as SampleArray;
use warptile_core::{ExtTagValue, SvClaim};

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

/// Extracts a string `INFO` value (first element if array).
#[must_use]
pub fn info_val_str(val: &InfoValue) -> Option<String> {
    match val {
        InfoValue::String(s) => Some(s.clone()),
        InfoValue::Character(c) => Some(c.to_string()),
        InfoValue::Array(InfoArray::String(xs)) => xs.first().cloned().flatten(),
        InfoValue::Array(InfoArray::Character(xs)) => {
            xs.first().copied().flatten().map(|c| c.to_string())
        }
        _ => None,
    }
}

/// Parses a `VCFv4.5` `SVCLAIM` token (`D`, `J`, `DJ`/`JD`) into [`SvClaim`].
#[must_use]
pub fn parse_svclaim_str(raw: &str) -> Option<SvClaim> {
    match raw.trim().to_ascii_uppercase().as_str() {
        "D" => Some(SvClaim::Abundance),
        "J" => Some(SvClaim::Junction),
        "DJ" | "JD" => Some(SvClaim::AbundanceAndJunction),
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
        SampleValue::String(s) => {
            if s == "." {
                Vec::new()
            } else {
                s.parse::<u32>().into_iter().collect()
            }
        }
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
            .filter_map(|opt| opt.and_then(|n| u16::try_from(n.clamp(0, i32::from(u16::MAX))).ok()))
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
