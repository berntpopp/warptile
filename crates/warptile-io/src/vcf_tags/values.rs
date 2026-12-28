//! Low-level `noodles` `INFO`/`FORMAT` value conversion helpers (`ExtTagValue`, `SVCLAIM`, and
//! truncation-free float conversions).

use std::str::FromStr;

use noodles::vcf::header::record::value::map::format::Type as FormatType;
use noodles::vcf::header::record::value::map::info::Type as InfoType;
use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
use noodles::vcf::variant::record_buf::info::field::value::Array as InfoArray;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::samples::sample::value::Array as SampleArray;
use warptile_core::{ExtTagValue, SvClaim};

/// Converts an [`ExtTagValue`] back to a `noodles` `INFO` field value.
#[must_use]
pub fn ext_to_info_val(val: &ExtTagValue) -> InfoValue {
    match val {
        ExtTagValue::Int(n) => {
            InfoValue::Integer(i32::try_from(*n).unwrap_or_else(|_| clamp_i64_to_i32(*n)))
        }
        ExtTagValue::Float(f) => InfoValue::Float(f64_to_f32(*f)),
        ExtTagValue::Str(s) if s.contains(',') => {
            InfoValue::Array(InfoArray::String(split_list(s)))
        }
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

/// Converts an [`ExtTagValue`] back to a `noodles` `FORMAT` sample value.
#[must_use]
pub fn ext_to_sample_val(val: &ExtTagValue) -> SampleValue {
    match val {
        ExtTagValue::Int(n) => {
            SampleValue::Integer(i32::try_from(*n).unwrap_or_else(|_| clamp_i64_to_i32(*n)))
        }
        ExtTagValue::Float(f) => SampleValue::Float(f64_to_f32(*f)),
        ExtTagValue::Str(s) if s.contains(',') => {
            SampleValue::Array(SampleArray::String(split_list(s)))
        }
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

/// Converts a `[0.0, 1.0]` probability or `[0.0, 255.0]` score to `u8`.
#[must_use]
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
pub fn fraction_to_u8(val: f64) -> u8 {
    if !val.is_finite() || val <= 0.0 {
        return 0;
    }
    let scaled = if val <= 1.0 {
        (val * 255.0).round()
    } else {
        val.clamp(0.0, 255.0).round()
    };
    scaled.clamp(0.0, 255.0) as u8
}

/// Converts `f64` to `f32`, mapping non-finite or out-of-range values to `0.0`.
#[must_use]
#[allow(clippy::cast_possible_truncation)]
pub fn f64_to_f32(val: f64) -> f32 {
    if !val.is_finite() {
        return 0.0;
    }
    let narrow = val as f32;
    if narrow.is_finite() { narrow } else { 0.0 }
}

/// Gives a list that was kept as text, because items are missing, the type its header declares.
pub fn typed_info_list(val: InfoValue, ty: InfoType) -> InfoValue {
    let InfoValue::Array(InfoArray::String(items)) = &val else {
        return val;
    };
    let typed = match ty {
        InfoType::Integer => parse_items(items).map(InfoArray::Integer),
        InfoType::Float => parse_items(items).map(InfoArray::Float),
        _ => None,
    };
    typed.map_or(val, InfoValue::Array)
}

/// `FORMAT` counterpart of [`typed_info_list`].
pub fn typed_sample_list(val: SampleValue, ty: FormatType) -> SampleValue {
    let SampleValue::Array(SampleArray::String(items)) = &val else {
        return val;
    };
    let typed = match ty {
        FormatType::Integer => parse_items(items).map(SampleArray::Integer),
        FormatType::Float => parse_items(items).map(SampleArray::Float),
        _ => None,
    };
    typed.map_or(val, SampleValue::Array)
}

/// `None` if an item is not of type `T`.
fn parse_items<T: FromStr>(items: &[Option<String>]) -> Option<Vec<Option<T>>> {
    let parse = |item: &Option<String>| match item {
        Some(text) => text.parse().ok().map(Some),
        None => Some(None),
    };
    items.iter().map(parse).collect()
}

/// Elements of a comma-separated text list; `.` entries are missing.
fn split_list(s: &str) -> Vec<Option<String>> {
    s.split(',')
        .map(|t| (t != ".").then(|| t.to_owned()))
        .collect()
}

const fn clamp_i64_to_i32(n: i64) -> i32 {
    if n < 0 { i32::MIN } else { i32::MAX }
}
