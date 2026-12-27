//! Types of the header, the `INFO` column, and values that are stored as they are.

use std::collections::HashMap;

use noodles::vcf;
use noodles::vcf::header::record::value::map::{format, info};
use warptile_core::{CoreError, ExtTagValue};

use super::site::SiteContext;
use crate::vcf_tags::{INFO_EXT_PREFIX, STANDARD_INFO_KEYS, fraction_to_u8, parse_svclaim_str};

/// Declared value type of an `INFO`/`FORMAT` key, deciding how its text is stored.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum TagType {
    Integer,
    Float,
    Text,
}

/// Header facts the line parsers need.
#[derive(Debug, Default)]
pub(super) struct HeaderInfo {
    /// Number of genotype columns (`0` for sites-only files).
    pub(super) sample_count: usize,
    info_types: HashMap<String, TagType>,
    pub(super) format_types: HashMap<String, TagType>,
}

impl HeaderInfo {
    /// Whether the header declares `FORMAT/AD`.
    pub(super) fn has_allele_depths(&self) -> bool {
        self.format_types.contains_key("AD")
    }

    pub(super) fn new(header: &vcf::Header) -> Self {
        let info_types = header.infos().iter().map(|(k, m)| {
            let ty = match m.ty() {
                info::Type::Integer => TagType::Integer,
                info::Type::Float => TagType::Float,
                _ => TagType::Text,
            };
            (k.clone(), ty)
        });
        let format_types = header.formats().iter().map(|(k, m)| {
            let ty = match m.ty() {
                format::Type::Integer => TagType::Integer,
                format::Type::Float => TagType::Float,
                _ => TagType::Text,
            };
            (k.clone(), ty)
        });
        Self {
            sample_count: header.sample_names().len(),
            info_types: info_types.collect(),
            format_types: format_types.collect(),
        }
    }
}

/// Parses a non-negative integer; `.` and an empty field are missing.
///
/// # Errors
/// Returns [`CoreError::Codec`] for any other text.
pub(super) fn parse_u32_opt(key: &str, s: &str) -> Result<Option<u32>, CoreError> {
    if s.is_empty() || s == "." {
        return Ok(None);
    }
    s.parse()
        .map(Some)
        .map_err(|_| CoreError::Codec(format!("{key} '{s}' is not a non-negative integer")))
}

/// The `INFO` fields that [`parse_raw_info`] reads in every mode.
pub(super) const STRUCTURAL_INFO: [&str; 10] = [
    "END", "DP", "SVLEN", "SVTYPE", "SVCLAIM", "SOMATIC", "M5mC", "M5MC", "M5hmC", "M5HMC",
];

/// Parses `INFO`; `sample_count` decides whether `DP` can describe a sample.
///
/// # Errors
/// Returns [`CoreError::Codec`] when a structural key (`END`, `SVLEN`) is not an integer.
pub(super) fn parse_raw_info(
    info_str: &str,
    strip_cohort_info: bool,
    header: &HeaderInfo,
    ctx: &mut SiteContext,
) -> Result<(), CoreError> {
    for (k, opt_v) in site_info_entries(info_str) {
        let present = opt_v.filter(|v| *v != ".");
        match k {
            "END" => {
                ctx.info_end = present
                    .map(|v| parse_u32_opt("INFO/END", v))
                    .transpose()?
                    .flatten();
            }
            "DP" if header.sample_count == 1 => {
                ctx.info_dp = present
                    .map(|v| parse_u32_opt("INFO/DP", v))
                    .transpose()?
                    .flatten();
            }
            "SVLEN" => {
                let parse = |v: &str| {
                    if v == "." {
                        return Ok(None);
                    }
                    v.parse::<i32>().map(Some).map_err(|_| {
                        CoreError::Codec(format!("INFO/SVLEN '{v}' is not an integer"))
                    })
                };
                ctx.info_svlen = present
                    .map(|v| v.split(',').map(parse).collect::<Result<_, _>>())
                    .transpose()?
                    .unwrap_or_default();
            }
            "SVTYPE" => ctx.info_svtype = present.map(str::to_owned),
            "SVCLAIM" => ctx.info_svclaim = present.and_then(parse_svclaim_str),
            "SOMATIC" => ctx.info_somatic = true,
            "M5mC" | "M5MC" => ctx.info_m5mc = present.and_then(parse_mod_u8),
            "M5hmC" | "M5HMC" => ctx.info_m5hmc = present.and_then(parse_mod_u8),
            _ => {}
        }
    }
    if !strip_cohort_info {
        ctx.info_ext_tags = info_tags(info_str, header);
    }
    Ok(())
}

/// `INFO` entries preserved verbatim for export.
pub(super) fn info_tags(info_str: &str, header: &HeaderInfo) -> Vec<(String, ExtTagValue)> {
    info_entries(info_str)
        .filter(|(k, _)| !STANDARD_INFO_KEYS.contains(k))
        .map(|(k, v)| {
            let val = v.map_or(ExtTagValue::Flag, |v| {
                raw_to_ext(v, header.info_types.get(k).copied())
            });
            (format!("{INFO_EXT_PREFIX}{k}"), val)
        })
        .collect()
}

/// The entries that [`parse_raw_info`] may use, found by their first letter.
fn site_info_entries(info_str: &str) -> impl Iterator<Item = (&str, Option<&str>)> {
    let bytes = info_str.as_bytes();
    let ends = bytes.iter().enumerate().filter(|(_, b)| **b == b';');
    let starts = std::iter::once(0).chain(ends.map(|(at, _)| at.saturating_add(1)));
    let wanted = |at: &usize| matches!(bytes.get(*at), Some(b'D' | b'E' | b'M' | b'S'));
    starts.filter(wanted).filter_map(|at| {
        let rest = info_str.get(at..)?;
        info_entries(rest.split_once(';').map_or(rest, |(entry, _)| entry)).next()
    })
}

fn info_entries(info_str: &str) -> impl Iterator<Item = (&str, Option<&str>)> {
    info_str
        .split(';')
        .filter(|e| !e.is_empty() && *e != ".")
        .map(|e| e.split_once('=').map_or((e, None), |(k, v)| (k, Some(v))))
}

/// Stores a value as a number only when it is declared as one, or undeclared, and formatting the
/// number gives the source text back (`007` and `1e400` stay text). Lists with missing entries
/// stay text too, so no entry shifts.
pub(super) fn raw_to_ext(v: &str, ty: Option<TagType>) -> ExtTagValue {
    if ty == Some(TagType::Text) {
        return text_to_ext(v);
    }
    let int = |t: &str| t.parse::<i32>().ok().filter(|i| i.to_string() == t);
    let float = |t: &str| {
        let wide = t.parse::<f64>().ok()?;
        let narrow = t.parse::<f32>().ok()?;
        let exact = narrow.is_finite() && (narrow != 0.0 || wide == 0.0);
        let faithful = ty == Some(TagType::Float) || narrow.to_string() == t;
        (exact && faithful).then_some((wide, narrow))
    };
    if v.contains(',') {
        if let Some(xs) = v.split(',').map(|t| int(t).map(i64::from)).collect() {
            return ExtTagValue::IntVec(xs);
        }
        if let Some(xs) = v.split(',').map(|t| float(t).map(|(_, n)| n)).collect() {
            return ExtTagValue::FloatVec(xs);
        }
    } else if let Some(i) = int(v) {
        return ExtTagValue::Int(i64::from(i));
    } else if let Some((f, _)) = float(v) {
        return ExtTagValue::Float(f);
    }
    text_to_ext(v)
}

fn text_to_ext(v: &str) -> ExtTagValue {
    if v.contains('%') {
        // An escaped comma stays escaped: decoded, it would read as a list separator.
        let decoded = percent_decode(v);
        if decoded.matches(',').count() == v.matches(',').count() {
            return ExtTagValue::Str(decoded);
        }
    }
    ExtTagValue::Str(v.to_owned())
}

/// Decodes the `%XX` escapes of `VCFv4.3+`; malformed escapes are kept.
fn percent_decode(v: &str) -> String {
    let mut out = Vec::with_capacity(v.len());
    let mut rest = v.as_bytes();
    while let Some((&b, tail)) = rest.split_first() {
        let hex = tail.get(..2).and_then(|h| std::str::from_utf8(h).ok());
        if b == b'%'
            && let Some(byte) = hex.and_then(|h| u8::from_str_radix(h, 16).ok())
        {
            out.push(byte);
            rest = tail.get(2..).unwrap_or(&[]);
        } else {
            out.push(b);
            rest = tail;
        }
    }
    String::from_utf8(out).unwrap_or_else(|_| v.to_owned())
}

pub(super) fn parse_mod_u8(s: &str) -> Option<u8> {
    let tok = s.split(',').next()?;
    if let Ok(v) = tok.parse::<u32>() {
        return Some(u8::try_from(v).unwrap_or(u8::MAX));
    }
    tok.parse::<f64>().ok().map(fraction_to_u8)
}
