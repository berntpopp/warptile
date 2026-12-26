//! Raw `VCF` `FORMAT`, `INFO`, and per-sample token parsers.

use std::collections::HashMap;

use noodles::vcf;
use noodles::vcf::header::record::value::map::{format, info};
use warptile_core::{CoreError, ExtTagValue, GenotypeCall};

use super::VcfIngestOptions;
use super::fields::{IntList, SampleFields};
use super::notes::IngestNotes;
use super::site::SiteContext;
use crate::vcf_tags::{
    FORMAT_EXT_PREFIX, INFO_EXT_PREFIX, STANDARD_INFO_KEYS, fraction_to_u8, parse_svclaim_str,
};

/// Declared value type of an `INFO`/`FORMAT` key, deciding how its text is stored.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TagType {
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
    format_types: HashMap<String, TagType>,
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

#[derive(Debug, Default)]
pub(super) struct FormatLayout {
    pub(super) keys: usize,
    pub(super) gt: Option<usize>,
    pub(super) gq: Option<usize>,
    pub(super) dp: Option<usize>,
    pub(super) min_dp: Option<usize>,
    pub(super) ad: Option<usize>,
    pub(super) pl: Option<usize>,
    /// `LEN`, the length of a reference block.
    pub(super) len: Option<usize>,
    /// `PGT` and `PID` of a file of which no other extra field is kept.
    pub(super) shared_reads: Vec<usize>,
    kinds: Vec<Field>,
    pub(super) has_special_flags: bool,
    pub(super) has_no_extra_tags: bool,
    pub(super) has_no_phase_tags: bool,
}

/// What a `FORMAT` column holds.
#[derive(Debug, Clone, PartialEq, Eq)]
enum Field {
    Gt,
    Gq,
    Dp,
    MinDp,
    Len,
    Ad,
    Pl,
    Laa,
    Lad,
    Lpl,
    PhaseSet,
    PhaseSetList,
    PhaseSetOrdinal,
    Vaf,
    Heteroplasmy,
    M5mc,
    M5hmc,
    Somatic,
    Extra(String, Option<TagType>),
    Ignored,
}

impl HeaderInfo {
    fn extra_field(&self, key: &str) -> Field {
        let ty = self.format_types.get(key).copied();
        Field::Extra(format!("{FORMAT_EXT_PREFIX}{key}"), ty)
    }
}

impl FormatLayout {
    /// Whether depths are given for the alleles of each sample only (`LAD`).
    pub(super) fn has_local_alleles(&self) -> bool {
        let is_local = |kind: &Field| matches!(kind, Field::Laa | Field::Lad | Field::Lpl);
        self.kinds.iter().any(is_local)
    }

    /// Parses a `FORMAT` column.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for empty or repeated keys.
    pub(super) fn parse(
        fmt: &str,
        options: &VcfIngestOptions,
        header: &HeaderInfo,
    ) -> Result<Self, CoreError> {
        let strip_vendor_format = options.strip_cohort_info;
        let mut out = Self::default();
        let mut seen: Vec<&str> = Vec::new();
        if fmt == "." {
            out.keys = 1;
            out.kinds.push(Field::Ignored);
            return Ok(out);
        }
        for (idx, key) in fmt.split(':').enumerate() {
            if key.is_empty() || seen.contains(&key) {
                return Err(CoreError::Codec(format!(
                    "empty or repeated key in FORMAT '{fmt}'"
                )));
            }
            seen.push(key);
            let kind = match key {
                "GT" => Field::Gt,
                "GQ" => Field::Gq,
                "DP" => Field::Dp,
                "MIN_DP" => Field::MinDp,
                "LEN" => Field::Len,
                "AD" => Field::Ad,
                "PL" => Field::Pl,
                "LAA" => Field::Laa,
                "LAD" => Field::Lad,
                "LPL" => Field::Lpl,
                "PS" => Field::PhaseSet,
                "PSL" => Field::PhaseSetList,
                "PSO" => Field::PhaseSetOrdinal,
                "VAF" | "AF" => Field::Vaf,
                "HF" => Field::Heteroplasmy,
                "M5mC" | "M5MC" => Field::M5mc,
                "M5hmC" | "M5HMC" => Field::M5hmc,
                "SOMATIC" => Field::Somatic,
                "PGT" | "PID"
                    if strip_vendor_format && !options.storage_profile.is_locus_only() =>
                {
                    out.shared_reads.push(idx);
                    header.extra_field(key)
                }
                _ if strip_vendor_format => Field::Ignored,
                _ => header.extra_field(key),
            };
            match kind {
                Field::Gt => out.gt = Some(idx),
                Field::Gq => out.gq = Some(idx),
                Field::Dp => out.dp = Some(idx),
                Field::MinDp => out.min_dp = Some(idx),
                Field::Ad => out.ad = Some(idx),
                Field::Pl => out.pl = Some(idx),
                Field::Len => out.len = Some(idx),
                _ => {}
            }
            out.kinds.push(kind);
        }
        out.keys = out.kinds.len();
        let has = |wanted: &[Field]| out.kinds.iter().any(|k| wanted.contains(k));
        out.has_special_flags = has(&[
            Field::Len,
            Field::Vaf,
            Field::Heteroplasmy,
            Field::M5mc,
            Field::M5hmc,
            Field::Somatic,
        ]);
        out.has_no_phase_tags =
            !has(&[Field::PhaseSet, Field::PhaseSetList, Field::PhaseSetOrdinal]);
        out.has_no_extra_tags =
            out.has_no_phase_tags
                && !out.has_local_alleles()
                && out.kinds.iter().enumerate().all(|(idx, k)| {
                    !matches!(k, Field::Extra(..)) || out.shared_reads.contains(&idx)
                });
        Ok(out)
    }

    /// Adds the tags of the [`Self::shared_reads`] of a sample column.
    pub(super) fn add_shared_reads(&self, sample: &str, tags: &mut Vec<(String, ExtTagValue)>) {
        let mut values = sample.split(':').enumerate();
        for wanted in &self.shared_reads {
            let value = values.find(|(idx, _)| idx == wanted);
            let Some((_, value)) = value.filter(|(_, v)| !v.is_empty() && *v != ".") else {
                continue;
            };
            if let Some(Field::Extra(key, ty)) = self.kinds.get(*wanted) {
                tags.push((key.clone(), raw_to_ext(value, *ty)));
            }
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

/// Parses `GQ`. Fractional values are rounded to the nearest integer and values above `255`
/// saturate, which `notes` counts, because capsules store `GQ` in one byte.
///
/// # Errors
/// Returns [`CoreError::Codec`] for negative or non-numeric text.
pub(super) fn parse_gq(s: &str, notes: &IngestNotes) -> Result<Option<u8>, CoreError> {
    if s.is_empty() || s == "." {
        return Ok(None);
    }
    if let Ok(v) = s.parse::<u32>() {
        if v > u32::from(u8::MAX) {
            notes.add_capped_gq();
        }
        return Ok(Some(u8::try_from(v).unwrap_or(u8::MAX)));
    }
    match s.parse::<f64>() {
        Ok(f) if f.is_finite() && f >= 0.0 => {
            if f.round() > 255.0 {
                notes.add_capped_gq();
            }
            let rounded = f.min(255.0).round();
            Ok(format!("{rounded:.0}").parse::<u8>().ok())
        }
        _ => Err(CoreError::Codec(format!(
            "FORMAT/GQ '{s}' is not a non-negative number"
        ))),
    }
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

/// Parses one sample column.
///
/// # Errors
/// Returns [`CoreError::Codec`] for malformed values or more subfields than `FORMAT` keys.
pub(super) fn parse_sample_token(
    tok: &str,
    fmt: &FormatLayout,
    notes: &IngestNotes,
) -> Result<SampleFields, CoreError> {
    let mut out = SampleFields::default();
    for (idx, val) in tok.split(':').enumerate() {
        let Some(kind) = fmt.kinds.get(idx) else {
            return Err(CoreError::Codec(format!(
                "sample value '{tok}' has more subfields than FORMAT"
            )));
        };
        if val.is_empty() || val == "." {
            if matches!(kind, Field::Laa | Field::Lad | Field::Lpl) {
                out.has_local_fields = true;
            }
            continue;
        }
        apply_sample_subfield(&mut out, kind, val, notes)?;
    }
    if out.gt.alleles.is_empty() {
        out.gt = GenotypeCall::diploid(None, None, false);
    }
    out.phase.phased = out.gt.phased || out.phase.phase_set.is_some() || !out.phase.psl.is_empty();
    Ok(out)
}

fn apply_sample_subfield(
    out: &mut SampleFields,
    kind: &Field,
    val: &str,
    notes: &IngestNotes,
) -> Result<(), CoreError> {
    match kind {
        Field::Gt => out.gt = parse_gt_str(val)?,
        Field::Gq => out.gq = parse_gq(val, notes)?,
        Field::Dp => out.dp = parse_u32_opt("FORMAT/DP", val)?,
        Field::MinDp => out.min_dp = parse_u32_opt("FORMAT/MIN_DP", val)?,
        Field::Len => out.ref_block_len = parse_u32_opt("FORMAT/LEN", val)?,
        Field::Ad => out.ad = parse_int_list("FORMAT/AD", val)?,
        Field::Pl => out.pl = parse_int_list("FORMAT/PL", val)?,
        Field::Laa => {
            out.has_local_fields = true;
            out.laa = parse_int_list("FORMAT/LAA", val)?;
        }
        Field::Lad => {
            out.has_local_fields = true;
            out.lad = parse_int_list("FORMAT/LAD", val)?;
        }
        Field::Lpl => {
            out.has_local_fields = true;
            out.lpl = parse_int_list("FORMAT/LPL", val)?;
        }
        // Some tools write text phase-set names; those are kept verbatim.
        Field::PhaseSet => match val.parse::<u32>() {
            Ok(ps) => out.phase.phase_set = Some(ps),
            Err(_) => out
                .ext_tags
                .push(("FORMAT:PS".to_owned(), ExtTagValue::Str(val.to_owned()))),
        },
        Field::PhaseSetList => out.phase.psl = parse_phase_list("FORMAT/PSL", val)?,
        Field::PhaseSetOrdinal => out.phase.pso = parse_phase_list("FORMAT/PSO", val)?,
        Field::Vaf => out.vaf = parse_fractions("FORMAT/AF", val)?,
        Field::Heteroplasmy => out.heteroplasmy = parse_fractions("FORMAT/HF", val)?,
        Field::M5mc => out.m5mc = parse_mod_u8(val),
        Field::M5hmc => out.m5hmc = parse_mod_u8(val),
        Field::Somatic => {
            out.somatic_flag = val != "0" && !val.eq_ignore_ascii_case("false");
        }
        Field::Extra(key, ty) => out.ext_tags.push((key.clone(), raw_to_ext(val, *ty))),
        Field::Ignored => {}
    }
    Ok(())
}

/// Stores a value as a number only when it is declared as one, or undeclared, and formatting the
/// number gives the source text back (`007` and `1e400` stay text). Lists with missing entries
/// stay text too, so no entry shifts.
fn raw_to_ext(v: &str, ty: Option<TagType>) -> ExtTagValue {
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

fn parse_mod_u8(s: &str) -> Option<u8> {
    let tok = s.split(',').next()?;
    if let Ok(v) = tok.parse::<u32>() {
        return Some(u8::try_from(v).unwrap_or(u8::MAX));
    }
    tok.parse::<f64>().ok().map(fraction_to_u8)
}

/// Parses a `GT` string; `VCFv4.4+` allows a leading phasing separator.
pub(super) fn parse_gt_str(s: &str) -> Result<GenotypeCall, CoreError> {
    let body = s.strip_prefix(['/', '|']).unwrap_or(s);
    let alleles = body
        .split(['/', '|'])
        .map(|part| {
            if part == "." {
                return Ok(None);
            }
            part.parse::<u16>()
                .map(Some)
                .map_err(|_| CoreError::Codec(format!("invalid genotype '{s}'")))
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok(GenotypeCall {
        alleles,
        phased: body.contains('|'),
    })
}

fn parse_int_list(key: &str, s: &str) -> Result<IntList, CoreError> {
    s.split(',').map(|p| parse_u32_opt(key, p)).collect()
}

fn parse_phase_list(key: &str, s: &str) -> Result<Vec<u32>, CoreError> {
    s.split(',')
        .map(|p| {
            parse_u32_opt(key, p)?.ok_or_else(|| {
                CoreError::Codec(format!(
                    "{key} '{s}' has a missing entry, which is unsupported"
                ))
            })
        })
        .collect()
}

fn parse_fractions(key: &str, s: &str) -> Result<Vec<Option<f64>>, CoreError> {
    s.split(',')
        .map(|p| {
            if p == "." {
                return Ok(None);
            }
            p.parse::<f64>()
                .map(Some)
                .map_err(|_| CoreError::Codec(format!("{key} '{s}' is not numeric")))
        })
        .collect()
}
