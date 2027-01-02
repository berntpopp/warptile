//! Fields of the sample columns: which there are, and what each value sets.

use std::borrow::Cow;

use warptile_core::{CoreError, ExtTagValue, GenotypeCall};

use super::VcfIngestOptions;
use super::bulk_parse::{HeaderInfo, TagType, parse_mod_u8, parse_u32_opt, raw_to_ext};
use super::fields::{IntList, SampleFields};
use super::genotype::Gt;
use super::notes::IngestNotes;
use crate::vcf_tags::FORMAT_EXT_PREFIX;

const SV_HAS_CN: u8 = 1 << 0;
const SV_HAS_METRICS: u8 = 1 << 1;
const SV_HAS_NP: u8 = 1 << 2;
const SV_HAS_QS: u8 = 1 << 3;

/// Flag of a metric that decides how genotypes are read, `0` for others.
const fn sv_flag(kind: SvMetricKind) -> u8 {
    match kind {
        SvMetricKind::Cn => SV_HAS_CN,
        SvMetricKind::Np => SV_HAS_NP,
        SvMetricKind::Qs => SV_HAS_QS,
        _ => 0,
    }
}

#[derive(Debug, Default)]
pub(super) struct FormatLayout {
    pub(super) keys: usize,
    /// What [`Cell`](super::cells::Cell) needs of each field.
    pub(super) roles: Vec<Role>,
    pub(super) gt: Option<usize>,
    pub(super) dp: Option<usize>,
    /// `LEN`, the length of a reference block.
    pub(super) len: Option<usize>,
    /// `PGT` and `PID` of a file of which no other extra field is kept.
    pub(super) shared_reads: Vec<usize>,
    kinds: Vec<Field>,
    pub(super) has_special_flags: bool,
    pub(super) has_no_extra_tags: bool,
    pub(super) has_no_phase_tags: bool,
    sv_flags: u8,
}

/// What a `FORMAT` column is for in a [`Cell`](super::cells::Cell).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Role {
    Gt,
    Gq,
    Dp,
    MinDp,
    Ad,
    Unused,
}

/// Per-sample SV `FORMAT` quality metric keys (`#87.3`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SvMetricKind {
    Cn,
    Qs,
    Np,
    Pe,
    Pr,
    Sr,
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
    SvMetric(SvMetricKind, Option<(String, Option<TagType>)>),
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
    /// `FORMAT/CN` is present on this line (triggers GATK gCNV `GT` normalization on symbolic CNVs).
    pub(super) const fn has_cn(&self) -> bool {
        self.sv_flags & SV_HAS_CN != 0
    }

    /// The line has the fields of a GATK gCNV segment.
    pub(super) const fn is_gcnv(&self) -> bool {
        let fields = SV_HAS_CN | SV_HAS_NP | SV_HAS_QS;
        self.sv_flags & fields == fields
    }

    /// One or more SV `FORMAT` metrics (`CN`, `QS`, `NP`, `PE`, `PR`, `SR`) are present.
    pub(super) const fn has_sv_metrics(&self) -> bool {
        self.sv_flags & SV_HAS_METRICS != 0
    }

    /// `AD` is among the fields.
    pub(super) fn has_reads(&self) -> bool {
        self.kinds.contains(&Field::Ad)
    }

    /// `PL` or `LPL` is among the fields.
    pub(super) fn has_likelihoods(&self) -> bool {
        self.kinds
            .iter()
            .any(|kind| matches!(kind, Field::Pl | Field::Lpl))
    }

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
            out.roles.push(Role::Unused);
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
                "CN" | "QS" | "NP" | "PE" | "PR" | "SR" => {
                    let sv_kind = match key {
                        "CN" => SvMetricKind::Cn,
                        "QS" => SvMetricKind::Qs,
                        "NP" => SvMetricKind::Np,
                        "PE" => SvMetricKind::Pe,
                        "PR" => SvMetricKind::Pr,
                        _ => SvMetricKind::Sr,
                    };
                    out.sv_flags |= SV_HAS_METRICS | sv_flag(sv_kind);
                    let extra = (!strip_vendor_format).then(|| {
                        (
                            format!("{FORMAT_EXT_PREFIX}{key}"),
                            header.format_types.get(key).copied(),
                        )
                    });
                    Field::SvMetric(sv_kind, extra)
                }
                "PGT" | "PID"
                    if strip_vendor_format && !options.storage_profile.is_locus_only() =>
                {
                    out.shared_reads.push(idx);
                    header.extra_field(key)
                }
                _ if strip_vendor_format => Field::Ignored,
                _ => header.extra_field(key),
            };
            out.roles.push(match kind {
                Field::Gt => Role::Gt,
                Field::Gq => Role::Gq,
                Field::Dp => Role::Dp,
                Field::MinDp => Role::MinDp,
                // Reads do not matter where only genotypes are stored.
                Field::Ad if !options.storage_profile.is_gt_only() => Role::Ad,
                _ => Role::Unused,
            });
            match kind {
                Field::Gt => out.gt = Some(idx),
                Field::Dp => out.dp = Some(idx),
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
        out.has_no_extra_tags = out.has_no_phase_tags
            && !out.has_local_alleles()
            && out.kinds.iter().enumerate().all(|(idx, k)| {
                !matches!(k, Field::Extra(..) | Field::SvMetric(_, Some(..)))
                    || out.shared_reads.contains(&idx)
            });
        Ok(out)
    }
}

/// A value of a sample.
pub(super) enum Value<'a> {
    Text(Cow<'a, str>),
    Genotype(Gt),
    Integers(Vec<Option<i32>>),
}

impl Value<'_> {
    fn is_missing(&self) -> bool {
        match self {
            Self::Text(text) => matches!(text.as_ref(), "" | "."),
            Self::Genotype(gt) => *gt == Gt::MISSING,
            Self::Integers(values) => matches!(values.as_slice(), [None]),
        }
    }

    fn into_text(self) -> String {
        let integer = |v: &Option<i32>| v.map_or_else(|| ".".to_owned(), |n| n.to_string());
        match self {
            Self::Text(text) => text.into_owned(),
            // Is always given for the field `GT`.
            Self::Genotype(_) => String::new(),
            Self::Integers(values) => values.iter().map(integer).collect::<Vec<_>>().join(","),
        }
    }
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
    let mut values = tok.split(':');
    let next = |_| values.next().map(|v| Value::Text(Cow::Borrowed(v)));
    let fields = parse_values(fmt, notes, next)?;
    if values.next().is_some() {
        return Err(CoreError::Codec(format!(
            "sample value '{tok}' has more subfields than FORMAT"
        )));
    }
    Ok(fields)
}

/// Collects the values of a sample. `value_of` is asked for those of all fields in their order.
///
/// # Errors
/// Returns [`CoreError::Codec`] for malformed values.
pub(super) fn parse_values<'a>(
    fmt: &FormatLayout,
    notes: &IngestNotes,
    mut value_of: impl FnMut(usize) -> Option<Value<'a>>,
) -> Result<SampleFields, CoreError> {
    let mut out = SampleFields::default();
    for (idx, kind) in fmt.kinds.iter().enumerate() {
        let Some(value) = value_of(idx) else { break };
        if value.is_missing() {
            continue;
        }
        out.has_local_fields |= matches!(kind, Field::Laa | Field::Lad | Field::Lpl);
        let is_set = match &value {
            Value::Text(text) => {
                apply_sample_subfield(&mut out, kind, text, notes)?;
                true
            }
            Value::Genotype(gt) => gt.call().map(|gt| out.gt = gt).is_some(),
            Value::Integers(values) => set_integers(&mut out, kind, values, notes).is_some(),
        };
        if !is_set {
            apply_sample_subfield(&mut out, kind, &value.into_text(), notes)?;
        }
    }
    if out.gt.alleles.is_empty() {
        out.gt = GenotypeCall::diploid(None, None, false);
    }
    out.phase.phased = out.gt.phased || out.phase.phase_set.is_some() || !out.phase.psl.is_empty();
    Ok(out)
}

/// Sets a field that holds integers. `None` if `values` are not what it holds; their text then tells
/// what to do.
fn set_integers(
    out: &mut SampleFields,
    kind: &Field,
    values: &[Option<i32>],
    notes: &IngestNotes,
) -> Option<()> {
    let one = || match values {
        [Some(value)] => u32::try_from(*value).ok(),
        _ => None,
    };
    let list = || {
        let numbers = values.iter().map(|v| v.map(u32::try_from).transpose());
        numbers.collect::<Result<IntList, _>>().ok()
    };
    match kind {
        Field::Gq => set_gq(out, one()?, notes),
        Field::Dp => out.dp = Some(one()?),
        Field::MinDp => out.min_dp = Some(one()?),
        Field::Len => out.ref_block_len = Some(one()?),
        Field::Ad => out.ad = list()?,
        Field::Pl => out.pl = list()?,
        Field::Laa => out.laa = list()?,
        Field::Lad => out.lad = list()?,
        Field::Lpl => out.lpl = list()?,
        Field::PhaseSet => out.phase.phase_set = Some(one()?),
        Field::SvMetric(sv_kind, extra) => {
            apply_sv_metric_ints(out, *sv_kind, values);
            if let Some((key, _)) = extra {
                let value = match values {
                    [Some(value)] => ExtTagValue::Int(i64::from(*value)),
                    _ => ExtTagValue::IntVec(
                        values
                            .iter()
                            .map(|v| v.map(i64::from))
                            .collect::<Option<_>>()?,
                    ),
                };
                out.ext_tags.push((key.clone(), value));
            }
        }
        Field::Extra(key, _) => {
            let value = match values {
                [Some(value)] => ExtTagValue::Int(i64::from(*value)),
                _ => ExtTagValue::IntVec(
                    values
                        .iter()
                        .map(|v| v.map(i64::from))
                        .collect::<Option<_>>()?,
                ),
            };
            out.ext_tags.push((key.clone(), value));
        }
        Field::Ignored => {}
        _ => return None,
    }
    Some(())
}

fn apply_sample_subfield(
    out: &mut SampleFields,
    kind: &Field,
    val: &str,
    notes: &IngestNotes,
) -> Result<(), CoreError> {
    match kind {
        Field::Gt => out.gt = parse_gt_str(val)?,
        Field::Gq => parse_gq(out, val, notes)?,
        Field::Dp => out.dp = parse_u32_opt("FORMAT/DP", val)?,
        Field::MinDp => out.min_dp = parse_u32_opt("FORMAT/MIN_DP", val)?,
        Field::Len => out.ref_block_len = parse_u32_opt("FORMAT/LEN", val)?,
        Field::Ad => out.ad = parse_int_list("FORMAT/AD", val)?,
        Field::Pl => out.pl = parse_int_list("FORMAT/PL", val)?,
        Field::Laa => out.laa = parse_int_list("FORMAT/LAA", val)?,
        Field::Lad => out.lad = parse_int_list("FORMAT/LAD", val)?,
        Field::Lpl => out.lpl = parse_int_list("FORMAT/LPL", val)?,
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
        Field::SvMetric(sv_kind, extra) => {
            apply_sv_metric_str(out, *sv_kind, val);
            if let Some((key, ty)) = extra {
                out.ext_tags.push((key.clone(), raw_to_ext(val, *ty)));
            }
        }
        Field::Extra(key, ty) => out.ext_tags.push((key.clone(), raw_to_ext(val, *ty))),
        Field::Ignored => {}
    }
    Ok(())
}

/// Sets `GQ`. Values above `255` are stored as 255, which `notes` counts, because capsules have one
/// byte for it. A tag keeps such a value for exports.
fn set_gq(out: &mut SampleFields, value: u32, notes: &IngestNotes) {
    out.gq = Some(u8::try_from(value).unwrap_or_else(|_| {
        notes.add_capped_gq();
        keep_gq(out, ExtTagValue::Int(value.into()));
        u8::MAX
    }));
}

fn keep_gq(out: &mut SampleFields, value: ExtTagValue) {
    out.ext_tags.push(("FORMAT:GQ".to_owned(), value));
}

/// Parses `GQ`. Fractional values are rounded to the nearest integer, and a tag keeps them for
/// exports.
///
/// # Errors
/// Returns [`CoreError::Codec`] for negative or non-numeric text.
fn parse_gq(out: &mut SampleFields, s: &str, notes: &IngestNotes) -> Result<(), CoreError> {
    if s.is_empty() || s == "." {
        return Ok(());
    }
    if let Ok(v) = s.parse::<u32>() {
        set_gq(out, v, notes);
        return Ok(());
    }
    match s.parse::<f64>() {
        Ok(f) if f.is_finite() && f >= 0.0 => {
            if f.round() > 255.0 {
                notes.add_capped_gq();
            }
            let rounded = f.min(255.0).round();
            out.gq = Some(f64_to_u8_clamped(rounded));
            keep_gq(out, ExtTagValue::Float(f));
            Ok(())
        }
        _ => Err(CoreError::Codec(format!(
            "FORMAT/GQ '{s}' is not a non-negative number"
        ))),
    }
}

#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn f64_to_u8_clamped(val: f64) -> u8 {
    val.clamp(0.0, 255.0) as u8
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

#[allow(clippy::cast_precision_loss)]
const fn i32_to_f32(v: i32) -> f32 {
    v as f32
}

fn alt_count_from_ints(values: &[Option<i32>]) -> Option<u32> {
    let raw = match values {
        [Some(single)] => *single,
        [_, Some(alt), ..] => *alt,
        _ => return None,
    };
    u32::try_from(raw).ok()
}

fn apply_sv_metric_ints(out: &mut SampleFields, kind: SvMetricKind, values: &[Option<i32>]) {
    let single_i32 = || match values {
        [Some(v)] => Some(*v),
        _ => None,
    };
    match kind {
        SvMetricKind::Cn => {
            if let Some(v) = single_i32() {
                out.sv_metrics.cn = Some(i32_to_f32(v));
            }
        }
        SvMetricKind::Qs => {
            if let Some(v) = single_i32() {
                out.sv_metrics.qs = Some(i32_to_f32(v));
            }
        }
        SvMetricKind::Np => {
            if let Some(v) = single_i32().and_then(|v| u32::try_from(v).ok()) {
                out.sv_metrics.np = Some(v);
            }
        }
        SvMetricKind::Pe => {
            if let Some(v) = alt_count_from_ints(values) {
                out.sv_metrics.pe = Some(v);
            }
        }
        SvMetricKind::Pr => {
            if out.sv_metrics.pe.is_none()
                && let Some(v) = alt_count_from_ints(values)
            {
                out.sv_metrics.pe = Some(v);
            }
        }
        SvMetricKind::Sr => {
            if let Some(v) = alt_count_from_ints(values) {
                out.sv_metrics.sr = Some(v);
            }
        }
    }
}

fn parse_sv_f32(val: &str) -> Option<f32> {
    let tok = val.split(',').next()?;
    if tok.is_empty() || tok == "." {
        return None;
    }
    tok.parse::<f32>().ok().filter(|v| v.is_finite())
}

fn parse_sv_alt_u32(val: &str) -> Option<u32> {
    let mut parts = val.split(',');
    let first = parts.next()?;
    let target = parts.next().unwrap_or(first);
    if target.is_empty() || target == "." {
        return None;
    }
    target.parse::<u32>().ok()
}

fn apply_sv_metric_str(out: &mut SampleFields, kind: SvMetricKind, val: &str) {
    match kind {
        SvMetricKind::Cn => {
            if let Some(v) = parse_sv_f32(val) {
                out.sv_metrics.cn = Some(v);
            }
        }
        SvMetricKind::Qs => {
            if let Some(v) = parse_sv_f32(val) {
                out.sv_metrics.qs = Some(v);
            }
        }
        SvMetricKind::Np => {
            if let Ok(v) = val.parse::<u32>() {
                out.sv_metrics.np = Some(v);
            }
        }
        SvMetricKind::Pe => {
            if let Some(v) = parse_sv_alt_u32(val) {
                out.sv_metrics.pe = Some(v);
            }
        }
        SvMetricKind::Pr => {
            if out.sv_metrics.pe.is_none()
                && let Some(v) = parse_sv_alt_u32(val)
            {
                out.sv_metrics.pe = Some(v);
            }
        }
        SvMetricKind::Sr => {
            if let Some(v) = parse_sv_alt_u32(val) {
                out.sv_metrics.sr = Some(v);
            }
        }
    }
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
