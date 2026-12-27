//! `BCF` records as the site columns of a `VCF` line and the columns of the samples. Every
//! record can be converted on its own.

use std::fmt::Write as _;
use std::ops::Range;

use noodles::vcf::variant::RecordBuf;
use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
use noodles::vcf::variant::record_buf::info::field::value::Array as InfoArray;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::samples::sample::value::Array as SampleArray;
use noodles::vcf::variant::record_buf::samples::sample::value::Genotype;
use noodles::{bcf, vcf};
use warptile_core::CoreError;

use super::bcf_columns::{BcfColumns, has_field_without_values};
use super::bcf_info::keep_info;
use super::source::MAX_RECORD_BYTES;

/// The place of every whole record at the start of `bytes`, and the length of all of them. The last
/// record can be cut off if there is `more`.
///
/// # Errors
/// Returns [`CoreError::Codec`] for overlong or truncated records, with the number of those before.
#[allow(clippy::type_complexity)]
pub(super) fn split_records(
    bytes: &[u8],
    more: bool,
) -> Result<(Vec<Range<usize>>, usize), (u64, CoreError)> {
    let mut places = Vec::new();
    let mut at = 0_usize;
    while at < bytes.len() {
        let length = |from: usize| word(bytes, at.saturating_add(from)).map(u64::from);
        let whole = length(0).zip(length(4)).map(|(a, b)| a.saturating_add(b));
        let failed = |text| {
            let count = u64::try_from(places.len()).unwrap_or(u64::MAX);
            Err((count, CoreError::Codec(text)))
        };
        if let Some(length) = whole.filter(|len| *len > MAX_RECORD_BYTES) {
            return failed(format!(
                "record length {length} exceeds {MAX_RECORD_BYTES} bytes"
            ));
        }
        let end = whole.and_then(|len| at.checked_add(usize::try_from(len).ok()?)?.checked_add(8));
        match end.filter(|end| *end <= bytes.len()) {
            Some(end) => {
                places.push(at..end);
                at = end;
            }
            None if more => break,
            None => return failed("record is truncated".to_owned()),
        }
    }
    Ok((places, at))
}

/// `record` as the columns of a `VCF` line: all of them, or those before the samples and
/// the samples. Of `INFO` only the fields `kept` are read, if given.
///
/// # Errors
/// Returns [`CoreError::Codec`] for a malformed record.
pub(super) fn line_of_record(
    record: &[u8],
    kept: Option<&[&str]>,
    header: &vcf::Header,
) -> Result<(String, Option<BcfColumns>), CoreError> {
    let bytes = kept.and_then(|kept| keep_info(record, kept, header));
    let bytes = bytes.unwrap_or_else(|| record.to_vec());
    let mut line = String::new();
    let columns = convert(bytes, header, &mut line)?;
    Ok((line, columns))
}

fn word(bytes: &[u8], at: usize) -> Option<u32> {
    let bytes = bytes.get(at..at.checked_add(4)?)?;
    Some(u32::from_le_bytes(bytes.try_into().ok()?))
}

/// Offset of the numbers of fields and samples: two lengths, contig, position, length, quality and
/// the numbers of `INFO` fields and alleles, four bytes each.
const COUNTS_AT: usize = 28;

/// Writes the columns of the site, and the names of the fields, as those of a `VCF` line. A record of
/// which the samples do not have the usual form becomes a whole line by way of the general decoder.
fn convert(
    bytes: Vec<u8>,
    header: &vcf::Header,
    line: &mut String,
) -> Result<Option<BcfColumns>, CoreError> {
    let shared = word(&bytes, 0).and_then(|n| usize::try_from(n).ok());
    let (Some(start), Some(counts)) = (
        shared.and_then(|n| n.checked_add(8)),
        word(&bytes, COUNTS_AT),
    ) else {
        return write_general(&bytes, header, line).map(|()| None);
    };
    if start < COUNTS_AT + 4 || counts >> 24 == 0 {
        return write_general(&bytes, header, line).map(|()| None);
    }
    let mut site = bytes.get(..start).unwrap_or(&bytes).to_vec();
    let mut format = String::new();
    match BcfColumns::of_record(bytes, start, counts, header, &mut format) {
        Ok(columns) => {
            // A record without genotypes.
            for at in [4, COUNTS_AT] {
                if let Some(field) = site.get_mut(at..at + 4) {
                    field.fill(0);
                }
            }
            write_general(&site, header, line)?;
            line.push_str(&format);
            Ok(Some(columns))
        }
        Err(bytes) => write_general(&bytes, header, line).map(|()| None),
    }
}

fn write_general(bytes: &[u8], header: &vcf::Header, line: &mut String) -> Result<(), CoreError> {
    let counts = word(bytes, COUNTS_AT).unwrap_or(0);
    let shared = word(bytes, 0).and_then(|n| usize::try_from(n).ok());
    let samples = shared.and_then(|n| bytes.get(n.checked_add(8)?..));
    if samples.and_then(|s| has_field_without_values(s, counts, header)) == Some(true) {
        let text = "malformed record: a FORMAT field without a type".to_owned();
        return Err(CoreError::Codec(text));
    }
    let mut record = RecordBuf::default();
    bcf::io::Reader::from(bytes)
        .read_record_buf(header, &mut record)
        .map_err(|e| CoreError::Codec(format!("malformed record: {e}")))?;
    render_record(&record, line);
    Ok(())
}

fn render_record(record: &RecordBuf, out: &mut String) {
    out.push_str(record.reference_sequence_name());
    let pos = record.variant_start().map_or(0, usize::from);
    let _ = write!(out, "\t{pos}\t");
    push_joined(out, record.ids().as_ref().iter(), ';', |o, id| {
        o.push_str(id);
    });
    out.push('\t');
    out.push_str(record.reference_bases());
    out.push('\t');
    push_joined(
        out,
        record.alternate_bases().as_ref().iter(),
        ',',
        |o, alt| o.push_str(alt.as_deref().unwrap_or(".")),
    );
    out.push('\t');
    if let Some(q) = record.quality_score() {
        let _ = write!(out, "{q}");
    } else {
        out.push('.');
    }
    out.push('\t');
    push_joined(out, record.filters().as_ref().iter(), ';', |o, f| {
        o.push_str(f);
    });
    out.push('\t');
    let info = record.info();
    push_joined(
        out,
        info.keys().zip(info.values()),
        ';',
        |o, (key, value)| {
            o.push_str(key);
            match value {
                Some(InfoValue::Flag) => {}
                Some(v) => {
                    o.push('=');
                    push_info_value(o, v);
                }
                None => o.push_str("=."),
            }
        },
    );
    let samples = record.samples();
    if samples.keys().as_ref().is_empty() {
        return;
    }
    out.push('\t');
    push_joined(out, samples.keys().as_ref().iter(), ':', |o, k| {
        o.push_str(k);
    });
    for sample in samples.values() {
        out.push('\t');
        push_joined(out, sample.values().iter(), ':', |o, v| match v {
            Some(v) => push_sample_value(o, v),
            None => o.push('.'),
        });
    }
}

/// Appends `items` separated by `sep`, or `.` when there are none.
fn push_joined<T>(
    out: &mut String,
    items: impl Iterator<Item = T>,
    sep: char,
    mut push: impl FnMut(&mut String, T),
) {
    let mut empty = true;
    for item in items {
        if !empty {
            out.push(sep);
        }
        empty = false;
        push(out, item);
    }
    if empty {
        out.push('.');
    }
}

fn push_opt<T: std::fmt::Display>(out: &mut String, v: Option<&T>) {
    match v {
        Some(v) => {
            let _ = write!(out, "{v}");
        }
        None => out.push('.'),
    }
}

/// Appends text, escaping `sep` and the characters that would end the column.
fn push_text(out: &mut String, text: &str, sep: char) {
    for c in text.chars() {
        if c == sep || c.is_ascii_control() {
            let _ = write!(out, "%{:02X}", u32::from(c));
        } else {
            out.push(c);
        }
    }
}

fn push_info_value(out: &mut String, value: &InfoValue) {
    match value {
        InfoValue::Integer(n) => push_opt(out, Some(n)),
        InfoValue::Float(f) => push_opt(out, Some(f)),
        InfoValue::Flag => {}
        InfoValue::Character(c) => push_text(out, c.encode_utf8(&mut [0; 4]), ';'),
        InfoValue::String(s) => push_text(out, s, ';'),
        InfoValue::Array(InfoArray::Integer(xs)) => {
            push_joined(out, xs.iter(), ',', |o, v| push_opt(o, v.as_ref()));
        }
        InfoValue::Array(InfoArray::Float(xs)) => {
            push_joined(out, xs.iter(), ',', |o, v| push_opt(o, v.as_ref()));
        }
        InfoValue::Array(InfoArray::Character(xs)) => {
            push_joined(out, xs.iter(), ',', |o, v| push_opt(o, v.as_ref()));
        }
        InfoValue::Array(InfoArray::String(xs)) => push_joined(out, xs.iter(), ',', |o, v| {
            push_text(o, v.as_deref().unwrap_or("."), ';');
        }),
    }
}

fn push_sample_value(out: &mut String, value: &SampleValue) {
    match value {
        SampleValue::Integer(n) => push_opt(out, Some(n)),
        SampleValue::Float(f) => push_opt(out, Some(f)),
        SampleValue::Character(c) => push_text(out, c.encode_utf8(&mut [0; 4]), ':'),
        SampleValue::String(s) => push_text(out, s, ':'),
        SampleValue::Genotype(gt) => push_genotype(out, gt),
        SampleValue::Array(SampleArray::Integer(xs)) => {
            push_joined(out, xs.iter(), ',', |o, v| push_opt(o, v.as_ref()));
        }
        SampleValue::Array(SampleArray::Float(xs)) => {
            push_joined(out, xs.iter(), ',', |o, v| push_opt(o, v.as_ref()));
        }
        SampleValue::Array(SampleArray::Character(xs)) => {
            push_joined(out, xs.iter(), ',', |o, v| push_opt(o, v.as_ref()));
        }
        SampleValue::Array(SampleArray::String(xs)) => push_joined(out, xs.iter(), ',', |o, v| {
            push_text(o, v.as_deref().unwrap_or("."), ':');
        }),
    }
}

fn push_genotype(out: &mut String, gt: &Genotype) {
    for (i, allele) in gt.as_ref().iter().enumerate() {
        if i > 0 {
            out.push(if allele.phasing() == Phasing::Phased {
                '|'
            } else {
                '/'
            });
        }
        push_opt(out, allele.position().as_ref());
    }
}

#[cfg(test)]
#[path = "bcf_records_tests.rs"]
pub(super) mod tests;
