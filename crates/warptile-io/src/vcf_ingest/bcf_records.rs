//! `BCF` records as the site columns of a `VCF` line and the columns of the samples. Records are read
//! one after another and converted in parallel.

use std::collections::VecDeque;
use std::fmt::Write as _;
use std::io::Read;
use std::panic::resume_unwind;
use std::thread;

use noodles::vcf::variant::RecordBuf;
use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
use noodles::vcf::variant::record_buf::info::field::value::Array as InfoArray;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::samples::sample::value::Array as SampleArray;
use noodles::vcf::variant::record_buf::samples::sample::value::Genotype;
use noodles::{bcf, vcf};
use rayon::prelude::*;
use warptile_core::CoreError;

use super::bcf_columns::{BcfColumns, has_field_without_values};
use super::bcf_info::keep_info;
use super::source::MAX_RECORD_BYTES;

/// Records converted at once, unless they are long.
const RECORDS_AHEAD: usize = 1024;
/// Size at which records are converted at once with fewer of them. Text is a few times longer.
const BYTES_AHEAD: usize = 8 * 1024 * 1024;

/// Buffers of one record.
#[derive(Default)]
struct Record {
    bytes: Vec<u8>,
    line: String,
    columns: Option<BcfColumns>,
    failed: Option<CoreError>,
}

/// The records of a `BCF` file.
pub(super) struct BcfRecords<'r> {
    reader: Box<dyn Read + Send + 'r>,
    ready: VecDeque<Record>,
    /// Records that are not converted yet.
    next: Vec<Record>,
    /// Nothing was read yet.
    unread: bool,
    used: Vec<Record>,
    /// Names of the `INFO` fields to read, if not all.
    pub(super) kept_info: Option<&'static [&'static str]>,
}

impl<'r> BcfRecords<'r> {
    pub(super) fn new(reader: Box<dyn Read + Send + 'r>) -> Self {
        Self {
            reader,
            ready: VecDeque::new(),
            next: Vec::new(),
            unread: true,
            used: Vec::new(),
            kept_info: None,
        }
    }

    /// Puts the next record into `line`, and its samples into `columns` unless `line` has them;
    /// `false` at end of input.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for overlong, truncated, or malformed records, in their order.
    pub(super) fn next_line(
        &mut self,
        header: &vcf::Header,
        line: &mut String,
        columns: &mut Option<BcfColumns>,
    ) -> Result<bool, CoreError> {
        if self.ready.is_empty() {
            self.convert_ahead(header);
        }
        let Some(mut record) = self.ready.pop_front() else {
            return Ok(false);
        };
        if let Some(e) = record.failed.take() {
            return Err(e);
        }
        std::mem::swap(line, &mut record.line);
        if let Some(done) = std::mem::replace(columns, record.columns.take()) {
            record.bytes = done.into_record();
        }
        self.used.push(record);
        Ok(true)
    }

    /// Converts the records read last, and reads the ones after them meanwhile.
    fn convert_ahead(&mut self, header: &vcf::Header) {
        if self.unread {
            self.unread = false;
            self.next = read_ahead(&mut self.reader, std::mem::take(&mut self.used));
        }
        let mut records = std::mem::take(&mut self.next);
        let is_last = records.is_empty() || records.iter().any(|r| r.failed.is_some());
        let kept_info = self.kept_info;
        let (reader, used) = (&mut self.reader, std::mem::take(&mut self.used));
        // Reading mostly waits for other threads, so it gets a thread of its own.
        self.next = thread::scope(|scope| {
            let next = (!is_last).then(|| scope.spawn(|| read_ahead(reader, used)));
            records.par_iter_mut().for_each(|record| {
                if record.failed.is_none() {
                    record.line.clear();
                    if let Some(kept) = kept_info {
                        keep_info(&mut record.bytes, kept, header);
                    }
                    let bytes = std::mem::take(&mut record.bytes);
                    match convert(bytes, header, &mut record.line) {
                        Ok(columns) => record.columns = columns,
                        Err(e) => record.failed = Some(e),
                    }
                }
            });
            let next = next.map(|next| next.join().unwrap_or_else(|e| resume_unwind(e)));
            next.unwrap_or_default()
        });
        self.ready = records.into();
    }
}

/// Reads the next records into the buffers `used`: none at the end, and nothing after an error.
fn read_ahead(reader: &mut dyn Read, mut used: Vec<Record>) -> Vec<Record> {
    let mut records = Vec::new();
    let mut bytes = 0_usize;
    while records.len() < RECORDS_AHEAD && bytes < BYTES_AHEAD {
        let mut record = used.pop().unwrap_or_default();
        match read_record(reader, &mut record.bytes) {
            Ok(true) => {}
            Ok(false) => break,
            Err(e) => record.failed = Some(e),
        }
        bytes = bytes.saturating_add(record.bytes.len());
        let failed = record.failed.is_some();
        records.push(record);
        if failed {
            break;
        }
    }
    records
}

/// Reads one record with its two lengths into `bytes`; `false` at end of input.
fn read_record(reader: &mut dyn Read, bytes: &mut Vec<u8>) -> Result<bool, CoreError> {
    let io_err = |e: std::io::Error| CoreError::Codec(format!("cannot read record: {e}"));
    bytes.clear();
    reader.take(8).read_to_end(bytes).map_err(io_err)?;
    if bytes.is_empty() {
        return Ok(false);
    }
    let truncated = || CoreError::Codec("record is truncated".to_owned());
    let length = |at| word(bytes, at).map(u64::from).ok_or_else(truncated);
    let body_len = length(0)?.saturating_add(length(4)?);
    if body_len > MAX_RECORD_BYTES {
        return Err(CoreError::Codec(format!(
            "record length {body_len} exceeds {MAX_RECORD_BYTES} bytes"
        )));
    }
    let got = reader.take(body_len).read_to_end(bytes).map_err(io_err)?;
    if u64::try_from(got).unwrap_or(0) != body_len {
        return Err(truncated());
    }
    Ok(true)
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
