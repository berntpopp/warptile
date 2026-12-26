//! `BCF` records as `VCF` lines. Records are read one after another and written as text in parallel.

use std::collections::VecDeque;
use std::fmt::Write as _;
use std::io::Read;
use std::sync::{Arc, OnceLock};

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

use super::bcf_info::keep_info;
use super::bcf_samples::push_samples;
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
    /// `line` has only the genotypes of the samples.
    is_short: bool,
    failed: Option<CoreError>,
}

/// All columns of a record whose line has only the genotypes of the samples.
pub(super) struct FullLine {
    header: Arc<vcf::Header>,
    record: Vec<u8>,
    line: OnceLock<String>,
}

impl FullLine {
    /// Size of the record.
    pub(super) const fn len(&self) -> usize {
        self.record.len()
    }

    /// Sample columns with all fields.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for a malformed record.
    pub(super) fn samples(&self) -> Result<Option<&str>, CoreError> {
        if self.line.get().is_none() {
            let mut line = String::new();
            write_line(&self.record, &self.header, false, &mut line)?;
            // Another thread can only have written the same.
            let _ = self.line.set(line);
        }
        Ok(self.line.get().and_then(|l| l.splitn(10, '\t').nth(9)))
    }
}

/// The records of a `BCF` file.
pub(super) struct BcfRecords<'r> {
    reader: Box<dyn Read + Send + 'r>,
    ready: VecDeque<Record>,
    used: Vec<Record>,
    /// Names of the `INFO` fields to read, if not all.
    pub(super) kept_info: Option<&'static [&'static str]>,
    /// The header, if lines get only the genotypes of the samples.
    pub(super) genotypes_only: Option<Arc<vcf::Header>>,
}

impl<'r> BcfRecords<'r> {
    pub(super) fn new(reader: Box<dyn Read + Send + 'r>) -> Self {
        Self {
            reader,
            ready: VecDeque::new(),
            used: Vec::new(),
            kept_info: None,
            genotypes_only: None,
        }
    }

    /// Puts the next record into `line`, and into `full` if columns are left out; `false` at end of
    /// input.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for overlong, truncated, or malformed records, in their order.
    pub(super) fn next_line(
        &mut self,
        header: &vcf::Header,
        line: &mut String,
        full: &mut Option<FullLine>,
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
        *full = None;
        if let Some(header) = self.genotypes_only.as_ref().filter(|_| record.is_short) {
            *full = Some(FullLine {
                header: Arc::clone(header),
                record: std::mem::take(&mut record.bytes),
                line: OnceLock::new(),
            });
        }
        self.used.push(record);
        Ok(true)
    }

    fn convert_ahead(&mut self, header: &vcf::Header) {
        let mut bytes = 0_usize;
        while self.ready.len() < RECORDS_AHEAD && bytes < BYTES_AHEAD {
            let mut record = self.used.pop().unwrap_or_default();
            match read_record(&mut self.reader, &mut record.bytes) {
                Ok(true) => {}
                Ok(false) => break,
                Err(e) => record.failed = Some(e),
            }
            bytes = bytes.saturating_add(record.bytes.len());
            let failed = record.failed.is_some();
            self.ready.push_back(record);
            if failed {
                break;
            }
        }
        self.used.clear();
        let (kept_info, short) = (self.kept_info, self.genotypes_only.is_some());
        self.ready.par_iter_mut().for_each(|record| {
            if record.failed.is_none() {
                record.line.clear();
                if let Some(kept) = kept_info {
                    keep_info(&mut record.bytes, kept, header);
                }
                match write_line(&record.bytes, header, short, &mut record.line) {
                    Ok(is_short) => record.is_short = is_short,
                    Err(e) => record.failed = Some(e),
                }
            }
        });
    }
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

/// Appends the record as a `VCF` line. The genotype columns are written straight from the record if
/// they have the usual form, or else by way of the general decoder. Returns whether the samples got
/// only their genotypes, which `genotypes_only` allows.
fn write_line(
    bytes: &[u8],
    header: &vcf::Header,
    genotypes_only: bool,
    line: &mut String,
) -> Result<bool, CoreError> {
    let mut columns = String::new();
    if let (Some(shared), Some(counts)) = (word(bytes, 0), word(bytes, COUNTS_AT))
        && let Some(split) = usize::try_from(shared).ok().and_then(|n| n.checked_add(8))
        && split >= COUNTS_AT + 4
        && let Some(samples) = bytes.get(split..)
        && let Some(is_short) = push_samples(samples, counts, header, genotypes_only, &mut columns)
    {
        // A record without genotypes.
        let mut site = bytes.get(..split).unwrap_or_default().to_vec();
        for at in [4, COUNTS_AT] {
            if let Some(field) = site.get_mut(at..at + 4) {
                field.fill(0);
            }
        }
        write_general(&site, header, line)?;
        line.push_str(&columns);
        return Ok(is_short);
    }
    write_general(bytes, header, line)?;
    Ok(false)
}

fn write_general(bytes: &[u8], header: &vcf::Header, line: &mut String) -> Result<(), CoreError> {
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
