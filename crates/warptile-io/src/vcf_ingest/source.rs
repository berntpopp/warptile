//! Bounded readers turning `VCF`, `BGZF` `VCF`, and `BCF` input into batches of `VCF` data lines,
//! so every format goes through the same parser and the same validation.

use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

use noodles::vcf::variant::RecordBuf;
use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
use noodles::vcf::variant::record_buf::info::field::value::Array as InfoArray;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::samples::sample::value::Array as SampleArray;
use noodles::vcf::variant::record_buf::samples::sample::value::Genotype;
use noodles::{bcf, bgzf, vcf};
use warptile_core::CoreError;

use super::MAX_VCF_HEADER_BYTES;
use super::io_helpers::{read_bcf_header_with_raw, read_bounded_header_string};

/// Number of data lines batched per `rayon` parallel dispatch.
pub(super) const LINE_BATCH_SIZE: usize = 64;

/// Longest accepted `VCF` line or `BCF` record (`1 GiB`, about 10 million genotype columns).
/// Buffers grow with the bytes actually read, so a forged length does not allocate this much.
const MAX_RECORD_BYTES: u64 = 1024 * 1024 * 1024;

/// The empty `BGZF` block that marks a complete file.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

/// Reusable line buffers of one batch.
pub(super) struct LineBatch {
    lines: Vec<NumberedLine>,
    len: usize,
}

/// One data line with its 1-based line (`VCF`) or record (`BCF`) number.
#[derive(Default)]
pub(super) struct NumberedLine {
    pub(super) number: u64,
    pub(super) text: String,
}

impl LineBatch {
    pub(super) fn new() -> Self {
        Self {
            lines: Vec::new(),
            len: 0,
        }
    }

    pub(super) fn lines(&self) -> &[NumberedLine] {
        self.lines.get(..self.len).unwrap_or(&[])
    }

    fn next_slot(&mut self) -> Option<&mut NumberedLine> {
        if self.lines.len() <= self.len {
            self.lines.push(NumberedLine::default());
        }
        self.lines.get_mut(self.len)
    }
}

/// Adds the line or record number to a parse error.
pub(super) fn at_line(err: CoreError, unit: &str, number: impl std::fmt::Display) -> CoreError {
    match err {
        CoreError::Codec(msg) | CoreError::InvalidAllele(msg) => {
            CoreError::Codec(format!("{unit} {number}: {msg}"))
        }
        other => CoreError::Codec(format!("{unit} {number}: {other}")),
    }
}

/// A variant file positioned after its header.
pub(super) struct VariantSource<'r> {
    pub(super) raw_header: String,
    pub(super) header: vcf::Header,
    body: Body<'r>,
    number: u64,
}

enum Body<'r> {
    Text(Box<dyn BufRead + 'r>),
    Bcf(Box<dyn Read + 'r>),
}

impl<'r> VariantSource<'r> {
    /// Opens a plain `VCF`, `BGZF` `VCF`, or `BCF` file by content.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors and [`CoreError::Codec`] for unsupported
    /// compression, a truncated `BGZF` file, or a malformed header.
    pub(super) fn open(path: &Path) -> Result<Self, CoreError> {
        let io_err =
            |e: std::io::Error| CoreError::Storage(format!("read {}: {e}", path.display()));
        let mut file = File::open(path)
            .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
        let mut probe = Vec::with_capacity(18);
        (&mut file)
            .take(18)
            .read_to_end(&mut probe)
            .map_err(io_err)?;
        file.rewind().map_err(io_err)?;
        if probe.starts_with(b"BCF") {
            return Err(CoreError::Codec(format!(
                "{} is uncompressed BCF; write it with `bcftools view -Ob`",
                path.display()
            )));
        }
        if !probe.starts_with(&[0x1f, 0x8b]) {
            return Self::from_vcf(BufReader::with_capacity(256 * 1024, file));
        }
        if probe.get(12..14) != Some(b"BC") {
            return Err(CoreError::Codec(format!(
                "{} is plain gzip, not BGZF; recompress it with `gzip -dc | bgzip`",
                path.display()
            )));
        }
        let mut tail = Vec::with_capacity(BGZF_EOF.len());
        let len = file.metadata().map_err(io_err)?.len();
        file.seek(SeekFrom::Start(len.saturating_sub(28)))
            .map_err(io_err)?;
        file.read_to_end(&mut tail).map_err(io_err)?;
        file.rewind().map_err(io_err)?;
        if tail != BGZF_EOF {
            return Err(CoreError::Codec(format!(
                "{} is truncated: the BGZF end-of-file block is missing",
                path.display()
            )));
        }
        let mut magic = Vec::with_capacity(3);
        bgzf::io::Reader::new(&mut file)
            .take(3)
            .read_to_end(&mut magic)
            .map_err(io_err)?;
        file.rewind().map_err(io_err)?;
        let inner = bgzf::io::MultithreadedReader::new(file);
        if magic == b"BCF" {
            Self::from_bcf(inner)
        } else {
            Self::from_vcf(BufReader::with_capacity(256 * 1024, inner))
        }
    }

    /// Reads the header of an uncompressed `VCF` stream.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for an oversized or malformed header.
    pub(super) fn from_vcf<R: BufRead + 'r>(reader: R) -> Result<Self, CoreError> {
        let mut vcf_reader = vcf::io::Reader::new(reader);
        let raw_header = read_bounded_header_string(
            vcf_reader.header_reader(),
            MAX_VCF_HEADER_BYTES,
            "VCF header",
        )?;
        let header: vcf::Header = raw_header
            .parse()
            .map_err(|e| CoreError::Codec(format!("VCF header parse: {e}")))?;
        let number = u64::try_from(raw_header.lines().count()).unwrap_or(u64::MAX);
        Ok(Self {
            raw_header,
            header,
            body: Body::Text(Box::new(vcf_reader.into_inner())),
            number,
        })
    }

    /// Reads the header of a decompressed `BCF` stream.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for an oversized or malformed header.
    pub(super) fn from_bcf<R: Read + 'r>(reader: R) -> Result<Self, CoreError> {
        let mut bcf_reader = bcf::io::Reader::from(reader);
        let (raw_header, header) = read_bcf_header_with_raw(&mut bcf_reader)?;
        Ok(Self {
            raw_header,
            header,
            body: Body::Bcf(Box::new(bcf_reader.into_inner())),
            number: 0,
        })
    }

    /// What [`NumberedLine::number`] counts.
    pub(super) const fn unit(&self) -> &'static str {
        match self.body {
            Body::Text(_) => "VCF line",
            Body::Bcf(_) => "BCF record",
        }
    }

    /// Fills `batch` with up to [`LINE_BATCH_SIZE`] data lines; `false` at end of input.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for overlong, truncated, or malformed records.
    pub(super) fn next_batch(&mut self, batch: &mut LineBatch) -> Result<bool, CoreError> {
        batch.len = 0;
        let unit = self.unit();
        while batch.len < LINE_BATCH_SIZE {
            let Some(slot) = batch.next_slot() else {
                break;
            };
            slot.text.clear();
            self.number = self.number.saturating_add(1);
            slot.number = self.number;
            let more = match &mut self.body {
                Body::Text(reader) => read_text_line(reader, &mut slot.text),
                Body::Bcf(reader) => read_bcf_line(reader, &self.header, &mut slot.text),
            }
            .map_err(|e| at_line(e, unit, self.number))?;
            if !more {
                break;
            }
            if !slot.text.is_empty() {
                batch.len = batch.len.saturating_add(1);
            }
        }
        Ok(batch.len > 0)
    }
}

fn read_text_line(reader: &mut dyn BufRead, line: &mut String) -> Result<bool, CoreError> {
    let n = reader
        .take(MAX_RECORD_BYTES)
        .read_line(line)
        .map_err(|e| CoreError::Codec(format!("cannot read line: {e}")))?;
    if n == 0 {
        return Ok(false);
    }
    if u64::try_from(n).unwrap_or(u64::MAX) >= MAX_RECORD_BYTES {
        return Err(CoreError::Codec(format!(
            "line exceeds {MAX_RECORD_BYTES} bytes"
        )));
    }
    line.truncate(line.trim_end_matches(['\r', '\n']).len());
    if line.starts_with('#') {
        return Err(CoreError::Codec(
            "header line after the first record".to_owned(),
        ));
    }
    Ok(true)
}

/// Reads one `BCF` record and renders it as a `VCF` line.
fn read_bcf_line(
    reader: &mut dyn Read,
    header: &vcf::Header,
    line: &mut String,
) -> Result<bool, CoreError> {
    let io_err = |e: std::io::Error| CoreError::Codec(format!("cannot read record: {e}"));
    let mut bytes = Vec::new();
    reader.take(8).read_to_end(&mut bytes).map_err(io_err)?;
    if bytes.is_empty() {
        return Ok(false);
    }
    let truncated = || CoreError::Codec("record is truncated".to_owned());
    let word = |at: usize| {
        bytes
            .get(at..at.saturating_add(4))
            .and_then(|b| b.try_into().ok())
            .map(u32::from_le_bytes)
            .map(u64::from)
            .ok_or_else(truncated)
    };
    let body_len = word(0)?.saturating_add(word(4)?);
    if body_len > MAX_RECORD_BYTES {
        return Err(CoreError::Codec(format!(
            "record length {body_len} exceeds {MAX_RECORD_BYTES} bytes"
        )));
    }
    let got = reader
        .take(body_len)
        .read_to_end(&mut bytes)
        .map_err(io_err)?;
    if u64::try_from(got).unwrap_or(0) != body_len {
        return Err(truncated());
    }
    let mut record = RecordBuf::default();
    bcf::io::Reader::from(bytes.as_slice())
        .read_record_buf(header, &mut record)
        .map_err(|e| CoreError::Codec(format!("malformed record: {e}")))?;
    render_record(&record, line);
    Ok(true)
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
