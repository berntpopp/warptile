//! Bounded readers turning `VCF`, `BGZF` `VCF`, and `BCF` input into batches of `VCF` data lines,
//! so every format goes through the same parser and the same validation.

use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufRead, BufReader, ErrorKind, Read, Seek, SeekFrom};
use std::num::NonZero;
use std::path::Path;

use flate2::bufread::MultiGzDecoder;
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

/// Number of data lines batched per `rayon` parallel dispatch, unless they are long.
const LINE_BATCH_SIZE: usize = 1024;
/// Text size at which a batch is complete with fewer lines.
const LINE_BATCH_BYTES: usize = 16 * 1024 * 1024;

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
    /// Line read beyond the end of the last batch.
    pending: Option<NumberedLine>,
}

enum Body<'r> {
    Text(Box<dyn BufRead + Send + 'r>),
    Bcf(Box<dyn Read + Send + 'r>),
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
        if !is_bgzf(path, &mut file)? {
            return Self::from_vcf(BufReader::with_capacity(256 * 1024, file));
        }
        let mut magic = Vec::with_capacity(3);
        bgzf::io::Reader::new(&mut file)
            .take(3)
            .read_to_end(&mut magic)
            .map_err(io_err)?;
        file.rewind().map_err(io_err)?;
        let inner = multithreaded(file);
        if magic == b"BCF" {
            Self::from_bcf(inner)
        } else {
            Self::from_vcf(inner)
        }
    }

    /// Reads the header of an uncompressed `VCF` stream.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for an oversized or malformed header.
    pub(super) fn from_vcf<R: BufRead + Send + 'r>(reader: R) -> Result<Self, CoreError> {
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
            pending: None,
        })
    }

    /// Reads the header of a decompressed `BCF` stream.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for an oversized or malformed header.
    pub(super) fn from_bcf<R: Read + Send + 'r>(reader: R) -> Result<Self, CoreError> {
        let mut bcf_reader = bcf::io::Reader::from(reader);
        let (raw_header, header) = read_bcf_header_with_raw(&mut bcf_reader)?;
        Ok(Self {
            raw_header,
            header,
            body: Body::Bcf(Box::new(bcf_reader.into_inner())),
            number: 0,
            pending: None,
        })
    }

    /// What [`NumberedLine::number`] counts.
    pub(super) const fn unit(&self) -> &'static str {
        match self.body {
            Body::Text(_) => "VCF line",
            Body::Bcf(_) => "BCF record",
        }
    }

    /// Fills `batch` with about [`LINE_BATCH_SIZE`] data lines; `false` at end of input. Lines whose
    /// alleles can share a position are never split between batches.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for overlong, truncated, or malformed records.
    pub(super) fn next_batch(&mut self, batch: &mut LineBatch) -> Result<bool, CoreError> {
        batch.len = 0;
        let mut bytes = 0_usize;
        while batch.len < LINE_BATCH_SIZE && bytes < LINE_BATCH_BYTES {
            let Some(slot) = batch.next_slot() else {
                break;
            };
            if !self.next_line(slot)? {
                return Ok(batch.len > 0);
            }
            bytes = bytes.saturating_add(slot.text.len());
            batch.len = batch.len.saturating_add(1);
        }
        let mut reach = Reach::default();
        batch.lines().iter().for_each(|l| reach.add(&l.text));
        while let Some(slot) = batch.next_slot() {
            if !self.next_line(slot)? {
                break;
            }
            if !reach.meets(&slot.text) {
                self.pending = Some(std::mem::take(slot));
                break;
            }
            reach.add(&slot.text);
            batch.len = batch.len.saturating_add(1);
        }
        Ok(batch.len > 0)
    }

    /// Reads the next line that is not empty into `slot`; `false` at end of input.
    fn next_line(&mut self, slot: &mut NumberedLine) -> Result<bool, CoreError> {
        if let Some(line) = self.pending.take() {
            *slot = line;
            return Ok(true);
        }
        let unit = self.unit();
        loop {
            slot.text.clear();
            self.number = self.number.saturating_add(1);
            slot.number = self.number;
            let more = match &mut self.body {
                Body::Text(reader) => read_text_line(reader, &mut slot.text),
                Body::Bcf(reader) => read_bcf_line(reader, &self.header, &mut slot.text),
            }
            .map_err(|e| at_line(e, unit, self.number))?;
            if !more {
                return Ok(false);
            }
            if !slot.text.is_empty() {
                return Ok(true);
            }
        }
    }
}

/// Last position on a contig that an allele of the lines so far can have.
#[derive(Default)]
struct Reach {
    contig: String,
    last: u64,
}

impl Reach {
    /// Contig, `POS`, and the last `POS` that trimming can give an allele, of a well-formed line.
    fn of(line: &str) -> Option<(&str, u64, u64)> {
        let mut cols = line.split('\t');
        let contig = cols.next()?;
        let pos: u64 = cols.next()?.parse().ok()?;
        let reference = cols.nth(1)?.len();
        let longest = cols.next()?.split(',').map(str::len).max()?;
        let shared = u64::try_from(reference.min(longest)).ok()?;
        Some((contig, pos, pos.saturating_add(shared.saturating_sub(1))))
    }

    fn add(&mut self, line: &str) {
        let Some((contig, _, last)) = Self::of(line) else {
            return;
        };
        if self.contig == contig {
            self.last = self.last.max(last);
        } else {
            contig.clone_into(&mut self.contig);
            self.last = last;
        }
    }

    fn meets(&self, line: &str) -> bool {
        Self::of(line).is_some_and(|(contig, pos, _)| self.contig == contig && pos <= self.last)
    }
}

fn read_text_line(reader: &mut dyn BufRead, line: &mut String) -> Result<bool, CoreError> {
    let failed = |e: &dyn std::fmt::Display| CoreError::Codec(format!("cannot read line: {e}"));
    let mut bytes = std::mem::take(line).into_bytes();
    bytes.clear();
    loop {
        let input = match reader.fill_buf() {
            Err(e) if e.kind() == ErrorKind::Interrupted => continue,
            input => input.map_err(|e| failed(&e))?,
        };
        let end = newline_end(input);
        let taken = input.get(..end.unwrap_or(input.len())).unwrap_or(input);
        bytes.extend_from_slice(taken);
        let count = taken.len();
        reader.consume(count);
        if u64::try_from(bytes.len()).unwrap_or(u64::MAX) >= MAX_RECORD_BYTES {
            return Err(CoreError::Codec(format!(
                "line exceeds {MAX_RECORD_BYTES} bytes"
            )));
        }
        if end.is_some() || count == 0 {
            break;
        }
    }
    if bytes.is_empty() {
        return Ok(false);
    }
    while bytes.pop_if(|b| matches!(b, b'\r' | b'\n')).is_some() {}
    *line = String::from_utf8(bytes).map_err(|e| failed(&e.utf8_error()))?;
    if line.starts_with('#') {
        return Err(CoreError::Codec(
            "header line after the first record".to_owned(),
        ));
    }
    Ok(true)
}

/// Position after the first newline. Whole blocks are compared at once, which vectorises.
fn newline_end(bytes: &[u8]) -> Option<usize> {
    let has_newline = |block: &[u8; 64]| {
        let any = block.iter().fold(0, |any, b| any | u8::from(*b == b'\n'));
        any != 0
    };
    let skipped = bytes.as_chunks().0.iter().take_while(|b| !has_newline(b));
    let skipped = skipped.count() * 64;
    let at = bytes.get(skipped..)?.iter().position(|b| *b == b'\n')?;
    Some(skipped + at + 1)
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

/// First bytes of a `gzip` member, with which `BGZF` starts too.
const GZIP: [u8; 2] = [0x1f, 0x8b];

/// The first bytes of `file`, which is rewound.
fn read_probe(path: &Path, file: &mut File) -> Result<Vec<u8>, CoreError> {
    let io_err = |e: std::io::Error| CoreError::Storage(format!("read {}: {e}", path.display()));
    let mut probe = Vec::with_capacity(18);
    file.take(18).read_to_end(&mut probe).map_err(io_err)?;
    file.rewind().map_err(io_err)?;
    Ok(probe)
}

/// Whether a `gzip` header has the field of `BGZF`.
fn names_bgzf(probe: &[u8]) -> bool {
    probe.get(12..14) == Some(b"BC")
}

/// Whether `file`, which is read from its start, is `BGZF`; `false` for uncompressed text.
fn is_bgzf(path: &Path, file: &mut File) -> Result<bool, CoreError> {
    let io_err = |e: std::io::Error| CoreError::Storage(format!("read {}: {e}", path.display()));
    let probe = read_probe(path, file)?;
    if probe.starts_with(b"BCF") {
        return Err(CoreError::Codec(format!(
            "{} is uncompressed BCF; write it with `bcftools view -Ob`",
            path.display()
        )));
    }
    if !probe.starts_with(&GZIP) {
        return Ok(false);
    }
    if !names_bgzf(&probe) {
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
    Ok(true)
}

fn multithreaded(file: File) -> bgzf::io::MultithreadedReader<File> {
    // One worker inflates about 1 GB of text per second, which the parser can outrun.
    let cores = std::thread::available_parallelism().map_or(1, NonZero::get);
    let workers = NonZero::new(cores.div_ceil(2).min(4)).unwrap_or(NonZero::<usize>::MIN);
    bgzf::io::MultithreadedReader::with_worker_count(workers, file)
}

/// Opens a text file that can be compressed with `bgzip` or `gzip`. A truncated `gzip` file gives an
/// error when its end is read.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors and [`CoreError::Codec`] on a truncated `BGZF` file.
pub fn open_text(path: &Path) -> Result<Box<dyn BufRead + Send>, CoreError> {
    let mut file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
    let probe = read_probe(path, &mut file)?;
    Ok(if probe.starts_with(&GZIP) && !names_bgzf(&probe) {
        let text = MultiGzDecoder::new(BufReader::with_capacity(256 * 1024, file));
        Box::new(BufReader::with_capacity(256 * 1024, text))
    } else if is_bgzf(path, &mut file)? {
        Box::new(multithreaded(file))
    } else {
        Box::new(BufReader::with_capacity(256 * 1024, file))
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn lines_are_split_at_every_length_and_buffer_size() {
        let lengths = [1_usize, 2, 63, 64, 65, 127, 128, 129, 300];
        let text: String = lengths
            .iter()
            .map(|n| "x".repeat(*n) + if n % 2 == 0 { "\n" } else { "\r\n" })
            .collect();
        for capacity in [1, 7, 64, 100, 4096] {
            for text in [text.as_str(), text.trim_end()] {
                let mut reader = BufReader::with_capacity(capacity, text.as_bytes());
                let mut line = String::from("old");
                for n in lengths {
                    assert!(read_text_line(&mut reader, &mut line).unwrap());
                    assert_eq!(line, "x".repeat(n), "buffer {capacity}");
                }
                assert!(!read_text_line(&mut reader, &mut line).unwrap());
            }
        }
        let mut invalid = &b"ab\xff\n"[..];
        let err = read_text_line(&mut invalid, &mut String::new()).unwrap_err();
        assert!(err.to_string().contains("cannot read line"), "{err}");
    }
}
