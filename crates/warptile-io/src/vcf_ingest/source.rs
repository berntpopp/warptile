//! Bounded readers turning `VCF`, `BGZF` `VCF`, and `BCF` input into batches of data lines. The site
//! columns of all formats go through the same parser and the same validation.

use std::borrow::Cow;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::num::NonZero;
use std::ops::Range;
use std::path::Path;

use flate2::bufread::MultiGzDecoder;
use noodles::{bcf, bgzf, vcf};
use rayon::prelude::*;
use warptile_core::CoreError;

use super::MAX_VCF_HEADER_BYTES;
use super::bcf_columns::BcfColumns;
use super::bcf_records::{line_of_record, split_records};
use super::bulk_parse::STRUCTURAL_INFO;
use super::io_helpers::{read_bcf_header_with_raw, read_bounded_header_string};
use super::pieces::{Buffer, Pieces};
use crate::vcf_header::parse_header;

/// Number of lines in a batch, as far as its size allows.
const BATCH_LINES: usize = 1024;
/// Smallest size of a batch. Short lines come in larger numbers, which costs little.
const MIN_BATCH_BYTES: usize = 1024 * 1024;

/// Largest size of a batch, with which all threads have work for each of its lines.
fn max_batch_bytes() -> usize {
    MIN_BATCH_BYTES * rayon::current_num_threads().clamp(8, 32)
}

/// Longest accepted `VCF` line or `BCF` record (`1 GiB`, about 10 million genotype columns).
/// Buffers grow with the bytes actually read, so a forged length does not allocate this much.
pub(super) const MAX_RECORD_BYTES: u64 = 1024 * 1024 * 1024;

/// The empty `BGZF` block that marks a complete file.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

/// Lines that are parsed together, with reusable buffers.
#[derive(Default)]
pub(super) struct LineBatch {
    /// Whole lines of text.
    text: Buffer,
    /// Number and place in `text` of every line that is not empty.
    places: Vec<(u64, Range<usize>)>,
    /// Lines of a `BCF` file.
    records: Vec<NumberedLine<'static>>,
}

/// One data line with its 1-based line (`VCF`) or record (`BCF`) number.
#[derive(Default)]
pub(super) struct NumberedLine<'t> {
    pub(super) number: u64,
    /// All columns, or those before the samples.
    pub(super) text: Cow<'t, str>,
    /// The samples, if `text` does not have them.
    pub(super) columns: Option<BcfColumns>,
}

impl LineBatch {
    /// Passes the lines on. Text is checked before.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for text that is no `UTF-8` or a header, and errors of `parse`.
    pub(super) fn with_lines<T>(
        &self,
        parse: impl FnOnce(&[NumberedLine<'_>]) -> Result<T, CoreError>,
    ) -> Result<T, CoreError> {
        if self.places.is_empty() {
            return parse(&self.records);
        }
        let line = |(number, place): &(u64, Range<usize>)| {
            let bytes = self.text.as_slice().get(place.clone()).unwrap_or_default();
            let failed = |e: String| at_line(CoreError::Codec(e), TEXT_UNIT, number);
            let text =
                std::str::from_utf8(bytes).map_err(|e| failed(format!("cannot read line: {e}")))?;
            if text.starts_with('#') {
                return Err(failed("header line after the first record".to_owned()));
            }
            Ok(NumberedLine {
                number: *number,
                text: text.into(),
                columns: None,
            })
        };
        let lines = self.places.par_iter().map(line).collect::<Vec<_>>();
        parse(&lines.into_iter().collect::<Result<Vec<_>, _>>()?)
    }

    /// Takes the lines out, with the errors of [`Self::with_lines`].
    ///
    /// # Errors
    /// Same as [`Self::with_lines`].
    pub(super) fn take_lines(&mut self) -> Result<Vec<NumberedLine<'static>>, CoreError> {
        if self.places.is_empty() {
            return Ok(std::mem::take(&mut self.records));
        }
        self.with_lines(|lines| {
            let owned = lines.par_iter().map(|line| NumberedLine {
                number: line.number,
                text: line.text.to_string().into(),
                columns: None,
            });
            Ok(owned.collect())
        })
    }

    pub(super) fn of_lines(lines: Vec<NumberedLine<'static>>) -> Self {
        Self {
            records: lines,
            ..Self::default()
        }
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
    body: Pieces<'r>,
    /// The file is `BCF`.
    is_bcf: bool,
    /// Names of the `INFO` fields to read from `BCF`, if not all.
    kept_info: Option<&'static [&'static str]>,
    /// Number of the last line of the last batch.
    number: u64,
    /// Bytes behind the last batch.
    rest: Buffer,
    /// Records behind the last batch.
    records: Vec<NumberedLine<'static>>,
    /// Size of the next batch.
    batch_bytes: usize,
}

const TEXT_UNIT: &str = "VCF line";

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
        let pieces = Pieces::compressed(file);
        if magic == b"BCF" {
            Self::bcf_of(pieces)
        } else {
            Self::vcf_of(pieces)
        }
    }

    /// Reads the header of an uncompressed `VCF` stream.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for an oversized or malformed header.
    pub(super) fn from_vcf<R: Read + Send + 'r>(reader: R) -> Result<Self, CoreError> {
        Self::vcf_of(Pieces::plain(reader))
    }

    fn vcf_of(reader: Pieces<'r>) -> Result<Self, CoreError> {
        let mut vcf_reader = vcf::io::Reader::new(reader);
        let raw_header = read_bounded_header_string(
            vcf_reader.header_reader(),
            MAX_VCF_HEADER_BYTES,
            "VCF header",
        )?;
        let header = parse_header(&raw_header)?;
        let number = u64::try_from(raw_header.lines().count()).unwrap_or(u64::MAX);
        Ok(Self {
            raw_header,
            header,
            is_bcf: false,
            number,
            ..Self::empty(vcf_reader.into_inner())
        })
    }

    /// Reads the header of a decompressed `BCF` stream.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for an oversized or malformed header.
    pub(super) fn from_bcf<R: Read + Send + 'r>(reader: R) -> Result<Self, CoreError> {
        Self::bcf_of(Pieces::plain(reader))
    }

    fn bcf_of(reader: Pieces<'r>) -> Result<Self, CoreError> {
        let mut bcf_reader = bcf::io::Reader::from(reader);
        let (raw_header, header) = read_bcf_header_with_raw(&mut bcf_reader)?;
        Ok(Self {
            raw_header,
            header,
            is_bcf: true,
            ..Self::empty(bcf_reader.into_inner())
        })
    }

    fn empty(body: Pieces<'r>) -> Self {
        Self {
            raw_header: String::new(),
            header: vcf::Header::default(),
            body,
            is_bcf: false,
            kept_info: None,
            number: 0,
            rest: Buffer::default(),
            records: Vec::new(),
            batch_bytes: MIN_BATCH_BYTES,
        }
    }

    /// Leaves out all `INFO` fields but [`STRUCTURAL_INFO`], where that saves time.
    pub(super) const fn drop_other_info(&mut self) {
        self.kept_info = Some(&STRUCTURAL_INFO);
    }

    /// What [`NumberedLine::number`] counts.
    pub(super) const fn unit(&self) -> &'static str {
        if self.is_bcf { "BCF record" } else { TEXT_UNIT }
    }

    /// Fills `batch` with the next data lines; `false` at end of input. Lines whose alleles can
    /// share a position are never split between batches.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for overlong, truncated, or malformed records.
    pub(super) fn next_batch(&mut self, batch: &mut LineBatch) -> Result<bool, CoreError> {
        batch.places.clear();
        let count = if self.is_bcf {
            self.next_records(batch)?
        } else {
            self.next_text(batch)?
        };
        Ok(count > 0)
    }

    /// Sets the size of the next batch after one of `count` lines with `bytes`.
    fn note_size(&mut self, count: usize, bytes: usize) {
        let wanted = (bytes / count.max(1)).saturating_mul(BATCH_LINES);
        self.batch_bytes = wanted.clamp(MIN_BATCH_BYTES, max_batch_bytes());
    }

    fn read_error(&self, e: &dyn std::fmt::Display) -> CoreError {
        let what = if self.is_bcf { "record" } else { "line" };
        let error = CoreError::Codec(format!("cannot read {what}: {e}"));
        at_line(error, self.unit(), self.number.saturating_add(1))
    }

    fn next_text(&mut self, batch: &mut LineBatch) -> Result<usize, CoreError> {
        let text = &mut batch.text;
        text.truncate(0);
        text.push(self.rest.as_slice());
        self.rest.truncate(0);
        let mut ends = Vec::new();
        let mut size = self.batch_bytes;
        let mut searched = 0;
        let cut = loop {
            let more = self.body.append(text, size);
            let more = more.map_err(|e| self.read_error(&e))?;
            let text = text.as_slice();
            add_newlines(text, searched, &mut ends);
            searched = text.len();
            if !more {
                if text.last().is_some_and(|last| *last != b'\n') {
                    ends.push(text.len());
                }
                break ends.len();
            }
            let start = ends.last().copied().unwrap_or(0);
            if u64::try_from(text.len() - start).unwrap_or(u64::MAX) >= MAX_RECORD_BYTES {
                let error = CoreError::Codec(format!("line exceeds {MAX_RECORD_BYTES} bytes"));
                let ahead = u64::try_from(ends.len()).unwrap_or(u64::MAX);
                return Err(at_line(
                    error,
                    TEXT_UNIT,
                    self.number.saturating_add(ahead).saturating_add(1),
                ));
            }
            let lines = places(&ends).map(|place| text.get(place).unwrap_or_default());
            if let Some(cut) = last_split(&lines.collect::<Vec<_>>()) {
                break cut;
            }
            size = text.len().max(size);
        };
        ends.truncate(cut);
        let end = ends.last().copied().unwrap_or(0);
        self.rest
            .push(text.as_slice().get(end..).unwrap_or_default());
        text.truncate(end);
        for mut place in places(&ends) {
            self.number = self.number.saturating_add(1);
            let line = text.as_slice().get(place.clone()).unwrap_or_default();
            let kept = line.iter().rposition(|b| !matches!(b, b'\r' | b'\n'));
            place.end = place.start + kept.map_or(0, |last| last + 1);
            if !place.is_empty() {
                batch.places.push((self.number, place));
            }
        }
        if batch.places.is_empty() && cut > 0 {
            // Nothing but empty lines.
            return self.next_text(batch);
        }
        self.note_size(cut, end);
        Ok(batch.places.len())
    }

    fn next_records(&mut self, batch: &mut LineBatch) -> Result<usize, CoreError> {
        let mut records = std::mem::take(&mut self.records);
        let mut size = self.batch_bytes;
        let cut = loop {
            let before = self.rest.as_slice().len();
            let more = self.body.append(&mut self.rest, size);
            let more = more.map_err(|e| self.read_error(&e))?;
            let read = self.rest.as_slice().len() - before;
            let (new, used) = split_records(self.rest.as_slice(), more).map_err(|e| {
                let (count, error) = e;
                at_line(
                    error,
                    "BCF record",
                    self.number.saturating_add(count).saturating_add(1),
                )
            })?;
            let (header, kept) = (&self.header, self.kept_info);
            let first = self.number.saturating_add(1);
            let new = new.par_iter().enumerate().map(|(at, place)| {
                let number = first.saturating_add(u64::try_from(at).unwrap_or(u64::MAX));
                let bytes = self.rest.as_slice().get(place.clone()).unwrap_or_default();
                line_of_record(bytes, kept, header)
                    .map(|(text, columns)| NumberedLine {
                        number,
                        text: text.into(),
                        columns,
                    })
                    .map_err(|e| at_line(e, "BCF record", number))
            });
            for record in new.collect::<Vec<_>>() {
                records.push(record?);
            }
            self.number = records.last().map_or(self.number, |r| r.number);
            self.rest.remove_first(used);
            if !more {
                break records.len();
            }
            self.note_size(records.len(), before.saturating_add(read));
            let lines: Vec<_> = records.iter().map(|r| r.text.as_bytes()).collect();
            if let Some(cut) = last_split(&lines) {
                break cut;
            }
            size = size.max(self.batch_bytes);
        };
        self.records = records.split_off(cut);
        batch.records = records;
        Ok(cut)
    }
}

/// The places of the lines that end at `ends`, with their newlines.
fn places(ends: &[usize]) -> impl Iterator<Item = Range<usize>> {
    let starts = std::iter::once(0).chain(ends.iter().copied());
    starts
        .zip(ends.iter().copied())
        .map(|(start, end)| start..end)
}

/// Appends the positions behind all newlines of `text` from `start` on.
fn add_newlines(text: &[u8], start: usize, ends: &mut Vec<usize>) {
    const PART: usize = 1 << 18;
    let parts = text.get(start..).unwrap_or_default().par_chunks(PART);
    let found = parts.enumerate().map(|(at, mut part)| {
        let mut end = start + at * PART;
        let mut found = Vec::new();
        while let Some(len) = newline_end(part) {
            end += len;
            found.push(end);
            part = part.get(len..).unwrap_or_default();
        }
        found
    });
    ends.extend(found.collect::<Vec<_>>().into_iter().flatten());
}

/// The last of `lines` that shares no position with those before, as their number.
pub(super) fn last_split(lines: &[&[u8]]) -> Option<usize> {
    let of_lines: Vec<_> = lines.par_iter().map(|line| Reach::of(line)).collect();
    let mut reach = Reach::default();
    let mut split = None;
    for (at, line) in of_lines.into_iter().enumerate() {
        let Some(line) = line else { continue };
        if at > 0 && !reach.meets(line) {
            split = Some(at);
        }
        reach.add(line);
    }
    split
}

/// Last position on a contig that an allele of the lines so far can have.
#[derive(Default)]
struct Reach<'l> {
    contig: &'l [u8],
    last: u64,
}

impl<'l> Reach<'l> {
    /// Contig, `POS`, and the last `POS` that trimming can give an allele, of a well-formed line.
    fn of(line: &'l [u8]) -> Option<(&'l [u8], u64, u64)> {
        let mut cols = line.split(|b| *b == b'\t');
        let contig = cols.next()?;
        let pos: u64 = std::str::from_utf8(cols.next()?).ok()?.parse().ok()?;
        let reference = cols.nth(1)?.len();
        let longest = cols.next()?.split(|b| *b == b',').map(<[u8]>::len).max()?;
        let shared = u64::try_from(reference.min(longest)).ok()?;
        Some((contig, pos, pos.saturating_add(shared.saturating_sub(1))))
    }

    fn add(&mut self, (contig, _, last): (&'l [u8], u64, u64)) {
        self.last = if self.contig == contig {
            self.last.max(last)
        } else {
            last
        };
        self.contig = contig;
    }

    fn meets(&self, (contig, pos, _): (&[u8], u64, u64)) -> bool {
        self.contig == contig && pos <= self.last
    }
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

/// Number of samples of the variant file `path`.
///
/// # Errors
/// Same as [`unusual_source`].
pub fn sample_count(path: &Path) -> Result<u64, CoreError> {
    let samples = VariantSource::open(path)?.header.sample_names().len();
    Ok(u64::try_from(samples).unwrap_or(u64::MAX))
}

/// What is unusual about the variant file `path` as a source of genotypes, for a warning.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors and [`CoreError::Codec`] for a malformed header.
pub fn unusual_source(path: &Path) -> Result<Vec<&'static str>, CoreError> {
    let io_err = |e: std::io::Error| CoreError::Storage(format!("read {}: {e}", path.display()));
    let header = VariantSource::open(path)?.header;
    let mut out = Vec::new();
    if header.sample_names().is_empty() {
        out.push("it has no samples, so it adds one person without genotypes");
    } else if !header.formats().contains_key("GT") {
        out.push("its header defines no genotypes (FORMAT/GT)");
    }
    let mut file = File::open(path).map_err(io_err)?;
    if !is_bgzf(path, &mut file)? {
        let mut last = Vec::new();
        file.seek(SeekFrom::End(-1)).map_err(io_err)?;
        file.read_to_end(&mut last).map_err(io_err)?;
        if last != b"\n" {
            out.push("its last line has no end, so the file may be cut off");
        }
    }
    Ok(out)
}

fn multithreaded(file: File) -> bgzf::io::MultithreadedReader<File> {
    // One worker inflates about 1 GB of text per second, which the parser can outrun.
    let cores = std::thread::available_parallelism().map_or(1, NonZero::get);
    let workers = NonZero::new(cores.min(6)).unwrap_or(NonZero::<usize>::MIN);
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
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    /// Lines of all batches with their numbers.
    fn read(text: &[u8], batch_bytes: usize) -> Result<Vec<Vec<(u64, String)>>, CoreError> {
        let mut source = VariantSource::empty(Pieces::plain(text));
        let (mut batch, mut out) = (LineBatch::default(), Vec::new());
        loop {
            source.batch_bytes = batch_bytes;
            if !source.next_batch(&mut batch)? {
                return Ok(out);
            }
            out.push(batch.with_lines(|lines| {
                let lines = lines.iter().map(|l| (l.number, l.text.to_string()));
                Ok(lines.collect())
            })?);
        }
    }

    #[test]
    fn lines_are_split_at_every_length_and_buffer_size() {
        let lengths = [1_usize, 2, 63, 64, 65, 127, 128, 129, 300];
        let text: String = lengths
            .iter()
            .map(|n| "x".repeat(*n) + if n % 2 == 0 { "\n" } else { "\r\n\n" })
            .collect();
        for size in [1, 7, 64, 100, 4096] {
            for text in [text.as_str(), text.trim_end()] {
                let lines: Vec<_> = read(text.as_bytes(), size).unwrap().concat();
                let found: Vec<_> = lines.iter().map(|l| l.1.len()).collect();
                assert_eq!(found, lengths, "{size}");
                let numbers: Vec<_> = lines.iter().map(|l| l.0).collect();
                assert_eq!(numbers, [1, 3, 4, 6, 7, 9, 11, 12, 14]);
            }
        }
        let err = read(b"ab\xff\n", 100).unwrap_err();
        assert!(
            err.to_string().contains("line 1: cannot read line"),
            "{err}"
        );
        let err = read(b"ab\n#c\n", 100).unwrap_err();
        assert!(err.to_string().contains("line 2: header line"), "{err}");
        assert_eq!(read(b"\n\n", 1).unwrap().len(), 0);
    }

    #[test]
    fn lines_that_can_share_a_position_stay_together() {
        // The deletion at 10 reaches until 13, and the next line of another contig is on its own.
        let sites = [
            "1 9 . A C",
            "1 10 . ACGT TCGA",
            "1 12 . A C",
            "1 13 . A C",
            "1 14 . A C",
            "2 14 . A C",
            "2 14 . A T",
            "2 15 . A C",
        ];
        let lines = sites.map(|s| s.replace(' ', "\t"));
        let lines: Vec<&[u8]> = lines.iter().map(String::as_bytes).collect();
        let splits: Vec<_> = (1..=8)
            .map(|n| last_split(&lines[..n]).unwrap_or(0))
            .collect();
        assert_eq!(splits, [0, 1, 1, 1, 4, 5, 5, 7]);
        let batches = read((lines.join(&b'\n')).as_slice(), 1).unwrap();
        assert_eq!(batches.iter().map(Vec::len).sum::<usize>(), 8);
    }
}
