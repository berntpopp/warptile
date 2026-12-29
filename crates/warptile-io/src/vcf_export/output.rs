//! Output of the `VCF` and `BCF` writers, and the `.tbi` or `.csi` index of its records.

use std::collections::VecDeque;
use std::io::{self, Write};

use noodles::core::Position;
use noodles::csi::binning_index::index::ReferenceSequence;
use noodles::csi::binning_index::index::header::{
    Builder as HeaderBuilder, ReferenceSequenceNames,
};
use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles::csi::binning_index::index::reference_sequence::index::{BinnedIndex, LinearIndex};
use noodles::csi::binning_index::{BinningIndex as _, Indexer, ReferenceSequence as _};
use noodles::{csi, tabix};
use warptile_core::CoreError;

use super::cohort::{CohortVcfFormat, write_err};
use super::parallel_bgzf::{BlockStarts, ParallelBgzf};

/// Bits of the smallest bin.
const MIN_SHIFT: u8 = 14;
/// Levels of bins of a `.tbi`, which end at [`TABIX_END`].
const TABIX_DEPTH: u8 = 5;
const TABIX_END: u32 = 1 << 29;

/// Index format selector for BGZF-compressed `VCF` and `BCF` exports (#34).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum IndexFormat {
    /// Emit `.tbi` for `VCF.gz` when all coordinates are `<= 512 Mb`, `.csi` for `> 512 Mb` or `BCF`.
    #[default]
    Auto,
    /// Force Tabix `.tbi` (requires `VCF.gz` and all coordinates `<= 512 Mb`).
    Tbi,
    /// Force Coordinate-Sorted Index `.csi` (works for both `VCF.gz` and `BCF`, including `> 512 Mb`).
    Csi,
}

/// Index of an exported file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FileIndex {
    /// `tbi` or `csi`, to add to the name of the file.
    pub extension: &'static str,
    /// Content.
    pub bytes: Vec<u8>,
}

enum Sink<W: Write> {
    Plain(W),
    Bgzf(ParallelBgzf<W>),
}

/// Destination of an export.
pub(super) struct Output<W: Write> {
    sink: Sink<W>,
    format: CohortVcfFormat,
    index: Option<RecordIndex>,
}

impl<W: Write> Output<W> {
    pub(super) fn new(writer: W, format: CohortVcfFormat) -> Self {
        let sink = match format {
            CohortVcfFormat::Vcf => Sink::Plain(writer),
            CohortVcfFormat::VcfGz | CohortVcfFormat::Bcf => Sink::Bgzf(ParallelBgzf::new(writer)),
        };
        Self {
            sink,
            format,
            index: None,
        }
    }

    pub(super) fn put(&mut self, bytes: &[u8]) -> Result<(), CoreError> {
        self.write_all(bytes).map_err(|e| write_err(&e))
    }

    /// Starts an index for records up to `end`, unless the output is plain text.
    pub(super) fn start_index(&mut self, end: u32) {
        if matches!(self.sink, Sink::Bgzf(_)) {
            self.index = RecordIndex::new(end, IndexFormat::Auto);
        }
    }

    /// Starts an index in an explicit [`IndexFormat`] (`Auto`, `Tbi`, or `Csi`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `Tbi` is requested for `BCF` or for coordinates exceeding
    /// the Tabix `512 Mb` (`2^29`) limit.
    pub(super) fn start_index_with_format(
        &mut self,
        end: u32,
        index_format: IndexFormat,
    ) -> Result<(), CoreError> {
        if !matches!(self.sink, Sink::Bgzf(_)) {
            return Ok(());
        }
        if index_format == IndexFormat::Tbi {
            if self.format == CohortVcfFormat::Bcf {
                return Err(CoreError::Codec(
                    "BCF files cannot use a Tabix (.tbi) index; use --write-index csi".to_owned(),
                ));
            }
            if end > TABIX_END {
                return Err(CoreError::Codec(format!(
                    "coordinate {end} exceeds the Tabix (.tbi) 512 Mb limit ({TABIX_END}); use \
                     --write-index csi"
                )));
            }
        }
        self.index = RecordIndex::new(end, index_format);
        Ok(())
    }

    /// Uncompressed bytes written so far; stays 0 for plain text, which has no index.
    pub(super) const fn position(&self) -> u64 {
        match &self.sink {
            Sink::Plain(_) => 0,
            Sink::Bgzf(w) => w.position(),
        }
    }

    /// Notes `count` records on `contig`, written since `from`. They start at `span.0` and end
    /// before `span.1` or earlier.
    pub(super) fn index_records(&mut self, contig: &str, span: (u32, u32), count: u64, from: u64) {
        if let (Some(index), Sink::Bgzf(out)) = (&mut self.index, &self.sink) {
            index.add(contig, span, count, (from, out.position()));
            index.settle(out.starts());
        }
    }

    /// Ends the stream. `contigs` are those of the header. The index is missing if it was not asked
    /// for or if the records are not sorted.
    pub(super) fn finish<'a>(
        self,
        contigs: impl Iterator<Item = &'a str>,
    ) -> Result<(W, Option<FileIndex>), CoreError> {
        let bgzf = match self.sink {
            Sink::Plain(writer) => return Ok((writer, None)),
            Sink::Bgzf(bgzf) => bgzf,
        };
        let (writer, starts) = bgzf.finish_with_starts().map_err(|e| write_err(&e))?;
        let index = self.index.and_then(|mut index| {
            index.settle(&starts);
            let header = (self.format == CohortVcfFormat::Bcf).then_some(contigs);
            index.is_sorted.then(|| index.build(header))
        });
        let index = index
            .transpose()
            .map_err(|e| CoreError::Storage(format!("index of the export: {e}")))?;
        Ok((writer, index))
    }
}

impl<W: Write> Write for Output<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match &mut self.sink {
            Sink::Plain(w) => w.write(buf),
            Sink::Bgzf(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match &mut self.sink {
            Sink::Plain(w) => w.flush(),
            Sink::Bgzf(w) => w.flush(),
        }
    }
}

/// Records whose blocks may not be written yet.
struct Waiting {
    contig: usize,
    span: (u32, u32),
    count: u64,
    bytes: (u64, u64),
}

/// Collects the places of records while they are written.
struct RecordIndex {
    indexer: Indexer<LinearIndex>,
    depth: u8,
    index_format: IndexFormat,
    /// Contigs with records, in the order of the file.
    names: Vec<String>,
    waiting: VecDeque<Waiting>,
    is_sorted: bool,
}

impl RecordIndex {
    fn new(end: u32, index_format: IndexFormat) -> Option<Self> {
        // One more level holds all positions of 32 bits.
        let depth = TABIX_DEPTH + u8::from(end > TABIX_END);
        Some(Self {
            indexer: Indexer::new(MIN_SHIFT, depth)?,
            depth,
            index_format,
            names: Vec::new(),
            waiting: VecDeque::new(),
            is_sorted: true,
        })
    }

    fn add(&mut self, contig: &str, span: (u32, u32), count: u64, bytes: (u64, u64)) {
        if self.names.last().is_none_or(|last| last != contig) {
            self.is_sorted &= !self.names.iter().any(|name| name == contig);
            self.names.push(contig.to_owned());
        }
        if self.is_sorted {
            self.waiting.push_back(Waiting {
                contig: self.names.len().saturating_sub(1),
                span,
                count,
                bytes,
            });
        }
    }

    /// Indexes the records whose blocks are written.
    fn settle(&mut self, starts: &BlockStarts) {
        while let Some(next) = self.waiting.front()
            && let (Some(from), Some(to)) =
                (starts.resolve(next.bytes.0), starts.resolve(next.bytes.1))
        {
            // One-based and inclusive.
            let end = usize::try_from(next.span.1.max(next.span.0.saturating_add(1)));
            let end = end.ok().and_then(Position::new);
            let start = usize::try_from(next.span.0).ok();
            let start = start.and_then(|p| Position::new(p.saturating_add(1)));
            let place = start.zip(end).map(|(s, e)| (next.contig, s, e, true));
            for _ in 0..next.count {
                let added = self.indexer.add_record(place, Chunk::new(from, to));
                self.is_sorted &= added.is_ok();
            }
            self.waiting.pop_front();
        }
    }

    /// The file. A `BCF` index lists the contigs by their place in the header, others by name.
    fn build<'a>(self, header: Option<impl Iterator<Item = &'a str>>) -> io::Result<FileIndex> {
        let names: ReferenceSequenceNames =
            self.names.iter().map(|n| n.as_bytes().into()).collect();
        let vcf = HeaderBuilder::vcf().set_reference_sequence_names(names);
        let index = self.indexer.set_header(vcf.build()).build(self.names.len());
        let write_tbi =
            header.is_none() && self.depth == TABIX_DEPTH && self.index_format != IndexFormat::Csi;
        if write_tbi {
            let mut writer = tabix::io::Writer::new(Vec::new());
            writer.write_index(&index)?;
            let bytes = writer.into_inner().finish()?;
            return Ok(FileIndex {
                extension: "tbi",
                bytes,
            });
        }
        let used = index.reference_sequences().iter();
        let mut used: Vec<_> = used.map(|s| with_bin_offsets(s, self.depth)).collect();
        let mut builder = csi::Index::builder()
            .set_min_shift(MIN_SHIFT)
            .set_depth(self.depth)
            .set_unplaced_unmapped_record_count(0);
        if let Some(header) = header {
            let empty = || ReferenceSequence::new(<_>::default(), BinnedIndex::default(), None);
            let place = |name| self.names.iter().position(|n| n == name);
            let all = header.map(|name| {
                let used = place(name).and_then(|i| used.get_mut(i));
                used.map_or_else(empty, |s| std::mem::replace(s, empty()))
            });
            builder = builder.set_reference_sequences(all.collect());
        } else {
            builder = builder.set_reference_sequences(used);
            if let Some(vcf) = index.header() {
                builder = builder.set_header(vcf.clone());
            }
        }
        let mut writer = csi::io::Writer::new(Vec::new());
        writer.write_index(&builder.build())?;
        Ok(FileIndex {
            extension: "csi",
            bytes: writer.into_inner().finish()?,
        })
    }
}

/// The offset of a bin is that of the first record that overlaps the start of the bin, as a
/// `.tbi` has it for each window. The bins of [`BinnedIndex`] only know their own records, so that a
/// search would miss a longer record that starts before.
fn with_bin_offsets(
    sequence: &ReferenceSequence<LinearIndex>,
    depth: u8,
) -> ReferenceSequence<BinnedIndex> {
    let offset = |&id: &usize| {
        let (mut first, mut shift) = (0_usize, 3 * u32::from(depth));
        while id > first.saturating_mul(8) {
            first = first.saturating_mul(8).saturating_add(1);
            shift = shift.saturating_sub(3);
        }
        let window = id.saturating_sub(first) << shift;
        let offset = sequence.index().get(window).copied();
        (id, offset.unwrap_or_default())
    };
    let offsets = sequence.bins().keys().map(offset).collect();
    ReferenceSequence::new(
        sequence.bins().clone(),
        offsets,
        sequence.metadata().cloned(),
    )
}
