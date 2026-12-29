//! What all stages see of the sample columns of a line, whatever the format of the file.
//!
//! Samples are processed one after another, through all lines of a batch, and most cells are plain
//! hom-ref calls. Eight bytes per cell are enough for those. Only samples that get a record of their
//! own need all values, which come from the source again.

use warptile_core::{CoreError, GenotypeCall};

use super::bcf_columns::BcfColumns;
use super::fields::SampleFields;
use super::format_fields::FormatLayout;
use super::genotype::{Gt, GtCell, ListedGts};
use super::notes::IngestNotes;
use super::record::is_witness_depth;
use super::text_cells::TextColumns;

const NO_GQ: u8 = 1;
const NO_DEPTH: u8 = 1 << 1;
/// `AD` has a number for every allele.
const ALL_READS: u8 = 1 << 2;
/// `DP` is above 0.
const HAS_DEPTH: u8 = 1 << 3;
/// `AD` may support an alternate allele.
const ALT_READS: u8 = 1 << 4;
/// A value does not fit or is malformed.
const UNUSUAL: u8 = 1 << 5;

/// Genotype, quality and depth of one sample.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Cell {
    pub(super) gt: Gt,
    gq: u8,
    /// `MIN_DP`, or else `DP`.
    depth: u16,
    flags: u8,
}

/// An integer of a cell.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Number {
    Missing,
    Is(u32),
    /// Several, a negative one, or none at all.
    Other,
}

/// `AD` of a cell.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct Reads {
    entries: u32,
    /// Entries that are numbers.
    known: u32,
    /// Largest number behind the first.
    most_alt: u32,
    is_malformed: bool,
}

impl Reads {
    pub(super) fn push(&mut self, number: Number) {
        match number {
            Number::Missing => {}
            Number::Is(count) => {
                self.known += 1;
                if self.entries > 0 {
                    self.most_alt = self.most_alt.max(count);
                }
            }
            Number::Other => self.is_malformed = true,
        }
        self.entries += 1;
    }
}

/// The values of a cell that all stages may need.
#[derive(Debug, Clone, Copy)]
pub(super) struct CellValues {
    pub(super) gt: Gt,
    pub(super) gq: Number,
    pub(super) dp: Number,
    pub(super) min_dp: Number,
    pub(super) reads: Reads,
}

impl CellValues {
    /// Those of a cell without any value, on a line whose cells have the depth `dp`.
    pub(super) fn missing(dp: Option<u32>) -> Self {
        Self {
            gt: Gt::MISSING,
            gq: Number::Missing,
            dp: dp.map_or(Number::Missing, Number::Is),
            min_dp: Number::Missing,
            reads: Reads::default(),
        }
    }
}

/// Quality of a hom-ref call.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct RefQuality {
    pub(super) copies: u8,
    pub(super) gq: Option<u8>,
    pub(super) depth: Option<u32>,
}

impl Cell {
    /// The cell of a line with `alleles` alleles and witness read threshold `min_witness_ad`.
    #[inline]
    pub(super) fn new(values: &CellValues, alleles: u32, min_witness_ad: u16) -> Self {
        let CellValues {
            gt, dp, ref reads, ..
        } = *values;
        let mut flags = 0;
        let mut set = |flag: u8, on: bool| flags |= if on { flag } else { 0 };
        let gq = match values.gq {
            Number::Is(gq) => u8::try_from(gq).ok(),
            Number::Missing => {
                set(NO_GQ, true);
                Some(0)
            }
            Number::Other => None,
        };
        let depth = match (values.min_dp, dp) {
            (Number::Other, _) | (_, Number::Other) => None,
            (Number::Is(depth), _) | (_, Number::Is(depth)) => u16::try_from(depth).ok(),
            (Number::Missing, Number::Missing) => {
                set(NO_DEPTH, true);
                Some(0)
            }
        };
        set(
            UNUSUAL,
            gq.is_none() || depth.is_none() || reads.is_malformed,
        );
        set(HAS_DEPTH, matches!(dp, Number::Is(1..)));
        let is_complete = reads.known == alleles && reads.entries == alleles;
        set(ALL_READS, is_complete && !reads.is_malformed);
        let total = if let Number::Is(dp) = dp {
            Some(dp)
        } else {
            None
        };
        set(
            ALT_READS,
            reads.most_alt > 0 && is_witness_depth(reads.most_alt, total, min_witness_ad),
        );
        Self {
            gt,
            gq: gq.unwrap_or(0),
            depth: depth.unwrap_or(0),
            flags,
        }
    }

    /// A cell with nothing but a genotype, on a line without depths.
    pub(super) fn of_genotype(gt: Gt) -> Self {
        let flags = NO_GQ | NO_DEPTH;
        let (gq, depth) = (0, 0);
        Self {
            gt,
            gq,
            depth,
            flags,
        }
    }

    const fn has(self, flag: u8) -> bool {
        self.flags & flag != 0
    }

    /// `true` if `AD` has a number for every allele.
    pub(super) const fn has_all_reads(self) -> bool {
        self.has(ALL_READS)
    }

    /// `true` if `DP` is above 0.
    pub(super) const fn has_depth(self) -> bool {
        self.has(HAS_DEPTH)
    }

    /// `true` if `AD` may support an alternate allele meeting the witness threshold.
    pub(super) const fn has_alt_reads(self) -> bool {
        self.has(ALT_READS)
    }

    /// `true` if any value is unusual (missing/out-of-range/malformed).
    pub(super) const fn is_unusual(self) -> bool {
        self.has(UNUSUAL)
    }

    /// Reported `GQ`, `None` if missing.
    pub(super) const fn gq_opt(self) -> Option<u8> {
        if self.has(NO_GQ) { None } else { Some(self.gq) }
    }

    /// Reported `MIN_DP` or `DP`, `None` if missing.
    pub(super) fn depth_opt(self) -> Option<u32> {
        (!self.has(NO_DEPTH)).then(|| u32::from(self.depth))
    }

    /// `true` if `GQ`, `DP`, or `MIN_DP` is present on this cell.
    pub(super) const fn has_quality_or_depth(self) -> bool {
        self.has_depth() || !self.has(NO_GQ) || !self.has(NO_DEPTH)
    }

    /// The call, if it is a hom-ref one with usual values and without reads of other alleles.
    pub(super) fn plain_ref(self) -> Option<RefQuality> {
        let copies = self.gt.ref_copies()?;
        (!self.has(UNUSUAL | ALT_READS)).then(|| RefQuality {
            copies,
            gq: (!self.has(NO_GQ)).then_some(self.gq),
            depth: (!self.has(NO_DEPTH)).then_some(self.depth.into()),
        })
    }
}

/// The cells of a line.
pub(super) enum Cells {
    /// One for each sample.
    All(Vec<Cell>),
    /// Nothing but genotypes.
    Listed(ListedGts),
}

/// Where all values of a sample are.
enum Source<'a> {
    /// The cells have all that is needed.
    Cells,
    Text(TextColumns<'a>),
    Record(&'a BcfColumns),
}

/// The sample columns of a line.
pub(super) struct Samples<'a> {
    pub(super) cells: Cells,
    source: Source<'a>,
}

impl Samples<'static> {
    pub(super) const fn listed(list: ListedGts) -> Self {
        Self {
            cells: Cells::Listed(list),
            source: Source::Cells,
        }
    }

    /// Those of a line without samples.
    pub(super) const fn none() -> Self {
        Self {
            cells: Cells::All(Vec::new()),
            source: Source::Cells,
        }
    }
}

impl<'a> Samples<'a> {
    pub(super) const fn of_text(cells: Vec<Cell>, columns: TextColumns<'a>) -> Self {
        Self {
            cells: Cells::All(cells),
            source: Source::Text(columns),
        }
    }

    pub(super) const fn of_record(cells: Vec<Cell>, columns: &'a BcfColumns) -> Self {
        Self {
            cells: Cells::All(cells),
            source: Source::Record(columns),
        }
    }

    /// Detaches genotypes that are listed from the input.
    pub(super) fn detach(self) -> Option<Samples<'static>> {
        match self.cells {
            Cells::Listed(list) => Some(Samples::listed(list)),
            Cells::All(_) => None,
        }
    }

    pub(super) const fn list(&self) -> Option<&ListedGts> {
        match &self.cells {
            Cells::Listed(list) => Some(list),
            Cells::All(_) => None,
        }
    }

    /// The listed cells, without those that are in planes.
    pub(super) fn listed_cells(&self) -> Option<&[GtCell]> {
        self.list().map(|list| list.cells.as_slice())
    }

    /// `None` behind the last sample.
    pub(super) fn cell(&self, sample: usize) -> Option<Cell> {
        match &self.cells {
            Cells::All(cells) => cells.get(sample).copied(),
            Cells::Listed(list) => Some(Cell::of_genotype(list.get(sample))),
        }
    }

    /// Genotype of a sample, of any length; `None` if it is malformed.
    pub(super) fn genotype(&self, sample: usize, format: &FormatLayout) -> Option<GenotypeCall> {
        self.cell(sample)?.gt.call().or_else(|| match &self.source {
            Source::Cells => None,
            Source::Text(columns) => columns.genotype(sample, format),
            Source::Record(columns) => columns.genotype(sample, format),
        })
    }

    /// The number in the field at `field` of a sample.
    pub(super) fn number(&self, sample: usize, field: usize) -> Option<u32> {
        match &self.source {
            Source::Cells => None,
            Source::Text(columns) => columns.number(sample, field),
            Source::Record(columns) => columns.number(sample, field),
        }
    }

    /// All values of a sample.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for malformed values.
    pub(super) fn fields(
        &self,
        sample: usize,
        format: &FormatLayout,
        notes: &IngestNotes,
    ) -> Result<SampleFields, CoreError> {
        match &self.source {
            Source::Cells => {
                let gt = self.cell(sample).map(|c| c.gt);
                let gt = gt.filter(|gt| *gt != Gt::MISSING).and_then(Gt::call);
                Ok(gt.map_or_else(SampleFields::missing_call, SampleFields::of_genotype))
            }
            Source::Text(columns) => columns.fields(sample, format, notes),
            Source::Record(columns) => columns.fields(sample, format, notes),
        }
    }
}

#[cfg(test)]
#[path = "cells_tests.rs"]
mod tests;
