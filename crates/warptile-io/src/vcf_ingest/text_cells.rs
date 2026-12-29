//! Sample columns of a `VCF` line.

use warptile_core::{CoreError, GenotypeCall};

use super::cells::{Cell, CellValues, Number, Reads, Samples};
use super::fields::SampleFields;
use super::format_fields::{FormatLayout, Role, parse_gt_str, parse_sample_token};
use super::genotype::{Gt, ListedGts, first_hom_ref, unusual_cells};
use super::notes::IngestNotes;

/// The text of all cells.
pub(super) struct TextColumns<'a> {
    text: &'a str,
    /// Where each cell starts in `text`.
    starts: Vec<u32>,
}

impl<'a> TextColumns<'a> {
    /// Reads the columns `text` of a line with `alleles` alleles. `depth` counts for cells of a line
    /// without depths.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] for text beyond 4 GiB, which no line reaches.
    pub(super) fn read(
        text: &'a str,
        format: &FormatLayout,
        (samples, alleles): (usize, u32),
        depth: Option<u32>,
        min_witness_ad: u16,
    ) -> Result<Samples<'a>, CoreError> {
        let used = format.roles.iter().rposition(|r| *r != Role::Unused);
        let (roles, unused) = format.roles.split_at(used.map_or(0, |at| at + 1));
        let no_values = CellValues::missing(depth);
        let mut starts = Vec::with_capacity(samples);
        let mut cells = Vec::with_capacity(samples);
        let mut rest = Some(text.as_bytes());
        while let Some(cell) = rest {
            let start = u32::try_from(text.len() - cell.len());
            starts.push(start.map_err(|_| CoreError::IntegerOverflow {
                context: "sample columns",
            })?);
            let (values, next) = read_cell(cell, roles, unused.len(), no_values);
            cells.push(Cell::new(&values, alleles, min_witness_ad));
            rest = next;
        }
        Ok(Samples::of_text(cells, Self { text, starts }))
    }

    fn get(&self, sample: usize) -> Option<&'a str> {
        let place = |at: usize| usize::try_from(*self.starts.get(at)?).ok();
        // The next cell starts after a tab.
        let end = place(sample.checked_add(1)?).map_or(self.text.len(), |next| next - 1);
        self.text.get(place(sample)?..end)
    }

    fn value(&self, sample: usize, field: usize) -> Option<&'a str> {
        self.get(sample)?.split(':').nth(field)
    }

    pub(super) fn genotype(&self, sample: usize, format: &FormatLayout) -> Option<GenotypeCall> {
        parse_gt_str(self.value(sample, format.gt?)?).ok()
    }

    pub(super) fn number(&self, sample: usize, field: usize) -> Option<u32> {
        self.value(sample, field)?.parse().ok()
    }

    pub(super) fn fields(
        &self,
        sample: usize,
        format: &FormatLayout,
        notes: &IngestNotes,
    ) -> Result<SampleFields, CoreError> {
        parse_sample_token(self.get(sample).unwrap_or_default(), format, notes)
    }
}

/// Lists the genotypes of the columns `text`, whose cells start with them. `None` unless there are
/// `samples` columns with genotypes of up to two alleles, which are at most `max_allele`.
pub(super) fn list_genotypes(text: &str, samples: usize, max_allele: usize) -> Option<ListedGts> {
    let bytes = text.as_bytes();
    let gts = || {
        let cells = bytes.split(|b| *b == b'\t');
        cells.map(|cell| Gt::of_text(cell.split(|b| *b == b':').next().unwrap_or_default()))
    };
    let usual = first_hom_ref(gts());
    if bytes.len() == samples.checked_mul(4)?.checked_sub(1)?
        && let Some(list) = list_short_genotypes(bytes, usual, max_allele)
    {
        return Some(list);
    }
    let mut count = 0;
    let gts = (0..).zip(gts()).inspect(|_| count += 1);
    let list = ListedGts::new(gts, usual, max_allele);
    list.filter(|_| count == samples)
}

/// The same for cells of three bytes each.
fn list_short_genotypes(bytes: &[u8], usual: Gt, max_allele: usize) -> Option<ListedGts> {
    let separator = if usual.is_phased() { b'|' } else { b'/' };
    let (chunks, end) = bytes.as_chunks::<4>();
    let mut is_short = true;
    let cells = unusual_cells(bytes, [b'0', separator, b'0', b'\t'], [0; 4]);
    let gts = cells.map(|(sample, [cell @ .., tab])| {
        is_short &= tab == b'\t';
        (sample, Gt::of_text(&cell))
    });
    let final_gt = (u32::try_from(chunks.len()).ok()?, Gt::of_text(end));
    let list = ListedGts::new(gts.chain([final_gt]), usual, max_allele);
    list.filter(|_| is_short)
}

/// Values of the first cell of `rest`, and what follows its tab. The last `unused` of the fields
/// need no look.
fn read_cell<'t>(
    mut rest: &'t [u8],
    roles: &[Role],
    unused: usize,
    mut values: CellValues,
) -> (CellValues, Option<&'t [u8]>) {
    let mut has_more = true;
    for role in roles {
        rest = match role {
            Role::Gt => {
                let (gt, after) = split_value(rest);
                values.gt = Gt::of_text(gt);
                after
            }
            Role::Gq => read_number(rest, &mut values.gq),
            Role::Dp => read_number(rest, &mut values.dp),
            Role::MinDp => read_number(rest, &mut values.min_dp),
            Role::Ad => {
                let (reads, after) = split_value(rest);
                values.reads = reads_of_text(reads);
                after
            }
            Role::Unused => split_value(rest).1,
        };
        has_more = matches!(rest, [b':', ..]);
        if !has_more {
            break;
        }
        rest = rest.get(1..).unwrap_or_default();
    }
    let end = memchr::memchr(b'\t', rest);
    let (tail, next) = match end {
        Some(end) => (rest.get(..end), rest.get(end + 1..)),
        None => (Some(rest), None),
    };
    // More fields than names are an error, which is reported where all values are read.
    let fields = tail.unwrap_or_default().iter().filter(|b| **b == b':');
    if has_more && fields.count() >= unused {
        values.gt = Gt::LONG;
    }
    (values, next)
}

/// The first value of `rest`, and what follows from its separator on.
#[inline]
fn split_value(rest: &[u8]) -> (&[u8], &[u8]) {
    let end = memchr::memchr2(b':', b'\t', rest);
    rest.split_at_checked(end.unwrap_or(rest.len()))
        .unwrap_or((rest, &[]))
}

/// Reads the first value of `rest` into `to` and returns what follows.
#[inline]
fn read_number<'t>(rest: &'t [u8], to: &mut Number) -> &'t [u8] {
    if let Some((number, after)) = split_number(rest)
        && matches!(after, [] | [b':' | b'\t', ..])
    {
        *to = number;
        return after;
    }
    let (value, after) = split_value(rest);
    *to = number_of_text(value);
    after
}

/// The digits that `text` starts with as a number, if they are no more than nine, or its `.`, and
/// what follows.
#[inline]
fn split_number(text: &[u8]) -> Option<(Number, &[u8])> {
    if let [b'.', after @ ..] = text {
        return Some((Number::Missing, after));
    }
    let (mut number, mut rest) = (0_u32, text);
    while let [digit @ b'0'..=b'9', after @ ..] = rest {
        // Too many digits can overflow, but then the number is not used.
        number = number
            .wrapping_mul(10)
            .wrapping_add(u32::from(digit - b'0'));
        rest = after;
    }
    (1..=9)
        .contains(&(text.len() - rest.len()))
        .then_some((Number::Is(number), rest))
}

pub(super) fn reads_of_text(text: &[u8]) -> Reads {
    let mut reads = Reads::default();
    if matches!(text, [] | b".") {
        return reads;
    }
    let entries = text.split(|b| *b == b',');
    entries.for_each(|entry| reads.push(number_of_text(entry)));
    reads
}

/// An integer as [`parse_u32_opt`](super::bulk_parse::parse_u32_opt) reads it.
pub(super) fn number_of_text(text: &[u8]) -> Number {
    match text {
        [] | [b'.'] => Number::Missing,
        _ => {
            if let Some((number, [])) = split_number(text) {
                return number;
            }
            let text = std::str::from_utf8(text).ok();
            let number = text.and_then(|t| t.parse().ok());
            number.map_or(Number::Other, Number::Is)
        }
    }
}
