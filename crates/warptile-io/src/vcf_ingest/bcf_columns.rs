//! Sample columns of a `BCF` record. All values are checked once and read where they are needed.

use std::borrow::Cow;
use std::fmt::Write as _;

use noodles::vcf;
use noodles::vcf::header::record::value::Map;
use noodles::vcf::header::record::value::map::format::{Number as Count, Type};
use warptile_core::bits::numbers;
use warptile_core::{CoreError, GenotypeCall};

use super::cells::{Cell, CellValues, Number, Reads, Samples};
use super::fields::SampleFields;
use super::format_fields::{FormatLayout, Role, Value, parse_gt_str, parse_values};
use super::genotype::{Gt, ListedGts, first_hom_ref};
use super::gt_planes::{GtPlanes, planes_of_codes};
use super::notes::IngestNotes;
use super::text_cells::{number_of_text, reads_of_text};

/// Samples whose values are collected at once, which fit the cache.
const SAMPLES_AT_ONCE: usize = 256;
/// Marks the end of the genotype of a sample with fewer alleles than others.
const GT_END: u8 = 0x81;
const FLOAT_MISSING: u32 = 0x7f80_0001;
const FLOAT_END: u32 = 0x7f80_0002;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Genotype,
    Int8,
    Int16,
    Int32,
    Float,
    Text,
}

/// Values of one `FORMAT` field.
struct Column {
    kind: Kind,
    /// Place in the record.
    start: usize,
    /// Bytes per sample.
    stride: usize,
}

/// A record whose sample columns have the usual form.
pub(super) struct BcfColumns {
    record: Vec<u8>,
    samples: usize,
    columns: Vec<Column>,
}

impl BcfColumns {
    /// Finds the columns of `record`, which start at `start`, and appends the names of the fields to
    /// `format`. `counts` has the number of samples in its lower 24 bits and the number of fields
    /// above. Gives the record back if it has a form or a value that is not handled here.
    pub(super) fn of_record(
        record: Vec<u8>,
        start: usize,
        counts: u32,
        header: &vcf::Header,
        format: &mut String,
    ) -> Result<Self, Vec<u8>> {
        match find_columns(&record, start, counts, header, format) {
            Some((samples, columns)) => Ok(Self {
                record,
                samples,
                columns,
            }),
            None => Err(record),
        }
    }

    /// Reads the cells of a line with `alleles` alleles. `depth` counts for cells of a line without
    /// depths.
    pub(super) fn read(
        &self,
        format: &FormatLayout,
        alleles: u32,
        depth: Option<u32>,
        min_witness_ad: u16,
    ) -> Samples<'_> {
        let mut cells = Vec::with_capacity(self.samples);
        let mut values = [CellValues::missing(depth); SAMPLES_AT_ONCE];
        for start in (0..self.samples).step_by(SAMPLES_AT_ONCE) {
            values.fill(CellValues::missing(depth));
            let count = SAMPLES_AT_ONCE.min(self.samples - start);
            let values = values.get_mut(..count).unwrap_or_default();
            for (column, role) in self.columns.iter().zip(&format.roles) {
                // The kind as a constant makes loops of their own.
                match column.kind {
                    Kind::Int8 => self.read_values(column, Kind::Int8, *role, start, values),
                    Kind::Int16 => self.read_values(column, Kind::Int16, *role, start, values),
                    kind => self.read_values(column, kind, *role, start, values),
                }
            }
            cells.extend(
                values
                    .iter()
                    .map(|values| Cell::new(values, alleles, min_witness_ad)),
            );
        }
        Samples::of_record(cells, self)
    }

    /// Fills in the values of `column` for the samples from `start` on.
    #[inline]
    fn read_values(
        &self,
        column: &Column,
        kind: Kind,
        role: Role,
        start: usize,
        to: &mut [CellValues],
    ) {
        let data = self.data(column).get(start * column.stride..);
        let cells = to
            .iter_mut()
            .zip(data.unwrap_or_default().chunks_exact(column.stride));
        match role {
            Role::Gt => cells.for_each(|(to, cell)| to.gt = genotype(cell)),
            Role::Gq => cells.for_each(|(to, cell)| to.gq = number(kind, cell)),
            Role::Dp => cells.for_each(|(to, cell)| to.dp = number(kind, cell)),
            Role::MinDp => cells.for_each(|(to, cell)| to.min_dp = number(kind, cell)),
            Role::Ad => cells.for_each(|(to, cell)| to.reads = reads(kind, cell)),
            Role::Unused => {}
        }
    }

    /// Lists the genotypes of the first field. `None` unless there are `samples` ones of up to two
    /// alleles, which are at most `max_allele`.
    pub(super) fn list_genotypes(&self, samples: usize, max_allele: usize) -> Option<ListedGts> {
        let column = self.columns.first();
        let column = column.filter(|c| c.kind == Kind::Genotype && self.samples == samples)?;
        let data = self.data(column);
        let gts = data.chunks_exact(column.stride).map(genotype);
        let usual = first_hom_ref(gts.clone());
        if column.stride != 2 {
            return ListedGts::new((0..).zip(gts), usual, max_allele);
        }
        let (planes, others) = planes_of_codes(data, usual);
        let list = |samples: &[u64]| {
            let cells = data.as_chunks::<2>().0;
            let gts = numbers(samples).filter_map(|sample| {
                let codes = cells.get(usize::try_from(sample).ok()?)?;
                Some((sample, genotype(codes)))
            });
            ListedGts::new(gts, usual, max_allele)
        };
        if max_allele > 0 && GtPlanes::are_worth_it(planes.len(), samples) {
            return Some(ListedGts {
                planes: Some(planes),
                ..list(&others)?
            });
        }
        let mut unusual = planes.carriers();
        for (word, others) in unusual.iter_mut().zip(others) {
            *word |= others;
        }
        list(&unusual)
    }

    fn data(&self, column: &Column) -> &[u8] {
        let end = column.start + column.stride * self.samples;
        self.record.get(column.start..end).unwrap_or_default()
    }

    fn cell(&self, sample: usize, field: usize) -> Option<(Kind, &[u8])> {
        let column = self.columns.get(field)?;
        let start = column.stride.checked_mul(sample)?;
        let end = start.checked_add(column.stride)?;
        Some((column.kind, self.data(column).get(start..end)?))
    }

    pub(super) fn genotype(&self, sample: usize, format: &FormatLayout) -> Option<GenotypeCall> {
        let (_, cell) = self.cell(sample, format.gt?)?;
        parse_gt_str(&genotype_text(cell)).ok()
    }

    pub(super) fn number(&self, sample: usize, field: usize) -> Option<u32> {
        let (kind, cell) = self.cell(sample, field)?;
        match number(kind, cell) {
            Number::Is(number) => Some(number),
            Number::Missing | Number::Other => None,
        }
    }

    /// Genotype of a sample in the column `field`; `None` behind the last sample.
    pub(super) fn gt(&self, sample: usize, field: usize) -> Option<Gt> {
        self.cell(sample, field).map(|(_, cell)| genotype(cell))
    }

    /// Replaces `out` by the floats of a cell. Missing ones are no numbers.
    pub(super) fn floats(&self, sample: usize, field: usize, out: &mut Vec<f64>) {
        out.clear();
        if let Some((Kind::Float, cell)) = self.cell(sample, field) {
            let bits = cell.as_chunks().0.iter().map(|b| u32::from_le_bytes(*b));
            let bits = bits.take_while(|bits| *bits != FLOAT_END);
            out.extend(bits.map(|bits| f64::from(f32::from_bits(bits))));
        }
    }

    pub(super) fn fields(
        &self,
        sample: usize,
        format: &FormatLayout,
        notes: &IngestNotes,
    ) -> Result<SampleFields, CoreError> {
        let values = |field| {
            let (kind, cell) = self.cell(sample, field)?;
            Some(value(kind, cell))
        };
        parse_values(format, notes, values)
    }

    /// Formats all sample columns as tab-separated VCF text (`\tsample0\tsample1...`) so a BCF
    /// reference block can be clipped by `--region` (including per-sample `FORMAT/LEN`) without
    /// losing sample columns.
    pub(super) fn append_sample_text(&self, out: &mut String) {
        for sample in 0..self.samples {
            out.push('\t');
            for field in 0..self.columns.len() {
                if field > 0 {
                    out.push(':');
                }
                let Some((kind, cell)) = self.cell(sample, field) else {
                    out.push('.');
                    continue;
                };
                match kind {
                    Kind::Genotype => out.push_str(&genotype_text(cell)),
                    Kind::Int8 | Kind::Int16 | Kind::Int32 => {
                        let mut any = false;
                        for v in integers(kind, cell) {
                            if any {
                                out.push(',');
                            }
                            any = true;
                            match v {
                                Some(n) => {
                                    let _ = write!(out, "{n}");
                                }
                                None => out.push('.'),
                            }
                        }
                        if !any {
                            out.push('.');
                        }
                    }
                    Kind::Float => {
                        let s = float_text(cell);
                        out.push_str(if s.is_empty() { "." } else { &s });
                    }
                    Kind::Text => {
                        let raw = text_bytes(cell);
                        if raw.is_empty() {
                            out.push('.');
                        } else {
                            out.push_str(&String::from_utf8_lossy(raw));
                        }
                    }
                }
            }
        }
    }
}

/// Reads name, type and place of all fields, and checks the values.
fn find_columns(
    record: &[u8],
    start: usize,
    counts: u32,
    header: &vcf::Header,
    format: &mut String,
) -> Option<(usize, Vec<Column>)> {
    let samples = usize::try_from(counts & 0x00ff_ffff).ok()?;
    let mut rest = record.get(start..)?;
    let mut names: Vec<&str> = Vec::new();
    let mut columns = Vec::new();
    for _ in 0..counts >> 24 {
        let (kind, count) = take_type(&mut rest)?;
        let key = usize::try_from(take_integer(&mut rest, kind)?).ok()?;
        let key = header.string_maps().strings().get_index(key)?;
        let (name, declared) = header.formats().get_key_value(key)?;
        let (stored, values) = take_type(&mut rest)?;
        if count != 1 || values == 0 || names.contains(&name.as_str()) {
            return None;
        }
        let kind = match (stored, declared.ty()) {
            (1, _) if name == "GT" => Kind::Genotype,
            _ if name == "GT" || declared.number() == Count::Count(0) => return None,
            (1, Type::Integer) => Kind::Int8,
            (2, Type::Integer) => Kind::Int16,
            (3, Type::Integer) => Kind::Int32,
            (5, Type::Float) => Kind::Float,
            (7, Type::String) => Kind::Text,
            _ => return None,
        };
        let stride = values.checked_mul(width(stored)?)?;
        let (data, after) = rest.split_at_checked(stride.checked_mul(samples)?)?;
        let is_list = kind == Kind::Text && declared.number() != Count::Count(1);
        if !is_usual(kind, data, stride, is_list) {
            return None;
        }
        format.push(if names.is_empty() { '\t' } else { ':' });
        format.push_str(name);
        names.push(name);
        columns.push(Column {
            kind,
            start: record.len() - rest.len(),
            stride,
        });
        rest = after;
    }
    Some((samples, columns))
}

/// Whether all values can be read. Every sample must have one, and none may be reserved. Text must
/// need no escapes, also in a list, whose values are separated by commas.
fn is_usual(kind: Kind, data: &[u8], stride: usize, is_list: bool) -> bool {
    /// Whether each sample starts with a value, and no value of any is reserved.
    fn check<const N: usize>(
        data: &[u8],
        stride: usize,
        is_end: impl Fn([u8; N]) -> bool,
        is_reserved: impl Fn([u8; N]) -> bool,
    ) -> bool {
        // Looks at all values of a block, which vectorises.
        let mut blocks = data.as_chunks::<N>().0.chunks(256);
        let any = |any: bool, value: &[u8; N]| any | is_reserved(*value);
        let mut cells = data.chunks_exact(stride);
        !blocks.any(|block| block.iter().fold(false, any))
            && !cells.any(|cell| cell.first_chunk().is_none_or(|first| is_end(*first)))
    }
    /// The smallest number is missing, the next ends the values, and six more are reserved.
    const RESERVED: std::ops::Range<i32> = 2..8;
    match kind {
        Kind::Genotype => check(
            data,
            stride,
            |[c]| c == GT_END,
            |[c]| c > 0x7f && c != GT_END,
        ),
        Kind::Int8 => {
            let above = |v| i32::from(i8::from_le_bytes(v)) - i32::from(i8::MIN);
            check(
                data,
                stride,
                |v| above(v) == 1,
                |v| RESERVED.contains(&above(v)),
            )
        }
        Kind::Int16 => {
            let above = |v| i32::from(i16::from_le_bytes(v)) - i32::from(i16::MIN);
            check(
                data,
                stride,
                |v| above(v) == 1,
                |v| RESERVED.contains(&above(v)),
            )
        }
        Kind::Int32 => {
            let above = |v| i32::from_le_bytes(v).wrapping_sub(i32::MIN);
            check(
                data,
                stride,
                |v| above(v) == 1,
                |v| RESERVED.contains(&above(v)),
            )
        }
        Kind::Float => {
            let is_nan = |v| {
                let bits = u32::from_le_bytes(v);
                f32::from_bits(bits).is_nan() && bits != FLOAT_MISSING && bits != FLOAT_END
            };
            check(data, stride, |v| u32::from_le_bytes(v) == FLOAT_END, is_nan)
        }
        Kind::Text => {
            let plain =
                |b: &u8| (b' '..=b'~').contains(b) && *b != b':' && !(is_list && *b == b',');
            let mut cells = data.chunks_exact(stride).map(text_bytes);
            cells.all(|text| !text.is_empty() && text.iter().all(plain))
        }
    }
}

/// Text up to the zeros that fill it up.
fn text_bytes(cell: &[u8]) -> &[u8] {
    let end = memchr::memchr(0, cell).unwrap_or(cell.len());
    cell.get(..end).unwrap_or_default()
}

/// Bytes of a value of the type `code`.
const fn width(code: u8) -> Option<usize> {
    match code {
        1 | 7 => Some(1),
        2 => Some(2),
        3 | 5 => Some(4),
        _ => None,
    }
}

/// The integers of a cell; none for a field of another kind.
#[inline]
fn integers(kind: Kind, cell: &[u8]) -> impl Iterator<Item = Option<i32>> {
    let width = match kind {
        Kind::Int8 => 1,
        Kind::Int16 => 2,
        _ => 4,
    };
    let cell = match kind {
        Kind::Int8 | Kind::Int16 | Kind::Int32 => cell,
        Kind::Genotype | Kind::Float | Kind::Text => &[],
    };
    let values = cell.chunks_exact(width).map(|bytes| match *bytes {
        [a] => (i32::from(i8::from_le_bytes([a])), i32::from(i8::MIN)),
        [a, b] => (i32::from(i16::from_le_bytes([a, b])), i32::from(i16::MIN)),
        [a, b, c, d] => (i32::from_le_bytes([a, b, c, d]), i32::MIN),
        _ => (i32::MIN, i32::MIN),
    });
    let values = values.take_while(|(value, missing)| *value != missing + 1);
    values.map(|(value, missing)| (value != missing).then_some(value))
}

fn number_of(value: Option<i32>) -> Number {
    value.map_or(Number::Missing, |value| {
        u32::try_from(value).map_or(Number::Other, Number::Is)
    })
}

/// The only number of a cell.
#[inline]
fn number(kind: Kind, cell: &[u8]) -> Number {
    if matches!(kind, Kind::Float | Kind::Text) {
        return match value(kind, cell) {
            Value::Text(text) => number_of_text(text.as_bytes()),
            Value::Genotype(_) | Value::Integers(_) => Number::Other,
        };
    }
    let mut values = integers(kind, cell);
    match (values.next(), values.next()) {
        (Some(value), None) => number_of(value),
        _ => Number::Other,
    }
}

#[inline]
fn reads(kind: Kind, cell: &[u8]) -> Reads {
    if matches!(kind, Kind::Float | Kind::Text)
        && let Value::Text(text) = value(kind, cell)
    {
        return reads_of_text(text.as_bytes());
    }
    let mut reads = Reads::default();
    integers(kind, cell).for_each(|value| reads.push(number_of(value)));
    reads
}

/// Codes are twice the allele number plus two, or 0 if missing, plus 1 if phased with the one before.
fn genotype(codes: &[u8]) -> Gt {
    let allele = |code: u8| (code >> 1).checked_sub(1);
    match *codes {
        [a] | [a, GT_END, ..] => Gt::haploid(allele(a)),
        [a, b] | [a, b, GT_END, ..] => Gt::diploid(allele(a), allele(b), b & 1 == 1),
        _ => Gt::LONG,
    }
}

fn genotype_text(codes: &[u8]) -> String {
    let mut out = String::new();
    for (at, &code) in codes.iter().take_while(|c| **c != GT_END).enumerate() {
        if at > 0 {
            out.push(if code & 1 == 1 { '|' } else { '/' });
        }
        match (code >> 1).checked_sub(1) {
            None => out.push('.'),
            Some(allele) => out.push_str(&allele.to_string()),
        }
    }
    out
}

/// All values of a cell. Numbers with fractions become text, because what is stored of them is
/// defined by their text.
fn value(kind: Kind, cell: &[u8]) -> Value<'_> {
    match kind {
        Kind::Genotype => match genotype(cell) {
            Gt::LONG => Value::Text(Cow::Owned(genotype_text(cell))),
            gt => Value::Genotype(gt),
        },
        Kind::Int8 | Kind::Int16 | Kind::Int32 => Value::Integers(integers(kind, cell).collect()),
        Kind::Float => Value::Text(Cow::Owned(float_text(cell))),
        Kind::Text => Value::Text(String::from_utf8_lossy(text_bytes(cell))),
    }
}

fn float_text(cell: &[u8]) -> String {
    let mut text = String::new();
    for bytes in cell.as_chunks().0 {
        let bits = u32::from_le_bytes(*bytes);
        if bits == FLOAT_END {
            break;
        }
        if !text.is_empty() {
            text.push(',');
        }
        if bits == FLOAT_MISSING {
            text.push('.');
        } else {
            let _ = write!(text, "{}", f32::from_bits(bits));
        }
    }
    text
}

/// Whether a field among `bytes` has no type, or a type for which there cannot be values. The general
/// decoder panics on these.
pub(super) fn has_field_without_values(
    mut bytes: &[u8],
    counts: u32,
    header: &vcf::Header,
) -> Option<bool> {
    let samples = usize::try_from(counts & 0x00ff_ffff).ok()?;
    for _ in 0..counts >> 24 {
        let (kind, count) = take_type(&mut bytes)?;
        let key = usize::try_from(take_integer(&mut bytes, kind)?).ok()?;
        let (stored, values) = take_type(&mut bytes)?;
        let name = header.string_maps().strings().get_index(key)?;
        let number = header.formats().get(name).map(Map::number);
        if stored == 0 || (name != "GT" && number == Some(Count::Count(0))) {
            return Some(true);
        }
        let stride = values.checked_mul(width(stored)?).filter(|_| count == 1)?;
        bytes = bytes.get(stride.checked_mul(samples)?..)?;
    }
    Some(false)
}

/// Reads a type descriptor: code of the type and number of values.
pub(super) fn take_type(bytes: &mut &[u8]) -> Option<(u8, usize)> {
    let (&first, rest) = bytes.split_first()?;
    *bytes = rest;
    let kind = first & 0x0f;
    if first >> 4 < 15 {
        return Some((kind, usize::from(first >> 4)));
    }
    let (&of_length, rest) = bytes.split_first()?;
    *bytes = rest;
    if of_length >> 4 != 1 {
        return None;
    }
    let count = take_integer(bytes, of_length & 0x0f)?;
    Some((kind, usize::try_from(count).ok()?))
}

pub(super) fn take_integer(bytes: &mut &[u8], kind: u8) -> Option<i32> {
    let width = match kind {
        1 => 1,
        2 => 2,
        3 => 4,
        _ => return None,
    };
    let (value, rest) = bytes.split_at_checked(width)?;
    *bytes = rest;
    match *value {
        [a] => Some(i32::from(i8::from_le_bytes([a]))),
        [a, b] => Some(i32::from(i16::from_le_bytes([a, b]))),
        [a, b, c, d] => Some(i32::from_le_bytes([a, b, c, d])),
        _ => None,
    }
}
