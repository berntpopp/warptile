//! Text fields of an annotation layer: sets of values per allele and gene.
//!
//! A value belongs to one gene of an allele, or to the allele as such if the input states it without
//! a gene. The two are kept apart, so that no value is ever attributed to another gene. The format
//! is in `docs/spec/wann-layer-v1.md`.

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::sync::Arc;

use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use crate::annotation_input::Interner;
use crate::annotation_layer::GeneEffect;

/// Most values of a dictionary in the header. Fields with more have one dictionary per window, so
/// that opening a layer stays cheap.
const MAX_SHARED_VALUES: usize = 4096;
/// Most bytes of the values of a dictionary in the header.
const MAX_SHARED_BYTES: usize = 1 << 18;

/// A text field of a layer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TextField {
    pub name: String,
    /// Sorted; `None` if each window has its own dictionary.
    values: Option<Vec<Arc<str>>>,
}

impl TextField {
    /// A field with these values, or with one dictionary per window.
    #[cfg(test)]
    pub fn new(name: &str, values: Option<&[&str]>) -> Self {
        let values = values.map(|values| {
            let mut values: Vec<Arc<str>> = values.iter().map(|v| Arc::from(*v)).collect();
            values.sort_unstable();
            values
        });
        Self {
            name: name.to_owned(),
            values,
        }
    }

    /// All values of the field, sorted; `None` if there are so many that each window lists its own.
    pub fn known_values(&self) -> Option<&[Arc<str>]> {
        self.values.as_deref()
    }

    /// Writes the fields of a layer.
    pub fn encode_all(fields: &[Self], w: &mut WireWriter) -> Result<(), CoreError> {
        w.write_varint_u64(to_u64(fields.len()));
        for field in fields {
            w.write_str_u32(&field.name)?;
            w.write_u8(u8::from(field.values.is_some()));
            if let Some(values) = &field.values {
                write_dictionary(values, w);
            }
        }
        Ok(())
    }

    /// Reads what [`Self::encode_all`] wrote.
    pub fn decode_all(cur: &mut WireCursor<'_>) -> Result<Vec<Self>, CoreError> {
        let mut out = Vec::new();
        for _ in 0..cur.read_varint_u64()? {
            let name = cur.read_str_u32()?;
            let values = match cur.read_u8()? {
                0 => None,
                1 => Some(read_dictionary(cur)?),
                _ => return Err(damaged("unknown kind of dictionary")),
            };
            out.push(Self { name, values });
        }
        Ok(out)
    }
}

/// Index of `text` in a sorted dictionary.
pub fn find_text(dictionary: &[Arc<str>], text: &str) -> Option<u32> {
    let index = dictionary.binary_search_by(|v| (**v).cmp(text)).ok()?;
    u32::try_from(index).ok()
}

/// Values of one field in one window while they are collected.
#[derive(Debug, Default)]
pub struct TextDraft {
    values: Interner<Arc<str>>,
    /// Site, index of the gene in the header or `None` for the allele as such, and value.
    entries: Vec<(usize, Option<u32>, u32)>,
}

impl TextDraft {
    /// Adds a value to `site`, and there to the gene with this index in the header, if any.
    pub fn add(
        &mut self,
        site: usize,
        gene: Option<u32>,
        value: Arc<str>,
    ) -> Result<(), CoreError> {
        let value = self.values.index_of(value)?;
        self.entries.push((site, gene, value));
        Ok(())
    }
}

/// Values of one field in one window. An annotated site has a slot for the allele as such, then one
/// for each of its genes.
#[derive(Debug, Default)]
struct Column {
    /// Sorted; empty if the header has the dictionary.
    dictionary: Vec<Arc<str>>,
    /// End of each slot in `indices`.
    ends: Vec<u32>,
    /// Indices into the dictionary, ascending within each slot.
    indices: Vec<u32>,
}

impl Column {
    fn slot(&self, slot: usize) -> &[u32] {
        let at = |slot: usize| Some(usize::try_from(*self.ends.get(slot)?).unwrap_or(usize::MAX));
        let start = slot.checked_sub(1).map_or(Some(0), at);
        let range = start.zip(at(slot)).map(|(start, end)| start..end);
        range.and_then(|r| self.indices.get(r)).unwrap_or_default()
    }

    fn build(
        draft: TextDraft,
        first: &[usize],
        rows: &Rows,
        slots: usize,
    ) -> Result<Self, CoreError> {
        let mut dictionary = draft.values.values;
        let mut order: Vec<usize> = (0..dictionary.len()).collect();
        order.sort_unstable_by(|a, b| dictionary.get(*a).cmp(&dictionary.get(*b)));
        let mut ranks = vec![0_u32; order.len()];
        for (rank, old) in (0_u32..).zip(order) {
            if let Some(slot) = ranks.get_mut(old) {
                *slot = rank;
            }
        }
        dictionary.sort_unstable();
        let unknown = || damaged("text of an unknown allele or gene");
        let mut entries = Vec::with_capacity(draft.entries.len());
        for (site, gene, value) in draft.entries {
            let start = *first.get(site).ok_or_else(unknown)?;
            let row = rows.get(site).and_then(Option::as_ref);
            let row = row.ok_or_else(unknown)?;
            let slot = match gene {
                None => start,
                Some(gene) => {
                    let position = row.iter().position(|e| e.gene == gene);
                    start + 1 + position.ok_or_else(unknown)?
                }
            };
            let value = usize::try_from(value).ok().and_then(|v| ranks.get(v));
            entries.push((slot, *value.ok_or_else(unknown)?, start));
        }
        entries.sort_unstable();
        entries.dedup();
        // What is said about the allele as such holds for each gene and is not repeated there.
        let known = |slot, value| entries.binary_search(&(slot, value, slot)).is_ok();
        let mut out = Self {
            dictionary,
            ends: Vec::with_capacity(slots),
            indices: Vec::with_capacity(entries.len()),
        };
        let mut rest = entries.iter().peekable();
        for slot in 0..slots {
            while let Some((_, value, allele)) = rest.next_if(|(s, ..)| *s == slot) {
                if *allele == slot || !known(*allele, *value) {
                    out.indices.push(*value);
                }
            }
            out.ends.push(to_u32(out.indices.len())?);
        }
        Ok(out)
    }

    fn decode(
        cur: &mut WireCursor<'_>,
        slots: usize,
        shared: Option<&[Arc<str>]>,
    ) -> Result<Self, CoreError> {
        let mut out = Self::default();
        let known = if let Some(shared) = shared {
            shared.len()
        } else {
            out.dictionary = read_dictionary(cur)?;
            out.dictionary.len()
        };
        let mut end = 0_u32;
        for _ in 0..slots {
            let count = u32::try_from(cur.read_varint_u64()?).ok();
            let next = count.and_then(|count| end.checked_add(count));
            end = next.ok_or_else(|| damaged("too many texts"))?;
            out.ends.push(end);
        }
        let mut start = 0;
        for end in &out.ends {
            let mut last = None;
            for _ in start..*end {
                let index = cur.read_varint_u64()?;
                if last >= Some(index) || usize::try_from(index).is_ok_and(|i| i >= known) {
                    return Err(damaged("unknown or repeated text"));
                }
                last = Some(index);
                let index = u32::try_from(index).map_err(|_| damaged("unknown text"))?;
                out.indices.push(index);
            }
            start = *end;
        }
        Ok(out)
    }
}

type Rows = [Option<Vec<GeneEffect>>];

/// The text fields of the sites of one window.
#[derive(Debug, Default)]
pub struct WindowText {
    /// First slot of each site, and the number of slots. A site without annotation has none.
    first: Vec<usize>,
    columns: Vec<Column>,
}

/// First slot of each site followed by the number of slots, and that number alone.
fn slots_of(rows: &Rows) -> (Vec<usize>, usize) {
    let mut next = 0_usize;
    let first = rows.iter().map(|row| {
        let first = next;
        next = next.saturating_add(row.as_ref().map_or(0, |r| r.len().saturating_add(1)));
        first
    });
    let mut first: Vec<usize> = first.collect();
    first.push(next);
    (first, next)
}

impl WindowText {
    /// Joins what was collected per field with the final genes of each site. The window has its own
    /// dictionaries until [`share_dictionaries`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for text of a site or gene that `rows` does not have.
    pub fn build(rows: &Rows, drafts: Vec<TextDraft>) -> Result<Self, CoreError> {
        if drafts.is_empty() {
            return Ok(Self::default());
        }
        let (first, slots) = slots_of(rows);
        let columns = drafts
            .into_iter()
            .map(|draft| Column::build(draft, &first, rows, slots))
            .collect::<Result<_, _>>()?;
        Ok(Self { first, columns })
    }

    /// The reverse of [`Self::build`] for the sites with a flag in `keep`, numbered anew. Values that
    /// only other sites have are gone.
    pub fn draft(
        &self,
        rows: &Rows,
        fields: &[TextField],
        keep: &[bool],
    ) -> Result<Vec<TextDraft>, CoreError> {
        let mut out = Vec::with_capacity(fields.len());
        for (i, field) in fields.iter().enumerate() {
            let dictionary = self.dictionary(fields, i);
            let mut draft = TextDraft::default();
            let kept = rows.iter().enumerate().zip(keep).filter(|(_, k)| **k);
            for (new, ((site, row), _)) in kept.enumerate() {
                let Some(row) = row else { continue };
                let genes = row.iter().map(|e| Some(e.gene));
                for (position, gene) in std::iter::once(None).chain(genes).enumerate() {
                    for index in self.slot(i, site, position) {
                        let value = usize::try_from(*index).ok();
                        let value = value.and_then(|v| dictionary.get(v));
                        let value = value.ok_or_else(|| damaged(&field.name))?;
                        draft.add(new, gene, Arc::clone(value))?;
                    }
                }
            }
            out.push(draft);
        }
        Ok(out)
    }

    fn slot(&self, field: usize, site: usize, position: usize) -> &[u32] {
        let first = self.first.get(site).copied();
        let end = self.first.get(site.saturating_add(1)).copied();
        let slot = first.and_then(|f| f.checked_add(position));
        // Without the limit, this would give the text of the next site.
        let slot = slot.filter(|s| Some(*s) < end);
        let column = self.columns.get(field);
        column.zip(slot).map_or(&[], |(c, s)| c.slot(s))
    }

    /// Values that the indices of `field` refer to in this window, sorted.
    pub fn dictionary<'a>(&'a self, fields: &'a [TextField], field: usize) -> &'a [Arc<str>] {
        let shared = fields.get(field).and_then(TextField::known_values);
        let own = || self.columns.get(field).map(|c| c.dictionary.as_slice());
        shared.or_else(own).unwrap_or_default()
    }

    /// Indices into [`Self::dictionary`] of what `field` says about an annotated `site` and the gene
    /// at position `gene` of its row, together with what it says about the allele as such; only the
    /// latter without `gene`. No index occurs twice.
    pub fn indices(
        &self,
        field: usize,
        site: usize,
        gene: Option<usize>,
    ) -> impl Iterator<Item = u32> {
        let of_gene = gene.map(|g| self.slot(field, site, g.saturating_add(1)));
        let of_allele = self.slot(field, site, 0).iter();
        of_allele.chain(of_gene.unwrap_or_default()).copied()
    }

    /// Text of `field` for a table. The values of a gene are separated by commas; genes with
    /// different values by semicolons, in the order of `genes`, their positions in the row. `NA`
    /// stands for no value.
    pub fn cell(
        &self,
        fields: &[TextField],
        field: usize,
        site: usize,
        genes: impl IntoIterator<Item = usize>,
    ) -> String {
        let dictionary = self.dictionary(fields, field);
        let group = |gene| {
            let mut indices: Vec<u32> = self.indices(field, site, gene).collect();
            indices.sort_unstable();
            let values = indices.iter().filter_map(|i| {
                let value = dictionary.get(usize::try_from(*i).ok()?)?;
                Some(escape(value))
            });
            let values: Vec<String> = values.collect();
            if values.is_empty() {
                "NA".to_owned()
            } else {
                values.join(",")
            }
        };
        let mut groups: Vec<String> = genes.into_iter().map(|g| group(Some(g))).collect();
        if groups.is_empty() {
            return group(None);
        }
        if groups.iter().all(|g| Some(g) == groups.first()) {
            groups.truncate(1);
        }
        groups.join(";")
    }

    /// Writes the columns. Dictionaries that `fields` has are left out.
    pub fn encode(&self, fields: &[TextField], w: &mut WireWriter) {
        for (field, column) in fields.iter().zip(&self.columns) {
            if field.values.is_none() {
                write_dictionary(&column.dictionary, w);
            }
            let mut start = 0;
            for end in &column.ends {
                w.write_varint_u64(end.saturating_sub(start).into());
                start = *end;
            }
            for index in &column.indices {
                w.write_varint_u64((*index).into());
            }
        }
    }

    /// Reads what [`Self::encode`] wrote.
    ///
    /// # Errors
    /// Returns decoding errors, also for indices that the dictionary does not have.
    pub fn decode(
        cur: &mut WireCursor<'_>,
        rows: &Rows,
        fields: &[TextField],
    ) -> Result<Self, CoreError> {
        if fields.is_empty() {
            return Ok(Self::default());
        }
        let (first, slots) = slots_of(rows);
        let columns = fields
            .iter()
            .map(|field| Column::decode(cur, slots, field.known_values()))
            .collect::<Result<_, _>>()?;
        Ok(Self { first, columns })
    }
}

/// Chooses for each field of a layer between one dictionary for all `windows` and one per window.
/// The result depends on the values only, not on the order in which they were read.
pub fn share_dictionaries(names: &[String], windows: &mut [&mut WindowText]) -> Vec<TextField> {
    let fields = names.iter().enumerate().map(|(i, name)| {
        let values = shared_values(i, windows);
        for column in windows.iter_mut().filter_map(|w| w.columns.get_mut(i)) {
            let Some(values) = &values else { break };
            let own = std::mem::take(&mut column.dictionary);
            // Both are sorted, so the indices of a slot stay in order.
            let new = own.iter().map(|v| find_text(values, v).unwrap_or(u32::MAX));
            let new: Vec<u32> = new.collect();
            for index in &mut column.indices {
                let known = usize::try_from(*index).ok().and_then(|i| new.get(i));
                *index = known.copied().unwrap_or(u32::MAX);
            }
        }
        TextField {
            name: name.clone(),
            values,
        }
    });
    fields.collect()
}

/// The values of a field in all windows; `None` if they are too many for the header.
fn shared_values(field: usize, windows: &[&mut WindowText]) -> Option<Vec<Arc<str>>> {
    let mut values: BTreeSet<&Arc<str>> = BTreeSet::new();
    let mut bytes = 0_usize;
    let columns = windows.iter().filter_map(|w| w.columns.get(field));
    for value in columns.flat_map(|c| &c.dictionary) {
        if values.insert(value) {
            bytes = bytes.saturating_add(value.len());
        }
        if values.len() > MAX_SHARED_VALUES || bytes > MAX_SHARED_BYTES {
            return None;
        }
    }
    Some(values.into_iter().cloned().collect())
}

fn write_dictionary(values: &[Arc<str>], w: &mut WireWriter) {
    w.write_varint_u64(to_u64(values.len()));
    for value in values {
        w.write_varint_u64(to_u64(value.len()));
        w.write_raw(value.as_bytes());
    }
}

/// Every value takes at least two bytes of the input, which bounds the memory.
fn read_dictionary(cur: &mut WireCursor<'_>) -> Result<Vec<Arc<str>>, CoreError> {
    let mut out: Vec<Arc<str>> = Vec::new();
    for _ in 0..cur.read_varint_u64()? {
        let len = usize::try_from(cur.read_varint_u64()?);
        let bytes = cur.read_slice(len.map_err(|_| damaged("length of a text"))?)?;
        let value = std::str::from_utf8(bytes).map_err(|_| damaged("a text is not UTF-8"))?;
        if value.is_empty() || out.last().is_some_and(|last| **last >= *value) {
            return Err(damaged("a dictionary is not sorted"));
        }
        out.push(Arc::from(value));
    }
    Ok(out)
}

/// Percent-encodes what would be mistaken for a separator, for the end of a cell, or for `NA`.
fn escape(text: &str) -> String {
    if text == "NA" {
        return "%4EA".to_owned();
    }
    let mut out = String::with_capacity(text.len());
    let mut buffer = [0; 4];
    for c in text.chars() {
        if c.is_control() || matches!(c, '%' | ',' | ';') {
            for byte in c.encode_utf8(&mut buffer).bytes() {
                // Formatting into a `String` cannot fail.
                let _ = write!(out, "%{byte:02X}");
            }
        } else {
            out.push(c);
        }
    }
    out
}

fn damaged(what: &str) -> CoreError {
    CoreError::Codec(format!("annotation layer: {what}"))
}

fn to_u64(len: usize) -> u64 {
    u64::try_from(len).unwrap_or(u64::MAX)
}

fn to_u32(len: usize) -> Result<u32, CoreError> {
    u32::try_from(len).map_err(|_| CoreError::IntegerOverflow {
        context: "texts of an annotation window",
    })
}

#[cfg(test)]
#[path = "annotation_text_tests.rs"]
mod tests;
