//! Catalog pages that say where the tiles and annotation tables of neighbouring windows are. See
//! `docs/spec/packed-objects-v1.md`.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{ContigId, CoreError, SubjectStripeId, WindowId};

use crate::compact_pages::{
    KIND_ANNOTATIONS, KIND_TILES, damaged, expect_kind, finish, open, read_near, seal, write_near,
};
use crate::frame::{len_u64, to_usize};
use crate::lsm_summary::SummaryDeltaRef;
use crate::manifest::{AnnotationTableRef, StripeStateRef, WindowSummaryRef};
use crate::packed::{Place, data_id, piece_key, stated_length};
use crate::tile_parts::TilePart;

/// Windows of a page: `window_idx >> 8`.
const WINDOWS_SHIFT: u32 = 8;
/// Stripes of a page of tiles: `stripe >> 4`. It is a part of a group of 256, as a page of that many
/// would be too large to write for one changed window.
const STRIPES_SHIFT: u32 = 4;

/// Names a page with the tiles of 16 stripes, or the annotation tables, of 256 windows.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct WindowPageId {
    /// Contig.
    pub contig: ContigId,
    /// `window_idx >> 8`.
    pub windows: u32,
    /// `stripe >> 4`, or 0 for annotations.
    pub stripes: u32,
}

impl WindowPageId {
    /// The page with the tile of `(window, stripe)`.
    #[must_use]
    pub const fn of_tile(window: WindowId, stripe: SubjectStripeId) -> Self {
        Self {
            contig: window.contig,
            windows: window.window_idx >> WINDOWS_SHIFT,
            stripes: stripe.0 >> STRIPES_SHIFT,
        }
    }

    /// The page with the annotation table of `window`.
    #[must_use]
    pub const fn of_annotation(window: WindowId) -> Self {
        Self::of_tile(window, SubjectStripeId(0))
    }

    /// Whether `window` belongs to the page.
    #[must_use]
    pub fn has_window(&self, window: WindowId) -> bool {
        self.contig == window.contig && self.windows == window.window_idx >> WINDOWS_SHIFT
    }

    /// First and last window of the page.
    pub(crate) fn windows(self) -> (WindowId, WindowId) {
        let first = self.windows << WINDOWS_SHIFT;
        let window = |window_idx| WindowId {
            contig: self.contig,
            window_idx,
        };
        (window(first), window(first | ((1 << WINDOWS_SHIFT) - 1)))
    }

    /// Group of 256 stripes that the page is a part of.
    pub(crate) const fn stripe_group(self) -> u32 {
        self.stripes >> (8 - STRIPES_SHIFT)
    }

    pub(crate) const fn has_stripe(self, stripe: SubjectStripeId) -> bool {
        stripe.0 >> STRIPES_SHIFT == self.stripes
    }

    /// Fails unless the entry at `now` belongs to the page and comes after `last`.
    fn expect_next(
        self,
        last: Option<(WindowId, SubjectStripeId)>,
        now: (WindowId, SubjectStripeId),
    ) -> Result<(), CoreError> {
        if !(self.has_window(now.0) && self.has_stripe(now.1)) {
            return Err(damaged("an entry of another page"));
        }
        if last.is_some_and(|last| last >= now) {
            return Err(damaged("entries that are not in order"));
        }
        Ok(())
    }
}

/// Strings that many entries share, by number.
#[derive(Default)]
struct Names {
    numbers: BTreeMap<String, u64>,
    ordered: Vec<String>,
}

impl Names {
    fn number(&mut self, name: &str) -> Result<u64, CoreError> {
        if let Some(known) = self.numbers.get(name) {
            return Ok(*known);
        }
        let number = len_u64(self.ordered.len(), "names of a page")?;
        self.numbers.insert(name.to_owned(), number);
        self.ordered.push(name.to_owned());
        Ok(number)
    }

    fn write(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        w.write_varint_u64(len_u64(self.ordered.len(), "names of a page")?);
        for name in &self.ordered {
            w.write_str_u32(name)?;
        }
        Ok(())
    }

    fn read(r: &mut WireCursor<'_>) -> Result<Vec<String>, CoreError> {
        let count = to_usize(r.read_varint_u64()?, "names of a page")?;
        let mut out = Vec::new();
        for _ in 0..count {
            out.push(r.read_str_u32()?);
        }
        Ok(out)
    }
}

fn name_of(names: &[String], number: u64) -> Result<&str, CoreError> {
    let name = names.get(to_usize(number, "name of a page")?);
    name.map(String::as_str)
        .ok_or_else(|| damaged("unknown name"))
}

/// Splits `<name>.<number>`.
fn split_number(id: &str) -> Option<(&str, u64)> {
    let (name, digits) = id.rsplit_once('.')?;
    let number: u64 = digits.parse().ok()?;
    (number < u64::MAX && number.to_string() == digits).then_some((name, number))
}

#[derive(Default)]
struct Encoder {
    objects: Names,
    ids: Names,
    body: WireWriter,
    /// Where the last piece of each object ended.
    ends: BTreeMap<u64, u64>,
    last_number: u64,
}

impl Encoder {
    fn key(&mut self, key: &str) -> Result<(), CoreError> {
        let place = Place::of(key)?;
        let object = self.objects.number(place.object)?;
        let shift = |n: u64, flag: bool| (n << 1) | u64::from(flag);
        self.body
            .write_varint_u64(shift(object, place.range.is_some()));
        let Some(range) = place.range else {
            return Ok(());
        };
        let end = self.ends.insert(object, range.end).unwrap_or(0);
        write_near(&mut self.body, range.start, end);
        self.body
            .write_varint_u64(range.end.saturating_sub(range.start));
        let id = data_id(key);
        if id == key {
            self.body.write_varint_u64(0);
            return Ok(());
        }
        let (name, number) = split_number(id).map_or((id, None), |(name, n)| (name, Some(n)));
        let name = self.ids.number(name)?.saturating_add(1);
        self.body.write_varint_u64(shift(name, number.is_some()));
        if let Some(number) = number {
            write_near(&mut self.body, number, self.last_number);
            self.last_number = number.wrapping_add(1);
        }
        Ok(())
    }

    fn tile(
        &mut self,
        key: &str,
        sidecar: Option<&String>,
        byte_len: u64,
        needed: Option<bool>,
        more: u8,
    ) -> Result<(), CoreError> {
        let needed = match needed {
            None => 0,
            Some(false) => 1,
            Some(true) => 2,
        };
        let flags = u8::from(sidecar.is_some()) | needed << 1 | more << 3;
        self.body.write_u8(flags);
        self.key(key)?;
        self.body.write_varint_u64(byte_len);
        sidecar.map_or(Ok(()), |key| self.key(key))
    }

    fn seal(self, kind: u8, entries: usize) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        w.write_u8(kind);
        self.objects.write(&mut w)?;
        self.ids.write(&mut w)?;
        w.write_varint_u64(len_u64(entries, "entries of a page")?);
        w.write_raw(self.body.as_slice());
        seal(&w)
    }
}

struct Decoder<'a> {
    objects: Vec<String>,
    ids: Vec<String>,
    r: WireCursor<'a>,
    ends: BTreeMap<u64, u64>,
    last_number: u64,
}

struct TileEntry {
    key: String,
    byte_len: u64,
    sidecar: Option<String>,
    needed: Option<bool>,
    more: u8,
}

impl<'a> Decoder<'a> {
    /// The decoder and the number of entries.
    fn new(body: &'a [u8], kind: u8) -> Result<(Self, usize), CoreError> {
        let mut r = WireCursor::new(body);
        expect_kind(&mut r, kind)?;
        let objects = Names::read(&mut r)?;
        let ids = Names::read(&mut r)?;
        let entries = to_usize(r.read_varint_u64()?, "entries of a page")?;
        let decoder = Self {
            objects,
            ids,
            r,
            ends: BTreeMap::new(),
            last_number: 0,
        };
        Ok((decoder, entries))
    }

    fn key(&mut self) -> Result<String, CoreError> {
        let coded = self.r.read_varint_u64()?;
        let object = coded >> 1;
        let name = name_of(&self.objects, object)?;
        if coded & 1 == 0 {
            return Ok(name.to_owned());
        }
        let start = read_near(&mut self.r, self.ends.get(&object).copied().unwrap_or(0))?;
        let end = start.checked_add(self.r.read_varint_u64()?);
        let end = end.ok_or_else(|| damaged("end of a piece"))?;
        if stated_length(name).is_some_and(|length| end > length) {
            return Err(damaged("a piece beyond the end of its object"));
        }
        self.ends.insert(object, end);
        let coded = self.r.read_varint_u64()?;
        let Some(id) = (coded >> 1).checked_sub(1) else {
            return Ok(piece_key(name, &(start..end), ""));
        };
        let mut id = name_of(&self.ids, id)?.to_owned();
        if coded & 1 == 1 {
            let number = read_near(&mut self.r, self.last_number)?;
            self.last_number = number.wrapping_add(1);
            id = format!("{id}.{number}");
        }
        Ok(piece_key(name, &(start..end), &id))
    }

    fn tile(&mut self) -> Result<TileEntry, CoreError> {
        let flags = self.r.read_u8()?;
        let key = self.key()?;
        let byte_len = self.r.read_varint_u64()?;
        let sidecar = (flags & 1 == 1).then(|| self.key()).transpose()?;
        Ok(TileEntry {
            key,
            byte_len,
            sidecar,
            needed: match flags >> 1 & 3 {
                0 => None,
                1 => Some(false),
                2 => Some(true),
                _ => return Err(damaged("unknown flags of a tile")),
            },
            more: flags >> 3,
        })
    }
}

/// Encodes tiles, ascending by window and stripe.
pub(crate) fn encode_tiles(tiles: &[(WindowId, &StripeStateRef)]) -> Result<Vec<u8>, CoreError> {
    let mut e = Encoder::default();
    let (mut contig, mut next_window, mut stripe, mut last_lsn) = (0, 0, 0, 0);
    let mut generation = 0;
    for (window, tile) in tiles {
        // Whoever adds a field must store it.
        let StripeStateRef {
            stripe: tile_stripe,
            object_key,
            aux_column_key,
            generation: tile_generation,
            folded_lsn,
            byte_len,
            aux_needed_for_an,
            window_summary,
            parts,
        } = tile;
        write_near(&mut e.body, u64::from(window.contig.0), contig);
        contig = u64::from(window.contig.0);
        write_near(&mut e.body, u64::from(window.window_idx), next_window);
        next_window = u64::from(window.window_idx).wrapping_add(1);
        write_near(&mut e.body, u64::from(tile_stripe.0), stripe);
        stripe = u64::from(tile_stripe.0);
        write_near(&mut e.body, *tile_generation, generation);
        generation = *tile_generation;
        write_near(&mut e.body, *folded_lsn, last_lsn);
        last_lsn = *folded_lsn;
        let sidecar = aux_column_key.as_ref();
        let has_deltas = window_summary
            .as_ref()
            .is_some_and(|s| !s.deltas.is_empty());
        let summarized = u8::from(window_summary.is_some()) | (u8::from(has_deltas) << 1);
        e.tile(
            object_key,
            sidecar,
            *byte_len,
            *aux_needed_for_an,
            summarized,
        )?;
        if let Some(summary) = window_summary {
            e.key(&summary.object_key)?;
            e.body.write_varint_u64(summary.byte_len);
            if has_deltas {
                e.body
                    .write_varint_u64(len_u64(summary.deltas.len(), "summary deltas")?);
                for d in &summary.deltas {
                    e.key(&d.object_key)?;
                    e.body.write_varint_u64(d.byte_len);
                    e.body.write_varint_u64(d.snapshot_seq);
                    e.body.write_varint_u64(u64::from(d.stripe_count));
                    e.body.write_varint_u64(u64::from(d.allele_count));
                }
            }
        }
        e.body
            .write_varint_u64(len_u64(parts.len(), "parts of a tile")?);
        for part in parts {
            let TilePart {
                object_key,
                aux_column_key,
                byte_len,
                aux_needed_for_an,
                people,
                has_sidecar,
                superseded_subjects,
            } = part;
            let sidecar = aux_column_key.as_ref();
            let more = u8::from(*has_sidecar) | (u8::from(!superseded_subjects.is_empty()) << 1);
            e.tile(object_key, sidecar, *byte_len, *aux_needed_for_an, more)?;
            e.body.write_varint_u64(*people);
            if !superseded_subjects.is_empty() {
                e.body.write_bytes_u32(superseded_subjects)?;
            }
        }
    }
    e.seal(KIND_TILES, tiles.len())
}

fn small<T: TryFrom<u64>>(value: u64) -> Result<T, CoreError> {
    T::try_from(value).map_err(|_| damaged("a number is too large"))
}

/// Reads what [`encode_tiles`] wrote for `page`.
pub(crate) fn decode_tiles(
    page: WindowPageId,
    bytes: &[u8],
) -> Result<Vec<(WindowId, StripeStateRef)>, CoreError> {
    let body = open(bytes)?;
    let (mut d, count) = Decoder::new(&body, KIND_TILES)?;
    let (mut contig, mut next_window, mut stripe, mut folded_lsn) = (0, 0, 0, 0);
    let mut generation = 0;
    let mut out: Vec<(WindowId, StripeStateRef)> = Vec::new();
    for _ in 0..count {
        contig = read_near(&mut d.r, contig)?;
        let window_idx = read_near(&mut d.r, next_window)?;
        next_window = window_idx.wrapping_add(1);
        stripe = read_near(&mut d.r, stripe)?;
        generation = read_near(&mut d.r, generation)?;
        folded_lsn = read_near(&mut d.r, folded_lsn)?;
        let tile = d.tile()?;
        let window_summary = if tile.more & 1 == 1 {
            let object_key = d.key()?;
            let byte_len = d.r.read_varint_u64()?;
            let mut deltas = Vec::new();
            if tile.more & 2 != 0 {
                let d_count = d.r.read_varint_u64()?;
                for _ in 0..d_count {
                    deltas.push(SummaryDeltaRef {
                        object_key: d.key()?,
                        byte_len: d.r.read_varint_u64()?,
                        snapshot_seq: d.r.read_varint_u64()?,
                        stripe_count: small(d.r.read_varint_u64()?)?,
                        allele_count: small(d.r.read_varint_u64()?)?,
                    });
                }
            }
            Some(WindowSummaryRef {
                object_key,
                byte_len,
                deltas,
            })
        } else {
            None
        };
        let mut parts = Vec::new();
        for _ in 0..d.r.read_varint_u64()? {
            let part = d.tile()?;
            let people = d.r.read_varint_u64()?;
            let superseded_subjects = if part.more & 2 != 0 {
                d.r.read_bytes_u32()?.to_vec()
            } else {
                Vec::new()
            };
            parts.push(TilePart {
                object_key: part.key,
                aux_column_key: part.sidecar,
                byte_len: part.byte_len,
                aux_needed_for_an: part.needed,
                people,
                has_sidecar: part.more & 1 == 1,
                superseded_subjects,
            });
        }
        let window = WindowId {
            contig: ContigId(small(contig)?),
            window_idx: small(window_idx)?,
        };
        let tile = StripeStateRef {
            stripe: SubjectStripeId(small(stripe)?),
            object_key: tile.key,
            aux_column_key: tile.sidecar,
            generation,
            folded_lsn,
            byte_len: tile.byte_len,
            aux_needed_for_an: tile.needed,
            window_summary,
            parts,
        };
        let last = out.last().map(|(window, tile)| (*window, tile.stripe));
        page.expect_next(last, (window, tile.stripe))?;
        out.push((window, tile));
    }
    finish(&d.r)?;
    Ok(out)
}

/// Encodes references to annotation tables, ascending by window.
pub(crate) fn encode_annotations(tables: &[&AnnotationTableRef]) -> Result<Vec<u8>, CoreError> {
    let mut e = Encoder::default();
    for table in tables {
        let AnnotationTableRef {
            window,
            object_key,
            byte_len,
            allele_count,
        } = table;
        e.body.write_varint_u64(u64::from(window.contig.0));
        e.body.write_varint_u64(u64::from(window.window_idx));
        e.key(object_key)?;
        e.body.write_varint_u64(*byte_len);
        e.body.write_varint_u64(u64::from(*allele_count));
    }
    e.seal(KIND_ANNOTATIONS, tables.len())
}

/// Reads what [`encode_annotations`] wrote for `page`.
pub(crate) fn decode_annotations(
    page: WindowPageId,
    bytes: &[u8],
) -> Result<Vec<AnnotationTableRef>, CoreError> {
    let body = open(bytes)?;
    let (mut d, count) = Decoder::new(&body, KIND_ANNOTATIONS)?;
    let mut out: Vec<AnnotationTableRef> = Vec::new();
    for _ in 0..count {
        let window = WindowId {
            contig: ContigId(small(d.r.read_varint_u64()?)?),
            window_idx: small(d.r.read_varint_u64()?)?,
        };
        let last = out.last().map(|table| (table.window, SubjectStripeId(0)));
        page.expect_next(last, (window, SubjectStripeId(0)))?;
        out.push(AnnotationTableRef {
            window,
            object_key: d.key()?,
            byte_len: d.r.read_varint_u64()?,
            allele_count: small(d.r.read_varint_u64()?)?,
        });
    }
    finish(&d.r)?;
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
#[path = "tile_pages_tests.rs"]
mod tests;
