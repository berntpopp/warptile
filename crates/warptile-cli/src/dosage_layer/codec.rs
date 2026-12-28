//! The dosages of the alleles in one window, each of which can be decoded on its own.

use std::ops::Range;

use warptile_core::bits::{count_bits, numbers, set_bit};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{AlleleUid, CoreError, WindowId};
use warptile_io::{AlleleDosages, DOSAGE_UNITS};

use crate::store_sites::RawBlock;

/// Columns are listed if fewer than one in so many have a difference, and else have a bit each.
const PEOPLE_PER_ENTRY: usize = 4;
/// The flags of an allele.
const BITMAP: u8 = 1;
const THOUSANDTHS: u8 = 2;
const ZSTD_LEVEL: i32 = 3;
/// Largest difference of either sign, in copies.
const MOST_COPIES: i32 = 2;

/// Identifies an allele: the digest covers its position and the coordinate system.
pub type Digest = [u8; 24];

pub const fn digest_of(allele: &AlleleUid) -> &Digest {
    &allele.vrs_digest
}

/// An allele in the form of the file.
pub struct Packed {
    pub window: WindowId,
    digest: Digest,
    count: usize,
    flags: u8,
    columns: Vec<u8>,
    values: Vec<u8>,
}

fn damaged() -> CoreError {
    CoreError::Codec("damaged dosages".to_owned())
}

fn compress(bytes: &[u8]) -> Result<Vec<u8>, CoreError> {
    zstd::bulk::compress(bytes, ZSTD_LEVEL)
        .map_err(|e| CoreError::Codec(format!("compress dosages: {e}")))
}

/// Unpacks at most `limit` bytes.
fn decompress(bytes: &[u8], limit: usize) -> Result<Vec<u8>, CoreError> {
    zstd::bulk::decompress(bytes, limit)
        .map_err(|e| CoreError::Codec(format!("damaged dosages: {e}")))
}

const fn zigzag(value: i32) -> u32 {
    (value.unsigned_abs() << 1).wrapping_sub((value > 0) as u32)
}

fn unzigzag(value: u32) -> Option<i32> {
    let size = i32::try_from(value.div_ceil(2)).ok()?;
    Some(if value & 1 == 1 { size } else { -size })
}

impl Packed {
    /// Encodes an allele of a file with so many `people`.
    ///
    /// # Errors
    /// Returns compression errors.
    pub fn new(allele: &AlleleDosages, people: usize) -> Result<Self, CoreError> {
        Self::encode(
            allele.window,
            *digest_of(&allele.allele),
            allele.is_thousandths,
            &allele.differences,
            people,
        )
    }

    fn encode(
        window: WindowId,
        digest: Digest,
        is_thousandths: bool,
        differences: &[(u32, i32)],
        people: usize,
    ) -> Result<Self, CoreError> {
        let has_bitmap = differences.len().saturating_mul(PEOPLE_PER_ENTRY) >= people;
        let mut flags = if is_thousandths { THOUSANDTHS } else { 0 };
        let mut columns = WireWriter::new();
        let mut values = WireWriter::new();
        if has_bitmap {
            flags |= BITMAP;
            let mut bits = vec![0_u64; people.div_ceil(64)];
            for (column, _) in differences {
                set_bit(&mut bits, *column);
            }
            for word in &bits {
                columns.write_u64(*word);
            }
            for shift in [0, 8, 16] {
                for (_, value) in differences {
                    let [byte, ..] = (zigzag(*value) >> shift).to_le_bytes();
                    values.write_u8(byte);
                }
            }
        } else {
            let mut next = 0;
            for (column, value) in differences {
                columns.write_varint_u64(u64::from(column.saturating_sub(next)));
                values.write_varint_u64(u64::from(zigzag(*value)));
                next = column.saturating_add(1);
            }
        }
        Ok(Self {
            window,
            digest,
            count: differences.len(),
            flags,
            columns: compress(columns.as_slice())?,
            values: compress(values.as_slice())?,
        })
    }

    pub fn len(&self) -> usize {
        self.columns.len().saturating_add(self.values.len())
    }

    /// Whether no one has a difference, so that there is nothing to store.
    pub const fn is_empty(&self) -> bool {
        self.count == 0
    }
}

/// Puts the alleles of one window into a block.
///
/// # Errors
/// Returns [`CoreError::Codec`] for an allele that is there twice.
pub fn block(window: WindowId, mut alleles: Vec<Packed>) -> Result<RawBlock, CoreError> {
    let long = |n: usize| u64::try_from(n).unwrap_or(u64::MAX);
    alleles.sort_unstable_by_key(|a| a.digest);
    if !alleles.is_sorted_by(|a, b| a.digest < b.digest) {
        return Err(CoreError::Codec("an allele has dosages twice".to_owned()));
    }
    let mut out = WireWriter::new();
    for allele in &alleles {
        out.write_raw(&allele.digest);
        out.write_u8(allele.flags);
        for number in [allele.count, allele.columns.len(), allele.values.len()] {
            out.write_varint_u64(long(number));
        }
    }
    for allele in &alleles {
        out.write_raw(&allele.columns);
        out.write_raw(&allele.values);
    }
    Ok(RawBlock {
        window,
        count: alleles.len(),
        raw: out.into_bytes(),
    })
}

struct Entry {
    digest: Digest,
    flags: u8,
    count: usize,
    columns: Range<usize>,
    values: Range<usize>,
}

/// The alleles of a window that was read.
pub struct Window {
    raw: Vec<u8>,
    /// Ascending by digest.
    entries: Vec<Entry>,
    people: usize,
}

impl Window {
    /// Reads the directory of a block with `count` alleles of a file with so many `people`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for damaged data.
    pub fn new(count: usize, raw: Vec<u8>, people: usize) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(&raw);
        let mut entries: Vec<Entry> = Vec::new();
        let mut end = 0_usize;
        for _ in 0..count {
            let (digest, flags) = (cur.read_array()?, cur.read_u8()?);
            let mut number = || usize::try_from(cur.read_varint_u64()?).map_err(|_| damaged());
            let (count, columns, values) = (number()?, number()?, number()?);
            let middle = end.checked_add(columns).ok_or_else(damaged)?;
            let start = end;
            end = middle.checked_add(values).ok_or_else(damaged)?;
            let is_next = entries.last().is_none_or(|e| e.digest < digest);
            if !is_next || flags > (BITMAP | THOUSANDTHS) || count > people {
                return Err(damaged());
            }
            entries.push(Entry {
                digest,
                flags,
                count,
                columns: start..middle,
                values: middle..end,
            });
        }
        let start = cur.position();
        if cur.remaining() != end {
            return Err(damaged());
        }
        for entry in &mut entries {
            for range in [&mut entry.columns, &mut entry.values] {
                *range = range.start + start..range.end + start;
            }
        }
        Ok(Self {
            raw,
            entries,
            people,
        })
    }

    /// Column and difference, in copies, of everyone who has one at `allele`,
    /// ascending by column. `None` for an allele that is not listed.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for damaged data.
    pub fn differences(&self, allele: &Digest) -> Result<Option<Vec<(u32, f64)>>, CoreError> {
        let found = self.entries.binary_search_by_key(allele, |e| e.digest);
        let Some(entry) = found.ok().and_then(|at| self.entries.get(at)) else {
            return Ok(None);
        };
        let units = f64::from(units(entry.flags));
        let stored = self.stored(entry)?.into_iter();
        let in_copies = stored.map(|(column, value)| (column, f64::from(value) / units));
        Ok(Some(in_copies.collect()))
    }

    fn stored(&self, entry: &Entry) -> Result<Vec<(u32, i32)>, CoreError> {
        let part = |range: &Range<usize>| self.raw.get(range.clone()).ok_or_else(damaged);
        let (columns, values) = (part(&entry.columns)?, part(&entry.values)?);
        let limit = |bytes: usize| entry.count.saturating_mul(bytes);
        let mut out = Vec::with_capacity(entry.count);
        if entry.flags & BITMAP != 0 {
            let columns = decompress(columns, self.people.div_ceil(64).saturating_mul(8))?;
            let (words, rest) = columns.as_chunks();
            let words: Vec<u64> = words.iter().map(|w| u64::from_le_bytes(*w)).collect();
            let values = decompress(values, limit(3))?;
            let (low, high) = values.split_at_checked(entry.count).ok_or_else(damaged)?;
            let (middle, high) = high.split_at_checked(entry.count).ok_or_else(damaged)?;
            if !rest.is_empty() || high.len() != entry.count || count_bits(&words) != entry.count {
                return Err(damaged());
            }
            let values = low.iter().zip(middle).zip(high);
            for (column, ((low, middle), high)) in numbers(&words).zip(values) {
                out.push((
                    column,
                    value(entry, u32::from_le_bytes([*low, *middle, *high, 0]))?,
                ));
            }
        } else {
            let (columns, values) = (
                decompress(columns, limit(5))?,
                decompress(values, limit(5))?,
            );
            let (mut columns, mut values) = (WireCursor::new(&columns), WireCursor::new(&values));
            let mut next = 0_u32;
            for _ in 0..entry.count {
                let number = |from: &mut WireCursor<'_>| {
                    u32::try_from(from.read_varint_u64()?).map_err(|_| damaged())
                };
                let column = next
                    .checked_add(number(&mut columns)?)
                    .ok_or_else(damaged)?;
                out.push((column, value(entry, number(&mut values)?)?));
                next = column.checked_add(1).ok_or_else(damaged)?;
            }
            if !columns.is_eof() || !values.is_eof() {
                return Err(damaged());
            }
        }
        let last = out
            .last()
            .and_then(|(column, _)| usize::try_from(*column).ok());
        if last.is_some_and(|column| column >= self.people) {
            return Err(damaged());
        }
        Ok(out)
    }

    /// The alleles for a file with so many `people`, of whom `column_of` gives the new columns in the
    /// same order. Alleles without a difference are left out.
    ///
    /// # Errors
    /// Same as [`Self::differences`].
    pub fn rewrite(
        &self,
        window: WindowId,
        column_of: &[Option<u32>],
        people: usize,
    ) -> Result<Vec<Packed>, CoreError> {
        let mut out = Vec::with_capacity(self.entries.len());
        for entry in &self.entries {
            let stored = self.stored(entry)?.into_iter();
            let kept = stored.filter_map(|(column, value)| {
                let column = usize::try_from(column).ok()?;
                Some(((*column_of.get(column)?)?, value))
            });
            let kept: Vec<(u32, i32)> = kept.collect();
            let is_thousandths = entry.flags & THOUSANDTHS != 0;
            out.push(Packed::encode(
                window,
                entry.digest,
                is_thousandths,
                &kept,
                people,
            )?);
        }
        out.retain(|allele| !allele.is_empty());
        Ok(out)
    }
}

/// Parts of a copy in which the values of an allele with these `flags` are.
const fn units(flags: u8) -> i32 {
    if flags & THOUSANDTHS == 0 {
        DOSAGE_UNITS
    } else {
        1000
    }
}

fn value(entry: &Entry, stored: u32) -> Result<i32, CoreError> {
    let most = MOST_COPIES.saturating_mul(units(entry.flags));
    unzigzag(stored)
        .filter(|v| *v != 0 && v.abs() <= most)
        .ok_or_else(damaged)
}

#[cfg(test)]
#[path = "codec_tests.rs"]
mod tests;
