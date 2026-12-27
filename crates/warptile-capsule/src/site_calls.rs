//! Genotypes of one sample at every line of the site list of its bulk load.
//!
//! The capsule of a bulk-loaded sample stores hom-ref calls as runs, which do not tell the source
//! lines apart. [`SiteCalls`] numbers the lines instead. The lines themselves are stored once for
//! all samples of the load, so the capsule names their list and keeps only the calls that differ
//! from the line's usual hom-ref genotype.
//!
//! Stream layout, all numbers varint. Each entry starts with `v`; `v & 3` is the kind:
//! - `0` haploid, `1` diploid unphased, `2` diploid phased: `v >> 3` is the genotype, bit `2`
//!   tells that a record list follows. Alleles are numbered `. = 0`, `REF = 1`, `ALT n = n + 1`; a
//!   diploid pair `(a, b)` is `a * a + a + b` if `a >= b`, else `b * b + a`.
//! - `3` with `v >> 2 == 0`: any other genotype, written in full, always with a record list.
//! - `3` with `v >> 2 == n`: the previous entry applies to the next `n` lines too, without records.
//!
//! All but repeats continue with the number of lines skipped since the previous entry, the full
//! genotype if any, and the record list if any: its length and the `ALT` number of each record.
//! Without a list the call has one record per distinct `ALT` it carries.

use serde::{Deserialize, Serialize};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, GenotypeCall};

use crate::record_codec::{get_gt, put_gt};
use crate::wire_ext::{get_bytes, get_len, get_varint_u16, get_varint_u32, put_bytes, put_len};

const KIND_HAPLOID: u64 = 0;
const KIND_UNPHASED: u64 = 1;
const KIND_PHASED: u64 = 2;
const KIND_OTHER: u64 = 3;
const HAS_RECORD_LIST: u64 = 4;

/// Call of a sample at one line, see [`SiteCalls::calls`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SiteCall {
    /// Line number in the site list.
    pub line: u32,
    /// Genotype as written in the line, except for `<NON_REF>` being the last allele.
    pub gt: GenotypeCall,
    /// `ALT` numbers of the capsule records the line produced, in record order.
    pub records: Vec<u16>,
}

/// Calls of one sample that differ from the usual hom-ref genotype of their line.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SiteCalls {
    list_id: u64,
    lines: u32,
    stream: Vec<u8>,
    #[serde(skip)]
    writer: WriterState,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct WriterState {
    next_line: u32,
    /// Code of the last entry, if repeats can refer to it.
    last: Option<u64>,
    repeats: u32,
}

fn distinct_alts(gt: &GenotypeCall) -> Vec<u16> {
    let mut alts: Vec<u16> = gt.alleles.iter().flatten().copied().collect();
    alts.sort_unstable();
    alts.dedup();
    alts.retain(|&a| a > 0);
    alts
}

fn code_of(gt: &GenotypeCall) -> Option<u64> {
    let number = |a: Option<u16>| a.map_or(0, |a| u64::from(a) + 1);
    Some(match *gt.alleles.as_slice() {
        [a] if !gt.phased => (number(a) << 3) | KIND_HAPLOID,
        [a, b] => {
            let (a, b) = (number(a), number(b));
            let pair = if a >= b { a * a + a + b } else { b * b + a };
            let kind = if gt.phased {
                KIND_PHASED
            } else {
                KIND_UNPHASED
            };
            (pair << 3) | kind
        }
        _ => return None,
    })
}

fn genotype_of(code: u64) -> Result<GenotypeCall, CoreError> {
    let allele = |n: u64| -> Result<Option<u16>, CoreError> {
        let number = u16::try_from(n).map_err(|_| CoreError::IntegerOverflow {
            context: "site call allele (u16)",
        })?;
        Ok(number.checked_sub(1))
    };
    let value = code >> 3;
    let kind = code & 3;
    if kind == KIND_HAPLOID {
        return Ok(GenotypeCall {
            alleles: vec![allele(value)?],
            phased: false,
        });
    }
    let root = value.isqrt();
    let rest = value - root * root;
    let (a, b) = if rest >= root {
        (root, rest - root)
    } else {
        (rest, root)
    };
    Ok(GenotypeCall::diploid(
        allele(a)?,
        allele(b)?,
        kind == KIND_PHASED,
    ))
}

impl SiteCalls {
    /// Starts an empty stream over the site list `list_id`.
    #[must_use]
    pub fn new(list_id: u64) -> Self {
        Self {
            list_id,
            lines: 0,
            stream: Vec::new(),
            writer: WriterState::default(),
        }
    }

    /// Identifier of the site list that holds the lines.
    #[must_use]
    pub const fn list_id(&self) -> u64 {
        self.list_id
    }

    /// Number of lines of the site list.
    #[must_use]
    pub const fn lines(&self) -> u32 {
        self.lines
    }

    /// Appends the call at `line`, which must follow all lines added before. `records` lists the
    /// `ALT` number of every record stored for it.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for lines out of order and [`CoreError::IntegerOverflow`] for
    /// lengths beyond the wire width.
    pub fn push(&mut self, line: u32, gt: &GenotypeCall, records: &[u16]) -> Result<(), CoreError> {
        let skipped = line
            .checked_sub(self.writer.next_line)
            .ok_or_else(|| CoreError::Codec("site calls are out of order".to_owned()))?;
        let code = code_of(gt);
        self.writer.next_line = line.saturating_add(1);
        if skipped == 0 && records.is_empty() && code.is_some() && code == self.writer.last {
            self.writer.repeats += 1;
            return Ok(());
        }
        self.flush_repeats();
        let has_alts = gt.alleles.iter().flatten().any(|a| *a > 0);
        let listed = if records.is_empty() {
            has_alts
        } else {
            distinct_alts(gt) != records
        };
        let mut w = WireWriter::after(std::mem::take(&mut self.stream));
        if let Some(code) = code {
            w.write_varint_u64(code | if listed { HAS_RECORD_LIST } else { 0 });
            w.write_varint_u64(u64::from(skipped));
        } else {
            w.write_varint_u64(KIND_OTHER);
            w.write_varint_u64(u64::from(skipped));
            put_gt(&mut w, gt)?;
        }
        if listed || code.is_none() {
            put_len(&mut w, records.len())?;
            for &alt in records {
                w.write_varint_u64(u64::from(alt));
            }
        }
        self.stream = w.into_bytes();
        self.writer.last = code;
        Ok(())
    }

    fn flush_repeats(&mut self) {
        if self.writer.repeats > 0 {
            let mut w = WireWriter::after(std::mem::take(&mut self.stream));
            w.write_varint_u64((u64::from(self.writer.repeats) << 2) | KIND_OTHER);
            self.stream = w.into_bytes();
            self.writer.repeats = 0;
        }
    }

    /// Ends the stream of a list with `lines` lines.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if calls were added for more lines.
    pub fn finish(&mut self, lines: u32) -> Result<(), CoreError> {
        if self.writer.next_line > lines {
            return Err(CoreError::Codec(
                "site calls exceed their site list".to_owned(),
            ));
        }
        self.flush_repeats();
        self.writer = WriterState::default();
        self.lines = lines;
        Ok(())
    }

    /// The stored calls in line order. Lines that are not listed have their usual genotype.
    #[must_use]
    pub fn calls(&self) -> SiteCallIter<'_> {
        SiteCallIter {
            cur: WireCursor::new(&self.stream),
            lines: self.lines,
            next_line: 0,
            last: None,
            repeats: 0,
        }
    }

    pub(crate) fn encode_into(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        w.write_u64(self.list_id);
        w.write_u32(self.lines);
        put_bytes(w, &self.stream)
    }

    pub(crate) fn decode_from(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        Ok(Self {
            list_id: cur.read_u64()?,
            lines: cur.read_u32()?,
            stream: get_bytes(cur)?.to_vec(),
            writer: WriterState::default(),
        })
    }
}

/// Iterator returned by [`SiteCalls::calls`].
#[derive(Debug, Clone)]
pub struct SiteCallIter<'a> {
    cur: WireCursor<'a>,
    lines: u32,
    next_line: u32,
    last: Option<GenotypeCall>,
    repeats: u32,
}

impl SiteCallIter<'_> {
    fn read(&mut self) -> Result<SiteCall, CoreError> {
        let mut code = 0;
        if self.repeats == 0 {
            code = self.cur.read_varint_u64()?;
            if code & 3 == KIND_OTHER && code >> 2 > 0 {
                self.repeats =
                    u32::try_from(code >> 2).map_err(|_| CoreError::IntegerOverflow {
                        context: "site call repeats (u32)",
                    })?;
            }
        }
        if self.repeats > 0 {
            self.repeats -= 1;
            let gt = self
                .last
                .clone()
                .ok_or_else(|| CoreError::Codec("site calls repeat nothing".to_owned()))?;
            return self.advance(0, gt, Vec::new());
        }
        let skipped = get_varint_u32(&mut self.cur)?;
        let other = code & 3 == KIND_OTHER;
        let gt = if other {
            get_gt(&mut self.cur)?
        } else {
            genotype_of(code)?
        };
        let records = if other || code & HAS_RECORD_LIST != 0 {
            let n = get_len(&mut self.cur, 1)?;
            (0..n)
                .map(|_| get_varint_u16(&mut self.cur))
                .collect::<Result<_, _>>()?
        } else {
            distinct_alts(&gt)
        };
        self.last = (!other).then(|| gt.clone());
        self.advance(skipped, gt, records)
    }

    fn advance(
        &mut self,
        skipped: u32,
        gt: GenotypeCall,
        records: Vec<u16>,
    ) -> Result<SiteCall, CoreError> {
        let line = self.next_line.saturating_add(skipped);
        if line >= self.lines {
            return Err(CoreError::Codec(
                "site calls exceed their site list".to_owned(),
            ));
        }
        self.next_line = line.saturating_add(1);
        Ok(SiteCall { line, gt, records })
    }
}

impl Iterator for SiteCallIter<'_> {
    type Item = Result<SiteCall, CoreError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.repeats == 0 && self.cur.is_eof() {
            return None;
        }
        let call = self.read();
        if call.is_err() {
            // Nothing after a damaged entry can be trusted.
            self.repeats = 0;
            self.cur = WireCursor::new(&[]);
        }
        Some(call)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn gt(alleles: &[Option<u16>], phased: bool) -> GenotypeCall {
        GenotypeCall {
            alleles: alleles.to_vec(),
            phased,
        }
    }

    #[test]
    fn every_genotype_and_record_list_survives() {
        let numbers = [None, Some(0), Some(1), Some(2), Some(7), Some(300)];
        let mut expected = Vec::new();
        let mut line = 0;
        for a in numbers {
            expected.push((gt(&[a], false), vec![]));
            expected.push((gt(&[a], true), vec![1]));
            for b in numbers {
                for phased in [false, true] {
                    let call = gt(&[a, b], phased);
                    expected.push((call.clone(), distinct_alts(&call)));
                    expected.push((call, vec![2, 3]));
                }
            }
        }
        expected.push((gt(&[], false), vec![]));
        expected.push((gt(&[None, None, None], false), vec![]));
        let mut calls = SiteCalls::new(9);
        let mut listed = Vec::new();
        for (i, (gt, records)) in expected.into_iter().enumerate() {
            line += u32::try_from(i % 3).unwrap() * 100;
            calls.push(line, &gt, &records).unwrap();
            listed.push(SiteCall { line, gt, records });
            line += 1;
        }
        calls.finish(line).unwrap();
        let mut w = WireWriter::new();
        calls.encode_into(&mut w).unwrap();
        let bytes = w.into_bytes();
        let back = SiteCalls::decode_from(&mut WireCursor::new(&bytes)).unwrap();
        assert_eq!(back, calls);
        assert_eq!(back.calls().collect::<Result<Vec<_>, _>>().unwrap(), listed);
        assert!(
            calls.finish(1).is_ok(),
            "a finished stream has no open lines"
        );
        assert!(calls.calls().any(|c| c.is_err()), "lines beyond the list");
    }

    #[test]
    fn runs_of_equal_calls_take_constant_space() {
        let mut calls = SiteCalls::new(1);
        for line in 0..100_000 {
            calls.push(line, &gt(&[None, None], false), &[]).unwrap();
        }
        calls.finish(100_000).unwrap();
        assert!(calls.stream.len() < 10);
        assert_eq!(calls.calls().flatten().count(), 100_000);
    }

    #[test]
    fn lines_must_ascend() {
        let mut calls = SiteCalls::new(1);
        calls.push(5, &gt(&[None], false), &[]).unwrap();
        assert!(calls.push(5, &gt(&[None], false), &[]).is_err());
        assert!(calls.finish(5).is_err());
    }
}
