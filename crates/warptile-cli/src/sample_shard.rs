//! One file of the sample table: names, karyotypes and attributes of the subjects of one stripe in
//! columns, compressed with Zstd. See `docs/spec/sample-table-v2.md`.

use std::collections::BTreeMap;

use warptile_catalog::frame::{decode_frame, encode_frame};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, SexKaryotype};

use crate::sample_columns::{SampleColumns, Span, TextColumn};
use crate::sample_table::{SHARD_BITS, subject_of};

/// Magic of a file with samples.
pub const MAGIC_SAMPLES: [u8; 8] = *b"WSMP\x01\x00\x00\x00";
const ZSTD_LEVEL: i32 = 6;

/// Values stand one after another.
const PLAIN: u8 = 0;
/// Each different value stands once.
const DICTIONARY: u8 = 1;

const KARYOTYPES: [SexKaryotype; 6] = [
    SexKaryotype::Unknown,
    SexKaryotype::XX,
    SexKaryotype::XY,
    SexKaryotype::XO,
    SexKaryotype::XXY,
    SexKaryotype::XYY,
];

fn damaged(what: &str) -> CoreError {
    CoreError::Codec(format!("sample table: {what}"))
}

fn count(n: usize) -> Result<u64, CoreError> {
    u64::try_from(n).map_err(|_| damaged("too long"))
}

fn index(n: u64) -> Result<usize, CoreError> {
    usize::try_from(n).map_err(|_| damaged("too long"))
}

fn text(bytes: &[u8]) -> Result<&str, CoreError> {
    std::str::from_utf8(bytes).map_err(|_| damaged("text that is not UTF-8"))
}

/// Writes the lengths of `values` and then the values.
fn write_texts<'a>(
    w: &mut WireWriter,
    values: impl Iterator<Item = &'a [u8]> + Clone,
) -> Result<(), CoreError> {
    for value in values.clone() {
        w.write_varint_u64(count(value.len())?);
    }
    for value in values {
        w.write_raw(value);
    }
    Ok(())
}

fn read_texts<'a>(r: &mut WireCursor<'a>, n: usize) -> Result<Vec<&'a [u8]>, CoreError> {
    let lengths = read_numbers(r, n)?;
    let texts = lengths.into_iter().map(|len| r.read_slice(index(len)?));
    texts.collect()
}

fn read_numbers(r: &mut WireCursor<'_>, n: usize) -> Result<Vec<u64>, CoreError> {
    (0..n).map(|_| r.read_varint_u64()).collect()
}

/// Encodes the samples of `shard`.
///
/// # Errors
/// Returns [`CoreError::Codec`] if they are too long.
pub fn encode(shard: u64, samples: &SampleColumns) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    w.write_varint_u64(count(samples.len())?);
    let mut next = if samples.is_empty() {
        0
    } else {
        subject_of(shard, 0)
    };
    w.write_varint_u64(next);
    for local in &samples.locals {
        let id = subject_of(shard, *local);
        w.write_varint_u64(id.saturating_sub(next));
        next = id.saturating_add(1);
    }
    for karyotype in &samples.karyotypes {
        let code = (0_u8..).zip(KARYOTYPES);
        let code = code.into_iter().find(|(_, k)| k == karyotype);
        w.write_u8(code.map_or(0, |(code, _)| code));
    }
    // Of each name only what differs from the start of the one before.
    let mut before: &[u8] = &[];
    let mut rests = Vec::with_capacity(samples.len());
    for (_, sample) in samples.iter() {
        let name = sample.name().as_bytes();
        let same = before.iter().zip(name).take_while(|(a, b)| a == b).count();
        w.write_varint_u64(count(same)?);
        rests.push(name.get(same..).unwrap_or_default());
        before = name;
    }
    write_texts(&mut w, rests.iter().copied())?;
    w.write_varint_u64(count(samples.attribute_names().count())?);
    for name in samples.attribute_names() {
        write_texts(&mut w, std::iter::once(name.as_bytes()))?;
        if let Some(column) = samples.attributes.get(name) {
            write_attribute(&mut w, column)?;
        }
    }
    let packed = zstd::bulk::compress(w.as_slice(), ZSTD_LEVEL)
        .map_err(|e| damaged(&format!("compress: {e}")))?;
    encode_frame(MAGIC_SAMPLES, &packed)
}

fn write_attribute(w: &mut WireWriter, column: &TextColumn) -> Result<(), CoreError> {
    let values = || column.values();
    let mut known: BTreeMap<&str, u64> = BTreeMap::new();
    for value in values().flatten() {
        known.entry(value).or_default();
    }
    if known.len().saturating_mul(2) > values().count() {
        w.write_u8(PLAIN);
        for v in values() {
            w.write_u8(u8::from(v.is_some()));
        }
        return write_texts(w, values().flatten().map(str::as_bytes));
    }
    w.write_u8(DICTIONARY);
    w.write_varint_u64(count(known.len())?);
    write_texts(w, known.keys().map(|value| value.as_bytes()))?;
    for (number, n) in known.values_mut().zip(1..) {
        *number = n;
    }
    for value in values() {
        let number = value.and_then(|value| known.get(value));
        w.write_varint_u64(number.copied().unwrap_or(0));
    }
    Ok(())
}

/// Reads what [`encode`] wrote for `shard`.
///
/// # Errors
/// Returns framing and decoding errors.
pub fn decode(shard: u64, bytes: &[u8]) -> Result<SampleColumns, CoreError> {
    CoreError::reject_newer(MAGIC_SAMPLES, bytes)?;
    let body = zstd::stream::decode_all(decode_frame(MAGIC_SAMPLES, bytes)?)
        .map_err(|e| damaged(&format!("decompress: {e}")))?;
    let r = &mut WireCursor::new(&body);
    let n = index(r.read_varint_u64()?)?;
    let mut next = r.read_varint_u64()?;
    let mut out = SampleColumns::default();
    for gap in read_numbers(r, n)? {
        let id = next.saturating_add(gap);
        let local = u16::try_from(id & 0xffff).unwrap_or_default();
        if id >> SHARD_BITS != shard || out.locals.last().is_some_and(|last| *last >= local) {
            return Err(damaged("a sample outside of its file"));
        }
        next = id.saturating_add(1);
        out.locals.push(local);
    }
    for code in r.read_slice(n)? {
        let karyotype = KARYOTYPES.get(usize::from(*code)).copied();
        let karyotype = karyotype.ok_or_else(|| damaged("unknown karyotype"))?;
        out.karyotypes.push(karyotype);
    }
    let same = read_numbers(r, n)?;
    let rests = read_texts(r, n)?;
    let mut name: Vec<u8> = Vec::new();
    for (same, rest) in same.into_iter().zip(rests) {
        let same = index(same)?;
        if same > name.len() {
            return Err(damaged("a name refers to more than the one before"));
        }
        name.truncate(same);
        name.extend_from_slice(rest);
        let span = out.names.store(text(&name)?)?;
        out.names.push(span);
    }
    for _ in 0..r.read_varint_u64()? {
        let name = read_texts(r, 1)?.concat();
        let column = read_attribute(r, n)?;
        out.attributes.insert(text(&name)?.to_owned(), column);
    }
    if !r.is_eof() {
        return Err(damaged("trailing bytes"));
    }
    Ok(out)
}

/// Reads one attribute of `n` samples.
fn read_attribute(r: &mut WireCursor<'_>, n: usize) -> Result<TextColumn, CoreError> {
    let mut out = TextColumn::default();
    match r.read_u8()? {
        PLAIN => {
            let has = r.read_slice(n)?;
            let known = has.iter().filter(|has| **has != 0).count();
            let mut values = read_texts(r, known)?.into_iter();
            for has in has {
                let value = values.by_ref().take(usize::from(*has != 0)).next();
                let span = value.map(|value| out.store(text(value)?)).transpose()?;
                out.push(span.unwrap_or(Span::MISSING));
            }
        }
        DICTIONARY => {
            let known = index(r.read_varint_u64()?)?;
            let values = read_texts(r, known)?.into_iter();
            let spans = values.map(|value| out.store(text(value)?));
            let spans: Vec<Span> = spans.collect::<Result<_, _>>()?;
            for _ in 0..n {
                let span = match index(r.read_varint_u64()?)?.checked_sub(1) {
                    Some(number) => spans.get(number).copied(),
                    None => Some(Span::MISSING),
                };
                out.push(span.ok_or_else(|| damaged("unknown value"))?);
            }
        }
        other => return Err(damaged(&format!("unknown kind of column {other}"))),
    }
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::sample_columns::Sample;

    /// All that the samples say.
    fn rows(samples: &SampleColumns) -> Vec<String> {
        let names: Vec<&str> = samples.attribute_names().collect();
        let row = |(local, s): (u16, Sample<'_>)| {
            let attributes: Vec<_> = names.iter().map(|n| (*n, s.attribute(n))).collect();
            format!("{local} {:?} {:?} {attributes:?}", s.name(), s.karyotype())
        };
        samples.iter().map(row).collect()
    }

    /// Random numbers.
    struct Dice(u64);

    impl Dice {
        fn below(&mut self, n: u64) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mixed = (self.0 ^ (self.0 >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            let mixed = (mixed ^ (mixed >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            (mixed ^ (mixed >> 31)) % n
        }

        fn of<T: Copy>(&mut self, all: &[T]) -> T {
            let n = self.below(all.len() as u64);
            *all.get(usize::try_from(n).unwrap()).unwrap()
        }
    }

    #[test]
    fn samples_with_any_names_and_attributes_come_back() {
        let mut dice = Dice(2);
        for round in 0..60 {
            let shard = dice.below(1 << 40);
            let mut samples = SampleColumns::default();
            for _ in 0..dice.below(200) {
                let local = u16::try_from(dice.below(1 << SHARD_BITS)).unwrap();
                if samples.get(local).is_some() {
                    continue;
                }
                let name = (0..dice.below(8)).map(|_| dice.of(&['a', 'é', '1', '𝛼']));
                let name: String = name.collect();
                samples.set(local, &name, dice.of(&KARYOTYPES)).unwrap();
                for (column, values) in [("batch", 3), ("age", 9_999), ("größe", 2)] {
                    if dice.below(2) == 0 {
                        let value = match dice.below(values) {
                            0 => String::new(),
                            n => n.to_string(),
                        };
                        samples.set_attribute(local, column, Some(&value)).unwrap();
                    }
                }
            }
            let bytes = encode(shard, &samples).unwrap();
            let decoded = decode(shard, &bytes).unwrap();
            assert_eq!(rows(&decoded), rows(&samples), "round {round}");
            assert_eq!(encode(shard, &decoded).unwrap(), bytes);
            if !samples.is_empty() {
                assert!(decode(shard + 1, &bytes).is_err());
            }
        }
    }

    #[test]
    fn numbered_samples_take_about_a_byte() {
        let mut samples = SampleColumns::default();
        for local in 0..=u16::MAX {
            let name = format!("P{local:07}");
            samples.set(local, &name, SexKaryotype::Unknown).unwrap();
        }
        let bytes = encode(0, &samples).unwrap();
        assert!(bytes.len() < 1 << SHARD_BITS, "{} bytes", bytes.len());
    }
}
