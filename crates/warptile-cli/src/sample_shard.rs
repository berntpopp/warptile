//! One file of the sample table: names, karyotypes and attributes of the subjects of one stripe in
//! columns, compressed with Zstd. See `docs/spec/sample-table-v2.md`.

use std::collections::{BTreeMap, BTreeSet};

use warptile_catalog::frame::{decode_frame, encode_frame};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, SexKaryotype};

use crate::sample_table::{SHARD_BITS, Samples};
use crate::store_meta::SampleEntry;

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

fn text(bytes: Vec<u8>) -> Result<String, CoreError> {
    String::from_utf8(bytes).map_err(|_| damaged("text that is not UTF-8"))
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

/// Encodes the samples of one shard.
///
/// # Errors
/// Returns [`CoreError::Codec`] if they are too long.
pub fn encode(samples: &Samples) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    w.write_varint_u64(count(samples.len())?);
    let mut next = samples.keys().next().map_or(0, |id| shard_start(*id));
    w.write_varint_u64(next);
    for id in samples.keys() {
        w.write_varint_u64(id.saturating_sub(next));
        next = id.saturating_add(1);
    }
    for entry in samples.values() {
        let code = (0_u8..).zip(KARYOTYPES);
        let code = code.into_iter().find(|(_, k)| *k == entry.karyotype);
        w.write_u8(code.map_or(0, |(code, _)| code));
    }
    // Of each name only what differs from the start of the one before.
    let mut before: &[u8] = &[];
    let mut rests = Vec::with_capacity(samples.len());
    for entry in samples.values() {
        let name = entry.sample_name.as_bytes();
        let same = before.iter().zip(name).take_while(|(a, b)| a == b).count();
        w.write_varint_u64(count(same)?);
        rests.push(name.get(same..).unwrap_or_default());
        before = name;
    }
    write_texts(&mut w, rests.iter().copied())?;
    let names: BTreeSet<&str> = samples
        .values()
        .flat_map(|s| s.attributes.keys().map(String::as_str))
        .collect();
    w.write_varint_u64(count(names.len())?);
    for name in names {
        write_texts(&mut w, std::iter::once(name.as_bytes()))?;
        write_attribute(&mut w, samples, name)?;
    }
    let packed = zstd::bulk::compress(w.as_slice(), ZSTD_LEVEL)
        .map_err(|e| damaged(&format!("compress: {e}")))?;
    encode_frame(MAGIC_SAMPLES, &packed)
}

const fn shard_start(id: u64) -> u64 {
    (id >> SHARD_BITS) << SHARD_BITS
}

fn write_attribute(w: &mut WireWriter, samples: &Samples, name: &str) -> Result<(), CoreError> {
    let values = || samples.values().map(|s| s.attributes.get(name));
    let mut known: BTreeMap<&str, u64> = BTreeMap::new();
    for value in values().flatten() {
        known.entry(value).or_default();
    }
    if known.len().saturating_mul(2) > samples.len() {
        w.write_u8(PLAIN);
        for v in values() {
            w.write_u8(u8::from(v.is_some()));
        }
        return write_texts(w, values().flatten().map(String::as_bytes));
    }
    w.write_u8(DICTIONARY);
    w.write_varint_u64(count(known.len())?);
    write_texts(w, known.keys().map(|value| value.as_bytes()))?;
    for (number, n) in known.values_mut().zip(1..) {
        *number = n;
    }
    for value in values() {
        let number = value.and_then(|value| known.get(value.as_str()));
        w.write_varint_u64(number.copied().unwrap_or(0));
    }
    Ok(())
}

/// Reads what [`encode`] wrote for `shard`.
///
/// # Errors
/// Returns framing and decoding errors.
pub fn decode(shard: u64, bytes: &[u8]) -> Result<Samples, CoreError> {
    CoreError::reject_newer(MAGIC_SAMPLES, bytes)?;
    let body = zstd::stream::decode_all(decode_frame(MAGIC_SAMPLES, bytes)?)
        .map_err(|e| damaged(&format!("decompress: {e}")))?;
    let r = &mut WireCursor::new(&body);
    let n = index(r.read_varint_u64()?)?;
    let mut next = r.read_varint_u64()?;
    let mut entries = Vec::new();
    for gap in read_numbers(r, n)? {
        let id = next.saturating_add(gap);
        if id >> SHARD_BITS != shard {
            return Err(damaged("a sample outside of its file"));
        }
        next = id.saturating_add(1);
        entries.push(SampleEntry {
            subject_id: id,
            sample_name: String::new(),
            karyotype: SexKaryotype::Unknown,
            attributes: BTreeMap::new(),
        });
    }
    for (entry, code) in entries.iter_mut().zip(r.read_slice(n)?) {
        let karyotype = KARYOTYPES.get(usize::from(*code));
        entry.karyotype = *karyotype.ok_or_else(|| damaged("unknown karyotype"))?;
    }
    let same = read_numbers(r, n)?;
    let rests = read_texts(r, n)?;
    let mut name: Vec<u8> = Vec::new();
    for ((entry, same), rest) in entries.iter_mut().zip(same).zip(rests) {
        let same = index(same)?;
        if same > name.len() {
            return Err(damaged("a name refers to more than the one before"));
        }
        name.truncate(same);
        name.extend_from_slice(rest);
        entry.sample_name = text(name.clone())?;
    }
    for _ in 0..r.read_varint_u64()? {
        let attribute = read_texts(r, 1)?.concat();
        read_attribute(r, &mut entries, &text(attribute)?)?;
    }
    if !r.is_eof() {
        return Err(damaged("trailing bytes"));
    }
    Ok(entries.into_iter().map(|s| (s.subject_id, s)).collect())
}

fn read_attribute(
    r: &mut WireCursor<'_>,
    entries: &mut [SampleEntry],
    name: &str,
) -> Result<(), CoreError> {
    let owned = |value: &[u8]| text(value.to_vec());
    match r.read_u8()? {
        PLAIN => {
            let has = r.read_slice(entries.len())?;
            let known = entries.iter_mut().zip(has).filter(|(_, has)| **has != 0);
            let known: Vec<&mut SampleEntry> = known.map(|(entry, _)| entry).collect();
            let values = read_texts(r, known.len())?;
            for (entry, value) in known.into_iter().zip(values) {
                entry.attributes.insert(name.to_owned(), owned(value)?);
            }
        }
        DICTIONARY => {
            let n = index(r.read_varint_u64()?)?;
            let values = read_texts(r, n)?;
            for entry in entries {
                let Some(number) = index(r.read_varint_u64()?)?.checked_sub(1) else {
                    continue;
                };
                let value = values.get(number);
                let value = value.ok_or_else(|| damaged("unknown value"))?;
                entry.attributes.insert(name.to_owned(), owned(value)?);
            }
        }
        other => return Err(damaged(&format!("unknown kind of column {other}"))),
    }
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn sample(id: u64, name: String) -> (u64, SampleEntry) {
        let entry = SampleEntry {
            subject_id: id,
            sample_name: name,
            karyotype: SexKaryotype::Unknown,
            attributes: BTreeMap::new(),
        };
        (id, entry)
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
            let mut samples = Samples::new();
            for _ in 0..dice.below(200) {
                let id = (shard << SHARD_BITS) + dice.below(1 << SHARD_BITS);
                let name = (0..dice.below(8)).map(|_| dice.of(&['a', 'é', '1', '𝛼']));
                let (id, mut entry) = sample(id, name.collect());
                entry.karyotype = dice.of(&KARYOTYPES);
                for (column, values) in [("batch", 3), ("age", 9_999), ("größe", 2)] {
                    if dice.below(2) == 0 {
                        let value = match dice.below(values) {
                            0 => String::new(),
                            n => n.to_string(),
                        };
                        entry.attributes.insert(column.to_owned(), value);
                    }
                }
                samples.insert(id, entry);
            }
            let bytes = encode(&samples).unwrap();
            assert_eq!(decode(shard, &bytes).unwrap(), samples, "round {round}");
            if !samples.is_empty() {
                assert!(decode(shard + 1, &bytes).is_err());
            }
        }
    }

    #[test]
    fn numbered_samples_take_about_a_byte() {
        let samples = (0..1 << SHARD_BITS).map(|id| sample(id, format!("P{id:07}")));
        let bytes = encode(&samples.collect()).unwrap();
        assert!(bytes.len() < 1 << SHARD_BITS, "{} bytes", bytes.len());
    }
}
