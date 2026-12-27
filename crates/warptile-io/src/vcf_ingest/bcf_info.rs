//! Removes `INFO` fields from a `BCF` record that nobody will read. Decoding them would take much
//! of the time of an import: joint calls and annotated files have hundreds.

use noodles::vcf;

use super::bcf_columns::{take_integer, take_type};

/// Offset of the number of `INFO` fields, after the lengths of both parts, and of the lower half of
/// the number of alleles.
const COUNT_AT: usize = 24;
/// Offset of the identifier.
const STRINGS_AT: usize = 32;

/// Removes all fields but those with the names `kept`. A record of unknown form stays as it is, so
/// that the general decoder finds its errors.
pub(super) fn keep_info(record: &mut Vec<u8>, kept: &[&str], header: &vcf::Header) {
    let _ = try_keep(record, kept, header);
}

fn try_keep(record: &mut Vec<u8>, kept: &[&str], header: &vcf::Header) -> Option<()> {
    let shared = u32::from_le_bytes(*record.first_chunk()?);
    let shared_end = usize::try_from(shared).ok()?.checked_add(8)?;
    let counts: [u8; 4] = *record.get(COUNT_AT..)?.first_chunk()?;
    let [info_low, info_high, alleles_low, alleles_high] = counts;
    let mut rest = record.get(STRINGS_AT..shared_end)?;
    // Identifier, alleles and filters.
    for _ in 0..u32::from(u16::from_le_bytes([alleles_low, alleles_high])) + 2 {
        skip_value(&mut rest)?;
    }
    let start = shared_end.checked_sub(rest.len())?;
    let mut left = Vec::new();
    let mut count = 0_u16;
    for _ in 0..u16::from_le_bytes([info_low, info_high]) {
        let field = rest;
        let (kind, 1) = take_type(&mut rest)? else {
            return None;
        };
        let key = usize::try_from(take_integer(&mut rest, kind)?).ok()?;
        let key = header.string_maps().strings().get_index(key)?;
        skip_value(&mut rest)?;
        if kept.contains(&key) {
            left.extend(field.get(..field.len().checked_sub(rest.len())?)?);
            count += 1;
        }
    }
    if !rest.is_empty() {
        return None;
    }
    let length = u32::try_from(start.checked_add(left.len())?.checked_sub(8)?).ok()?;
    record.splice(start..shared_end, left);
    record
        .first_chunk_mut()
        .map(|to| *to = length.to_le_bytes())?;
    let to = record.get_mut(COUNT_AT..)?.first_chunk_mut::<2>()?;
    *to = count.to_le_bytes();
    Some(())
}

fn skip_value(bytes: &mut &[u8]) -> Option<()> {
    let (kind, count) = take_type(bytes)?;
    let width = match kind {
        0 if count == 0 => 0,
        1 | 7 => 1,
        2 => 2,
        3 | 5 => 4,
        _ => return None,
    };
    *bytes = bytes.get(count.checked_mul(width)?..)?;
    Some(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use crate::vcf_ingest::bcf_records::tests::header;

    /// A record without genotypes, with `AC` twice (keys 1 and 2 of the header) around a text.
    fn record(info: &[&[u8]]) -> Vec<u8> {
        let mut shared = Vec::new();
        for n in [0, 9, 1, 0x7f80_0001_u32] {
            shared.extend(n.to_le_bytes());
        }
        let count = u32::try_from(info.len()).unwrap();
        shared.extend(((2 << 16) | count).to_le_bytes());
        shared.extend(0_u32.to_le_bytes());
        shared.extend([0x07, 0x17, b'A', 0x17, b'C', 0x11, 0x00]);
        shared.extend(info.concat());
        let mut out = Vec::new();
        out.extend(u32::try_from(shared.len()).unwrap().to_le_bytes());
        out.extend(3_u32.to_le_bytes());
        out.extend(shared);
        out.extend(b"end");
        out
    }

    #[test]
    fn only_the_named_fields_stay() {
        let header = header();
        let strings = header.string_maps().strings();
        let key = |name: &str| u8::try_from(strings.get_index_of(name).unwrap()).unwrap();
        let ac = [0x11, key("AC"), 0x12, 300_u16.to_le_bytes()[0], 1];
        // 20 bytes, whose number is a value of its own, a flag, and no value.
        let long = [&[0x11, key("PID"), 0xf7, 0x11, 20][..], &[b'x'; 20]].concat();
        let flag = [0x11, key("GQ"), 0x00];
        let all = record(&[&long, &ac, &flag, &long]);
        for (kept, expected) in [
            (vec!["AC"], record(&[&ac])),
            (vec!["GQ", "AC"], record(&[&ac, &flag])),
            (vec![], record(&[])),
            (vec!["AC", "GQ", "PID"], all.clone()),
        ] {
            let mut found = all.clone();
            keep_info(&mut found, &kept, &header);
            assert_eq!(found, expected);
        }
        // Cut within the fields, an unknown key, or an unknown type.
        let mut short = all.clone();
        short[0] -= 1;
        let mut unknown = record(&[&ac]);
        let at = unknown.len() - 7;
        unknown[at] = 100;
        let mut odd = record(&[&ac]);
        let at = odd.len() - 6;
        odd[at] = 0x14;
        for broken in [short, unknown, odd, all[..30].to_vec(), Vec::new()] {
            let mut found = broken.clone();
            keep_info(&mut found, &[], &header);
            assert_eq!(found, broken);
        }
    }
}
