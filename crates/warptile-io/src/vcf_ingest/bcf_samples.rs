//! Genotype columns of a `BCF` record as `VCF` text, without decoding every value into a buffer of
//! its own. Only the usual forms are handled; the general decoder does the rest and finds errors.

use std::fmt::Write as _;

use noodles::vcf;
use noodles::vcf::header::record::value::map::format::{Number, Type};

/// Fields that say which genotypes are phased with each other.
const PHASE_TAGS: [&str; 3] = ["PS", "PSL", "PSO"];

/// Values of one `FORMAT` field: for each sample `width` numbers or bytes.
struct Field<'a> {
    kind: Kind,
    data: &'a [u8],
    /// Bytes per sample.
    stride: usize,
}

#[derive(Clone, Copy)]
enum Kind {
    Genotype,
    Int8,
    Int16,
    Int32,
    Float,
    Text,
    /// Text in which commas separate values.
    TextList,
}

/// Appends the columns `FORMAT` and following to `out`, each after a tab. `counts` has the number of
/// samples in its lower 24 bits and the number of fields above. With `genotypes_only`, the cells end
/// after `GT` if it is the first field and there are no phase sets, although `FORMAT` names all;
/// returns whether they do.
/// `None`, with `out` in any state, if the record has a form that is not handled here.
pub(super) fn push_samples(
    mut bytes: &[u8],
    counts: u32,
    header: &vcf::Header,
    genotypes_only: bool,
    out: &mut String,
) -> Option<bool> {
    let samples = usize::try_from(counts & 0x00ff_ffff).ok()?;
    let mut names: Vec<&str> = Vec::new();
    let mut fields = Vec::new();
    for _ in 0..counts >> 24 {
        let (name, field) = take_field(&mut bytes, samples, header)?;
        if names.contains(&name) {
            return None;
        }
        out.push(if names.is_empty() { '\t' } else { ':' });
        out.push_str(name);
        names.push(name);
        fields.push(field);
    }
    if fields.is_empty() {
        return Some(false);
    }
    // Phase sets are kept in every profile.
    let is_short = genotypes_only
        && names.first() == Some(&"GT")
        && names.len() > 1
        && !names.iter().any(|name| PHASE_TAGS.contains(name));
    if is_short {
        fields.truncate(1);
    }
    let mut text = std::mem::take(out).into_bytes();
    let expected: usize = fields.iter().map(|f| f.data.len()).sum();
    text.reserve(expected.saturating_mul(2));
    if let [field] = fields.as_slice()
        && matches!(field.kind, Kind::Genotype)
        && field.stride == 2
    {
        push_diploid(field.data, &mut text)?;
        *out = String::from_utf8(text).ok()?;
        return Some(is_short);
    }
    for _ in 0..samples {
        for (at, field) in fields.iter_mut().enumerate() {
            text.push(if at == 0 { b'\t' } else { b':' });
            let (value, rest) = field.data.split_at_checked(field.stride)?;
            field.data = rest;
            push_value(field.kind, value, &mut text)?;
        }
    }
    *out = String::from_utf8(text).ok()?;
    Some(is_short)
}

/// Reads name, type and values of the next field.
fn take_field<'a, 'h>(
    bytes: &mut &'a [u8],
    samples: usize,
    header: &'h vcf::Header,
) -> Option<(&'h str, Field<'a>)> {
    let (kind, count) = take_type(bytes)?;
    if count != 1 {
        return None;
    }
    let key = usize::try_from(take_integer(bytes, kind)?).ok()?;
    let key = header.string_maps().strings().get_index(key)?;
    let (name, format) = header.formats().get_key_value(key)?;
    let (stored, count) = take_type(bytes)?;
    if count == 0 {
        return None;
    }
    let kind = match (stored, format.ty(), format.number()) {
        (1, _, _) if name == "GT" => Kind::Genotype,
        _ if name == "GT" => return None,
        (1, Type::Integer, _) => Kind::Int8,
        (2, Type::Integer, _) => Kind::Int16,
        (3, Type::Integer, _) => Kind::Int32,
        (5, Type::Float, _) => Kind::Float,
        (7, Type::String, Number::Count(1)) => Kind::Text,
        (7, Type::String, _) => Kind::TextList,
        _ => return None,
    };
    if matches!(format.number(), Number::Count(0)) && !matches!(kind, Kind::Genotype) {
        return None;
    }
    let width = match kind {
        Kind::Int16 => 2,
        Kind::Int32 | Kind::Float => 4,
        _ => 1,
    };
    let stride = count.checked_mul(width)?;
    let (data, rest) = bytes.split_at_checked(stride.checked_mul(samples)?)?;
    *bytes = rest;
    Some((name.as_str(), Field { kind, data, stride }))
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

fn push_value(kind: Kind, value: &[u8], out: &mut Vec<u8>) -> Option<()> {
    match kind {
        Kind::Genotype => push_genotype(value, out),
        Kind::Int8 => {
            let values = value.iter().map(|b| i32::from(i8::from_le_bytes([*b])));
            push_integers(values, i32::from(i8::MIN), out)
        }
        Kind::Int16 => {
            let values = value.as_chunks().0.iter();
            let values = values.map(|b| i32::from(i16::from_le_bytes(*b)));
            push_integers(values, i32::from(i16::MIN), out)
        }
        Kind::Int32 => {
            let values = value.as_chunks().0.iter().map(|b| i32::from_le_bytes(*b));
            push_integers(values, i32::MIN, out)
        }
        Kind::Float => push_floats(value, out),
        Kind::Text => push_text(value, false, out),
        Kind::TextList => push_text(value, true, out),
    }
}

/// The smallest number stands for a missing value, the next for the end of the values, and six more
/// are reserved.
fn push_integers(values: impl Iterator<Item = i32>, missing: i32, out: &mut Vec<u8>) -> Option<()> {
    let mut count = 0_usize;
    for value in values {
        if value == missing + 1 {
            break;
        }
        if count > 0 {
            out.push(b',');
        }
        count += 1;
        if value == missing {
            out.push(b'.');
        } else if value < missing + 8 {
            return None;
        } else {
            push_integer(value, out);
        }
    }
    (count > 0).then_some(())
}

fn push_integer(value: i32, out: &mut Vec<u8>) {
    // Most depths and qualities have two digits.
    if let Ok(small @ 0..=99) = u8::try_from(value) {
        if small >= 10 {
            out.push(b'0' + small / 10);
        }
        out.push(b'0' + small % 10);
        return;
    }
    if value < 0 {
        out.push(b'-');
    }
    let mut rest = value.unsigned_abs();
    let mut digits = [0_u8; 10];
    let mut used = 0_usize;
    for digit in digits.iter_mut().rev() {
        *digit = b'0' + u8::try_from(rest % 10).unwrap_or(0);
        rest /= 10;
        used += 1;
        if rest == 0 {
            break;
        }
    }
    out.extend(digits.iter().skip(10 - used));
}

/// Twice the allele number plus two, or 0 if missing, plus 1 if phased.
fn push_genotype(value: &[u8], out: &mut Vec<u8>) -> Option<()> {
    const END: u8 = 0x81;
    for (at, &code) in value.iter().take_while(|c| **c != END).enumerate() {
        if code >= 0x80 {
            return None;
        }
        if at > 0 {
            out.push(if code & 1 == 1 { b'|' } else { b'/' });
        }
        match code >> 1 {
            0 => out.push(b'.'),
            allele => push_integer(i32::from(allele) - 1, out),
        }
    }
    (value.first() != Some(&END)).then_some(())
}

/// Cells of diploid genotypes, each after a tab. Blocks in which all alleles have one digit are
/// written at once, which vectorises.
fn push_diploid(data: &[u8], out: &mut Vec<u8>) -> Option<()> {
    /// Code of allele 9, phased.
    const LAST: u8 = 21;
    let digit = |code: u8| b'/' + (code >> 1) - u8::from(code < 2);
    let (blocks, rest) = data.as_chunks::<32>();
    for block in blocks {
        if block.iter().fold(0, |most, code| most.max(*code)) <= LAST {
            let mut text = [[0_u8; 4]; 16];
            for (cell, [a, b]) in text.iter_mut().zip(block.as_chunks().0) {
                let separator = if b & 1 == 1 { b'|' } else { b'/' };
                *cell = [b'\t', digit(*a), separator, digit(*b)];
            }
            out.extend_from_slice(text.as_flattened());
        } else {
            push_cells(block, out)?;
        }
    }
    push_cells(rest, out)
}

fn push_cells(data: &[u8], out: &mut Vec<u8>) -> Option<()> {
    data.chunks(2).try_for_each(|cell| {
        out.push(b'\t');
        push_genotype(cell, out)
    })
}

fn push_floats(value: &[u8], out: &mut Vec<u8>) -> Option<()> {
    const MISSING: u32 = 0x7f80_0001;
    const END: u32 = 0x7f80_0002;
    let mut text = String::new();
    for bytes in value.as_chunks().0 {
        let bits = u32::from_le_bytes(*bytes);
        if bits == END {
            break;
        }
        if !text.is_empty() {
            text.push(',');
        }
        let number = f32::from_bits(bits);
        if bits == MISSING {
            text.push('.');
        } else if number.is_nan() {
            return None;
        } else {
            write!(text, "{number}").ok()?;
        }
    }
    out.extend(text.as_bytes());
    (!text.is_empty()).then_some(())
}

fn push_text(value: &[u8], list: bool, out: &mut Vec<u8>) -> Option<()> {
    let end = value.iter().position(|b| *b == 0).unwrap_or(value.len());
    let text = value.get(..end)?;
    let plain = |b: &u8| (b' '..=b'~').contains(b) && *b != b':' && !(list && *b == b',');
    if text.is_empty() || !text.iter().all(plain) {
        return None;
    }
    out.extend(text);
    Some(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn blocks_of_diploid_genotypes_equal_single_cells() {
        let mut seed = 5_u32;
        let mut next = |most: u32| {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            u8::try_from((seed >> 8) % most).unwrap()
        };
        let mut failed = 0;
        for round in 0..3_000 {
            // Codes up to those of allele 9, of alleles with more digits, or any.
            let most = [22, 24, 256][round % 3];
            let mut data: Vec<u8> = (0..2 * (round % 70)).map(|_| next(22)).collect();
            if let Some(code) = data.get_mut(round % 53) {
                *code = next(most);
            }
            let (mut blocks, mut cells) = (Vec::new(), Vec::new());
            let is_valid = push_cells(&data, &mut cells);
            assert_eq!(push_diploid(&data, &mut blocks), is_valid);
            if is_valid.is_some() {
                assert_eq!(blocks, cells);
            } else {
                failed += 1;
            }
        }
        assert!(failed > 100, "{failed}");
    }
}
