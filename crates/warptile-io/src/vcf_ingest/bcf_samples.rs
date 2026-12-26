//! Genotype columns of a `BCF` record as `VCF` text, without decoding every value into a buffer of
//! its own. Only the usual forms are handled; the general decoder does the rest and finds errors.

use std::fmt::Write as _;

use noodles::vcf;
use noodles::vcf::header::record::value::map::format::{Number, Type};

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
/// samples in its lower 24 bits and the number of fields above. `None`, with `out` in any state,
/// if the record has a form that is not handled here.
pub(super) fn push_samples(
    mut bytes: &[u8],
    counts: u32,
    header: &vcf::Header,
    out: &mut String,
) -> Option<()> {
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
        return Some(());
    }
    let mut text = std::mem::take(out).into_bytes();
    let expected: usize = fields.iter().map(|f| f.data.len()).sum();
    text.reserve(expected.saturating_mul(2));
    for _ in 0..samples {
        for (at, field) in fields.iter_mut().enumerate() {
            text.push(if at == 0 { b'\t' } else { b':' });
            let (value, rest) = field.data.split_at_checked(field.stride)?;
            field.data = rest;
            push_value(field.kind, value, &mut text)?;
        }
    }
    *out = String::from_utf8(text).ok()?;
    Some(())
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
