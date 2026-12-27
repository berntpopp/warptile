//! Catalog pages with the vectors of 256 neighbouring stripes, see `docs/spec/catalog-pages-v2.md`.
//!
//! Every open needs all of them, so one page per stripe would be one request per stripe.

use std::ops::RangeInclusive;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, SubjectStripeId};

use crate::compact_pages::{damaged, expect_kind, finish, open, seal};
use crate::frame::{len_u64, to_usize};
use crate::manifest::{StripeVectorRecord, VectorRef};

/// Stripes of a page: `stripe >> 8`, a [stripe group](SubjectStripeId::stripe_group).
const STRIPES_SHIFT: u32 = 8;
const KIND_VECTORS: u8 = 7;
const TAG_INLINE: u8 = 0;
const TAG_PUFFIN: u8 = 1;

/// The stripes of a page.
pub(crate) const fn stripes_of(group: u32) -> RangeInclusive<u32> {
    let first = group << STRIPES_SHIFT;
    first..=first | ((1 << STRIPES_SHIFT) - 1)
}

/// Encodes the records of the stripes of `group`, ascending by stripe.
pub(crate) fn encode_vectors(
    group: u32,
    records: &[&StripeVectorRecord],
) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    w.write_u8(KIND_VECTORS);
    w.write_varint_u64(group.into());
    w.write_varint_u64(len_u64(records.len(), "stripes of a page")?);
    for record in records {
        w.write_varint_u64(record.stripe.offset_in_group().into());
        w.write_varint_u64(record.generation);
        w.write_varint_u64(record.folded_lsn);
        match &record.vector {
            VectorRef::Inline { bytes } => {
                w.write_u8(TAG_INLINE);
                w.write_bytes_u32(bytes)?;
            }
            VectorRef::Puffin {
                object_key,
                byte_len,
            } => {
                w.write_u8(TAG_PUFFIN);
                w.write_str_u32(object_key)?;
                w.write_varint_u64(*byte_len);
            }
        }
    }
    seal(&w)
}

/// Decodes what [`encode_vectors`] wrote.
pub(crate) fn decode_vectors(
    group: u32,
    bytes: &[u8],
) -> Result<Vec<StripeVectorRecord>, CoreError> {
    let body = open(bytes)?;
    let r = &mut WireCursor::new(&body);
    expect_kind(r, KIND_VECTORS)?;
    if r.read_varint_u64()? != u64::from(group) {
        return Err(damaged("it belongs to other stripes"));
    }
    let mut out: Vec<StripeVectorRecord> = Vec::new();
    for _ in 0..to_usize(r.read_varint_u64()?, "stripes of a page")? {
        let offset = r.read_varint_u64()?;
        let stripe = stripes_of(group).nth(to_usize(offset, "stripe of a page")?);
        let stripe = SubjectStripeId(stripe.ok_or_else(|| damaged("stripe outside of it"))?);
        if out.last().is_some_and(|before| before.stripe >= stripe) {
            return Err(damaged("stripes out of order"));
        }
        out.push(StripeVectorRecord {
            stripe,
            generation: r.read_varint_u64()?,
            folded_lsn: r.read_varint_u64()?,
            vector: match r.read_u8()? {
                TAG_INLINE => VectorRef::Inline {
                    bytes: r.read_bytes_u32()?.to_vec(),
                },
                TAG_PUFFIN => VectorRef::Puffin {
                    object_key: r.read_str_u32()?,
                    byte_len: r.read_varint_u64()?,
                },
                other => return Err(damaged(&format!("unknown vector tag {other}"))),
            },
        });
    }
    finish(r)?;
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn vectors_are_read_back() {
        let record = |stripe, vector| StripeVectorRecord {
            stripe: SubjectStripeId(stripe),
            generation: 3,
            folded_lsn: u64::MAX,
            vector,
        };
        let puffin = VectorRef::Puffin {
            object_key: "data/vectors/a.puffin".to_owned(),
            byte_len: 9_000,
        };
        let inline = |bytes| VectorRef::Inline { bytes };
        // The last group of a store with as many stripes as there can be.
        let group = u32::MAX >> 8;
        let first = group << 8;
        let records = [
            record(first, inline(vec![1, 2, 3])),
            record(first + 7, puffin),
            record(first + 255, inline(Vec::new())),
        ];
        let page = encode_vectors(group, &records.iter().collect::<Vec<_>>()).unwrap();
        assert_eq!(decode_vectors(group, &page).unwrap(), records);
        assert!(decode_vectors(group - 1, &page).is_err());
        for len in 0..page.len() {
            assert!(decode_vectors(group, page.get(..len).unwrap()).is_err());
        }
        let [first, second, _] = &records;
        let page = encode_vectors(group, &[second, first]).unwrap();
        assert!(decode_vectors(group, &page).is_err());
    }
}
