//! Planes of a part of the carriers of a site.

use crate::RoaringBitmap as Bitmap;
use warptile_core::CoreError;
use warptile_core::bits::count_bits;
use warptile_core::wire::{WireCursor, WireWriter};

use super::Words;
use super::pbwt::{STRIPE_WORDS, get_word_bit, set_word_bit};
use crate::wire_ext::{
    codec_err, portable_bytes, read_subject_bitmap, read_varint_usize, varint_len_u64, write_len,
};

pub(super) const SUBSET_EMPTY: u8 = 0;
pub(super) const SUBSET_FULL: u8 = 1;
pub(super) const SUBSET_DEFICIT: u8 = 2;
pub(super) const SUBSET_DIRECT: u8 = 3;
pub(super) const SUBSET_RANK_BITS: u8 = 4;

/// One bit per subject, for as many subjects as `len` words have.
pub(super) fn words_of(set: &Bitmap, len: usize) -> Words {
    let mut words = vec![0; len];
    set.word_range_to_bitset(0, &mut words);
    words.into()
}

fn pack_rank_subset(carriers: &Bitmap, plane: &Bitmap, carrier_count: usize) -> Vec<u8> {
    let mut plane_words = [0_u64; STRIPE_WORDS];
    for s in plane.to_vec() {
        set_word_bit(&mut plane_words, s);
    }
    let rank_bytes = carrier_count.div_ceil(8);
    let mut out = Vec::with_capacity(1 + rank_bytes);
    out.push(SUBSET_RANK_BITS);
    out.resize(1 + rank_bytes, 0);
    if let Some(packed) = out.get_mut(1..) {
        for (rank, s) in carriers.to_vec().into_iter().enumerate() {
            if get_word_bit(&plane_words, s)
                && let Some(byte) = packed.get_mut(rank / 8)
            {
                *byte |= 1_u8 << (rank % 8);
            }
        }
    }
    out
}

/// Encodes a subset bitmap (`plane ⊆ carriers`) using the smallest of:
/// empty (`1 B`), full (`1 B`), rank-aligned 1-bit/carrier slice (`1 + ceil(k/8) B`),
/// deficit `carriers \ plane` (e.g. `fail = carriers \ pass`), or direct portable Roaring.
pub(super) fn encode_subset_plane(carriers: &Bitmap, plane: &Bitmap) -> Result<Vec<u8>, CoreError> {
    let plane_card = plane.cardinality();
    if plane_card == 0 {
        return Ok(vec![SUBSET_EMPTY]);
    }
    let carrier_card = carriers.cardinality();
    if plane_card == carrier_card {
        return Ok(vec![SUBSET_FULL]);
    }
    let deficit_card = carrier_card - plane_card;
    let (mode, roaring_raw) = if deficit_card <= plane_card {
        (SUBSET_DEFICIT, portable_bytes(&carriers.andnot(plane)))
    } else {
        (SUBSET_DIRECT, portable_bytes(plane))
    };
    let k = usize::try_from(carrier_card).unwrap_or(0);
    let rank_total = 1 + k.div_ceil(8);
    let roaring_total =
        1 + varint_len_u64(u64::try_from(roaring_raw.len()).unwrap_or(0)) + roaring_raw.len();
    if rank_total < roaring_total {
        return Ok(pack_rank_subset(carriers, plane, k));
    }
    let mut w = WireWriter::with_capacity(roaring_total);
    w.write_u8(mode);
    write_len(&mut w, roaring_raw.len(), "subset bitmap length")?;
    w.write_raw(&roaring_raw);
    Ok(w.into_bytes())
}

/// Members of `carriers` whose rank has its bit set in `raw`.
fn select_ranks(carriers: &[u64], raw: &[u8]) -> Words {
    let mut raw = raw.iter();
    // Bits that were read but not yet used.
    let (mut ranks, mut count) = (0_u128, 0_u32);
    let selected = carriers.iter().map(|&word| {
        while count < word.count_ones() {
            let Some(byte) = raw.next() else { break };
            ranks |= u128::from(*byte) << count;
            count += 8;
        }
        let (mut left, mut out) = (word, 0);
        while left != 0 {
            // Not branching on the bit of the rank, which follows no pattern.
            let lowest = left & left.wrapping_neg();
            out |= lowest * u64::from(ranks & 1 == 1);
            ranks >>= 1;
            left ^= lowest;
        }
        count = count.saturating_sub(word.count_ones());
        out
    });
    selected.collect()
}

/// Members of `carriers`, one bit per subject. `None` stands for all of them.
pub(super) fn read_subset_plane(
    cur: &mut WireCursor<'_>,
    carriers: &[u64],
    bound: u32,
    name: &str,
) -> Result<Option<Words>, CoreError> {
    let mode = cur.read_u8()?;
    match mode {
        SUBSET_EMPTY => Ok(Some(vec![0; carriers.len()].into())),
        SUBSET_FULL => Ok(None),
        SUBSET_DEFICIT | SUBSET_DIRECT => {
            let set = read_subject_bitmap(cur, bound)?;
            let mut words = words_of(&set, carriers.len());
            if set.is_empty() || words.iter().zip(carriers).any(|(w, c)| w & !c != 0) {
                return Err(codec_err(format!(
                    "{name} plane is invalid or not a subset of its carriers"
                )));
            }
            if mode == SUBSET_DEFICIT {
                for (word, all) in words.iter_mut().zip(carriers) {
                    *word ^= all;
                }
            }
            Ok(Some(words))
        }
        SUBSET_RANK_BITS => decode_rank_bits_subset(cur, carriers, name).map(Some),
        other => Err(codec_err(format!("invalid {name} subset mode {other}"))),
    }
}

pub(super) fn decode_rank_bits_subset(
    cur: &mut WireCursor<'_>,
    carriers: &[u64],
    name: &str,
) -> Result<Words, CoreError> {
    let k = count_bits(carriers);
    let raw = cur.read_slice(k.div_ceil(8))?;
    let rem = k % 8;
    if rem != 0 && raw.last().is_some_and(|&b| (b >> rem) != 0) {
        return Err(codec_err(format!(
            "non-zero padding bits in {name} rank plane"
        )));
    }
    let selected = select_ranks(carriers, raw);
    let count = count_bits(&selected);
    if count == 0 || count == k {
        return Err(codec_err(format!("non-canonical {name} rank plane")));
    }
    Ok(selected)
}

pub(super) fn skip_subset_plane(
    cur: &mut WireCursor<'_>,
    carrier_count: usize,
    name: &str,
) -> Result<(), CoreError> {
    match cur.read_u8()? {
        SUBSET_EMPTY | SUBSET_FULL => Ok(()),
        SUBSET_DEFICIT | SUBSET_DIRECT => {
            let len = read_varint_usize(cur, "subset bitmap length")?;
            let _ = cur.read_slice(len)?;
            Ok(())
        }
        SUBSET_RANK_BITS => {
            let _ = cur.read_slice(carrier_count.div_ceil(8))?;
            Ok(())
        }
        other => Err(codec_err(format!("invalid {name} subset mode {other}"))),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    #[test]
    fn ranks_select_carriers() {
        for step in [1_u32, 2, 3, 7, 50, 64, 129] {
            let carriers: Vec<u32> = (0..1_000).filter(|s| s % step == 0).collect();
            let chosen = |rank: usize| (rank * rank) % 5 < 2;
            let mut raw = vec![0_u8; carriers.len().div_ceil(8)];
            for rank in (0..carriers.len()).filter(|rank| chosen(*rank)) {
                *raw.get_mut(rank / 8).unwrap() |= 1 << (rank % 8);
            }
            let members = carriers.iter().enumerate();
            let members = members.filter(|(rank, _)| chosen(*rank)).map(|(_, s)| *s);
            let expected = words_of(&members.collect(), 16);
            let carriers = words_of(&Bitmap::of(&carriers), 16);
            assert_eq!(select_ranks(&carriers, &raw), expected, "{step}");
        }
    }
}
