//! Cheap construction and checks of stripe-local Roaring bitmaps.

use croaring::{Bitmap, Portable};
use warptile_core::bits::{count_bits, numbers};

/// Portable serialization cookie of a bitmap without run containers.
const NO_RUN_COOKIE: u32 = 12_346;
/// Bytes before the values of a one-container portable bitmap.
const HEADER_LEN: u32 = 16;
/// Largest cardinality stored as an array container; larger ones have a bit per value.
const MAX_ARRAY_LEN: usize = 4_096;
const BITS_LEN: usize = 8_192;

/// Builds a bitmap from subject ids, which are usually strictly ascending.
///
/// Ascending ids are copied as one container instead of being inserted one at a time.
#[must_use]
pub fn bitmap_from_u16s(values: &[u16]) -> Bitmap {
    if values.is_empty() {
        return Bitmap::new();
    }
    let ascending = values.windows(2).all(|w| matches!(w, [a, b] if a < b));
    ascending
        .then(|| one_container(values))
        .flatten()
        .unwrap_or_else(|| {
            let widened: Vec<u32> = values.iter().map(|&v| u32::from(v)).collect();
            Bitmap::of(&widened)
        })
}

/// Same as [`bitmap_from_u16s`] for wider ids, which may lie outside a stripe.
#[must_use]
pub fn bitmap_from_ids(ids: &[u32]) -> Bitmap {
    let narrow: Option<Vec<u16>> = ids.iter().map(|&id| u16::try_from(id).ok()).collect();
    narrow.map_or_else(|| Bitmap::of(ids), |ids| bitmap_from_u16s(&ids))
}

/// Bitmap of the stripe-local ids whose bit is set in `words`. Ids beyond a stripe are left out.
#[must_use]
pub fn bitmap_from_words(words: &[u64]) -> Bitmap {
    let words = words.get(..BITS_LEN / 8).unwrap_or(words);
    let count = count_bits(words);
    if count <= MAX_ARRAY_LEN {
        let ids: Vec<u16> = numbers(words).map_while(|id| id.try_into().ok()).collect();
        return bitmap_from_u16s(&ids);
    }
    let bits = container(count, BITS_LEN, |body| {
        for (slot, word) in body.as_chunks_mut::<8>().0.iter_mut().zip(words) {
            *slot = word.to_le_bytes();
        }
    });
    bits.unwrap_or_default()
}

fn one_container(values: &[u16]) -> Option<Bitmap> {
    if values.len() <= MAX_ARRAY_LEN {
        return container(values.len(), values.len().saturating_mul(2), |body| {
            for (slot, v) in body.as_chunks_mut::<2>().0.iter_mut().zip(values) {
                *slot = v.to_le_bytes();
            }
        });
    }
    container(values.len(), BITS_LEN, |body| {
        for v in values {
            if let Some(byte) = body.get_mut(usize::from(v >> 3)) {
                *byte |= 1 << (v & 7);
            }
        }
    })
}

/// Bitmap of `count` ids in one container, whose `body_len` bytes `fill` writes.
fn container(count: usize, body_len: usize, fill: impl FnOnce(&mut [u8])) -> Option<Bitmap> {
    let last = u16::try_from(count.checked_sub(1)?).ok()?;
    let header_len = usize::try_from(HEADER_LEN).ok()?;
    let mut wire = vec![0_u8; body_len.saturating_add(header_len)];
    let (header, body) = wire.split_at_mut_checked(header_len)?;
    // Cookie, one container, its key 0 and cardinality less one, and its offset.
    let fields = [NO_RUN_COOKIE, 1, u32::from(last) << 16, HEADER_LEN];
    for (slot, field) in header.as_chunks_mut::<4>().0.iter_mut().zip(fields) {
        *slot = field.to_le_bytes();
    }
    fill(body);
    Bitmap::try_deserialize::<Portable>(&wire)
}

/// Returns `true` when `plane` is a subset of `carriers`, testing the usual cases (no subject, or
/// every carrier) without intersecting the bitmaps.
#[must_use]
pub fn is_subset_plane(plane: &Bitmap, carriers: &Bitmap) -> bool {
    // Roaring counts an intersection several times faster than it tests a subset.
    let count = plane.cardinality();
    count == 0 || (count <= carriers.cardinality() && plane.and_cardinality(carriers) == count)
}

#[cfg(test)]
mod tests {
    use warptile_core::bits::set_bit;

    use super::*;

    #[test]
    fn matches_element_wise_insertion() {
        let every_third: Vec<u16> = (0..=u16::MAX).step_by(3).collect();
        let cases: [&[u16]; 8] = [
            &[],
            &[0],
            &[u16::MAX],
            &[0, 1, 2, 7, 65_535],
            &[5, 3, 3, 9],
            &[4, 4],
            every_third.get(..4_096).unwrap_or_default(),
            &every_third,
        ];
        for values in cases {
            let mut expected = Bitmap::new();
            for &v in values {
                expected.add(u32::from(v));
            }
            let built = bitmap_from_u16s(values);
            assert_eq!(built, expected);
            let wide: Vec<u32> = values.iter().map(|&v| u32::from(v)).collect();
            let mut words = [0; 1024];
            for id in &wide {
                set_bit(&mut words, *id);
            }
            let from_words = bitmap_from_words(&words);
            assert_eq!(from_words, expected);
            assert_eq!(
                from_words.serialize::<Portable>(),
                expected.serialize::<Portable>()
            );
            assert_eq!(bitmap_from_ids(&wide), expected);
            assert_eq!(
                built.serialize::<Portable>(),
                expected.serialize::<Portable>()
            );
        }
    }

    #[test]
    fn subset_shortcuts_agree_with_the_definition() {
        let sets = [&[][..], &[1], &[1, 2], &[2, 3], &[1, 2, 3], &[4]].map(Bitmap::of);
        for a in &sets {
            for b in &sets {
                let expected = a.iter().all(|x| b.contains(x));
                assert_eq!(is_subset_plane(a, b), expected, "{a:?} {b:?}");
            }
        }
    }
}
