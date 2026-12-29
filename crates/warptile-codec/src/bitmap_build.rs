//! Cheap construction and checks of stripe-local Roaring bitmaps.

use crate::roaring::RoaringBitmap as Bitmap;

/// Builds a bitmap from subject ids, which are usually strictly ascending.
///
/// Ascending ids are copied directly into a single container instead of being inserted one by one.
#[must_use]
pub fn bitmap_from_u16s(values: &[u16]) -> Bitmap {
    if values.is_empty() {
        return Bitmap::new();
    }
    let ascending = values.windows(2).all(|w| matches!(w, [a, b] if a < b));
    if ascending {
        return Bitmap::from_sorted_unique_u16s(values);
    }
    let mut sorted = values.to_vec();
    sorted.sort_unstable();
    sorted.dedup();
    Bitmap::from_sorted_unique_u16s(&sorted)
}

/// Same as [`bitmap_from_u16s`] for wider ids, which may lie outside a stripe.
#[must_use]
pub fn bitmap_from_ids(ids: &[u32]) -> Bitmap {
    Bitmap::of(ids)
}

/// Bitmap of the stripe-local ids whose bit is set in `words`. Ids beyond a stripe are left out.
#[must_use]
pub fn bitmap_from_words(words: &[u64]) -> Bitmap {
    Bitmap::from_stripe_words(words)
}

/// Returns `true` when `plane` is a subset of `carriers`, testing the usual cases (no subject, or
/// every carrier) without intersecting the bitmaps.
#[must_use]
pub fn is_subset_plane(plane: &Bitmap, carriers: &Bitmap) -> bool {
    let count = plane.cardinality();
    count == 0 || (count <= carriers.cardinality() && plane.and_cardinality(carriers) == count)
}

#[cfg(test)]
mod tests {
    use warptile_core::bits::set_bit;

    use super::*;
    use crate::roaring::Portable;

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
