//! Cheap construction and checks of stripe-local Roaring bitmaps.

use croaring::{Bitmap, Portable};

/// Portable serialization cookie of a bitmap without run containers.
const NO_RUN_COOKIE: u32 = 12_346;
/// Bytes before the values of a one-container portable bitmap.
const HEADER_LEN: u32 = 16;
/// Largest cardinality stored as an array container.
const MAX_ARRAY_LEN: usize = 4_096;

/// Builds a bitmap from subject ids, which are usually strictly ascending.
///
/// Ascending ids are copied as one array container instead of being inserted one at a time.
#[must_use]
pub fn bitmap_from_u16s(values: &[u16]) -> Bitmap {
    if values.is_empty() {
        return Bitmap::new();
    }
    let ascending = values.windows(2).all(|w| matches!(w, [a, b] if a < b));
    ascending
        .then(|| array_bitmap(values))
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

fn array_bitmap(values: &[u16]) -> Option<Bitmap> {
    if values.len() > MAX_ARRAY_LEN {
        return None;
    }
    let last = u16::try_from(values.len().checked_sub(1)?).ok()?;
    let header_len = usize::try_from(HEADER_LEN).ok()?;
    let mut wire = vec![0_u8; values.len().saturating_mul(2).saturating_add(header_len)];
    let (header, body) = wire.split_at_mut_checked(header_len)?;
    // Cookie, one container, its key 0 and cardinality less one, and its offset.
    let fields = [NO_RUN_COOKIE, 1, u32::from(last) << 16, HEADER_LEN];
    for (slot, field) in header.as_chunks_mut::<4>().0.iter_mut().zip(fields) {
        *slot = field.to_le_bytes();
    }
    for (slot, v) in body.as_chunks_mut::<2>().0.iter_mut().zip(values) {
        *slot = v.to_le_bytes();
    }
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
