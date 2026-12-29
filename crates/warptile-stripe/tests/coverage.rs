//! `WBS4` partly covered callability through the stripe readers.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{AssayScope, CallabilityBand, ContigId, LocalSubjectId, WindowId};
use warptile_stripe::{CallabilityPlane, ComplementBsiBuilder, StripeBitset};

#[test]
fn forward_cursor_and_blocks_honour_covered_positions() {
    let window = WindowId {
        contig: ContigId(1),
        window_idx: 0,
    };
    let mut b = ComplementBsiBuilder::new(window, &AssayScope::FullGenome, Bitmap::of(&[0, 1]))
        .unwrap()
        .with_coverage(Bitmap::of(&[10, 20, 9000]));
    let high = CallabilityBand::Band3HighPass;
    b.add_offsets(LocalSubjectId(0), 10, 9001, high).unwrap();
    b.add_offsets(LocalSubjectId(1), 20, 21, high).unwrap();
    let plane = CallabilityPlane::from_bsi(window, b.build().unwrap());

    let mut cursor = plane.forward_cursor().unwrap();
    let mut out = StripeBitset::new();
    let expected: [(u32, u32); 8] = [
        (9, 0),
        (10, 1),
        (15, 0),
        (20, 2),
        (21, 0),
        (9000, 1),
        (9001, 0),
        (20, 2),
    ];
    for (pos, count) in expected {
        cursor
            .advance_and_fill_ref_pass(pos, high, &mut out)
            .unwrap();
        assert_eq!(out.popcnt(), u64::from(count), "cursor at {pos}");
        assert_eq!(
            plane.callable_bitmap_at(pos, high).unwrap().cardinality(),
            u64::from(count),
            "plane at {pos}"
        );
    }
    let blocks = plane.blocks();
    assert!(blocks[0].is_covered(10) && !blocks[0].is_covered(11));
}
