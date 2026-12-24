//! Partly covered callability windows (`WBS4`): evidence at listed positions only.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use croaring::Bitmap;
use warptile_codec::{BSI_V4_TAG, ComplementBsiBuilder, ComplementBsiWindow};
use warptile_core::{AssayScope, CallabilityBand, ContigId, LocalSubjectId, WindowId};

const WINDOW: WindowId = WindowId {
    contig: ContigId(1),
    window_idx: 0,
};

/// Sites 100, 200, and 5000. Subject 0 is called at all three, subject 1 at 100 and 5000 with a
/// low band at 5000, subject 2 at 200 only.
fn sparse_window() -> ComplementBsiWindow {
    let scope = AssayScope::FullGenome;
    let mut b = ComplementBsiBuilder::new(WINDOW, &scope, Bitmap::of(&[0, 1, 2]))
        .unwrap()
        .with_coverage(Bitmap::of(&[100, 200, 5000]));
    let high = CallabilityBand::Band3HighPass;
    b.add_offsets(LocalSubjectId(0), 100, 5001, high).unwrap();
    b.add_offsets(LocalSubjectId(1), 100, 101, high).unwrap();
    b.add_offsets(LocalSubjectId(1), 5000, 5001, CallabilityBand::Band1Low)
        .unwrap();
    b.add_offsets(LocalSubjectId(2), 150, 300, high).unwrap();
    b.build().unwrap()
}

#[test]
fn only_covered_positions_are_callable_in_every_decoder() {
    let window = sparse_window();
    let bytes = window.encode_wire().unwrap();
    assert_eq!(bytes[..4], BSI_V4_TAG);
    let decoded = ComplementBsiWindow::decode_wire(&bytes).unwrap();
    assert_eq!(decoded, window);
    let expected: [(u16, &[u32]); 9] = [
        (99, &[]),
        (100, &[0, 1]),
        (101, &[]),
        (150, &[]),
        (200, &[0, 2]),
        (4999, &[]),
        (5000, &[0, 1]),
        (5001, &[]),
        (65_535, &[]),
    ];
    let all = Bitmap::of(&[0, 1, 2]);
    for (offset, subjects) in expected {
        let lazy = ComplementBsiWindow::decode_subblock_at(&bytes, offset).unwrap();
        for w in [&window, &decoded, &lazy] {
            let got = w.callable_bitmap_at(offset, CallabilityBand::Band1Low, &all);
            assert_eq!(got.to_vec(), subjects, "offset {offset}");
        }
    }
    assert_eq!(
        decoded.band_of(5000, LocalSubjectId(1)),
        CallabilityBand::Band1Low
    );
    assert_eq!(
        decoded.band_of(4000, LocalSubjectId(0)),
        CallabilityBand::Band0Uncallable
    );
    assert!(decoded.encode_wire_v2().is_err());
}

#[test]
fn sites_called_by_everybody_need_no_transitions() {
    let sites: Vec<u32> = (0..600).map(|i| 50 + i * 100).collect();
    let active = Bitmap::from_range(0..1000);
    let mut b = ComplementBsiBuilder::new(WINDOW, &AssayScope::FullGenome, active)
        .unwrap()
        .with_coverage(Bitmap::of(&sites));
    for subject in 0..1000 {
        for &s in &sites {
            b.add_offsets(
                LocalSubjectId(subject),
                s,
                s + 1,
                CallabilityBand::Band3HighPass,
            )
            .unwrap();
        }
    }
    let window = b.build().unwrap();
    // One transition where the first site starts; everybody is callable from there on.
    assert_eq!(
        (0..16).map(|i| window.transition_count(i)).sum::<usize>(),
        1
    );
    assert_eq!(window.covered_offsets(0).unwrap().to_vec()[..2], [50, 150]);
    let bytes = window.encode_wire().unwrap();
    assert!(bytes.len() < 2_000, "{} bytes", bytes.len());
}
