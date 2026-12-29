//! Partly covered callability windows (`WBS4` and `WBS5`): evidence at listed positions only.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{BSI_V4_TAG, BSI_V5_TAG, ComplementBsiBuilder, ComplementBsiWindow};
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
    let (new, old) = (window.encode_wire(), window.encode_wire_unpacked());
    let forms = [(new.unwrap(), BSI_V5_TAG), (old.unwrap(), BSI_V4_TAG)];
    for (bytes, tag) in forms {
        assert_eq!(bytes[..4], tag);
        check_sparse_window(&window, &bytes);
    }
}

fn check_sparse_window(window: &ComplementBsiWindow, bytes: &[u8]) {
    let decoded = ComplementBsiWindow::decode_wire(bytes).unwrap();
    assert_eq!(&decoded, window);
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
        let lazy = ComplementBsiWindow::decode_subblock_at(bytes, offset).unwrap();
        for w in [window, &decoded, &lazy] {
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

/// Every site lacks other subjects, some of them as an earlier site does.
fn window_with_no_calls(subjects: u32, sites: u32, partly: bool) -> ComplementBsiWindow {
    let mut rng = fastrand::Rng::with_seed(u64::from(subjects * 7 + sites));
    let gap = 65_536 / sites;
    let positions: Vec<u32> = (0..sites).map(|i| i * gap + rng.u32(0..gap)).collect();
    let mut b = ComplementBsiBuilder::new(WINDOW, &AssayScope::FullGenome, (0..subjects).collect())
        .unwrap();
    if partly {
        b = b.with_coverage(Bitmap::of(&positions));
    }
    let often: Vec<bool> = (0..subjects).map(|_| rng.u32(0..10) == 0).collect();
    for subject in 0..subjects {
        for (i, &pos) in positions.iter().enumerate() {
            let rare = if often[subject as usize] { 2 } else { 60 };
            let band = match (rng.u32(0..rare), subject % 3) {
                (0, _) => continue,
                (1, 0) => CallabilityBand::Band1Low,
                (2, 0) => CallabilityBand::Band2Medium,
                _ => CallabilityBand::Band3HighPass,
            };
            let end = positions.get(i + 1).copied().unwrap_or(65_536);
            b.add_offsets(
                LocalSubjectId(u16::try_from(subject).unwrap()),
                pos,
                end,
                band,
            )
            .unwrap();
        }
    }
    b.build().unwrap()
}

#[test]
fn packed_blocks_say_the_same_in_every_decoder() {
    for (subjects, sites, partly) in [(700, 300, true), (700, 300, false), (65_536, 5, true)] {
        let window = window_with_no_calls(subjects, sites, partly);
        let bytes = window.encode_wire().unwrap();
        assert_eq!(bytes[..4], BSI_V5_TAG);
        let decoded = ComplementBsiWindow::decode_wire(&bytes).unwrap();
        assert_eq!(decoded, window);
        assert_eq!(decoded.encode_wire().unwrap(), bytes);
        for offset in (0..=65_535_u16).step_by(4099) {
            let lazy = ComplementBsiWindow::decode_subblock_at(&bytes, offset).unwrap();
            for band in [CallabilityBand::Band1Low, CallabilityBand::Band3HighPass] {
                let of = |w: &ComplementBsiWindow| w.callable_bitmap_at(offset, band, w.active());
                assert_eq!(of(&lazy), of(&window));
            }
        }
        // The body kind belongs to the new tag only.
        let mut old = bytes.clone();
        old[..4].copy_from_slice(&BSI_V4_TAG);
        assert!(ComplementBsiWindow::decode_wire(&old).is_err());
    }
}

#[test]
fn broken_packed_blocks_are_refused_or_read_without_panic() {
    let bytes = window_with_no_calls(300, 64, true).encode_wire().unwrap();
    assert_eq!(bytes[..4], BSI_V5_TAG);
    let mut rng = fastrand::Rng::with_seed(5);
    for _ in 0..500 {
        let mut bad = bytes.clone();
        bad[rng.usize(4..bytes.len())] ^= 1 << rng.u32(0..8);
        if let Ok(window) = ComplementBsiWindow::decode_wire(&bad) {
            let again = window.encode_wire().unwrap();
            assert_eq!(ComplementBsiWindow::decode_wire(&again).unwrap(), window);
        }
        let _ = ComplementBsiWindow::decode_wire(&bad[..rng.usize(0..bad.len())]);
    }
}

#[test]
fn a_transition_count_beyond_the_data_is_refused() {
    const EMPTY: [u8; 9] = [8, 0x3a, 0x30, 0, 0, 0, 0, 0, 0];
    let body = [&[0][..], &EMPTY, &EMPTY, &[0xFF, 0xFF, 0xFF, 0xFF, 0x0F]].concat();
    let len = u32::try_from(body.len()).unwrap().to_le_bytes();
    let window = [b"WBSI", &EMPTY[..], &[1, 0], &len, &body].concat();
    assert!(ComplementBsiWindow::decode_wire(&window).is_err());
}
