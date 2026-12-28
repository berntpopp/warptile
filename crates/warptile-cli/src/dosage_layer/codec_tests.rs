#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use warptile_core::ContigId;

use super::*;

const WINDOW: WindowId = WindowId {
    contig: ContigId(3),
    window_idx: 7,
};

fn packed(digest: u8, thousandths: bool, differences: &[(u32, i32)], people: usize) -> Packed {
    Packed::encode(WINDOW, [digest; 24], thousandths, differences, people).unwrap()
}

fn window(alleles: Vec<Packed>, people: usize) -> Window {
    let block = block(WINDOW, alleles).unwrap();
    Window::new(block.count, block.raw, people).unwrap()
}

#[test]
fn numbers_have_the_documented_form() {
    for (value, stored) in [
        (1, 1),
        (-1, 2),
        (2, 3),
        (-2, 4),
        (32_768, 65_535),
        (-32_768, 65_536),
    ] {
        assert_eq!((zigzag(value), unzigzag(stored)), (stored, Some(value)));
    }

    // Few people: gaps between the columns, and values.
    let list = packed(9, true, &[(2, 1), (300, -100)], 1000);
    assert_eq!((list.flags, list.count), (THOUSANDTHS, 2));
    // 300 - 3 = 297 = 2 * 128 + 41
    assert_eq!(decompress(&list.columns, 100).unwrap(), [2, 0x80 + 41, 2]);
    assert_eq!(decompress(&list.values, 100).unwrap(), [1, 0x80 + 72, 1]);
    // Many: a bit for each column, and the bytes of all values one after another.
    let bits = packed(9, false, &[(0, 1), (2, -300), (3, -32_768)], 5);
    assert_eq!((bits.flags, bits.count), (BITMAP, 3));
    assert_eq!(
        decompress(&bits.columns, 100).unwrap(),
        [0b1101, 0, 0, 0, 0, 0, 0, 0]
    );
    assert_eq!(
        decompress(&bits.values, 100).unwrap(),
        [1, 88, 0, 0, 2, 0, 0, 0, 1]
    );
}

#[test]
fn alleles_are_read_one_by_one() {
    let few = [(5, 7), (99, -1000)];
    let many: Vec<(u32, i32)> = (0..100)
        .map(|c| (c, i32::try_from(c).unwrap() * 300 - 32_768))
        .collect();
    let all = vec![packed(2, false, &many, 100), packed(1, true, &few, 100)];
    let window = window(all, 100);
    let of = |digest: u8| window.differences(&[digest; 24]).unwrap();
    assert_eq!(of(1).unwrap(), [(5, 0.007), (99, -1.0)]);
    let copies = many.iter().map(|(c, v)| (*c, f64::from(*v) / 32_768.0));
    assert_eq!(of(2).unwrap(), copies.collect::<Vec<_>>());
    assert_eq!(of(3), None);
    let twice = vec![packed(1, true, &few, 100), packed(1, true, &few, 100)];
    assert!(block(WINDOW, twice).is_err());
}

#[test]
fn people_can_be_taken_out() {
    let many: Vec<(u32, i32)> = (0..10).map(|c| (c, 100)).collect();
    let all = vec![packed(1, true, &[(4, 7)], 10), packed(2, true, &many, 10)];
    let columns: Vec<Option<u32>> = (0..10).map(|c| (c >= 8).then(|| c - 8)).collect();
    let left = window(all, 10).rewrite(WINDOW, &columns, 2).unwrap();
    assert_eq!(left.len(), 1);
    let left = window(left, 2);
    assert_eq!(
        left.differences(&[2; 24]).unwrap().unwrap(),
        [(0, 0.1), (1, 0.1)]
    );
}

/// Damage that a checksum would not show, because the file was written like that.
#[test]
fn inconsistent_data_is_refused() {
    let few = [(5, 7), (99, -1000)];
    let good = block(WINDOW, vec![packed(1, true, &few, 100)]).unwrap();
    let read = |raw: Vec<u8>, people: usize| {
        Window::new(1, raw, people).and_then(|w| w.differences(&[1; 24]))
    };
    assert!(read(good.raw.clone(), 100).is_ok());
    // A column behind the last person.
    assert!(read(good.raw.clone(), 99).is_err());
    for len in 0..good.raw.len() {
        assert!(read(good.raw[..len].to_vec(), 100).is_err(), "{len}");
    }
    let mut longer = good.raw.clone();
    longer.push(0);
    assert!(read(longer, 100).is_err());
    // Unknown flags, and another number of entries.
    for (at, value) in [(24, 4), (24, 3), (25, 1), (25, 3)] {
        let mut raw = good.raw.clone();
        raw[at] = value;
        assert!(read(raw, 100).is_err(), "{at} {value}");
    }
    // Zero, or more than two copies.
    for value in [0, 2001, -2001] {
        let block = block(WINDOW, vec![packed(1, true, &[(1, value)], 100)]).unwrap();
        assert!(read(block.raw, 100).is_err(), "{value}");
    }
}
