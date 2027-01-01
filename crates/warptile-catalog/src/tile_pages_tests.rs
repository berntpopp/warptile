use super::*;

fn window(window_idx: u32) -> WindowId {
    WindowId {
        contig: ContigId(7),
        window_idx,
    }
}

fn tile(stripe: u32, key: &str) -> StripeStateRef {
    StripeStateRef {
        stripe: SubjectStripeId(stripe),
        object_key: key.to_owned(),
        aux_column_key: None,
        generation: 3,
        folded_lsn: 99,
        byte_len: 1_234,
        aux_needed_for_an: None,
        window_summary: None,
        parts: Vec::new(),
    }
}

/// The page of the window with number 256 and `stripe`.
const fn page(stripe: u32) -> WindowPageId {
    WindowPageId {
        contig: ContigId(7),
        windows: 1,
        stripes: stripe >> 4,
    }
}

/// Old and new kinds of keys, with every option.
fn examples() -> Vec<(WindowId, StripeStateRef)> {
    let mut packed = tile(
        17,
        "data/tiles/a_000000009999_1f.wtls#0-1234-0123456789abcdef.1",
    );
    packed.aux_column_key = Some("data/tiles/a_000000009999_1f.wtls#1234-50".to_owned());
    packed.aux_needed_for_an = Some(false);
    packed.window_summary = Some(WindowSummaryRef {
        object_key: "data/summaries/000000000100_2f.wsums#7-9".to_owned(),
        byte_len: 9,
        deltas: Vec::new(),
    });
    let part = |key: &str, has_sidecar: bool| TilePart {
        object_key: key.to_owned(),
        aux_column_key: has_sidecar.then(|| format!("{key}.col")),
        byte_len: 5,
        aux_needed_for_an: Some(true),
        people: 70_000,
        has_sidecar,
    };
    packed.parts = vec![
        part("data/tiles/b.wtl", false),
        part("data/tiles/c.wtl", true),
    ];
    let mut odd = tile(31, "data/tiles/x#18446744073709551000-3-id.007");
    odd.generation = u64::MAX;
    odd.folded_lsn = 0;
    odd.window_summary = Some(WindowSummaryRef {
        object_key: String::new(),
        byte_len: 0,
        deltas: vec![SummaryDeltaRef {
            object_key: "data/summaries/deltas/x.wsmd".to_owned(),
            byte_len: 8,
            snapshot_seq: u64::MAX,
            stripe_count: 1,
            allele_count: u32::MAX,
        }],
    });
    let old = tile(16, "data/tiles/c00007_w0000000256/s16.wtl");
    vec![
        (window(256), old),
        (window(256), packed),
        (window(300), odd),
        (window(511), tile(16, "y#0-1-plain")),
        (window(511), tile(17, "y#0-1-z.18446744073709551615")),
    ]
}

#[test]
fn pages_of_tiles_keep_everything() {
    let tiles = examples();
    let refs: Vec<_> = tiles.iter().map(|(w, t)| (*w, t)).collect();
    let bytes = encode_tiles(&refs).unwrap();
    assert_eq!(decode_tiles(page(16), &bytes).unwrap(), tiles);
    assert_eq!(encode_tiles(&refs).unwrap(), bytes);
    assert!(decode_annotations(page(16), &bytes).is_err());
    for cut in [0, 9, bytes.len() - 1] {
        assert!(decode_tiles(page(16), &bytes[..cut]).is_err());
    }
    let page = page(17);
    assert_eq!(
        page,
        WindowPageId::of_tile(window(256), SubjectStripeId(17))
    );
    assert!(page.has_stripe(SubjectStripeId(31)) && !page.has_stripe(SubjectStripeId(32)));
    assert_eq!(page.windows(), (window(256), window(511)));
    assert!(page.has_window(window(511)) && !page.has_window(window(512)));
    let late = WindowPageId::of_tile(window(0), SubjectStripeId(256 * 5 + 255));
    assert_eq!(late.stripe_group(), 5);
}

#[test]
fn a_page_of_packed_tiles_is_small() {
    let mut offset = 0;
    let tiles: Vec<_> = (0..4_096_u32)
        .map(|n| {
            let length = 1_000 + u64::from(n * 7_919 % 1_013);
            let object = "data/tiles/s0000000003_gen0000000004_000016777216_00112233445566778899aabbccddeeff.wtls";
            let id = format!("0123456789abcdef.{}", n + 1);
            let mut tile = tile(n % 16, &piece_key(object, &(offset..offset + length), &id));
            tile.byte_len = length;
            tile.aux_column_key =
                Some(piece_key(object, &(offset + length..offset + length + 300), ""));
            offset += length + 300;
            (window(256 + n / 16), tile)
        })
        .collect();
    let refs: Vec<_> = tiles.iter().map(|(w, t)| (*w, t)).collect();
    let bytes = encode_tiles(&refs).unwrap();
    assert_eq!(decode_tiles(page(0), &bytes).unwrap(), tiles);
    assert!(bytes.len() < 4_096 * 8, "{}", bytes.len());
}

#[test]
fn pages_of_annotations_keep_everything() {
    let table = |n: u32, key: &str| AnnotationTableRef {
        window: window(n),
        object_key: key.to_owned(),
        byte_len: 77,
        allele_count: u32::MAX,
    };
    let tables = [
        table(256, "data/annotations/old.wtl.ann"),
        table(265, "p#5-77"),
    ];
    let refs: Vec<_> = tables.iter().collect();
    let bytes = encode_annotations(&refs).unwrap();
    assert_eq!(decode_annotations(page(0), &bytes).unwrap(), tables);
    let other = WindowPageId::of_annotation(window(1));
    assert!(decode_annotations(other, &bytes).is_err());
    for wrong in [[&tables[1], &tables[0]], [&tables[0], &tables[0]]] {
        let bytes = encode_annotations(&wrong).unwrap();
        assert!(decode_annotations(page(0), &bytes).is_err());
    }
}

/// A page with a valid checksum can still be the wrong one, or come from a faulty writer.
#[test]
fn pages_that_cannot_be_right_are_refused() {
    let tiles = examples();
    let encoded = |order: &[usize]| {
        let refs: Vec<_> = order.iter().map(|&i| (tiles[i].0, &tiles[i].1)).collect();
        encode_tiles(&refs).unwrap()
    };
    let bytes = encoded(&[0, 1, 2, 3, 4]);
    let contig = WindowPageId {
        contig: ContigId(8),
        ..page(16)
    };
    let windows = WindowPageId {
        windows: 0,
        ..page(16)
    };
    for other in [contig, windows, page(0), page(32)] {
        assert!(decode_tiles(other, &bytes).is_err(), "{other:?}");
    }
    for order in [&[1, 0][..], &[2, 1], &[0, 0], &[0, 2, 2, 3]] {
        let error = decode_tiles(page(16), &encoded(order)).unwrap_err();
        assert!(error.to_string().contains("order"), "{order:?}: {error}");
    }

    let object = "data/tiles/a_000000009999_1f.wtls";
    for (range, fits) in [("9000-999", true), ("9000-1000", false), ("9999-1", false)] {
        let inside = format!("{object}#0-10-id.1");
        let piece = format!("{object}#{range}");
        let first = tile(16, &format!("{piece}-id.2"));
        let mut sidecar = tile(16, &inside);
        sidecar.aux_column_key = Some(piece.clone());
        let mut summary = tile(16, &inside);
        summary.window_summary = Some(WindowSummaryRef {
            object_key: piece,
            byte_len: 1,
            deltas: Vec::new(),
        });
        for tile in [first, sidecar, summary] {
            let bytes = encode_tiles(&[(window(256), &tile)]).unwrap();
            assert_eq!(decode_tiles(page(16), &bytes).is_ok(), fits, "{tile:?}");
        }
    }
}
