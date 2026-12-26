//! Tests of both directory forms.

use warptile_core::{AllelePayload, SuperTileId};

use super::*;
use crate::supertile::{SuperTile, SuperTileBuilder, TOC_PACKED_FLAGS};
use crate::supertile_builder::encode_soa_alleles;
use crate::supertile_toc::parse_allele_directory;

const WINDOW: WindowId = WindowId {
    contig: ContigId(21),
    window_idx: 3,
};
const START: u32 = 3 * 65_536;

fn coord() -> CoordSystemDigest {
    CoordSystemDigest::from_descriptor("GRCh38")
}

fn linear(pos_0based: u32, r: &[u8], a: &[u8]) -> TileAllele {
    let anchor = LocusAnchor::Linear {
        contig: WINDOW.contig,
        pos_0based,
        ref_len: u32::try_from(r.len()).unwrap(),
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: r.to_vec(),
        alt_bases: a.to_vec(),
    };
    let uid = AlleleUid::compute(coord(), &anchor, &payload);
    let direct = AlleleUid::compute_linear(coord(), WINDOW.contig, pos_0based, r, a);
    assert_eq!(uid, direct);
    TileAllele { uid, pos_0based }
}

/// Every SNV and one-base indel, and alleles that no label describes.
fn all_kinds() -> Vec<TileAllele> {
    let mut out = Vec::new();
    for r in BASES {
        for a in BASES {
            if r != a {
                out.push(linear(START, &[r], &[a]));
            }
            out.push(linear(START + 9, &[r], &[r, a]));
            out.push(linear(START + 9, &[r, a], &[r]));
        }
    }
    let far = START + 65_535;
    out.push(linear(START + 400, b"A", b"*"));
    out.push(linear(START + 400, b"N", b"A"));
    out.push(linear(START + 400, b"ACGTACGT", b"A"));
    out.push(linear(START + 400, b"AC", b"GT"));
    out.push(linear(far, b"A", b"ACCCCCCCCCCCC"));
    let mut odd = linear(far, b"A", b"C");
    odd.uid.anchor_sort_key = [7; 16];
    out.push(odd);
    odd.uid.vrs_digest = [9; 24];
    out.push(odd);
    out.sort_by_key(|a| a.pos_0based);
    out
}

/// Reads both forms of `alleles` and checks that all lookups agree.
fn check(alleles: &[TileAllele]) -> usize {
    let mut tile = SuperTileBuilder::new(SuperTileId {
        window: WINDOW,
        stripe_group: 0,
    });
    for a in alleles {
        tile.add_allele(a.uid, a.pos_0based).unwrap();
    }
    let header = tile.build().unwrap().header().unwrap();
    let packed = encode_packed(alleles, WINDOW).unwrap();
    let (columns, flags) = encode_soa_alleles(alleles);
    let forms = [(&packed, TOC_PACKED_FLAGS), (&columns, flags)];
    for (bytes, flags) in forms {
        let dir = parse_allele_directory(bytes, &header, flags, 0..bytes.len()).unwrap();
        assert_eq!(dir.shared_coord(bytes), Some(coord()));
        for (idx, a) in (0_u32..).zip(alleles) {
            assert_eq!(dir.allele(bytes, idx).unwrap(), Some(*a));
            assert_eq!(dir.allele_pos(bytes, idx), Some(a.pos_0based));
            assert_eq!(dir.allele_index(bytes, &a.uid), Some(idx));
        }
        assert_eq!(dir.allele(bytes, header.allele_count).unwrap(), None);
        assert_eq!(dir.allele_pos(bytes, header.allele_count), None);
        let ends = [
            0,
            START,
            START + 1,
            START + 9,
            START + 400,
            START + 65_535,
            u32::MAX,
        ];
        for lo in ends {
            for hi in ends {
                let expected: Vec<_> = (0_u32..)
                    .zip(alleles.iter().copied())
                    .filter(|(_, a)| (lo..=hi).contains(&a.pos_0based))
                    .collect();
                assert_eq!(dir.alleles_between(bytes, lo, hi).unwrap(), expected);
            }
        }
        for absent in [
            linear(START, b"A", b"AT"),
            linear(START + 77, b"A", b"C"),
            linear(START + 9, b"A", b"C"),
        ] {
            assert_eq!(dir.allele_index(bytes, &absent.uid), None);
        }
        let mut other = alleles[0].uid;
        other.coord_system = CoordSystemDigest([1; 24]);
        assert_eq!(dir.allele_index(bytes, &other), None);
    }
    packed.len()
}

#[test]
fn both_forms_answer_alike() {
    check(&all_kinds());
    check(&[linear(START + 65_535, b"G", b"A")]);
}

#[test]
fn snvs_cost_about_twelve_bits() {
    let alleles: Vec<_> = (0..2_000_u32)
        .map(|i| {
            linear(
                START + i * 32 + i % 7,
                b"C",
                if i % 3 == 0 { b"A" } else { b"T" },
            )
        })
        .collect();
    let bytes = check(&alleles);
    assert!(bytes < 2_000 * 12 / 8 + 64, "{bytes} bytes");
}

#[test]
fn alleles_that_do_not_fit_the_packed_form_keep_the_columns() {
    let a = linear(START + 5, b"A", b"C");
    let b = linear(START + 4, b"A", b"C");
    assert!(encode_packed(&[a, b], WINDOW).is_none(), "descending");
    let mut other = a;
    other.uid.coord_system = CoordSystemDigest([1; 24]);
    assert!(encode_packed(&[a, other], WINDOW).is_none(), "two systems");
    let before = linear(START - 1, b"A", b"C");
    assert!(encode_packed(&[before, a], WINDOW).is_none(), "outside");
    assert!(encode_packed(&[], WINDOW).is_none(), "empty");

    let mut tile = SuperTileBuilder::new(SuperTileId {
        window: WINDOW,
        stripe_group: 0,
    });
    for x in [a, b] {
        tile.add_allele(x.uid, x.pos_0based).unwrap();
    }
    let tile = tile.build().unwrap();
    let bytes = tile.encode_wire().unwrap();
    assert_eq!(SuperTile::decode_wire(&bytes).unwrap(), tile);
}

#[test]
fn damaged_packed_directories_are_rejected_or_decoded_without_panic() {
    let alleles = all_kinds();
    let bytes = encode_packed(&alleles, WINDOW).unwrap();
    for len in 0..bytes.len() {
        assert!(PackedAlleles::decode(&bytes[..len], WINDOW, alleles.len()).is_err());
    }
    assert!(PackedAlleles::decode(&bytes, WINDOW, alleles.len() - 1).is_err());
    assert!(PackedAlleles::decode(&bytes, WINDOW, alleles.len() + 1).is_err());
    assert!(PackedAlleles::decode(&bytes, WINDOW, usize::MAX).is_err());
    for bit in 0..bytes.len() * 8 {
        let mut bad = bytes.clone();
        bad[bit / 8] ^= 1 << (bit % 8);
        if let Ok(dir) = PackedAlleles::decode(&bad, WINDOW, alleles.len()) {
            for idx in 0..alleles.len() {
                assert!(dir.allele(idx).is_some());
            }
        }
    }
}

/// What a thread remembers must not change what it writes: every label gives its own identifier, and
/// a fresh thread writes the same bytes as one that has just read or written the alleles.
#[test]
fn remembered_labels_do_not_change_the_bytes() {
    let mut alleles = Vec::new();
    for pos in START..START + 300 {
        for r in *b"ACGT" {
            for a in *b"ACGT" {
                if r != a {
                    alleles.push(linear(pos, &[r], &[a]));
                }
                alleles.push(linear(pos, &[r], &[r, a]));
                alleles.push(linear(pos, &[r, a], &[r]));
            }
        }
        alleles.push(linear(pos, b"A", b"ATT"));
    }
    let distinct: std::collections::BTreeSet<_> = alleles.iter().map(|a| a.uid).collect();
    assert_eq!(distinct.len(), alleles.len());

    let warm = encode_packed(&alleles, WINDOW).unwrap();
    assert_eq!(encode_packed(&alleles, WINDOW).unwrap(), warm);
    let cold = std::thread::spawn(move || encode_packed(&alleles, WINDOW).unwrap());
    assert_eq!(cold.join().unwrap(), warm);
}
