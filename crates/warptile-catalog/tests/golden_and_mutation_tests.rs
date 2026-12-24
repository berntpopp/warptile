//! `WAUX` sidecars written by released encoders must keep decoding, and mutated catalog objects
//! must never panic their decoders.
//!
//! `aux_v1` was written at commit `d4662ca`, `aux_v2` at `1b59c5c`, `aux_v3` at `0536fc7`,
//! `aux_v4` at `d524428`. Never regenerate an existing file.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::ptr_arg
)]

#[path = "../../warptile-core/tests/support/mutate.rs"]
mod mutate;

use mutate::{check_never_panics, fix_trailing_crc, no_repair};
use warptile_catalog::{BlobPackBuilder, BlobPackReader, TileAuxData};
use warptile_core::{
    AllelePayload, AlleleUid, BlobPackId, CallsetId, ContigId, CoordSystemDigest, LocusAnchor,
    ModalitySlot, PackSlot,
};

const AUX: [(&str, &[u8]); 4] = [
    ("WAUX v1", include_bytes!("golden/aux_v1.golden")),
    ("WAUX v2", include_bytes!("golden/aux_v2.golden")),
    ("WAUX v3", include_bytes!("golden/aux_v3.golden")),
    ("WAUX v4", include_bytes!("golden/aux_v4.golden")),
];

#[test]
fn aux_sidecars_of_every_version_decode_to_the_documented_content() {
    let anchor = LocusAnchor::Linear {
        contig: ContigId(1),
        pos_0based: 4 * 65_536 + 100,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: b"G".to_vec(),
    };
    let coord = CoordSystemDigest::from_descriptor("seqcol:GRCh38");
    let uid = AlleleUid::compute(coord, &anchor, &payload);
    let mut want = TileAuxData::default();
    want.insert_exact_call_attr(ModalitySlot::HiFiWgs, uid, 5, 47, false);
    want.insert_exact_call_attr(ModalitySlot::HiFiWgs, uid, 50, 99, true);
    want.band0_intervals
        .push((ModalitySlot::HiFiWgs, 5, 100, 200));
    for (name, bytes) in AUX {
        let got = TileAuxData::decode_from_detached_column(bytes).expect(name);
        assert_eq!(got, want, "{name}");
    }
}

#[test]
fn aux_decoder_survives_mutation() {
    for (name, bytes) in AUX {
        check_never_panics(name, bytes, fix_trailing_crc, |b| {
            TileAuxData::decode_from_detached_column(b).is_ok()
        });
    }
}

#[test]
fn blob_pack_reader_survives_mutation() {
    let mut pack = BlobPackBuilder::new(BlobPackId(1));
    for i in 0..3 {
        pack.append_capsule(CallsetId(i + 1), &[7; 40]).unwrap();
    }
    let bytes = pack.finish("p".to_owned()).unwrap().bytes;
    check_never_panics("blob pack", &bytes, no_repair, |b| {
        BlobPackReader::open(b).is_ok_and(|r| r.read_capsule(PackSlot(1)).is_ok())
    });
}
