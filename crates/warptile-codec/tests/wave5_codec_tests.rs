//! Wave 5 codec tests: `WBS3` compact + per-sub-block Zstd callability, `decode_subblock_at`,
//! `decode_subblock_body`, legacy `WBSI`/`WBS2` backward compatibility, `CommonSiteRef`
//! zero-clone encoding, `GQ_BIN_FLOORS`, and bounded `WZB` decompression safety.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use warptile_codec::{
    BSI_TAG, BSI_V2_TAG, BSI_V3_TAG, CommonPlaneBlock, CommonSitePosting, ComplementBsiBuilder,
    ComplementBsiWindow, GQ_BIN_FLOORS, MAX_RARE_MINIBLOCK_BYTES, MAX_WBS3_SUBBLOCK_RAW_BYTES,
    PostingEncoding, RareCarrierCall, RareMiniBlock, RareSiteEntry, SUBBLOCK_SIZE_BP,
    SUBBLOCKS_PER_WINDOW, compress_flagged_zstd, compress_plane_block, decompress_flagged_zstd,
    decompress_plane_block, dequantize_gq, is_compressed_plane_block, quantize_gq,
};
use warptile_codec::{Portable, RoaringBitmap as Bitmap};
use warptile_core::wire::WireWriter;
use warptile_core::{
    AssayScope, CallabilityBand, ContigId, LocalSubjectId, WINDOW_SIZE_BP, WindowId,
};

const WIN: WindowId = WindowId {
    contig: ContigId(1),
    window_idx: 2,
};

fn build_v1_wbsi_from_v2(v2_bytes: &[u8]) -> Vec<u8> {
    assert_eq!(&v2_bytes[..4], &BSI_V2_TAG);
    let mut cur = warptile_core::wire::WireCursor::new(&v2_bytes[4..]);
    let active_len = usize::try_from(cur.read_varint_u64().unwrap()).unwrap();
    let active_bytes = cur.read_slice(active_len).unwrap();
    let mask = cur.read_u16().unwrap();
    let present_count = mask.count_ones() as usize;
    let mut lens = Vec::with_capacity(present_count);
    for _ in 0..present_count {
        lens.push(cur.read_u32().unwrap() as usize);
    }
    let mut w = WireWriter::new();
    w.write_raw(&BSI_TAG);
    w.write_varint_u64(active_len as u64);
    w.write_raw(active_bytes);
    w.write_u16(mask);
    for len in lens {
        let body = cur.read_slice(len).unwrap();
        w.write_bytes_u32(body).unwrap();
    }
    assert!(cur.is_eof());
    w.into_bytes()
}

#[test]
fn wbs3_matches_wbs2_and_wbsi_and_supports_single_subblock_decode() {
    let active = Bitmap::from_range(0..1024);
    let mut b = ComplementBsiBuilder::new(WIN, &AssayScope::FullGenome, active.clone()).unwrap();
    for s in 0..1024_u16 {
        let mut pos = 0_u32;
        let mut step = 0_u32;
        while pos < WINDOW_SIZE_BP {
            let len = 128 + ((u32::from(s) * 37 + step * 53) % 512);
            let end = (pos + len).min(WINDOW_SIZE_BP);
            let band = CallabilityBand::from_bits(((u32::from(s) + step) % 4) as u8);
            b.add_offsets(LocalSubjectId(s), pos, end, band).unwrap();
            pos = end;
            step += 1;
        }
    }
    let bsi = b.build().unwrap();
    let wbs3 = bsi.encode_wire().unwrap();
    let wbs2 = bsi.encode_wire_v2().unwrap();
    let wbs1 = build_v1_wbsi_from_v2(&wbs2);

    assert_eq!(&wbs3[..4], &BSI_V3_TAG);
    assert_eq!(&wbs2[..4], &BSI_V2_TAG);
    assert_eq!(&wbs1[..4], &BSI_TAG);
    assert!(
        wbs3.len() < wbs2.len() / 2,
        "WBS3 ({} B) should compress >2x smaller than WBS2 ({} B)",
        wbs3.len(),
        wbs2.len()
    );

    let d3 = ComplementBsiWindow::decode_wire(&wbs3).unwrap();
    let d2 = ComplementBsiWindow::decode_wire(&wbs2).unwrap();
    let d1 = ComplementBsiWindow::decode_wire(&wbs1).unwrap();
    assert_eq!(d3, bsi);
    assert_eq!(d2, bsi);
    assert_eq!(d1, bsi);

    // Single sub-block decode parity across WBS1, WBS2, and WBS3.
    for sb in 0..SUBBLOCKS_PER_WINDOW {
        let off = (sb as u32 * SUBBLOCK_SIZE_BP + 777) as u16;
        for wire in [&wbs3[..], &wbs2[..], &wbs1[..]] {
            let single = ComplementBsiWindow::decode_subblock_at(wire, off).unwrap();
            for min_band in [
                CallabilityBand::Band0Uncallable,
                CallabilityBand::Band1Low,
                CallabilityBand::Band2Medium,
                CallabilityBand::Band3HighPass,
            ] {
                assert_eq!(
                    single.callable_bitmap_at(off, min_band, &active),
                    bsi.callable_bitmap_at(off, min_band, &active)
                );
            }
        }
    }

    // Extract sub-block 5 raw body from WBS3 and decode via decode_subblock_body.
    let mut cur = warptile_core::wire::WireCursor::new(&wbs3[4..]);
    let active_len = cur.read_varint_u64().unwrap() as usize;
    let active_raw = cur.read_slice(active_len).unwrap();
    let active_dec = Bitmap::try_deserialize::<Portable>(active_raw).unwrap();
    let mask = cur.read_u16().unwrap();
    assert_eq!(mask, u16::MAX);
    let mut lens = [0_usize; SUBBLOCKS_PER_WINDOW];
    for slot in &mut lens {
        *slot = cur.read_u32().unwrap() as usize;
    }
    let mut body5: &[u8] = &[];
    for (i, &len) in lens.iter().enumerate() {
        let b_slice = cur.read_slice(len).unwrap();
        if i == 5 {
            body5 = b_slice;
        }
    }
    let sb5 = ComplementBsiWindow::decode_subblock_body(BSI_V3_TAG, active_dec, 5, body5).unwrap();
    let off5 = (5 * SUBBLOCK_SIZE_BP + 1234) as u16;
    assert_eq!(
        sb5.callable_bitmap_at(off5, CallabilityBand::Band3HighPass, &active),
        bsi.callable_bitmap_at(off5, CallabilityBand::Band3HighPass, &active)
    );
}

#[test]
fn common_site_ref_encode_matches_owned_and_unlocks_complement_ld() {
    let universe = 4_096_u32;
    let mut a_ids = Vec::new();
    let mut state = 0xCAFE_BABE_1234_5678_u64;
    for s in 0..universe {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        if (state >> 63) == 1 {
            a_ids.push(s);
        }
    }
    let anchor = Bitmap::of(&a_ids);
    let neg_ld = Bitmap::from_range(0..universe)
        .andnot(&anchor)
        .xor(&Bitmap::of(&[7, 100, 999, 2048, 4095]));

    let sites = vec![
        CommonSitePosting {
            site_key: 10,
            carriers: anchor.clone(),
            hom_alt: Bitmap::new(),
            phased: anchor.clone(),
            pass: anchor,
        },
        CommonSitePosting {
            site_key: 11,
            carriers: neg_ld.clone(),
            hom_alt: Bitmap::new(),
            phased: neg_ld.clone(),
            pass: neg_ld,
        },
    ];

    let owned_enc = CommonPlaneBlock {
        universe,
        sites: sites.clone(),
    }
    .encode()
    .unwrap();
    let slice_enc = CommonPlaneBlock::encode_slice(universe, &sites).unwrap();
    assert_eq!(owned_enc, slice_enc);
    assert_eq!(slice_enc.encodings[1], PostingEncoding::LdDifflist);

    // WZB transparent round-trip for CommonPlaneBlock and RareMiniBlock.
    let compressed_common = compress_plane_block(&slice_enc.bytes).unwrap();
    assert_eq!(
        CommonPlaneBlock::decode_wire(&compressed_common).unwrap(),
        CommonPlaneBlock { universe, sites }
    );
    let (dec_u, recs) = CommonPlaneBlock::decode_wire_records(&compressed_common).unwrap();
    assert_eq!(dec_u, universe);
    assert_eq!(recs.len(), 2);

    let rare_entries: Vec<RareSiteEntry> = (0..128_u32)
        .map(|k| {
            RareSiteEntry::new(
                k * 3 + 1,
                &[
                    RareCarrierCall {
                        subject: LocalSubjectId((k * 17 % 4096) as u16),
                        hom_alt: k % 5 == 0,
                        phased: true,
                        pass: true,
                        gq: 99,
                    },
                    RareCarrierCall {
                        subject: LocalSubjectId(((k * 17 + 1) % 4096) as u16),
                        hom_alt: false,
                        phased: true,
                        pass: true,
                        gq: 30,
                    },
                ],
            )
            .unwrap()
        })
        .collect();
    let mb = RareMiniBlock {
        entries: rare_entries,
    };
    let raw_mb = mb.encode_wire().unwrap();
    let comp_mb = compress_plane_block(&raw_mb).unwrap();
    assert!(is_compressed_plane_block(&comp_mb));
    assert!(comp_mb.len() < raw_mb.len());
    assert_eq!(RareMiniBlock::decode_wire(&comp_mb).unwrap(), mb);
    let hit = RareMiniBlock::lookup_in_wire(&comp_mb, 31)
        .unwrap()
        .unwrap();
    assert_eq!(hit.call_at(0).unwrap().gq, 99);
    assert_eq!(hit.call_at(1).unwrap().gq, 30);
}

#[test]
fn zstd_block_rejects_bombs_and_corrupt_envelopes() {
    // Flagged envelope round-trip & rejection.
    let small = b"hi";
    let wrapped_small = compress_flagged_zstd(small).unwrap();
    assert_eq!(wrapped_small[0], 0);
    assert_eq!(
        decompress_flagged_zstd(&wrapped_small, 1024)
            .unwrap()
            .as_ref(),
        small
    );

    let rep = vec![0xAB_u8; 4096];
    let wrapped_rep = compress_flagged_zstd(&rep).unwrap();
    assert_eq!(wrapped_rep[0], 1);
    assert!(wrapped_rep.len() < 64);
    assert_eq!(
        decompress_flagged_zstd(&wrapped_rep, 4096)
            .unwrap()
            .as_ref(),
        rep.as_slice()
    );
    // Reject declared raw_len exceeding max bound.
    assert!(decompress_flagged_zstd(&wrapped_rep, 1024).is_err());
    // Reject unknown compression flag.
    assert!(decompress_flagged_zstd(&[9, 1, 2, 3], 1024).is_err());
    assert!(decompress_flagged_zstd(&[], 1024).is_err());

    // WZB envelope bomb & corruption rejection.
    let mut bomb = Vec::from(*b"WZB");
    bomb.push(1);
    bomb.extend_from_slice(
        &(u32::try_from(MAX_WBS3_SUBBLOCK_RAW_BYTES + 1).unwrap()).to_le_bytes(),
    );
    bomb.extend_from_slice(&[0u8; 16]);
    assert!(decompress_plane_block(&bomb, MAX_RARE_MINIBLOCK_BYTES).is_err());
    assert!(CommonPlaneBlock::decode_wire(&bomb).is_err());
    assert!(RareMiniBlock::decode_wire(&bomb).is_err());
    assert!(RareMiniBlock::lookup_in_wire(&bomb, 0).is_err());

    // Exactness check for GQ_BIN_FLOORS.
    assert_eq!(GQ_BIN_FLOORS[0], 0);
    assert_eq!(GQ_BIN_FLOORS[8], 20);
    assert_eq!(GQ_BIN_FLOORS[10], 30);
    assert_eq!(GQ_BIN_FLOORS[15], 99);
    for gq in [0_u8, 20, 30, 99] {
        assert_eq!(dequantize_gq(quantize_gq(gq)), gq);
    }
}
