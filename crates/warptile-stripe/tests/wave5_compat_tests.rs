//! Backward-compatibility tests verifying legacy `WBSI`, `WBS2`, and uncompressed `WSTP` tiles
//! decode identically across `SuperTile`, `SuperTileView`, `CallabilityForwardCursor`, `matmul`,
//! and `range_read`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::too_many_lines
)]

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{
    BSI_TAG, BSI_V2_TAG, CommonPlaneBlock, ComplementBsiBuilder, RareMiniBlock, RareSiteEntry,
    quantize_gq,
};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, AssayScope, CallabilityBand, ContigId, CoordSystemDigest, LocalSubjectId,
    ModalitySlot, PrecedenceOrder, STRIPE_WIDTH, SubjectStripeId, SuperTileId, VariantClass,
    WINDOW_SIZE_BP, WindowId,
};
use warptile_stripe::{
    CallabilityPlane, CascadeConfig, LocusQuery, ModalitySection, PrefixParseOutcome,
    SECTION_SUBTOC_LEN, SectionLeafBytes, SectionSubToc, SitePlane, StripeBitset, SuperTile,
    SuperTileBuilder, SuperTileView, eval_locus_from_leaf_bytes, gwas_xty_wire, parse_tile_prefix,
    plan_locus_leaf_ranges, plan_section_dir_ranges, wstp_dir_required_range,
};

const WIN: WindowId = WindowId {
    contig: ContigId(1),
    window_idx: 4,
};
const WIN_START: u32 = 4 * WINDOW_SIZE_BP;

fn make_uid(idx: u32) -> AlleleUid {
    let pos = WIN_START + idx * 60;
    let mut vrs = [0_u8; 24];
    vrs[..4].copy_from_slice(&pos.to_le_bytes());
    vrs[4..8].copy_from_slice(&idx.to_le_bytes());
    let mut skey = [0_u8; 16];
    skey[..4].copy_from_slice(&pos.to_be_bytes());
    skey[4..8].copy_from_slice(&idx.to_be_bytes());
    AlleleUid {
        coord_system: CoordSystemDigest([0x55; 24]),
        anchor_sort_key: skey,
        vrs_digest: vrs,
    }
}

fn simulate_get_range(
    tile_bytes: &[u8],
    allele_idx: u32,
    pos_0based: u32,
    min_band: CallabilityBand,
    cfg: &CascadeConfig,
) -> (
    warptile_stripe::CascadeCounts,
    warptile_stripe::CascadeResult,
) {
    let file_len = tile_bytes.len() as u64;
    let mut prefix_len = 4096_usize.min(tile_bytes.len());
    let prefix = loop {
        match parse_tile_prefix(&tile_bytes[..prefix_len], file_len).unwrap() {
            PrefixParseOutcome::Ready(p) => break p,
            PrefixParseOutcome::NeedMoreBytes { required_len } => {
                prefix_len = (required_len as usize).min(tile_bytes.len());
            }
        }
    };
    let sec_entry = prefix
        .section_entries_for_stripe(SubjectStripeId(0))
        .unwrap()[0];
    let sec_off = u64::from(sec_entry.file_offset);
    let subtoc =
        SectionSubToc::parse(&tile_bytes[sec_off as usize..sec_off as usize + SECTION_SUBTOC_LEN])
            .unwrap();
    let dir_ranges = plan_section_dir_ranges(sec_off, &subtoc);
    let header_prefix =
        &tile_bytes[dir_ranges.header_prefix.start as usize..dir_ranges.header_prefix.end as usize];
    let mut sites_dir =
        &tile_bytes[dir_ranges.sites_dir.start as usize..dir_ranges.sites_dir.end as usize];
    if let Some(wider) = wstp_dir_required_range(sec_off, &subtoc, sites_dir).unwrap() {
        sites_dir = &tile_bytes[wider.start as usize..wider.end as usize];
    }
    let tail = &tile_bytes[dir_ranges.tail.start as usize..dir_ranges.tail.end as usize];
    let leaf_plan = plan_locus_leaf_ranges(
        sec_off,
        &subtoc,
        header_prefix,
        sites_dir,
        pos_0based,
        allele_idx,
    )
    .unwrap();
    let wbsi_subblock = leaf_plan.wbsi_subblock.as_ref().map_or(&[][..], |r| {
        &tile_bytes[r.range.start as usize..r.range.end as usize]
    });
    let site_block = leaf_plan.site_block.as_ref().map(|r| {
        (
            r.kind,
            &tile_bytes[r.range.start as usize..r.range.end as usize],
        )
    });
    let leaf = SectionLeafBytes {
        subtoc,
        header_prefix,
        wbsi_subblock,
        site_block,
        tail,
    };
    eval_locus_from_leaf_bytes(
        WIN,
        SubjectStripeId(0),
        pos_0based,
        allele_idx,
        min_band,
        None,
        cfg,
        &[leaf],
    )
    .unwrap()
}

#[test]
fn backward_compat_legacy_wbsi_wbs2_and_uncompressed_wstp() {
    let active = Bitmap::from_range(0..600);
    let mut bsi_b = ComplementBsiBuilder::new(WIN, &AssayScope::FullGenome, active).unwrap();
    for s in 0..600_u16 {
        bsi_b
            .add_offsets(LocalSubjectId(s), 0, 12_000, CallabilityBand::Band3HighPass)
            .unwrap();
        bsi_b
            .add_offsets(
                LocalSubjectId(s),
                12_000,
                32_000,
                CallabilityBand::Band2Medium,
            )
            .unwrap();
    }
    let bsi = bsi_b.build().unwrap();
    let wbs2 = bsi.encode_wire_v2().unwrap();
    assert_eq!(&wbs2[..4], &BSI_V2_TAG);

    // Build legacy WBSI v1 bytes from WBS2.
    let mut cur = WireCursor::new(&wbs2[4..]);
    let alen = cur.read_varint_u64().unwrap() as usize;
    let abytes = cur.read_slice(alen).unwrap();
    let mask = cur.read_u16().unwrap();
    let mut lens = Vec::new();
    for _ in 0..mask.count_ones() {
        lens.push(cur.read_u32().unwrap() as usize);
    }
    let mut wbs1_w = WireWriter::new();
    wbs1_w.write_raw(&BSI_TAG);
    wbs1_w.write_varint_u64(alen as u64);
    wbs1_w.write_raw(abytes);
    wbs1_w.write_u16(mask);
    for len in lens {
        wbs1_w
            .write_bytes_u32(cur.read_slice(len).unwrap())
            .unwrap();
    }
    let wbs1 = wbs1_w.into_bytes();

    for legacy_wbs in [&wbs1, &wbs2] {
        let mut cw = WireWriter::new();
        cw.write_u16(WIN.contig.0);
        cw.write_u32(WIN.window_idx);
        cw.write_bytes_u32(legacy_wbs).unwrap();
        let mut cal_cursor = WireCursor::new(cw.as_slice());
        let plane = CallabilityPlane::decode_from(&mut cal_cursor).unwrap();
        assert_eq!(plane.bsi(), &bsi);
        assert_eq!(
            plane
                .ref_pass_mask(WIN_START + 5000, CallabilityBand::Band3HighPass)
                .unwrap(),
            StripeBitset::from_range(0, 600)
        );
    }

    // Build a modern tile, then splice in a pre-Wave-5 section (WBS2 + uncompressed split WSTP
    // without FLAG_BLOCK_ZSTD) and verify SuperTile, SuperTileView, matmul, and GetRange parity.
    let mut tb = SuperTileBuilder::new(SuperTileId {
        window: WIN,
        stripe_group: 0,
    });
    let uid_c = make_uid(0);
    let uid_r = make_uid(1);
    let c_idx = tb.add_allele(uid_c, WIN_START + 100).unwrap();
    let r_idx = tb.add_allele(uid_r, WIN_START + 5000).unwrap();
    let mut sec = ModalitySection::new(
        SubjectStripeId(0),
        ModalitySlot::HiFiWgs,
        CallabilityPlane::from_bsi(WIN, bsi),
    );
    let c_carriers = Bitmap::from_range(0..550);
    sec.sites.push(
        SitePlane::new(
            c_idx,
            c_carriers.clone(),
            Bitmap::from_range(0..100),
            c_carriers.clone(),
            c_carriers,
            Vec::new(),
        )
        .unwrap(),
    );
    let r_carriers = Bitmap::of(&[5, 50, 500]);
    sec.sites.push(
        SitePlane::new(
            r_idx,
            r_carriers.clone(),
            Bitmap::of(&[50]),
            r_carriers.clone(),
            r_carriers,
            vec![quantize_gq(60), quantize_gq(30), quantize_gq(20)],
        )
        .unwrap(),
    );
    tb.add_section(sec.clone(), &AssayScope::FullGenome)
        .unwrap();
    let modern_tile = tb.build().unwrap();
    let modern_bytes = modern_tile.encode_wire().unwrap();

    let view = SuperTileView::open(modern_bytes.as_slice()).unwrap();
    let entry = view.section_directory().unwrap()[0];
    let sec_start = entry.file_offset as usize;
    let sec_end = sec_start + entry.byte_len as usize;

    let mut legacy_body = WireWriter::new();
    legacy_body.write_u32(0);
    legacy_body.write_u8(ModalitySlot::HiFiWgs.as_u8());
    legacy_body.write_u32(1);
    legacy_body.write_u32(WIN_START);
    legacy_body.write_u32(WIN_START + WINDOW_SIZE_BP);
    legacy_body
        .write_bytes_u32(&[0x3a, 0x30, 0, 0, 0, 0, 0, 0])
        .unwrap();
    legacy_body.write_u32(0);

    let cal_off = (SECTION_SUBTOC_LEN + legacy_body.len()) as u32;
    let cal_start = legacy_body.len();
    legacy_body.write_u16(WIN.contig.0);
    legacy_body.write_u32(WIN.window_idx);
    legacy_body.write_bytes_u32(&wbs2).unwrap();
    let cal_len = (legacy_body.len() - cal_start) as u32;

    let sites_off = (SECTION_SUBTOC_LEN + legacy_body.len()) as u32;
    let sites_start = legacy_body.len();
    let common_raw = CommonPlaneBlock {
        universe: STRIPE_WIDTH,
        sites: vec![sec.sites[0].to_common_posting()],
    }
    .encode_wire()
    .unwrap();
    let rare_raw = RareMiniBlock {
        // Writers without `FLAG_BLOCK_ZSTD` stored `GQ` as `gq / 5`.
        entries: vec![
            RareSiteEntry::new_legacy_gq(r_idx, &sec.sites[1].to_rare_entry().unwrap().calls())
                .unwrap(),
        ],
    }
    .encode_wire()
    .unwrap();
    let mut dir_w = WireWriter::new();
    dir_w.write_u32(0);
    dir_w.write_u32(1);
    dir_w.write_u32(c_idx);
    dir_w.write_u32(c_idx);
    dir_w.write_u32(0);
    dir_w.write_u32(common_raw.len() as u32);
    dir_w.write_u32(common_raw.len() as u32);
    dir_w.write_u32(1);
    dir_w.write_u8(1);
    dir_w.write_u32(1);
    dir_w.write_u32(r_idx);
    dir_w.write_u32(r_idx);
    dir_w.write_u32(0);
    dir_w.write_u32(rare_raw.len() as u32);
    dir_w.write_u32(rare_raw.len() as u32);

    let mut wstp_w = WireWriter::new();
    wstp_w.write_raw(b"WSTP");
    wstp_w.write_u8(0x01 | 0x02); // FLAG_ORDER_ASCENDING | FLAG_SPLIT_DIR (no FLAG_BLOCK_ZSTD)
    wstp_w.write_u32(dir_w.len() as u32);
    wstp_w.write_raw(dir_w.as_slice());
    wstp_w.write_raw(&common_raw);
    wstp_w.write_raw(&rare_raw);
    legacy_body.write_bytes_u32(wstp_w.as_slice()).unwrap();
    let sites_len = (legacy_body.len() - sites_start) as u32;

    let tail_off = (SECTION_SUBTOC_LEN + legacy_body.len()) as u32;
    let tail_start = legacy_body.len();
    legacy_body.write_bytes_u32(&[]).unwrap();
    legacy_body.write_u32(0);
    legacy_body.write_u32(0);
    legacy_body.write_u8(1);
    legacy_body.write_bytes_u32(&[]).unwrap();
    legacy_body.write_u32(0);
    let tail_len = (legacy_body.len() - tail_start) as u32;

    let subtoc = SectionSubToc {
        version: 1,
        callability_off: cal_off,
        callability_len: cal_len,
        sites_off,
        sites_len,
        tail_off,
        tail_len,
    };
    let mut legacy_sec_bytes = Vec::new();
    legacy_sec_bytes.extend_from_slice(&subtoc.encode());
    legacy_sec_bytes.extend_from_slice(legacy_body.as_slice());

    let mut legacy_tile_bytes = Vec::new();
    legacy_tile_bytes.extend_from_slice(&modern_bytes[..sec_start]);
    legacy_tile_bytes.extend_from_slice(&legacy_sec_bytes);
    legacy_tile_bytes.extend_from_slice(&modern_bytes[sec_end..]);

    let dir_len_pos = sec_start - 4;
    legacy_tile_bytes[dir_len_pos..dir_len_pos + 4]
        .copy_from_slice(&(legacy_sec_bytes.len() as u32).to_le_bytes());
    let body_end = legacy_tile_bytes.len() - 4;
    let body_crc = crc32fast::hash(&legacy_tile_bytes[64..body_end]);
    legacy_tile_bytes[body_end..].copy_from_slice(&body_crc.to_le_bytes());

    let decoded_legacy = SuperTile::decode_wire(&legacy_tile_bytes).unwrap();
    let sections = |t: &SuperTile| t.sections().cloned().collect::<Vec<_>>();
    let (mut got, mut want) = (sections(&decoded_legacy), sections(&modern_tile));
    let gq = |s: &SitePlane| s.to_rare_entry().unwrap().calls();
    assert_eq!(gq(&got[0].sites[1]), gq(&want[0].sites[1]));
    // Equal values on different `GQ` scales; everything else must match exactly.
    got[0].sites.pop();
    want[0].sites.pop();
    assert_eq!(got, want);
    assert_eq!(decoded_legacy.alleles(), modern_tile.alleles());
    let legacy_view = SuperTileView::open(legacy_tile_bytes.as_slice()).unwrap();
    for (uid, idx, pos) in [
        (uid_c, c_idx, WIN_START + 100),
        (uid_r, r_idx, WIN_START + 5000),
    ] {
        let cfg =
            CascadeConfig::autosomal(PrecedenceOrder::default_for_class(VariantClass::Snv), pos);
        let q = LocusQuery {
            stripe: SubjectStripeId(0),
            allele_uid: uid,
            min_band: CallabilityBand::Band3HighPass,
            active_mask: None,
        };
        let exp = modern_tile.query_locus_an(&q, &cfg).unwrap();
        assert_eq!(legacy_view.query_locus_an(&q, &cfg).unwrap(), exp);
        let (leaf_cnt, leaf_res) = simulate_get_range(
            &legacy_tile_bytes,
            idx,
            pos,
            CallabilityBand::Band3HighPass,
            &cfg,
        );
        assert_eq!(leaf_cnt, exp.counts());
        assert_eq!(leaf_res, exp);
    }

    let phen = vec![1.0_f64; 600];
    assert_eq!(
        gwas_xty_wire(
            &legacy_view,
            SubjectStripeId(0),
            ModalitySlot::HiFiWgs,
            &phen,
            1,
            600
        )
        .unwrap(),
        gwas_xty_wire(
            &view,
            SubjectStripeId(0),
            ModalitySlot::HiFiWgs,
            &phen,
            1,
            600
        )
        .unwrap()
    );
}
