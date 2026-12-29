//! Wave 5 Axis 2 quantitative verification and full-stack parity test on a realistic
//! 4,096-subject × 1,024-site `.wtl` Super-Tile.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::too_many_lines
)]

use std::time::Instant;

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{
    BSI_V2_TAG, BSI_V3_TAG, BSI_V5_TAG, CommonPlaneBlock, CommonSitePosting, ComplementBsiBuilder,
    GQ_BIN_FLOORS, PostingEncoding, RarePlaneCodec, SUBBLOCKS_PER_WINDOW, compress_plane_block,
    dequantize_gq, quantize_gq,
};
use warptile_core::{
    AlleleUid, AssayScope, CallabilityBand, ContigId, CoordSystemDigest, LocalSubjectId,
    ModalitySlot, PrecedenceOrder, STRIPE_WIDTH, SubjectStripeId, SuperTileId, VariantClass,
    WINDOW_SIZE_BP, WindowId,
};
use warptile_stripe::{
    CallabilityForwardCursor, CallabilityPlane, CascadeConfig, LocusQuery, ModalitySection,
    PrefixParseOutcome, SECTION_SUBTOC_LEN, SectionLeafBytes, SectionSubToc, SitePlane,
    StripeBitset, SuperTile, SuperTileBuilder, SuperTileView, TraitWeights,
    eval_locus_from_leaf_bytes, gwas_xty_wire, parse_tile_prefix, plan_locus_leaf_ranges,
    plan_section_dir_ranges, score_batch_xw_section, score_batch_xw_wire, wstp_dir_required_range,
};

const N_SUBJECTS: u32 = 4_096;
const N_SITES: u32 = 1_024;
const WIN: WindowId = WindowId {
    contig: ContigId(1),
    window_idx: 4,
};
const WIN_START: u32 = 4 * WINDOW_SIZE_BP;

struct Lcg(u64);
impl Lcg {
    const fn new(seed: u64) -> Self {
        Self(seed)
    }
    fn next_u64(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        self.0
    }
    fn below(&mut self, bound: u64) -> u64 {
        self.next_u64() % bound
    }
}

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

fn build_realistic_callability() -> CallabilityPlane {
    let active = Bitmap::from_range(0..N_SUBJECTS);
    let mut b = ComplementBsiBuilder::new(WIN, &AssayScope::FullGenome, active).unwrap();
    let mut rng = Lcg::new(0x5EED_CAFE_0001);
    for s in 0..N_SUBJECTS as u16 {
        let mut pos = 0_u32;
        let mut cur_band = 3_u8;
        // Average block ~64 bp => ~1,024 transitions per subject across 16 × 4 kb sub-blocks.
        while pos < WINDOW_SIZE_BP {
            let len = 32 + (rng.below(65) as u32);
            let end = (pos + len).min(WINDOW_SIZE_BP);
            b.add_offsets(
                LocalSubjectId(s),
                pos,
                end,
                CallabilityBand::from_bits(cur_band),
            )
            .unwrap();
            let delta = 1 + (rng.below(3) as u8);
            cur_band = (cur_band + delta) % 4;
            pos = end;
        }
    }
    CallabilityPlane::from_bsi(WIN, b.build().unwrap())
}

fn build_realistic_tile() -> (SuperTile, Vec<u32>, Vec<u32>) {
    let cal = build_realistic_callability();
    let mut builder = SuperTileBuilder::new(SuperTileId {
        window: WIN,
        stripe_group: 0,
    });
    let mut sec = ModalitySection::new(SubjectStripeId(0), ModalitySlot::HiFiWgs, cal);
    let mut rng = Lcg::new(0x5EED_CAFE_0002);

    let mut anchor_ids = Vec::with_capacity(2048);
    for s in 0..N_SUBJECTS {
        if rng.below(2) == 1 {
            anchor_ids.push(s);
        }
    }
    let anchor = Bitmap::of(&anchor_ids);
    let inv_anchor = Bitmap::from_range(0..N_SUBJECTS).andnot(&anchor);

    let mut common_indices = Vec::new();
    let mut rare_indices = Vec::new();

    for i in 0..N_SITES {
        let pos = WIN_START + i * 60;
        let allele_idx = builder.add_allele(make_uid(i), pos).unwrap();
        if i % 8 == 0 {
            let carriers = match (i / 8) % 4 {
                0 => anchor.clone(),
                1 => {
                    let mut diff = Bitmap::new();
                    for _ in 0..16 {
                        diff.add(rng.below(u64::from(N_SUBJECTS)) as u32);
                    }
                    anchor.xor(&diff)
                }
                2 => {
                    let mut diff = Bitmap::new();
                    for _ in 0..16 {
                        diff.add(rng.below(u64::from(N_SUBJECTS)) as u32);
                    }
                    inv_anchor.xor(&diff)
                }
                _ => (0..N_SUBJECTS).filter(|s| (s + i) % 3 == 0).collect(),
            };
            let hom_alt: Bitmap = carriers.iter().step_by(5).collect();
            sec.sites.push(
                SitePlane::new(
                    allele_idx,
                    carriers.clone(),
                    hom_alt,
                    carriers.clone(),
                    carriers,
                    Vec::new(),
                )
                .unwrap(),
            );
            common_indices.push(allele_idx);
        } else {
            let k = match i % 20 {
                0 => 20 + (rng.below(80) as usize),
                1..=3 => 3 + (rng.below(12) as usize),
                4..=7 => 2,
                _ => 1,
            };
            let mut carriers = Bitmap::new();
            while (carriers.cardinality() as usize) < k {
                carriers.add(rng.below(u64::from(N_SUBJECTS)) as u32);
            }
            let mut hom_alt = Bitmap::new();
            let mut gq_bins = Vec::with_capacity(k);
            for (rank, subj) in carriers.iter().enumerate() {
                if rank % 7 == 0 {
                    hom_alt.add(subj);
                }
                let gq = match (i as usize + rank) % 20 {
                    0 => 15,
                    1 => 20,
                    2 => 30,
                    _ => 99,
                };
                gq_bins.push(quantize_gq(gq));
            }
            sec.sites.push(
                SitePlane::new(
                    allele_idx,
                    carriers.clone(),
                    hom_alt,
                    carriers.clone(),
                    carriers,
                    gq_bins,
                )
                .unwrap(),
            );
            rare_indices.push(allele_idx);
        }
    }
    builder.add_section(sec, &AssayScope::FullGenome).unwrap();
    (builder.build().unwrap(), common_indices, rare_indices)
}

fn simulate_get_range_locus(
    tile_bytes: &[u8],
    allele_idx: u32,
    pos_0based: u32,
    min_band: CallabilityBand,
    cfg: &CascadeConfig,
) -> (
    warptile_stripe::CascadeCounts,
    warptile_stripe::CascadeResult,
    usize,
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
    let mut site_block = leaf_plan.site_block.as_ref().map(|r| {
        (
            r.kind,
            &tile_bytes[r.range.start as usize..r.range.end as usize],
        )
    });
    if let Some((warptile_stripe::SiteBlockKind::Common, cb)) = site_block
        && CommonPlaneBlock::decode_wire(cb)
            .unwrap()
            .site(allele_idx)
            .is_none()
        && let Some(rare_r) =
            warptile_stripe::plan_rare_site_block_range(sec_off, &subtoc, sites_dir, allele_idx)
                .unwrap()
    {
        site_block = Some((
            rare_r.kind,
            &tile_bytes[rare_r.range.start as usize..rare_r.range.end as usize],
        ));
    }
    let leaf_bytes_fetched = wbsi_subblock.len() + site_block.map_or(0, |(_, b)| b.len());
    let leaf = SectionLeafBytes {
        subtoc,
        header_prefix,
        wbsi_subblock,
        site_block,
        tail,
    };
    let (counts, result) = eval_locus_from_leaf_bytes(
        WIN,
        SubjectStripeId(0),
        pos_0based,
        allele_idx,
        min_band,
        None,
        cfg,
        &[leaf],
    )
    .unwrap();
    (counts, result, leaf_bytes_fetched)
}

#[test]
fn wave5_4096_subjects_1024_sites_compression_speed_and_full_parity() {
    let (tile, common_indices, rare_indices) = build_realistic_tile();
    let sec = tile
        .section(SubjectStripeId(0), ModalitySlot::HiFiWgs)
        .unwrap();

    // 1. Quantitative WBS3 vs WBS2 comparison (dense random 1,024 transitions/subject + sparse WGS dips).
    let wbs3_bytes = sec.callability.bsi().encode_wire_unpacked().unwrap();
    let wbs5_bytes = sec.callability.bsi().encode_wire().unwrap();
    let wbs2_bytes = sec.callability.bsi().encode_wire_v2().unwrap();
    assert_eq!(&wbs3_bytes[..4], &BSI_V3_TAG);
    assert_eq!(&wbs5_bytes[..4], &BSI_V5_TAG);
    assert!(wbs5_bytes.len() < wbs3_bytes.len());
    assert_eq!(&wbs2_bytes[..4], &BSI_V2_TAG);
    assert!(wbs3_bytes.len() * 2 < wbs2_bytes.len());

    let mut b_wgs_dips = ComplementBsiBuilder::new(
        WIN,
        &AssayScope::FullGenome,
        Bitmap::from_range(0..N_SUBJECTS),
    )
    .unwrap();
    let mut rng_wgs = Lcg::new(0x1234_5678_90AB_CDEF);
    for s in 0..N_SUBJECTS as u16 {
        let mut pos = 0_u32;
        while pos < WINDOW_SIZE_BP {
            let dip_start = (pos + 2_000 + (rng_wgs.below(4_000) as u32)).min(WINDOW_SIZE_BP);
            if dip_start > pos {
                b_wgs_dips
                    .add_offsets(
                        LocalSubjectId(s),
                        pos,
                        dip_start,
                        CallabilityBand::Band3HighPass,
                    )
                    .unwrap();
            }
            let dip_end = (dip_start + 30 + (rng_wgs.below(120) as u32)).min(WINDOW_SIZE_BP);
            if dip_end > dip_start {
                b_wgs_dips
                    .add_offsets(
                        LocalSubjectId(s),
                        dip_start,
                        dip_end,
                        CallabilityBand::Band2Medium,
                    )
                    .unwrap();
            }
            pos = dip_end;
        }
    }
    let wgs_bsi = b_wgs_dips.build().unwrap();
    let wgs_wbs3 = wgs_bsi.encode_wire().unwrap();
    let wgs_wbs2 = wgs_bsi.encode_wire_v2().unwrap();
    assert!(
        wgs_wbs3.len() * 4 < wgs_wbs2.len(),
        "expected >4x WBS3 win on realistic sparse WGS dips: {} B vs {} B",
        wgs_wbs3.len(),
        wgs_wbs2.len()
    );

    // 2. Tight universe (4096) vs 65536 PBWT/CommonPlaneBlock speed + complement LD.
    let first_32_common: Vec<CommonSitePosting> = common_indices
        .iter()
        .take(32)
        .map(|&idx| sec.site(idx).unwrap().to_common_posting())
        .collect();
    let t_tight = Instant::now();
    let enc_tight = CommonPlaneBlock::encode_slice(N_SUBJECTS, &first_32_common).unwrap();
    let dt_tight = t_tight.elapsed();
    let t_wide = Instant::now();
    let enc_wide = CommonPlaneBlock::encode_slice(STRIPE_WIDTH, &first_32_common).unwrap();
    let dt_wide = t_wide.elapsed();
    assert!(enc_tight.bytes.len() < enc_wide.bytes.len());
    assert!(enc_tight.encodings.contains(&PostingEncoding::LdDifflist));

    // 3. Measure compressed vs uncompressed WCMP + WRAR bytes.
    let mut raw_common_bytes = 0_usize;
    let mut zstd_common_bytes = 0_usize;
    for chunk in common_indices.chunks(32) {
        let posts: Vec<CommonSitePosting> = chunk
            .iter()
            .map(|&idx| sec.site(idx).unwrap().to_common_posting())
            .collect();
        let raw = CommonPlaneBlock::encode_slice(N_SUBJECTS, &posts)
            .unwrap()
            .bytes;
        let comp = compress_plane_block(&raw).unwrap();
        raw_common_bytes += raw.len();
        zstd_common_bytes += comp.len();
    }
    let rare_entries: Vec<_> = rare_indices
        .iter()
        .map(|&idx| sec.site(idx).unwrap().to_rare_entry().unwrap())
        .collect();
    let mut raw_rare_bytes = 0_usize;
    let mut zstd_rare_bytes = 0_usize;
    for mb in RarePlaneCodec::pack_miniblocks(&rare_entries).unwrap() {
        let raw = mb.encode_wire().unwrap();
        let comp = compress_plane_block(&raw).unwrap();
        raw_rare_bytes += raw.len();
        zstd_rare_bytes += comp.len();
    }
    assert!(zstd_common_bytes < raw_common_bytes);
    assert!(zstd_rare_bytes < raw_rare_bytes);

    // 4. Full .wtl encode + decode parity.
    let tile_bytes = tile.encode_wire().unwrap();
    let decoded = SuperTile::decode_wire(&tile_bytes).unwrap();
    assert_eq!(decoded, tile);
    assert_eq!(decoded.encode_wire().unwrap(), tile_bytes);

    let est_legacy_wtl = tile_bytes.len()
        + (wbs2_bytes.len() - wbs3_bytes.len())
        + (raw_common_bytes - zstd_common_bytes)
        + (raw_rare_bytes - zstd_rare_bytes);
    eprintln!(
        "\n=== Wave 5 Axis 2 Quantitative Results (4,096 subjects x 1,024 sites) ===\n\
         WBS2 -> WBS3 (4.2M dense toggles) : {:>10} B -> {:>10} B ({:.2}x smaller)\n\
         WBS2 -> WBS3 (sparse WGS dips)    : {:>10} B -> {:>10} B ({:.2}x smaller)\n\
         WCMP raw -> Zstd-3 (128 sites)    : {:>10} B -> {:>10} B ({:.2}x smaller)\n\
         WRAR raw -> Zstd-3 (896 sites)    : {:>10} B -> {:>10} B ({:.2}x smaller)\n\
         Total .wtl (legacy -> Wave 5)     : {:>10} B -> {:>10} B ({:.2}x smaller)\n\
         PBWT 32-site (65536 -> 4096)      : {:?} -> {:?} ({:.2}x faster)\n\
         WCMP 32-site (65536 -> 4096)      : {:>10} B -> {:>10} B ({:.2}x smaller)\n\
         =======================================================================",
        wbs2_bytes.len(),
        wbs3_bytes.len(),
        wbs2_bytes.len() as f64 / wbs3_bytes.len() as f64,
        wgs_wbs2.len(),
        wgs_wbs3.len(),
        wgs_wbs2.len() as f64 / wgs_wbs3.len() as f64,
        raw_common_bytes,
        zstd_common_bytes,
        raw_common_bytes as f64 / zstd_common_bytes as f64,
        raw_rare_bytes,
        zstd_rare_bytes,
        raw_rare_bytes as f64 / zstd_rare_bytes as f64,
        est_legacy_wtl,
        tile_bytes.len(),
        est_legacy_wtl as f64 / tile_bytes.len() as f64,
        dt_wide,
        dt_tight,
        dt_wide.as_secs_f64() / dt_tight.as_secs_f64().max(1e-9),
        enc_wide.bytes.len(),
        enc_tight.bytes.len(),
        enc_wide.bytes.len() as f64 / enc_tight.bytes.len() as f64,
    );

    // 5. Verify GQ=99 round-trip fidelity on rare sites.
    let dec_sec = decoded
        .section(SubjectStripeId(0), ModalitySlot::HiFiWgs)
        .unwrap();
    for &r_idx in rare_indices.iter().take(20) {
        let s_plane = dec_sec.site(r_idx).unwrap();
        assert_eq!(s_plane.gq_bins(), sec.site(r_idx).unwrap().gq_bins());
        assert!(
            s_plane
                .gq_bins()
                .iter()
                .any(|&b| dequantize_gq(b) == 99 && GQ_BIN_FLOORS[usize::from(b)] == 99)
        );
    }

    // 6. SuperTileView + range_read GetRange parity across Common & Rare loci.
    let view = SuperTileView::open(tile_bytes.as_slice()).unwrap();
    let sample_loci = [
        common_indices[0],
        common_indices[2],
        common_indices[33],
        common_indices[100],
        rare_indices[0],
        rare_indices[100],
        rare_indices[500],
        rare_indices[895],
    ];
    for &a_idx in &sample_loci {
        let allele = &tile.alleles()[a_idx as usize];
        let pos = allele.pos_0based;
        let cfg =
            CascadeConfig::autosomal(PrecedenceOrder::default_for_class(VariantClass::Snv), pos);
        for min_band in [
            CallabilityBand::Band1Low,
            CallabilityBand::Band2Medium,
            CallabilityBand::Band3HighPass,
        ] {
            let q = LocusQuery {
                stripe: SubjectStripeId(0),
                allele_uid: allele.uid,
                min_band,
                active_mask: None,
            };
            let full_res = decoded.query_locus_an(&q, &cfg).unwrap();
            let view_res = view.query_locus_an(&q, &cfg).unwrap();
            let view_cnt = view.query_locus_counts(&q, &cfg).unwrap();
            let (leaf_cnt, leaf_res, leaf_bytes) =
                simulate_get_range_locus(&tile_bytes, a_idx, pos, min_band, &cfg);
            assert_eq!(view_res, full_res);
            assert_eq!(view_cnt, full_res.counts());
            assert_eq!(leaf_cnt, view_cnt);
            assert_eq!(leaf_res, view_res);
            assert!(leaf_bytes < tile_bytes.len() / 8);
        }
        let slice = view
            .decode_locus_section_slice(
                SubjectStripeId(0),
                ModalitySlot::HiFiWgs,
                pos,
                CallabilityBand::Band3HighPass,
                &[a_idx],
            )
            .unwrap()
            .unwrap();
        assert_eq!(
            &slice.site(a_idx).unwrap().carriers,
            sec.site(a_idx).unwrap().carriers()
        );
    }

    // 7. CallabilityForwardCursor parity (monotonic + backward jump).
    let mut cursor = CallabilityForwardCursor::new(&dec_sec.callability).unwrap();
    let mut got = StripeBitset::new();
    let mut test_positions: Vec<u32> = (0..SUBBLOCKS_PER_WINDOW as u32)
        .flat_map(|sb| {
            let base = WIN_START + sb * 4096;
            [base, base + 17, base + 2048, base + 4095]
        })
        .collect();
    test_positions.push(WIN_START + 123);
    for &pos in &test_positions {
        for min_band in [
            CallabilityBand::Band0Uncallable,
            CallabilityBand::Band1Low,
            CallabilityBand::Band2Medium,
            CallabilityBand::Band3HighPass,
        ] {
            cursor
                .advance_and_fill_ref_pass(pos, min_band, &mut got)
                .unwrap();
            assert_eq!(
                got,
                dec_sec.callability.ref_pass_mask(pos, min_band).unwrap()
            );
        }
    }

    // 8. matmul (X*W and X^T*Y) parity — including subject_count > universe (5000 > 4096).
    let n_traits = 3_usize;
    let weights_storage: Vec<Vec<f64>> = (0..24)
        .map(|i| vec![(f64::from(i) + 1.0) * 0.25, -0.5 * f64::from(i), 1.5])
        .collect();
    let tws: Vec<TraitWeights<'_>> = common_indices
        .iter()
        .take(12)
        .chain(rare_indices.iter().take(12))
        .enumerate()
        .map(|(k, &idx)| TraitWeights {
            allele_idx: idx,
            weights: &weights_storage[k],
        })
        .collect();
    for subject_count in [N_SUBJECTS as usize, 5_000_usize] {
        let mut ref_scores = vec![0.0_f64; subject_count * n_traits];
        let mut wire_scores = vec![0.0_f64; subject_count * n_traits];
        score_batch_xw_section(dec_sec, &tws, n_traits, subject_count, &mut ref_scores).unwrap();
        score_batch_xw_wire(
            &view,
            SubjectStripeId(0),
            ModalitySlot::HiFiWgs,
            &tws,
            n_traits,
            subject_count,
            &mut wire_scores,
        )
        .unwrap();
        for (a, b) in ref_scores.iter().zip(wire_scores.iter()) {
            assert!((a - b).abs() < 1e-9, "X*W mismatch: {a} vs {b}");
        }

        let phenotypes: Vec<f64> = (0..subject_count * n_traits)
            .map(|i| ((i % 19) as f64 - 9.0) * 0.1)
            .collect();
        let xty_wire = gwas_xty_wire(
            &view,
            SubjectStripeId(0),
            ModalitySlot::HiFiWgs,
            &phenotypes,
            n_traits,
            subject_count,
        )
        .unwrap();
        assert_eq!(xty_wire.len(), N_SITES as usize);
        for &(a_idx, ref got_dots) in &xty_wire {
            let site = dec_sec.site(a_idx).unwrap();
            let mut exp_dots = vec![0.0_f64; n_traits];
            for raw in site.carriers().iter() {
                let s = raw as usize;
                if s >= subject_count {
                    break;
                }
                let d = if site.hom_alt().contains(raw) {
                    2.0
                } else {
                    1.0
                };
                for t in 0..n_traits {
                    exp_dots[t] += d * phenotypes[s * n_traits + t];
                }
            }
            for t in 0..n_traits {
                assert!((got_dots[t] - exp_dots[t]).abs() < 1e-9);
            }
        }
    }

    // 9. scrub_subjects parity.
    let shredded = Bitmap::from_range(100..356);
    let mut scrubbed = decoded.clone();
    let report = scrubbed.scrub_subjects(&shredded).unwrap();
    assert_eq!(report.scrubbed_subjects, 256);
    let scrubbed_bytes = scrubbed.encode_wire().unwrap();
    let scrubbed_dec = SuperTile::decode_wire(&scrubbed_bytes).unwrap();
    assert_eq!(scrubbed_dec, scrubbed);
    let scrubbed_section = scrubbed_dec
        .section(SubjectStripeId(0), ModalitySlot::HiFiWgs)
        .unwrap();
    assert!(!scrubbed_section.callability.active().intersect(&shredded));
    for site in &scrubbed_section.sites {
        assert!(!site.carriers().intersect(&shredded));
    }
}
