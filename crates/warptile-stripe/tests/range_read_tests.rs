//! Integration tests for `WSEC` Section Sub-TOC, `GetRange` partial-read planning & evaluation
//! ([`parse_tile_prefix`], [`plan_section_dir_ranges`], [`plan_locus_leaf_ranges`],
//! [`eval_locus_from_leaf_bytes`]), and backward-compatible decoding of legacy `.wtl` files
//! lacking [`FLAG_SECTION_SUBTOC`].

use std::ops::Range;

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::wire::WireWriter;
use warptile_core::{
    AlleleUid, AssayScope, CallabilityBand, ContigId, CoordSystemDigest, LocalSubjectId,
    ModalitySlot, PloidyException, PrecedenceOrder, SubjectStripeId, SuperTileId, VariantClass,
    WINDOW_SIZE_BP, WindowId,
};
use warptile_stripe::{
    BandInterval, CallabilityPlane, CascadeConfig, FLAG_SECTION_SUBTOC, LocusQuery,
    ModalitySection, PloidyExceptionEntry, PrefixParseOutcome, SECTION_SUBTOC_LEN,
    SectionLeafBytes, SectionSubToc, SitePlane, SpanningDeletionBuilder, StarEntry, StripeBitset,
    SuperTile, SuperTileBuilder, SuperTileHeader, SuperTileView, TargetedResolution, TraitWeights,
    WTL_HEADER_LEN, eval_locus_counts_from_leaf_bytes, eval_locus_from_leaf_bytes, gwas_xty_wire,
    parse_tile_prefix, plan_locus_leaf_ranges, plan_section_dir_ranges, score_batch_xw_wire,
    wstp_dir_required_range,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

const WIN: WindowId = WindowId {
    contig: ContigId(4),
    window_idx: 1,
};
const WS: u32 = WINDOW_SIZE_BP;

fn uid(pos: u32, salt: u16) -> AlleleUid {
    let mut vrs = [0_u8; 24];
    vrs[..4].copy_from_slice(&pos.to_le_bytes());
    vrs[4..6].copy_from_slice(&salt.to_le_bytes());
    let mut skey = [0_u8; 16];
    skey[..4].copy_from_slice(&pos.to_be_bytes());
    skey[4..6].copy_from_slice(&salt.to_be_bytes());
    AlleleUid {
        coord_system: CoordSystemDigest([0x44; 24]),
        anchor_sort_key: skey,
        vrs_digest: vrs,
    }
}

fn slice_range<'a>(
    file: &'a [u8],
    range: &Range<u64>,
) -> Result<&'a [u8], Box<dyn std::error::Error>> {
    let s = usize::try_from(range.start)?;
    let e = usize::try_from(range.end)?;
    file.get(s..e)
        .ok_or_else(|| format!("range {s}..{e} out of bounds {}", file.len()).into())
}

type MultiBlockFixture = (SuperTile, Vec<(AlleleUid, u32)>);

fn build_hifi_section(
    stripe: SubjectStripeId,
) -> Result<ModalitySection, Box<dyn std::error::Error>> {
    let active_hifi = Bitmap::from_range(0..900);
    let mut ivs_hifi = Vec::new();
    for sb in 0u32..16 {
        let base = WS + sb * 4_096;
        for s in 0u16..900 {
            let cut = base + 50 + u32::from(s % 200) * 15;
            ivs_hifi.push(BandInterval {
                local: LocalSubjectId(s),
                start_0based: base,
                end_0based_excl: cut,
                band: CallabilityBand::Band3HighPass,
            });
            ivs_hifi.push(BandInterval {
                local: LocalSubjectId(s),
                start_0based: cut,
                end_0based_excl: base + 4_096,
                band: if (s + u16::try_from(sb).unwrap_or(0)) % 3 == 0 {
                    CallabilityBand::Band2Medium
                } else {
                    CallabilityBand::Band3HighPass
                },
            });
        }
    }
    let cal_hifi = CallabilityPlane::build(WIN, &active_hifi, &ivs_hifi)?;
    let mut sdp_b = SpanningDeletionBuilder::new(WIN);
    sdp_b.add_offsets(LocalSubjectId(10), 0, 50_000, false)?;
    sdp_b.add_offsets(LocalSubjectId(11), 20_000, 60_000, true)?;
    let mut sec = ModalitySection::new(stripe, ModalitySlot::HiFiWgs, cal_hifi)
        .with_spanning_deletions(sdp_b.build()?);
    sec.site_qc_fail = Bitmap::of(&[50_000]);
    sec.stars.push(StarEntry {
        pos_0based: WS + 25_000,
        star_het: Bitmap::of(&[12]),
        star_hom: Bitmap::of(&[13]),
    });
    sec.ploidy.push(PloidyExceptionEntry {
        local: LocalSubjectId(14),
        start_0based: WS,
        end_0based_excl: WS + WINDOW_SIZE_BP,
        exception: PloidyException::Haploid,
    });
    Ok(sec)
}

fn build_uniform_section(
    stripe: SubjectStripeId,
    modality: ModalitySlot,
    start_s: u16,
    end_s: u16,
) -> Result<ModalitySection, Box<dyn std::error::Error>> {
    let active = Bitmap::from_range(u32::from(start_s)..u32::from(end_s));
    let ivs: Vec<BandInterval> = (start_s..end_s)
        .map(|s| BandInterval {
            local: LocalSubjectId(s),
            start_0based: WS,
            end_0based_excl: WS + WINDOW_SIZE_BP,
            band: CallabilityBand::Band3HighPass,
        })
        .collect();
    let cal = CallabilityPlane::build(WIN, &active, &ivs)?;
    Ok(ModalitySection::new(stripe, modality, cal))
}

fn build_multi_block_tile() -> Result<MultiBlockFixture, Box<dyn std::error::Error>> {
    let stripe = SubjectStripeId(0);
    let mut b = SuperTileBuilder::new(SuperTileId {
        window: WIN,
        stripe_group: 0,
    });

    let mut sec_hifi = build_hifi_section(stripe)?;
    let mut sec_sr = build_uniform_section(stripe, ModalitySlot::SrsWes, 400, 1_200)?;
    let mut sec_arr = build_uniform_section(stripe, ModalitySlot::TargetedAmplicon, 800, 1_400)?;
    sec_arr.targeted.push(TargetedResolution {
        pos_0based: WS + 25_000,
        resolved: Bitmap::from_range(800..1_350),
    });

    let mut tracked = Vec::new();
    let common_uid = uid(WS + 25_000, 0);
    let common_idx = b.add_allele(common_uid, WS + 25_000)?;
    tracked.push((common_uid, WS + 25_000));
    sec_hifi.sites.push(SitePlane::new(
        common_idx,
        Bitmap::from_range(0..600),
        Bitmap::from_range(0..100),
        Bitmap::new(),
        Bitmap::from_range(0..600),
        Vec::new(),
    )?);
    sec_sr.sites.push(SitePlane::new(
        common_idx,
        Bitmap::from_range(500..1_100),
        Bitmap::from_range(900..1_050),
        Bitmap::new(),
        Bitmap::from_range(500..1_100),
        Vec::new(),
    )?);
    sec_arr.sites.push(SitePlane::new(
        common_idx,
        Bitmap::from_range(1_100..1_300),
        Bitmap::from_range(1_250..1_300),
        Bitmap::new(),
        Bitmap::from_range(1_100..1_300),
        Vec::new(),
    )?);

    for r in 0u32..300 {
        let pos = WS + 100 + r * 200;
        let r_uid = uid(pos, u16::try_from(r + 1).unwrap_or(1));
        let idx = b.add_allele(r_uid, pos)?;
        if r == 0 || r == 150 || r == 299 {
            tracked.push((r_uid, pos));
        }
        let carriers: Bitmap = (0u32..120).map(|k| (r * 7 + k * 5) % 850).collect();
        let hom: Bitmap = carriers.iter().take(15).collect();
        sec_hifi.sites.push(SitePlane::new(
            idx,
            carriers.clone(),
            hom,
            Bitmap::new(),
            carriers,
            Vec::new(),
        )?);
    }

    let qc_uid = uid(WS + 50_000, 999);
    let qc_idx = b.add_allele(qc_uid, WS + 50_000)?;
    tracked.push((qc_uid, WS + 50_000));
    sec_hifi.sites.push(SitePlane::new(
        qc_idx,
        Bitmap::of(&[1, 2, 3]),
        Bitmap::of(&[1]),
        Bitmap::new(),
        Bitmap::of(&[1, 2, 3]),
        Vec::new(),
    )?);

    b.add_section(sec_hifi, &AssayScope::FullGenome)?;
    b.add_section(sec_sr, &AssayScope::FullGenome)?;
    b.add_section(sec_arr, &AssayScope::FullGenome)?;
    Ok((b.build()?, tracked))
}

fn fetch_and_verify_locus(
    wire: &[u8],
    view: &SuperTileView<&[u8]>,
    stripe_entries: &[warptile_stripe::SectionDirEntry],
    allele_uid: AlleleUid,
    allele_idx: u32,
    pos: u32,
    active_mask: &StripeBitset,
) -> TestResult {
    let stripe = SubjectStripeId(0);
    let file_len = u64::try_from(wire.len())?;
    let mut bytes_fetched = 0_u64;
    let mut leaf_slices = Vec::with_capacity(stripe_entries.len());

    for entry in stripe_entries {
        let sec_off = u64::from(entry.file_offset);
        let subtoc_range = sec_off..sec_off + u64::try_from(SECTION_SUBTOC_LEN)?;
        let subtoc_bytes = slice_range(wire, &subtoc_range)?;
        bytes_fetched += u64::try_from(subtoc_bytes.len())?;
        let subtoc = SectionSubToc::parse(subtoc_bytes)?;

        let dirs = plan_section_dir_ranges(sec_off, &subtoc);
        let header_prefix = slice_range(wire, &dirs.header_prefix)?;
        let mut sites_dir = slice_range(wire, &dirs.sites_dir)?;
        if let Some(exact_range) = wstp_dir_required_range(sec_off, &subtoc, sites_dir)? {
            sites_dir = slice_range(wire, &exact_range)?;
        }
        let tail = slice_range(wire, &dirs.tail)?;
        bytes_fetched += u64::try_from(header_prefix.len() + sites_dir.len() + tail.len())?;

        let plan =
            plan_locus_leaf_ranges(sec_off, &subtoc, header_prefix, sites_dir, pos, allele_idx)?;
        let wbsi_subblock = match &plan.wbsi_subblock {
            Some(r) => {
                let b = slice_range(wire, &r.range)?;
                bytes_fetched += u64::try_from(b.len())?;
                b
            }
            None => &[],
        };
        let site_block = match &plan.site_block {
            Some(r) => {
                let b = slice_range(wire, &r.range)?;
                bytes_fetched += u64::try_from(b.len())?;
                Some((r.kind, b))
            }
            None => None,
        };
        leaf_slices.push(SectionLeafBytes {
            subtoc,
            header_prefix,
            wbsi_subblock,
            site_block,
            tail,
        });
    }

    assert!(
        bytes_fetched < file_len,
        "expected GetRange bytes ({bytes_fetched}) < full file ({file_len}) at pos {pos}"
    );

    for min_band in [
        CallabilityBand::Band0Uncallable,
        CallabilityBand::Band2Medium,
        CallabilityBand::Band3HighPass,
    ] {
        let cfg =
            CascadeConfig::autosomal(PrecedenceOrder::default_for_class(VariantClass::Snv), pos);
        let q = LocusQuery {
            stripe,
            allele_uid,
            min_band,
            active_mask: Some(active_mask),
        };
        let expected_counts = view.query_locus_counts(&q, &cfg)?;
        let expected_result = view.query_locus_an(&q, &cfg)?;

        let got_counts = eval_locus_counts_from_leaf_bytes(
            WIN,
            stripe,
            pos,
            allele_idx,
            min_band,
            Some(active_mask),
            &cfg,
            &leaf_slices,
        )?;
        let (got_counts2, got_result) = eval_locus_from_leaf_bytes(
            WIN,
            stripe,
            pos,
            allele_idx,
            min_band,
            Some(active_mask),
            &cfg,
            &leaf_slices,
        )?;
        assert_eq!(got_counts, expected_counts);
        assert_eq!(got_counts2, expected_counts);
        assert_eq!(got_result, expected_result);
    }
    Ok(())
}

#[test]
fn prefix_parse_need_more_bytes_then_ready_and_get_range_parity() -> TestResult {
    let (tile, tracked) = build_multi_block_tile()?;
    let wire = tile.encode_wire()?;
    let file_len = u64::try_from(wire.len())?;
    let view = SuperTileView::open(wire.as_slice())?;

    let short_16 = parse_tile_prefix(wire.get(..16).ok_or("short")?, file_len)?;
    assert!(matches!(
        short_16,
        PrefixParseOutcome::NeedMoreBytes { required_len: 96 }
    ));
    let header_toc_only = parse_tile_prefix(wire.get(..96).ok_or("96")?, file_len)?;
    let required = match header_toc_only {
        PrefixParseOutcome::NeedMoreBytes { required_len } => required_len,
        PrefixParseOutcome::Ready(_) => return Err("expected NeedMoreBytes at 96 B".into()),
    };
    let req_usize = usize::try_from(required)?;
    let almost = parse_tile_prefix(wire.get(..req_usize - 1).ok_or("almost")?, file_len)?;
    assert!(matches!(
        almost,
        PrefixParseOutcome::NeedMoreBytes { required_len } if required_len == required
    ));
    let PrefixParseOutcome::Ready(prefix_idx) =
        parse_tile_prefix(wire.get(..req_usize).ok_or("exact")?, file_len)?
    else {
        return Err("expected Ready at exact required_len".into());
    };

    assert_eq!(prefix_idx.header(), view.header());
    assert!(prefix_idx.has_section_subtoc());
    assert_eq!(prefix_idx.section_dir_entries()?, view.section_directory()?);

    for &(allele_uid, pos) in &tracked {
        assert_eq!(
            prefix_idx.allele_index(&allele_uid),
            view.allele_index(&allele_uid)
        );
        assert_eq!(prefix_idx.alleles_at_pos(pos)?, view.alleles_at_pos(pos)?);
    }

    let stripe = SubjectStripeId(0);
    let stripe_entries = prefix_idx.section_entries_for_stripe(stripe)?;
    assert_eq!(stripe_entries.len(), 3);

    let mut active_mask = StripeBitset::full();
    active_mask.clear(LocalSubjectId(5));
    active_mask.clear(LocalSubjectId(550));

    for &(allele_uid, pos) in &tracked {
        let allele_idx = prefix_idx
            .allele_index(&allele_uid)
            .ok_or("missing allele_idx")?;
        fetch_and_verify_locus(
            &wire,
            &view,
            &stripe_entries,
            allele_uid,
            allele_idx,
            pos,
            &active_mask,
        )?;
    }
    Ok(())
}

/// Constructs a legacy `.wtl` buffer lacking `FLAG_SECTION_SUBTOC` (no 32-byte `WSEC` prefix)
/// by stripping the `WSEC` header from a freshly encoded single-section `.wtl` file and updating
/// header flags, `section_dir` `byte_len`, and CRCs.
fn strip_subtoc_to_legacy_wtl(modern_wtl: &[u8]) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let view = SuperTileView::open(modern_wtl)?;
    let mut header = view.header();
    header.flags &= !FLAG_SECTION_SUBTOC;
    let dir = view.section_directory()?;
    assert_eq!(dir.len(), 1);
    let entry = *dir.first().ok_or("missing dir entry")?;
    let sec_start = usize::try_from(entry.file_offset)?;
    let sec_end = sec_start + usize::try_from(entry.byte_len)?;
    let sec_slice = modern_wtl.get(sec_start..sec_end).ok_or("sec slice")?;
    let _ = SectionSubToc::parse(sec_slice)?;
    let legacy_sec = sec_slice.get(SECTION_SUBTOC_LEN..).ok_or("legacy sec")?;

    let mut body = modern_wtl
        .get(WTL_HEADER_LEN..sec_start)
        .ok_or("body prefix")?
        .to_vec();
    let dir_entry_off_in_body = sec_start - WTL_HEADER_LEN - 16;
    let new_len_bytes = u32::try_from(legacy_sec.len())?.to_le_bytes();
    if let Some(dst) = body.get_mut(dir_entry_off_in_body + 12..dir_entry_off_in_body + 16) {
        dst.copy_from_slice(&new_len_bytes);
    }
    body.extend_from_slice(legacy_sec);

    let mut body_w = WireWriter::with_capacity(body.len());
    body_w.write_raw(&body);
    let crc = body_w.crc32();

    let mut out = header.encode();
    out.extend_from_slice(&body);
    out.extend_from_slice(&crc.to_le_bytes());
    Ok(out)
}

#[test]
fn backward_compat_legacy_wtl_without_flag_section_subtoc() -> TestResult {
    let stripe = SubjectStripeId(0);
    let mut b = SuperTileBuilder::new(SuperTileId {
        window: WIN,
        stripe_group: 0,
    });
    let a_uid = uid(WS + 500, 1);
    let a_idx = b.add_allele(a_uid, WS + 500)?;
    let mut sec = build_uniform_section(stripe, ModalitySlot::HiFiWgs, 0, 20)?;
    sec.sites.push(SitePlane::new(
        a_idx,
        Bitmap::of(&[1, 3, 5]),
        Bitmap::of(&[5]),
        Bitmap::new(),
        Bitmap::of(&[1, 3, 5]),
        vec![10, 12, 15],
    )?);
    b.add_section(sec, &AssayScope::FullGenome)?;
    let tile = b.build()?;
    let modern_wire = tile.encode_wire()?;
    let legacy_wire = strip_subtoc_to_legacy_wtl(&modern_wire)?;

    let hdr = SuperTileHeader::decode(&legacy_wire)?;
    assert_eq!(hdr.flags & FLAG_SECTION_SUBTOC, 0);

    let decoded = SuperTile::decode_wire(&legacy_wire)?;
    assert_eq!(decoded, tile);

    let legacy_view = SuperTileView::open(legacy_wire.as_slice())?;
    let modern_view = SuperTileView::open(modern_wire.as_slice())?;
    let cfg = CascadeConfig::autosomal(
        PrecedenceOrder::default_for_class(VariantClass::Snv),
        WS + 500,
    );
    let q = LocusQuery {
        stripe,
        allele_uid: a_uid,
        min_band: CallabilityBand::Band3HighPass,
        active_mask: None,
    };
    assert_eq!(
        legacy_view.query_locus_counts(&q, &cfg)?,
        modern_view.query_locus_counts(&q, &cfg)?
    );
    assert_eq!(
        legacy_view.query_locus_an(&q, &cfg)?,
        modern_view.query_locus_an(&q, &cfg)?
    );
    assert_eq!(
        legacy_view.decode_locus_section_slice(
            stripe,
            ModalitySlot::HiFiWgs,
            WS + 500,
            CallabilityBand::Band3HighPass,
            &[a_idx],
        )?,
        modern_view.decode_locus_section_slice(
            stripe,
            ModalitySlot::HiFiWgs,
            WS + 500,
            CallabilityBand::Band3HighPass,
            &[a_idx],
        )?
    );

    let mut scores = vec![0.0_f64; 20];
    let w = [TraitWeights {
        allele_idx: a_idx,
        weights: &[2.5],
    }];
    score_batch_xw_wire(
        &legacy_view,
        stripe,
        ModalitySlot::HiFiWgs,
        &w,
        1,
        20,
        &mut scores,
    )?;
    assert!((scores.get(1).copied().unwrap_or(0.0) - 2.5).abs() < 1e-12);
    assert!((scores.get(5).copied().unwrap_or(0.0) - 5.0).abs() < 1e-12);

    let y: Vec<f64> = (0..20).map(f64::from).collect();
    let xty = gwas_xty_wire(&legacy_view, stripe, ModalitySlot::HiFiWgs, &y, 1, 20)?;
    assert_eq!(xty.len(), 1);
    let xty_val = xty
        .first()
        .and_then(|(_, v)| v.first())
        .copied()
        .unwrap_or(0.0);
    assert!((xty_val - (1.0 + 3.0 + 2.0 * 5.0)).abs() < 1e-12);

    let PrefixParseOutcome::Ready(prefix) =
        parse_tile_prefix(&legacy_wire, u64::try_from(legacy_wire.len())?)?
    else {
        return Err("expected Ready for legacy prefix".into());
    };
    assert!(!prefix.has_section_subtoc());
    Ok(())
}
