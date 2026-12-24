//! Exhaustive parity tests for [`warptile_stripe::CallabilityForwardCursor`] and
//! [`warptile_catalog::WarptileEngine::query_region_summary`] (both the single-modality autosome
//! fast path and the general multi-modality / spanning-deletion / ploidy-exception / chrX path).

use std::collections::BTreeMap;
use std::path::Path;

use croaring::Bitmap;
use tempfile::TempDir;
use warptile_catalog::query_region::RegionSiteSummary;
use warptile_catalog::{
    CallsetSubmission, CompactionOptions, EngineConfig, LocusQuery, PloidyInterval, QueryPolicy,
    StoreUri, WarptileEngine,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, AssayScope, CallabilityBand, CallsetId,
    CapsuleVariantRecord, ContigId, ContigPloidyKind, CoordSystemDigest, CoreError, GenotypeCall,
    GlobalSubjectId, LocalSubjectId, LocusAnchor, ModalitySlot, PartitionKind, PhaseInfo,
    PloidyException, ReferenceBlockInterval, SexKaryotype, SpanningDeletionInterval,
    SubjectStripeId, VariantClass, WINDOW_SIZE_BP, WindowId,
};
use warptile_stripe::{
    BandInterval, CallabilityPlane, ComplementBsiBuilder, SUBBLOCK_BP, SUBBLOCKS_PER_WINDOW,
    StripeBitset,
};

#[path = "region_cursor_parity/genotype_scan.rs"]
mod genotype_scan;
use genotype_scan::assert_scan_parity;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const CHR1: ContigId = ContigId(1);
const CHRX: ContigId = ContigId(23);
const ALL_BANDS: [CallabilityBand; 4] = [
    CallabilityBand::Band0Uncallable,
    CallabilityBand::Band1Low,
    CallabilityBand::Band2Medium,
    CallabilityBand::Band3HighPass,
];

fn gt_het() -> GenotypeCall {
    GenotypeCall::diploid(Some(0), Some(1), false)
}

fn gt_hom() -> GenotypeCall {
    GenotypeCall::diploid(Some(1), Some(1), false)
}

fn subj(stripe: u32, local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(stripe), LocalSubjectId(local))
}

fn make_sub(cid: u64, local: u16, modality: ModalitySlot) -> CallsetSubmission {
    CallsetSubmission::new(
        CallsetId(cid),
        subj(0, local),
        modality,
        PartitionKind::GermlineDiploid,
    )
}

fn snv_uid(contig: ContigId, pos_0based: u32, alt: &[u8]) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: alt.to_vec(),
    };
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-cursor-parity"),
        &anchor,
        &payload,
    )
}

fn snv_rec(
    contig: ContigId,
    pos_0based: u32,
    alt: &[u8],
    gt: GenotypeCall,
    gq: u8,
    pass: bool,
) -> CapsuleVariantRecord {
    CapsuleVariantRecord {
        allele_uid: snv_uid(contig, pos_0based, alt),
        anchor: LocusAnchor::Linear {
            contig,
            pos_0based,
            ref_len: 1,
        },
        payload: AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: alt.to_vec(),
        },
        flags: AlleleFlags::IS_SNV,
        partition: PartitionKind::GermlineDiploid,
        gt,
        phase: PhaseInfo::default(),
        filter: vec![if pass { "PASS" } else { "LowQual" }.to_owned()],
        gq,
        dp: 30,
        alt_depth: None,
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: Some(90.0),
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        missing: warptile_core::MissingQuality::empty(),
        ext_tags: Vec::new(),
    }
}

fn ref_block(
    contig: ContigId,
    start_0based: u32,
    end_0based_excl: u32,
    band: CallabilityBand,
) -> ReferenceBlockInterval {
    ReferenceBlockInterval {
        contig,
        start_0based,
        end_0based_excl,
        band,
        min_dp: 20,
        min_gq: 30,
        attrs: warptile_core::RefBlockAttrs::default(),
    }
}

async fn compact_and_reopen(
    eng: &mut WarptileEngine,
    dir: &Path,
    cfg: EngineConfig,
) -> Result<WarptileEngine, CoreError> {
    let stripes = eng.known_stripes();
    eng.compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await?;
    eng.flush().await?;
    WarptileEngine::open_readonly_uri(&StoreUri::Local(dir.to_path_buf()), cfg).await
}

fn assert_row_parity(
    eng: &WarptileEngine,
    contig: ContigId,
    row: &RegionSiteSummary,
) -> Result<(), CoreError> {
    let q = LocusQuery::at(contig, row.pos_0based, VariantClass::Snv).with_allele(row.allele_uid);
    let exp = eng.query_locus_an(&q)?;
    let p = row.pos_0based;
    assert_eq!(row.ac, exp.ac, "ac mismatch at {p}");
    assert_eq!(row.ac_pass, exp.ac_pass, "ac_pass mismatch at {p}");
    assert_eq!(row.an_non_star, exp.an.an_non_star, "an_non_star at {p}");
    assert_eq!(row.star_ac, exp.an.star_ac, "star_ac at {p}");
    assert_eq!(
        row.an_total_with_star, exp.an.an_total_with_star,
        "an_total_with_star at {p}"
    );
    assert_eq!(
        row.callable_subjects, exp.an.callable_subjects,
        "callable_subjects at {p}"
    );
    assert_eq!(
        row.carrier_subjects, exp.carrier_subjects,
        "carriers at {p}"
    );
    assert_eq!(row.hom_alt_subjects, exp.hom_alt_subjects, "hom_alt at {p}");
    Ok(())
}

fn build_mixed_polarity_plane(
    window: WindowId,
) -> Result<CallabilityPlane, Box<dyn std::error::Error>> {
    let base = u32::try_from(window.start_pos_0based())?;
    let active: Bitmap = (0_u32..200_u32).collect();
    let mut intervals = Vec::new();
    let mut push_iv = |local, s, e, band| {
        intervals.push(BandInterval {
            local,
            start_0based: s,
            end_0based_excl: e,
            band,
        });
    };

    // Base bands per quarter-window exercise all four (slice0, slice1) polarity combinations:
    // Q0: Band3 (comp/comp), Q1: Band0 (direct/direct), Q2: Band2 (direct/comp), Q3: Band1 (comp/direct).
    for local in 0_u16..200_u16 {
        let l32 = u32::from(local);
        let id = LocalSubjectId(local);
        let quarters: &[(u32, CallabilityBand)] = if local < 170 {
            &[
                (0, CallabilityBand::Band3HighPass),
                (8, CallabilityBand::Band2Medium),
                (12, CallabilityBand::Band1Low),
            ]
        } else {
            &[(4, CallabilityBand::Band3HighPass)]
        };
        for &(q, band) in quarters {
            push_iv(
                id,
                base + q * SUBBLOCK_BP,
                base + (q + 4) * SUBBLOCK_BP,
                band,
            );
        }
        for blk in 0_u32..16_u32 {
            let s = base + blk * SUBBLOCK_BP + ((l32 * 37 + blk * 113) % (SUBBLOCK_BP - 200));
            let len = 40 + ((l32 * 13 + blk * 29) % 150);
            let band = CallabilityBand::from_bits(u8::try_from((l32 + blk) % 4)?);
            push_iv(id, s, s + len, band);
        }
    }
    Ok(CallabilityPlane::build(window, &active, &intervals)?)
}

#[test]
fn forward_cursor_matches_fill_ref_pass_all_bands_subblocks_and_polarities() -> TestResult {
    let window = WindowId {
        contig: CHR1,
        window_idx: 3,
    };
    let base = u32::try_from(window.start_pos_0based())?;
    let plane = build_mixed_polarity_plane(window)?;

    let blocks = plane.blocks();
    assert_eq!(blocks.len(), SUBBLOCKS_PER_WINDOW);
    assert!(blocks.iter().any(|b| b.slice0.is_complement));
    assert!(blocks.iter().any(|b| !b.slice0.is_complement));
    assert!(blocks.iter().any(|b| b.slice1.is_complement));
    assert!(blocks.iter().any(|b| !b.slice1.is_complement));

    let mut positions: Vec<u32> = Vec::new();
    for blk in 0_u32..16_u32 {
        let b_start = base + blk * SUBBLOCK_BP;
        if blk > 0 {
            positions.push(b_start - 1);
        }
        positions.extend([b_start, b_start + 1]);
        positions.extend(
            (31_u32..SUBBLOCK_BP)
                .step_by(127)
                .map(|step| b_start + step),
        );
    }
    positions.push(base + WINDOW_SIZE_BP - 1);
    positions.sort_unstable();
    positions.dedup();

    let mut ref_out = Box::new(StripeBitset::new());
    let mut cur_out = Box::new(StripeBitset::new());
    for band in ALL_BANDS {
        let mut cursor = plane.forward_cursor()?;
        assert_eq!(cursor.window(), window);
        for &pos in &positions {
            plane.fill_ref_pass_mask(pos, band, &mut ref_out)?;
            cursor.advance_and_fill_ref_pass(pos, band, &mut cur_out)?;
            assert_eq!(&*cur_out, &*ref_out, "mismatch at pos={pos}, band={band:?}");
        }
    }
    Ok(())
}

#[test]
fn forward_cursor_handles_jumps_bounds_empty_and_partial_scope() -> TestResult {
    use CallabilityBand::{
        Band0Uncallable as B0, Band1Low as B1, Band2Medium as B2, Band3HighPass as B3,
    };
    let window = WindowId {
        contig: CHR1,
        window_idx: 3,
    };
    let base = u32::try_from(window.start_pos_0based())?;
    let plane = build_mixed_polarity_plane(window)?;
    let mut ref_out = Box::new(StripeBitset::new());
    let mut cur_out = Box::new(StripeBitset::new());

    let mut cursor = plane.forward_cursor()?;
    let jumps = [
        (base + 15 * SUBBLOCK_BP + 3000, B3),
        (base + 15 * SUBBLOCK_BP + 2500, B2),
        (base + 15 * SUBBLOCK_BP + 10, B1),
        (base + 15 * SUBBLOCK_BP, B3),
        (base + 7 * SUBBLOCK_BP + 1234, B0),
        (base + 7 * SUBBLOCK_BP + 1234, B3),
        (base + 2 * SUBBLOCK_BP + 50, B1),
        (base + 14 * SUBBLOCK_BP + 4095, B2),
        (base, B3),
    ];
    for (pos, band) in jumps {
        plane.fill_ref_pass_mask(pos, band, &mut ref_out)?;
        cursor.advance_and_fill_ref_pass(pos, band, &mut cur_out)?;
        assert_eq!(
            &*cur_out, &*ref_out,
            "jump mismatch at pos={pos}, band={band:?}"
        );
    }
    for bad_pos in [base - 1, base + WINDOW_SIZE_BP] {
        let err = cursor.advance_and_fill_ref_pass(bad_pos, B3, &mut cur_out);
        assert!(matches!(err, Err(CoreError::InvalidInterval { .. })));
    }

    let mut empty_cur = CallabilityPlane::empty(window).forward_cursor()?;
    for band in ALL_BANDS {
        *cur_out = StripeBitset::full();
        empty_cur.advance_and_fill_ref_pass(base + 500, band, &mut cur_out)?;
        assert!(cur_out.is_empty());
    }
    let oob = empty_cur.advance_and_fill_ref_pass(base + WINDOW_SIZE_BP, B1, &mut cur_out);
    assert!(matches!(oob, Err(CoreError::InvalidInterval { .. })));

    let scope = AssayScope::Intervals(vec![
        (CHR1, base + 2 * SUBBLOCK_BP, base + 3 * SUBBLOCK_BP),
        (CHR1, base + 10 * SUBBLOCK_BP, base + 11 * SUBBLOCK_BP),
    ]);
    let mut builder = ComplementBsiBuilder::new(window, &scope, (0_u32..32_u32).collect())?;
    for s in 0_u16..24_u16 {
        let id = LocalSubjectId(s);
        builder.add_offsets(id, 2 * SUBBLOCK_BP + 100, 2 * SUBBLOCK_BP + 2000, B3)?;
        builder.add_offsets(id, 10 * SUBBLOCK_BP + 50, 10 * SUBBLOCK_BP + 3000, B2)?;
    }
    let partial = CallabilityPlane::from_bsi(window, builder.build()?);
    let mut partial_cur = partial.forward_cursor()?;
    for band in ALL_BANDS {
        for blk in [0_u32, 2, 5, 10, 15] {
            for off in [0_u32, 150, 2500] {
                let pos = base + blk * SUBBLOCK_BP + off;
                partial.fill_ref_pass_mask(pos, band, &mut ref_out)?;
                partial_cur.advance_and_fill_ref_pass(pos, band, &mut cur_out)?;
                assert_eq!(
                    &*cur_out, &*ref_out,
                    "partial mismatch at pos={pos}, band={band:?}"
                );
            }
        }
    }
    Ok(())
}

fn add_dense_window_ref_blocks(
    sub: &mut CallsetSubmission,
    contig: ContigId,
    win_start: u32,
    local: u16,
) {
    let l = u32::from(local);
    for blk in 0_u32..16_u32 {
        let s0 = win_start + blk * SUBBLOCK_BP;
        let cut1 = s0 + 500 + ((l * 97 + blk * 53) % 1200);
        let cut2 = cut1 + 600 + ((l * 41 + blk * 71) % 1200);
        let b0 = if (l + blk).is_multiple_of(5) {
            CallabilityBand::Band1Low
        } else {
            CallabilityBand::Band3HighPass
        };
        let b1 = if (l + blk).is_multiple_of(4) {
            CallabilityBand::Band2Medium
        } else {
            CallabilityBand::Band3HighPass
        };
        sub.ref_blocks.push(ref_block(contig, s0, cut1, b0));
        sub.ref_blocks.push(ref_block(contig, cut1, cut2, b1));
        sub.ref_blocks.push(ref_block(
            contig,
            cut2,
            s0 + SUBBLOCK_BP,
            CallabilityBand::Band3HighPass,
        ));
    }
}

#[tokio::test]
async fn region_summary_2000_dense_sites_single_modality_autosome_fast_path_parity() -> TestResult {
    let dir = TempDir::new()?;
    let cfg = EngineConfig {
        policy: QueryPolicy {
            min_ref_band: CallabilityBand::Band3HighPass,
            min_dp: 1,
        },
        ..EngineConfig::default()
    };
    let mut eng = WarptileEngine::open_local(dir.path(), cfg.clone()).await?;

    let site_positions: Vec<u32> = (0_u32..3_u32)
        .flat_map(|w| (0_u32..700_u32).map(move |i| w * WINDOW_SIZE_BP + 10 + i * 93))
        .collect();
    assert_eq!(site_positions.len(), 2_100);

    for local in 0_u16..20_u16 {
        let mut sub = make_sub(u64::from(local) + 1, local, ModalitySlot::SrsWgs);
        for w in 0_u32..3_u32 {
            add_dense_window_ref_blocks(&mut sub, CHR1, w * WINDOW_SIZE_BP, local);
        }
        if local < 16 {
            for (idx, &pos) in site_positions.iter().enumerate() {
                let s = idx + usize::from(local);
                if s.is_multiple_of(8) {
                    let gt = if s.is_multiple_of(24) {
                        gt_hom()
                    } else {
                        gt_het()
                    };
                    sub.records
                        .push(snv_rec(CHR1, pos, b"C", gt, 45, !s.is_multiple_of(16)));
                }
                if local == 1 && idx.is_multiple_of(25) {
                    sub.records
                        .push(snv_rec(CHR1, pos, b"G", gt_het(), 40, true));
                }
            }
        }
        eng.ingest_callset(sub).await?;
    }

    let ro = compact_and_reopen(&mut eng, dir.path(), cfg).await?;
    let rows = ro.query_region_summary(CHR1, 0, 3 * WINDOW_SIZE_BP, VariantClass::Snv)?;
    assert!(
        rows.len() > 2_100,
        "expected >2100 alleles, got {}",
        rows.len()
    );
    for row in &rows {
        assert_row_parity(&ro, CHR1, row)?;
    }
    Ok(())
}

fn add_stars_and_ploidy(sub: &mut CallsetSubmission, local: u16, par_base: u32, nonpar_base: u32) {
    let mut push_star = |contig, start_0based, end_0based_excl, is_hom, origin_allele| {
        sub.spanning_deletions.push(SpanningDeletionInterval {
            contig,
            start_0based,
            end_0based_excl,
            is_hom,
            origin_allele,
            called_ploidy: None,
        });
    };
    let mut push_ploidy = |contig, start_0based, end_0based_excl, exception| {
        sub.ploidy_exceptions.push(PloidyInterval {
            contig,
            start_0based,
            end_0based_excl,
            exception,
        });
    };
    if local < 4 {
        push_star(CHR1, 5_000, 25_000, local == 0, snv_uid(CHR1, 4_995, b"G"));
        push_star(
            CHRX,
            nonpar_base + 1_000,
            nonpar_base + 20_000,
            local == 1,
            snv_uid(CHRX, nonpar_base + 995, b"C"),
        );
    }
    if local == 4 {
        push_ploidy(CHR1, 10_000, 80_000, PloidyException::Haploid);
    } else if local == 5 {
        push_ploidy(CHR1, 10_000, 80_000, PloidyException::ZeroCopy);
        push_ploidy(
            CHRX,
            par_base + 2_000,
            par_base + 30_000,
            PloidyException::ZeroCopy,
        );
    }
}

async fn ingest_multimodality_cohort(
    eng: &mut WarptileEngine,
    auto_sites: &[u32],
    sex_sites: &[u32],
    par_base: u32,
    nonpar_base: u32,
) -> TestResult {
    let mut next_cid = 1_u64;
    for local in 0_u16..16_u16 {
        let mut sub = make_sub(next_cid, local, ModalitySlot::SrsWgs);
        next_cid += 1;
        for (c, base) in [
            (CHR1, 0),
            (CHR1, WINDOW_SIZE_BP),
            (CHRX, par_base),
            (CHRX, nonpar_base),
        ] {
            add_dense_window_ref_blocks(&mut sub, c, base, local);
        }
        for (idx, &pos) in auto_sites.iter().enumerate() {
            let s = idx + usize::from(local);
            if s.is_multiple_of(6) {
                let gt = if s.is_multiple_of(18) {
                    gt_hom()
                } else {
                    gt_het()
                };
                sub.records
                    .push(snv_rec(CHR1, pos, b"T", gt, 50, !idx.is_multiple_of(11)));
            }
        }
        for (idx, &pos) in sex_sites.iter().enumerate() {
            let s = idx + usize::from(local);
            if s.is_multiple_of(6) {
                let gt = if s.is_multiple_of(12) {
                    gt_hom()
                } else {
                    gt_het()
                };
                sub.records
                    .push(snv_rec(CHRX, pos, b"G", gt, 52, !idx.is_multiple_of(9)));
            }
        }
        add_stars_and_ploidy(&mut sub, local, par_base, nonpar_base);
        eng.ingest_callset(sub).await?;
    }
    for local in 0_u16..6_u16 {
        let mut sub = make_sub(next_cid, local, ModalitySlot::HiFiWgs);
        next_cid += 1;
        add_dense_window_ref_blocks(&mut sub, CHR1, 0, local + 10);
        add_dense_window_ref_blocks(&mut sub, CHRX, nonpar_base, local + 10);
        for (idx, &pos) in auto_sites.iter().take(600).enumerate() {
            if (idx + usize::from(local)).is_multiple_of(9) {
                sub.records
                    .push(snv_rec(CHR1, pos, b"T", gt_hom(), 65, true));
            }
        }
        for (idx, &pos) in sex_sites.iter().skip(550).enumerate() {
            if (idx + usize::from(local)).is_multiple_of(7) {
                sub.records
                    .push(snv_rec(CHRX, pos, b"G", gt_het(), 65, true));
            }
        }
        eng.ingest_callset(sub).await?;
    }
    Ok(())
}

#[tokio::test]
async fn region_summary_2000_dense_sites_multimodality_stars_ploidy_and_chrx_parity() -> TestResult
{
    let dir = TempDir::new()?;
    let mut contig_kinds = BTreeMap::new();
    contig_kinds.insert(CHRX, ContigPloidyKind::ChrX);
    let cfg = EngineConfig {
        contig_kinds,
        policy: QueryPolicy {
            min_ref_band: CallabilityBand::Band3HighPass,
            min_dp: 1,
        },
        ..EngineConfig::default()
    };
    let mut eng = WarptileEngine::open_local(dir.path(), cfg.clone()).await?;
    for local in 0_u16..16_u16 {
        let k = if local.is_multiple_of(2) {
            SexKaryotype::XX
        } else {
            SexKaryotype::XY
        };
        eng.register_subject_karyotype(subj(0, local), k)?;
    }

    let auto_sites: Vec<u32> = (0_u32..2_u32)
        .flat_map(|w| (0_u32..600_u32).map(move |i| w * WINDOW_SIZE_BP + 15 + i * 107))
        .collect();
    let par_base = WINDOW_SIZE_BP;
    let nonpar_base = 76 * WINDOW_SIZE_BP;
    let sex_sites: Vec<u32> = [par_base, nonpar_base]
        .into_iter()
        .flat_map(|base| (0_u32..550_u32).map(move |i| base + 20 + i * 115))
        .collect();

    ingest_multimodality_cohort(&mut eng, &auto_sites, &sex_sites, par_base, nonpar_base).await?;
    assert_scan_parity(&eng, (CHR1, b"T"), &auto_sites, 16)?;
    let ro = compact_and_reopen(&mut eng, dir.path(), cfg).await?;
    assert_scan_parity(&ro, (CHR1, b"T"), &auto_sites, 16)?;
    assert_scan_parity(&ro, (CHRX, b"G"), &sex_sites, 16)?;

    let auto_rows = ro.query_region_summary(CHR1, 0, 2 * WINDOW_SIZE_BP, VariantClass::Snv)?;
    let sex_rows =
        ro.query_region_summary(CHRX, 0, nonpar_base + WINDOW_SIZE_BP, VariantClass::Snv)?;
    assert_eq!(auto_rows.len(), 1_200);
    assert_eq!(sex_rows.len(), 1_100);
    for row in &auto_rows {
        assert_row_parity(&ro, CHR1, row)?;
    }
    for row in &sex_rows {
        assert_row_parity(&ro, CHRX, row)?;
    }
    Ok(())
}

#[tokio::test]
async fn single_modality_autosome_common_plane_fast_path_parity() -> TestResult {
    let dir = TempDir::new()?;
    let cfg = EngineConfig {
        policy: QueryPolicy {
            min_ref_band: CallabilityBand::Band2Medium,
            min_dp: 1,
        },
        ..EngineConfig::default()
    };
    let mut eng = WarptileEngine::open_local(dir.path(), cfg.clone()).await?;

    for local in 0_u16..530_u16 {
        let mut sub = make_sub(u64::from(local) + 1, local, ModalitySlot::SrsWgs);
        let gt = if local.is_multiple_of(5) {
            gt_hom()
        } else {
            gt_het()
        };
        sub.records
            .push(snv_rec(CHR1, 4_096, b"T", gt, 45, !local.is_multiple_of(7)));
        if local < 12 {
            sub.records
                .push(snv_rec(CHR1, 8_192, b"C", gt_het(), 50, true));
        }
        let band = match local % 4 {
            0 => CallabilityBand::Band1Low,
            1 => CallabilityBand::Band2Medium,
            _ => CallabilityBand::Band3HighPass,
        };
        sub.ref_blocks.push(ref_block(CHR1, 0, 16_384, band));
        eng.ingest_callset(sub).await?;
    }

    let ro = compact_and_reopen(&mut eng, dir.path(), cfg).await?;
    assert_scan_parity(&ro, (CHR1, b"T"), &[4_096], 530)?;
    assert_scan_parity(&ro, (CHR1, b"C"), &[8_192], 530)?;
    let rows = ro.query_region_summary(CHR1, 0, 16_384, VariantClass::Snv)?;
    assert_eq!(rows.len(), 2);
    for row in &rows {
        assert_row_parity(&ro, CHR1, row)?;
    }
    Ok(())
}
