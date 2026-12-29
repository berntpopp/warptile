use super::*;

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
