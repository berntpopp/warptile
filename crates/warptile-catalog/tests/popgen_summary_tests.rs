//! Multi-stripe integration tests verifying cohort-wide `hwe_mid_p`, `inbreeding_f`, and
//! `popgen_stats()` produced by [`warptile_catalog::WarptileEngine::query_region_summary`].

use tempfile::TempDir;
use warptile_catalog::{
    CallsetSubmission, CompactionOptions, EngineConfig, QueryPolicy, RegionSiteSummary, StoreUri,
    WarptileEngine,
};
use warptile_core::popgen::{SitePopgenStats, hwe_mid_p, inbreeding_coeff_f};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocalSubjectId, LocusAnchor,
    ModalitySlot, PartitionKind, PhaseInfo, ReferenceBlockInterval, SubjectStripeId, VariantClass,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

const CHR1: ContigId = ContigId(1);

fn subj(stripe: u32, local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(stripe), LocalSubjectId(local))
}

fn snv_uid(pos_0based: u32, alt: &[u8]) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig: CHR1,
        pos_0based,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: alt.to_vec(),
    };
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-popgen-summary"),
        &anchor,
        &payload,
    )
}

fn snv_rec(pos_0based: u32, alt: &[u8], gt: GenotypeCall) -> CapsuleVariantRecord {
    CapsuleVariantRecord {
        allele_uid: snv_uid(pos_0based, alt),
        anchor: LocusAnchor::Linear {
            contig: CHR1,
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
        filter: vec!["PASS".to_owned()],
        gq: 50,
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

fn ref_block_full(end_0based_excl: u32) -> ReferenceBlockInterval {
    ReferenceBlockInterval {
        contig: CHR1,
        start_0based: 0,
        end_0based_excl,
        band: CallabilityBand::Band3HighPass,
        min_dp: 20,
        min_gq: 30,
        attrs: warptile_core::RefBlockAttrs::default(),
    }
}

fn gt_het() -> GenotypeCall {
    GenotypeCall::diploid(Some(0), Some(1), false)
}

fn gt_hom() -> GenotypeCall {
    GenotypeCall::diploid(Some(1), Some(1), false)
}

fn assert_rel_close(actual: f64, expected: f64, rel_tol: f64, label: &str) {
    assert!(actual.is_finite(), "{label}: actual is not finite");
    let denom = expected.abs().max(1e-300);
    let rel = (actual - expected).abs() / denom;
    assert!(
        rel <= rel_tol,
        "{label}: actual={actual:.15e}, expected={expected:.15e}, rel={rel:.3e}"
    );
}

fn find_row(rows: &[RegionSiteSummary], pos: u32) -> Result<&RegionSiteSummary, &'static str> {
    rows.iter()
        .find(|r| r.pos_0based == pos)
        .ok_or("missing expected site in region summary")
}

async fn ingest_three_stripe_cohort(eng: &mut WarptileEngine) -> TestResult {
    // 100 diploid subjects split across 3 disjoint SubjectStripes:
    //   Stripe 0: idx 0..25   (25 subjects)
    //   Stripe 1: idx 25..75  (50 subjects)
    //   Stripe 2: idx 75..100 (25 subjects)
    //
    // Sites encoded across all 3 stripes:
    //   pos 1000: Exact HWE (25 hom_ref in S0, 50 het in S1, 25 hom_alt in S2) -> F = 0.0
    //             (Every individual stripe is wildly out of HWE; only global sum is in HWE!)
    //   pos 2000: Excess homozygosity (50 hom_ref, 0 het, 50 hom_alt) -> F = 1.0
    //   pos 3000: Excess heterozygosity (0 hom_ref, 100 het, 0 hom_alt) -> F = -1.0
    //   pos 4000: Moderate excess heterozygosity (10 hom_ref, 80 het, 10 hom_alt) -> F = -0.6
    //   pos 5000: Monomorphic alt (0 hom_ref, 0 het, 100 hom_alt) -> F = None, mid-p = 1.0
    //   pos 6000: Singleton (99 hom_ref, 1 het, 0 hom_alt) -> mid-p = 0.5
    for idx in 0_u16..100_u16 {
        let (stripe, local) = if idx < 25 {
            (0_u32, idx)
        } else if idx < 75 {
            (1_u32, idx - 25)
        } else {
            (2_u32, idx - 75)
        };
        let mut sub = CallsetSubmission::new(
            CallsetId(u64::from(idx) + 1),
            subj(stripe, local),
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        sub.ref_blocks.push(ref_block_full(16_384));

        if (25..75).contains(&idx) {
            sub.records.push(snv_rec(1_000, b"C", gt_het()));
        } else if idx >= 75 {
            sub.records.push(snv_rec(1_000, b"C", gt_hom()));
        }
        if idx >= 50 {
            sub.records.push(snv_rec(2_000, b"G", gt_hom()));
        }
        sub.records.push(snv_rec(3_000, b"T", gt_het()));
        if (10..90).contains(&idx) {
            sub.records.push(snv_rec(4_000, b"C", gt_het()));
        } else if idx >= 90 {
            sub.records.push(snv_rec(4_000, b"C", gt_hom()));
        }
        sub.records.push(snv_rec(5_000, b"G", gt_hom()));
        if idx == 99 {
            sub.records.push(snv_rec(6_000, b"T", gt_het()));
        }
        eng.ingest_callset(sub).await?;
    }
    Ok(())
}

fn assert_three_stripe_popgen(label: &str, rows: &[RegionSiteSummary]) -> TestResult {
    assert_eq!(rows.len(), 6, "{label} row count");

    // pos 1000: exact HWE (25, 50, 25)
    let r1 = find_row(rows, 1_000)?;
    assert_eq!(
        r1.popgen_stats(),
        SitePopgenStats {
            n_hom_ref: 25,
            n_het: 50,
            n_hom_alt: 25,
            ab_het_alt_sum: 0,
            ab_het_dp_sum: 0,
        }
    );
    assert_rel_close(r1.hwe_mid_p, hwe_mid_p(25, 50, 25), 1e-12, "hwe balance");
    assert!(r1.inbreeding_f.is_some_and(|f| f.abs() < 1e-12));

    // pos 2000: zero hets (50, 0, 50) -> F = +1.0
    let r2 = find_row(rows, 2_000)?;
    assert_rel_close(r2.hwe_mid_p, hwe_mid_p(50, 0, 50), 1e-12, "excess hom");
    assert!(r2.inbreeding_f.is_some_and(|f| (f - 1.0).abs() < 1e-12));

    // pos 3000: all hets (0, 100, 0) -> F = -1.0
    let r3 = find_row(rows, 3_000)?;
    assert_rel_close(r3.hwe_mid_p, hwe_mid_p(0, 100, 0), 1e-12, "all het");
    assert!(r3.inbreeding_f.is_some_and(|f| (f + 1.0).abs() < 1e-12));

    // pos 4000: excess het (10, 80, 10) -> F = -0.6
    let r4 = find_row(rows, 4_000)?;
    assert_rel_close(r4.hwe_mid_p, hwe_mid_p(10, 80, 10), 1e-12, "excess het");
    assert!(r4.inbreeding_f.is_some_and(|f| (f + 0.6).abs() < 1e-12));

    // pos 5000: monomorphic alt (0, 0, 100) -> F = None, hwe_mid_p = 0.5 (as plink2 --hardy midp)
    let r5 = find_row(rows, 5_000)?;
    assert_rel_close(r5.hwe_mid_p, 0.5, 1e-15, "monomorphic alt");
    assert!(r5.inbreeding_f.is_none());

    // pos 6000: singleton (99, 1, 0) -> hwe_mid_p = 0.5, F = inbreeding_coeff_f(99, 1, 0)
    let r6 = find_row(rows, 6_000)?;
    assert_rel_close(r6.hwe_mid_p, 0.5, 1e-15, "singleton mid-p");
    let exp_f6 = inbreeding_coeff_f(99, 1, 0).ok_or("expected finite singleton F")?;
    assert!(r6.inbreeding_f.is_some_and(|f| (f - exp_f6).abs() < 1e-12));
    Ok(())
}

#[tokio::test]
async fn multi_stripe_region_summary_computes_exact_global_hwe_and_inbreeding_f() -> TestResult {
    let dir = TempDir::new()?;
    let cfg = EngineConfig {
        policy: QueryPolicy {
            min_ref_band: CallabilityBand::Band3HighPass,
            min_dp: 1,
        },
        ..EngineConfig::default()
    };
    let mut eng = WarptileEngine::open_local(dir.path(), cfg.clone()).await?;
    ingest_three_stripe_cohort(&mut eng).await?;

    // Compact only stripes 0 and 1 first to verify mixed cold (.wtl) + hot (MemWAL) parity!
    eng.compact_stripes_batch(
        &[SubjectStripeId(0), SubjectStripeId(1)],
        CompactionOptions { force: true },
    )
    .await?;
    let mixed_rows = eng.query_region_summary(CHR1, 0, 16_384, VariantClass::Snv)?;
    assert_three_stripe_popgen("mixed", &mixed_rows)?;

    // Now compact all stripes and reopen read-only to verify pure cold .wtl multi-stripe path.
    let all_stripes = eng.known_stripes();
    assert_eq!(all_stripes.len(), 3);
    eng.compact_stripes_batch(&all_stripes, CompactionOptions { force: true })
        .await?;
    eng.flush().await?;
    let ro =
        WarptileEngine::open_readonly_uri(&StoreUri::Local(dir.path().to_path_buf()), cfg).await?;
    let cold_rows = ro.query_region_summary(CHR1, 0, 16_384, VariantClass::Snv)?;
    assert_three_stripe_popgen("cold", &cold_rows)?;
    Ok(())
}

#[tokio::test]
async fn multi_stripe_wigginton_textbook_deficit_site_matches_exact_mid_p() -> TestResult {
    let dir = TempDir::new()?;
    let cfg = EngineConfig {
        policy: QueryPolicy {
            min_ref_band: CallabilityBand::Band3HighPass,
            min_dp: 1,
        },
        ..EngineConfig::default()
    };
    let mut eng = WarptileEngine::open_local(dir.path(), cfg.clone()).await?;

    // Wigginton (2005) (57, 14, 50) = 121 subjects distributed across 3 stripes (40 + 40 + 41).
    for idx in 0_u16..121_u16 {
        let stripe = u32::from(idx / 40).min(2);
        let local = if stripe < 2 { idx % 40 } else { idx - 80 };
        let mut sub = CallsetSubmission::new(
            CallsetId(u64::from(idx) + 1),
            subj(stripe, local),
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        sub.ref_blocks.push(ref_block_full(8_192));
        if (57..71).contains(&idx) {
            sub.records.push(snv_rec(500, b"C", gt_het()));
        } else if idx >= 71 {
            sub.records.push(snv_rec(500, b"C", gt_hom()));
        }
        eng.ingest_callset(sub).await?;
    }

    let stripes = eng.known_stripes();
    assert_eq!(stripes.len(), 3);
    eng.compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await?;
    eng.flush().await?;
    let ro =
        WarptileEngine::open_readonly_uri(&StoreUri::Local(dir.path().to_path_buf()), cfg).await?;
    let rows = ro.query_region_summary(CHR1, 0, 8_192, VariantClass::Snv)?;
    assert_eq!(rows.len(), 1);
    let row = find_row(&rows, 500)?;
    assert_rel_close(
        row.hwe_mid_p,
        3.010_854_612_452_727e-19,
        1e-12,
        "wigginton (57,14,50) mid-p",
    );
    let exp_f = inbreeding_coeff_f(57, 14, 50).ok_or("expected F > 0")?;
    assert!(exp_f > 0.7);
    assert!(row.inbreeding_f.is_some_and(|f| (f - exp_f).abs() < 1e-12));
    Ok(())
}
