//! Integration tests for exact `f64` VRS-keyed Polygenic Risk Scores (diploid, multiallelic,
//! haploid `chrX`, missing-site `2p` imputation, Z-score normalization, zero-valid-site non-NaN
//! safety) and the AF-parameterized 2-state log-space Viterbi ROH caller over `.wtl` Super-Tiles.

use std::collections::BTreeMap;
use warptile_analytics::AnalyticsEngine;

use warptile_analytics::analytics::{PrsWeightEntry, RohParams};
use warptile_catalog::{CallsetSubmission, CompactionOptions, EngineConfig, WarptileEngine};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, ContigPloidyKind, CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocalSubjectId,
    LocusAnchor, ModalitySlot, PartitionKind, PhaseInfo, ReferenceBlockInterval, SexKaryotype,
    SubjectStripeId, VariantClass,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

const CHR1: ContigId = ContigId(1);
const CHRX: ContigId = ContigId(23);

fn subj(local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(local))
}

fn allele_uid(contig: ContigId, pos_0based: u32, ref_bases: &[u8], alt_bases: &[u8]) -> AlleleUid {
    let ref_len = u32::try_from(ref_bases.len()).unwrap_or(1);
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based,
        ref_len,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: ref_bases.to_vec(),
        alt_bases: alt_bases.to_vec(),
    };
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-analytics-tests"),
        &anchor,
        &payload,
    )
}

fn variant_rec(
    contig: ContigId,
    pos_0based: u32,
    ref_bases: &[u8],
    alt_bases: &[u8],
    flags: AlleleFlags,
    gt: GenotypeCall,
) -> CapsuleVariantRecord {
    let ref_len = u32::try_from(ref_bases.len()).unwrap_or(1);
    CapsuleVariantRecord {
        allele_uid: allele_uid(contig, pos_0based, ref_bases, alt_bases),
        anchor: LocusAnchor::Linear {
            contig,
            pos_0based,
            ref_len,
        },
        payload: AllelePayload::LinearAlt {
            ref_bases: ref_bases.to_vec(),
            alt_bases: alt_bases.to_vec(),
        },
        flags,
        partition: PartitionKind::GermlineDiploid,
        gt,
        phase: PhaseInfo::default(),
        filter: vec!["PASS".to_owned()],
        gq: 99,
        dp: 30,
        alt_depth: None,
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: Some(99.0),
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        missing: warptile_core::MissingQuality::empty(),
        ext_tags: Vec::new(),
    }
}

fn ref_block(contig: ContigId, start_0based: u32, end_0based_excl: u32) -> ReferenceBlockInterval {
    ReferenceBlockInterval {
        contig,
        start_0based,
        end_0based_excl,
        band: CallabilityBand::Band3HighPass,
        min_dp: 25,
        min_gq: 40,
        attrs: warptile_core::RefBlockAttrs::default(),
    }
}

fn make_sub(cid: u64, local: u16) -> CallsetSubmission {
    CallsetSubmission::new(
        CallsetId(cid),
        subj(local),
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    )
}

fn engine_config() -> EngineConfig {
    let mut contig_kinds = BTreeMap::new();
    contig_kinds.insert(CHR1, ContigPloidyKind::Autosome);
    contig_kinds.insert(CHRX, ContigPloidyKind::ChrX);
    EngineConfig {
        contig_kinds,
        ..EngineConfig::default()
    }
}

async fn build_prs_cohort_engine() -> Result<WarptileEngine, Box<dyn std::error::Error>> {
    let mut engine = WarptileEngine::init_in_memory(engine_config()).await?;

    let s0 = subj(0); // XX
    let s1 = subj(1); // XY
    let s2 = subj(2); // XX
    let s3 = subj(3); // XY (missing at multiallelic site chr1:20_000!)
    engine.register_subject_karyotype(s0, SexKaryotype::XX)?;
    engine.register_subject_karyotype(s1, SexKaryotype::XY)?;
    engine.register_subject_karyotype(s2, SexKaryotype::XX)?;
    engine.register_subject_karyotype(s3, SexKaryotype::XY)?;

    let het = GenotypeCall::diploid(Some(0), Some(1), false);
    let hom = GenotypeCall::diploid(Some(1), Some(1), false);
    let hap_alt = GenotypeCall::haploid(Some(1));

    // S0 (XX): site1=het(1), multi_snv=het(1), multi_indel=ref(0), chrX=hom(2)
    let mut sub0 = make_sub(1, 0);
    sub0.ref_blocks = vec![
        ref_block(CHR1, 0, 30_000),
        ref_block(CHRX, 4_990_000, 5_010_000),
    ];
    sub0.records = vec![
        variant_rec(CHR1, 10_000, b"A", b"G", AlleleFlags::IS_SNV, het.clone()),
        variant_rec(CHR1, 20_000, b"A", b"T", AlleleFlags::IS_SNV, het.clone()),
        variant_rec(
            CHRX,
            5_000_000,
            b"A",
            b"C",
            AlleleFlags::IS_SNV,
            hom.clone(),
        ),
    ];
    engine.ingest_callset(sub0).await?;

    // S1 (XY): site1=hom(2), multi_snv=ref(0), multi_indel=hom(2), chrX=haploid ALT(1)
    let mut sub1 = make_sub(2, 1);
    sub1.ref_blocks = vec![
        ref_block(CHR1, 0, 30_000),
        ref_block(CHRX, 4_990_000, 5_010_000),
    ];
    sub1.records = vec![
        variant_rec(CHR1, 10_000, b"A", b"G", AlleleFlags::IS_SNV, hom.clone()),
        variant_rec(CHR1, 20_000, b"A", b"AT", AlleleFlags::empty(), hom),
        variant_rec(CHRX, 5_000_000, b"A", b"C", AlleleFlags::IS_SNV, hap_alt),
    ];
    engine.ingest_callset(sub1).await?;

    // S2 (XX): site1=ref(0), multi_snv=het(1), multi_indel=het(1), chrX=ref(0)
    let mut sub2 = make_sub(3, 2);
    sub2.ref_blocks = vec![
        ref_block(CHR1, 0, 30_000),
        ref_block(CHRX, 4_990_000, 5_010_000),
    ];
    sub2.records = vec![
        variant_rec(CHR1, 20_000, b"A", b"T", AlleleFlags::IS_SNV, het.clone()),
        variant_rec(CHR1, 20_000, b"A", b"AT", AlleleFlags::empty(), het.clone()),
    ];
    engine.ingest_callset(sub2).await?;

    // S3 (XY): site1=het(1), chr1:20_000=UNCALLABLE (hole in ref_blocks), chrX=haploid REF(0)
    let mut sub3 = make_sub(4, 3);
    sub3.ref_blocks = vec![
        ref_block(CHR1, 0, 15_000),
        ref_block(CHR1, 25_000, 30_000),
        ref_block(CHRX, 4_990_000, 5_010_000),
    ];
    sub3.records = vec![variant_rec(
        CHR1,
        10_000,
        b"A",
        b"G",
        AlleleFlags::IS_SNV,
        het,
    )];
    engine.ingest_callset(sub3).await?;

    let stripes = engine.known_stripes();
    engine
        .compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await?;
    engine.flush().await?;
    Ok(engine)
}

#[tokio::test]
async fn prs_exact_f64_diploid_multiallelic_chrx_imputation_and_zscore() -> TestResult {
    let engine = build_prs_cohort_engine().await?;
    let (s0, s1, s2, s3) = (subj(0), subj(1), subj(2), subj(3));

    let uid_snv = allele_uid(CHR1, 10_000, b"A", b"G");
    let uid_multi_snv = allele_uid(CHR1, 20_000, b"A", b"T");
    let uid_multi_indel = allele_uid(CHR1, 20_000, b"A", b"AT");
    let uid_chrx = allele_uid(CHRX, 5_000_000, b"A", b"C");

    // High-precision f64 weights that would suffer f32 drift.
    let w_snv = 0.345_678_901_234_567_f64;
    let w_multi_snv = -0.123_456_789_012_345_f64;
    let w_multi_indel = 0.777_777_777_777_777_f64;
    let w_chrx = 0.500_000_000_123_456_f64;
    let weights = vec![
        PrsWeightEntry {
            contig: CHR1,
            pos_0based: 10_000,
            allele_uid: uid_snv,
            weight: w_snv,
            class: VariantClass::Snv,
        },
        PrsWeightEntry {
            contig: CHR1,
            pos_0based: 20_000,
            allele_uid: uid_multi_snv,
            weight: w_multi_snv,
            class: VariantClass::Snv,
        },
        PrsWeightEntry {
            contig: CHR1,
            pos_0based: 20_000,
            allele_uid: uid_multi_indel,
            weight: w_multi_indel,
            class: VariantClass::SmallIndel,
        },
        PrsWeightEntry {
            contig: CHRX,
            pos_0based: 5_000_000,
            allele_uid: uid_chrx,
            weight: w_chrx,
            class: VariantClass::Snv,
        },
    ];

    let report = engine.score_prs_cohort(&weights, None)?;
    assert_eq!(report.matched_weights, 4);
    assert_eq!(report.scores.len(), 4);

    // Site multi_snv AF = 2/6 = 1/3 -> 2p = 2/3; multi_indel AF = 3/6 = 1/2 -> 2p = 1.0.
    let exp_s0 = w_snv * 1.0 + w_multi_snv * 1.0 + w_multi_indel * 0.0 + w_chrx * 2.0;
    let exp_s1 = w_snv * 2.0 + w_multi_snv * 0.0 + w_multi_indel * 2.0 + w_chrx * 1.0;
    let exp_s2 = w_snv * 0.0 + w_multi_snv * 1.0 + w_multi_indel * 1.0 + w_chrx * 0.0;
    let exp_s3_raw = w_snv * 1.0 + w_chrx * 0.0;
    let exp_s3_imp =
        exp_s3_raw + w_multi_snv * (2.0 * (2.0 / 6.0)) + w_multi_indel * (2.0 * (3.0 / 6.0));

    let exp_mean = (exp_s0 + exp_s1 + exp_s2 + exp_s3_imp) / 4.0;
    let exp_var = [exp_s0, exp_s1, exp_s2, exp_s3_imp]
        .iter()
        .map(|x| (x - exp_mean) * (x - exp_mean))
        .sum::<f64>()
        / 4.0;
    let exp_std = exp_var.sqrt();

    assert!((report.cohort_mean - exp_mean).abs() < 1e-12);
    assert!((report.cohort_std_dev - exp_std).abs() < 1e-12);

    let r0 = report.scores.first().ok_or("missing s0")?;
    assert_eq!(r0.subject, s0);
    assert_eq!(r0.valid_sites, 4);
    assert_eq!(r0.missing_sites, 0);
    assert!((r0.raw_score - exp_s0).abs() < 1e-12);
    assert!((r0.imputed_score - exp_s0).abs() < 1e-12);
    assert!((r0.mean_score - exp_s0 / 8.0).abs() < 1e-12);
    assert!((r0.z_score.ok_or("missing z0")? - (exp_s0 - exp_mean) / exp_std).abs() < 1e-12);

    let r1 = report.scores.get(1).ok_or("missing s1")?;
    assert_eq!(r1.subject, s1);
    assert!((r1.raw_score - exp_s1).abs() < 1e-12);
    assert!((r1.imputed_score - exp_s1).abs() < 1e-12);

    let r2 = report.scores.get(2).ok_or("missing s2")?;
    assert_eq!(r2.subject, s2);
    assert!((r2.raw_score - exp_s2).abs() < 1e-12);

    let r3 = report.scores.get(3).ok_or("missing s3")?;
    assert_eq!(r3.subject, s3);
    assert_eq!(r3.valid_sites, 2);
    assert_eq!(r3.missing_sites, 2);
    assert!((r3.raw_score - exp_s3_raw).abs() < 1e-12);
    assert!((r3.imputed_score - exp_s3_imp).abs() < 1e-12);
    assert!((r3.mean_score - exp_s3_imp / 8.0).abs() < 1e-12);

    let z_sum: f64 = report.scores.iter().filter_map(|s| s.z_score).sum();
    assert!(z_sum.abs() < 1e-12);
    Ok(())
}

#[tokio::test]
async fn prs_zero_valid_sites_and_empty_weights_never_nan() -> TestResult {
    let mut engine = WarptileEngine::init_in_memory(engine_config()).await?;
    let s0 = subj(0);
    let s_missing = subj(99);

    let mut sub0 = make_sub(10, 0);
    sub0.ref_blocks = vec![ref_block(CHR1, 0, 20_000)];
    sub0.records = vec![variant_rec(
        CHR1,
        10_000,
        b"A",
        b"G",
        AlleleFlags::IS_SNV,
        GenotypeCall::diploid(Some(0), Some(1), false),
    )];
    engine.ingest_callset(sub0).await?;

    // 1. Empty weights: zero valid + zero missing -> mean_score == 0.0, z_score == None, no NaN.
    let empty_rep = engine.score_prs_cohort(&[], Some(&[s0, s_missing]))?;
    assert_eq!(empty_rep.matched_weights, 0);
    assert!(!empty_rep.cohort_mean.is_nan());
    assert!(!empty_rep.cohort_std_dev.is_nan());
    for sc in &empty_rep.scores {
        assert_eq!(sc.valid_sites, 0);
        assert_eq!(sc.missing_sites, 0);
        assert!((sc.mean_score - 0.0).abs() < 1e-15);
        assert!(!sc.mean_score.is_nan());
        assert_eq!(sc.z_score, None);
    }

    // 2. Unmatched locus weight (outside coverage) -> zero matched weights, no NaN.
    let unmatched = vec![PrsWeightEntry {
        contig: CHR1,
        pos_0based: 500_000,
        allele_uid: allele_uid(CHR1, 500_000, b"A", b"G"),
        weight: 1.5,
        class: VariantClass::Snv,
    }];
    let unm_rep = engine.score_prs_cohort(&unmatched, Some(&[s_missing]))?;
    assert_eq!(unm_rep.matched_weights, 0);
    let sc_unm = unm_rep.scores.first().ok_or("missing score")?;
    assert!((sc_unm.mean_score - 0.0).abs() < 1e-15);
    assert!(!sc_unm.mean_score.is_nan());

    // 3. Covered locus with a subject who has 0 valid sites (all missing -> 2p imputed).
    // Cohort has only S0 (het => AC=1, AN=2, AF=0.5 => 2p=1.0).
    let matched = vec![PrsWeightEntry {
        contig: CHR1,
        pos_0based: 10_000,
        allele_uid: allele_uid(CHR1, 10_000, b"A", b"G"),
        weight: 2.0,
        class: VariantClass::Snv,
    }];
    let rep = engine.score_prs_cohort(&matched, Some(&[s_missing]))?;
    assert_eq!(rep.matched_weights, 1);
    let sc = rep.scores.first().ok_or("missing s_missing")?;
    assert_eq!(sc.valid_sites, 0);
    assert_eq!(sc.missing_sites, 1);
    assert!((sc.raw_score - 0.0).abs() < 1e-15);
    assert!((sc.imputed_score - 2.0).abs() < 1e-12);
    assert!((sc.mean_score - 1.0).abs() < 1e-12);
    assert!(sc.mean_score.is_finite());
    assert_eq!(sc.z_score, None);
    Ok(())
}

#[tokio::test]
async fn roh_viterbi_detects_autozygous_stretch_with_error_and_rejects_outbred() -> TestResult {
    let mut engine = WarptileEngine::init_in_memory(engine_config()).await?;

    let s_roh = subj(0);
    let s_outbred = subj(1);
    let het = GenotypeCall::diploid(Some(0), Some(1), false);
    let hom = GenotypeCall::diploid(Some(1), Some(1), false);

    // 50 polymorphic SNVs spaced 5 kb apart across chr1:100_000..=345_000 (245,001 bp, 5 windows).
    let positions: Vec<u32> = (0u32..50).map(|i| 100_000 + i * 5_000).collect();

    // Autozygous subject S0: homozygous at 49/50 sites (alternating 1/1 and 0/0),
    // with ONE sequencing error 0/1 right in the middle (site index 25, pos=225_000).
    let mut sub_roh = make_sub(100, 0);
    sub_roh.ref_blocks = vec![ref_block(CHR1, 0, 400_000)];
    for (idx, &pos) in positions.iter().enumerate() {
        if idx == 25 {
            sub_roh.records.push(variant_rec(
                CHR1,
                pos,
                b"A",
                b"G",
                AlleleFlags::IS_SNV,
                het.clone(),
            ));
        } else if idx % 2 == 0 {
            sub_roh.records.push(variant_rec(
                CHR1,
                pos,
                b"A",
                b"G",
                AlleleFlags::IS_SNV,
                hom.clone(),
            ));
        }
    }
    engine.ingest_callset(sub_roh).await?;

    // Background cohort S1..S9 establishing intermediate cohort AF ~ 0.45 at every site.
    // S1 is also our outbred heterozygous test subject (het at 50% of all sites).
    for local in 1u16..10 {
        let mut sub = make_sub(100 + u64::from(local), local);
        sub.ref_blocks = vec![ref_block(CHR1, 0, 400_000)];
        for (idx, &pos) in positions.iter().enumerate() {
            let phase = (idx + usize::from(local)) % 4;
            match phase {
                0 | 1 => sub.records.push(variant_rec(
                    CHR1,
                    pos,
                    b"A",
                    b"G",
                    AlleleFlags::IS_SNV,
                    het.clone(),
                )),
                2 => sub.records.push(variant_rec(
                    CHR1,
                    pos,
                    b"A",
                    b"G",
                    AlleleFlags::IS_SNV,
                    hom.clone(),
                )),
                _ => {} // 0/0 ref
            }
        }
        engine.ingest_callset(sub).await?;
    }

    let stripes = engine.known_stripes();
    engine
        .compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await?;
    engine.flush().await?;

    let params = RohParams::default();

    // Autozygous subject: called as ONE contiguous high-quality ROH bridging the single 0/1 error.
    let roh_calls = engine.call_roh_subject(s_roh, CHR1, 0, 400_000, &params)?;
    assert_eq!(
        roh_calls.len(),
        1,
        "expected exactly 1 contiguous ROH segment, got {roh_calls:?}"
    );
    let seg = roh_calls.first().ok_or("missing ROH segment")?;
    assert_eq!(seg.contig, CHR1);
    assert_eq!(seg.start_0based, 100_000);
    assert_eq!(seg.end_0based_excl, 345_001);
    assert_eq!(seg.length_bp, 245_001);
    assert_eq!(seg.site_count, 50);
    assert_eq!(seg.hom_alt_count, 25);
    assert_eq!(seg.het_count, 1);
    assert!(
        seg.phred_quality > 50.0,
        "expected high-quality ROH call, got Phred={}",
        seg.phred_quality
    );

    // Outbred subject: 50% heterozygous -> 0 ROH calls!
    let outbred_calls = engine.call_roh_subject(s_outbred, CHR1, 0, 400_000, &params)?;
    assert!(
        outbred_calls.is_empty(),
        "expected 0 ROH calls for outbred subject, got {outbred_calls:?}"
    );
    Ok(())
}
