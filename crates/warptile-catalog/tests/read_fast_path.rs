//! Integration tests for the read fast path:
//! 1. Lazy `.wtl.col` skipping (`cold_aux_fetches() == 0`) on `query_locus_an` + exact unquantized
//!    `GQ` preservation on `query_carriers`, plus `open_readonly` / `open_readonly_uri` skipping
//!    `cs/` and `pack/`.
//! 2. Exact 100% parity between streaming parallel `query_region_summary` and `query_locus_an`
//!    across multi-window, multi-stripe, multi-modality, multiallelic, Common-plane (`>= 512`),
//!    spanning-deletion (`*`), ploidy-exception, `Band3HighPass`, `Band0Uncallable`, and hybrid
//!    `MemWAL` cases.
//! 3. Direct `.wtl`-header + `MemWAL` `alleles_at_pos` without sidecar metadata.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::too_many_lines
)]

use std::collections::BTreeMap;

use tempfile::TempDir;
use warptile_catalog::query_region::RegionSiteSummary;
use warptile_catalog::{
    CallsetSubmission, CompactionOptions, EngineConfig, LocusQuery, PloidyInterval, QueryPolicy,
    StoreUri, WarptileEngine,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, ContigPloidyKind, CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocalSubjectId,
    LocusAnchor, ModalitySlot, PartitionKind, PhaseInfo, PloidyException, ReferenceBlockInterval,
    SexKaryotype, SpanningDeletionInterval, SubjectStripeId, VariantClass, WindowId,
};

const CHR1: ContigId = ContigId(1);
const CHRX: ContigId = ContigId(23);

fn gt_het() -> GenotypeCall {
    GenotypeCall::diploid(Some(0), Some(1), false)
}

fn gt_hom() -> GenotypeCall {
    GenotypeCall::diploid(Some(1), Some(1), false)
}

fn subj(stripe: u32, local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(stripe), LocalSubjectId(local))
}

fn snv_uid(c: ContigId, pos: u32, alt: &[u8]) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig: c,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: alt.to_vec(),
    };
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-fastpath"),
        &anchor,
        &payload,
    )
}

fn snv_rec(
    c: ContigId,
    pos: u32,
    alt: &[u8],
    gt: GenotypeCall,
    gq: u8,
    pass: bool,
) -> CapsuleVariantRecord {
    let anchor = LocusAnchor::Linear {
        contig: c,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: alt.to_vec(),
    };
    CapsuleVariantRecord {
        allele_uid: snv_uid(c, pos, alt),
        anchor,
        payload,
        flags: AlleleFlags::IS_SNV,
        partition: PartitionKind::GermlineDiploid,
        gt,
        phase: PhaseInfo::default(),
        filter: if pass {
            vec!["PASS".to_owned()]
        } else {
            vec!["LowQual".to_owned()]
        },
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

fn ref_block(c: ContigId, start: u32, end: u32, band: CallabilityBand) -> ReferenceBlockInterval {
    ReferenceBlockInterval {
        contig: c,
        start_0based: start,
        end_0based_excl: end,
        band,
        min_dp: 20,
        min_gq: 30,
        attrs: warptile_core::RefBlockAttrs::default(),
    }
}

fn assert_row_matches_locus_an(
    eng: &WarptileEngine,
    contig: ContigId,
    class: VariantClass,
    row: &RegionSiteSummary,
) {
    let q = LocusQuery::at(contig, row.pos_0based, class).with_allele(row.allele_uid);
    let expected = eng.query_locus_an(&q).unwrap();
    assert_eq!(row.ac, expected.ac, "ac mismatch at {}", row.pos_0based);
    assert_eq!(
        row.ac_pass, expected.ac_pass,
        "ac_pass mismatch at {}",
        row.pos_0based
    );
    assert_eq!(
        row.an_non_star, expected.an.an_non_star,
        "an_non_star mismatch at {}",
        row.pos_0based
    );
    assert_eq!(
        row.star_ac, expected.an.star_ac,
        "star_ac mismatch at {}",
        row.pos_0based
    );
    assert_eq!(
        row.an_total_with_star, expected.an.an_total_with_star,
        "an_total_with_star mismatch at {}",
        row.pos_0based
    );
    assert_eq!(
        row.callable_subjects, expected.an.callable_subjects,
        "callable_subjects mismatch at {}",
        row.pos_0based
    );
    assert_eq!(
        row.carrier_subjects, expected.carrier_subjects,
        "carrier_subjects mismatch at {}",
        row.pos_0based
    );
    assert_eq!(
        row.hom_alt_subjects, expected.hom_alt_subjects,
        "hom_alt_subjects mismatch at {}",
        row.pos_0based
    );
}

#[tokio::test]
async fn lazy_aux_skip_on_locus_an_and_exact_gq_on_carriers_with_open_readonly() {
    let dir = TempDir::new().unwrap();
    let cfg = EngineConfig::default();
    let mut eng = WarptileEngine::open_local(dir.path(), cfg.clone())
        .await
        .unwrap();

    let pos = 10_000_u32;
    let uid_c = snv_uid(CHR1, pos, b"C");
    let uid_g = snv_uid(CHR1, pos, b"G");

    // Non-multiple-of-5 GQs (42, 99, 37) force a .wtl.col sidecar while keeping
    // aux_needed_for_an == Some(false) (no Band0, no extra_somatic, no zero_dosage).
    for (cid, local, gt, gq, alt) in [
        (1_u64, 1_u16, gt_het(), 42_u8, b"C".as_slice()),
        (2, 2, gt_hom(), 99, b"C".as_slice()),
        (3, 3, gt_het(), 37, b"G".as_slice()),
    ] {
        let mut sub = CallsetSubmission::new(
            CallsetId(cid),
            subj(0, local),
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        sub.capsule_bytes = format!("cap-{cid}").into_bytes();
        sub.records.push(snv_rec(CHR1, pos, alt, gt, gq, true));
        sub.ref_blocks.push(ref_block(
            CHR1,
            pos - 50,
            pos + 50,
            CallabilityBand::Band3HighPass,
        ));
        eng.ingest_callset(sub).await.unwrap();
    }
    // Reference-only subject.
    let mut ref_sub = CallsetSubmission::new(
        CallsetId(4),
        subj(0, 4),
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    ref_sub.capsule_bytes = b"cap-4".to_vec();
    ref_sub.ref_blocks.push(ref_block(
        CHR1,
        pos - 50,
        pos + 50,
        CallabilityBand::Band3HighPass,
    ));
    eng.ingest_callset(ref_sub).await.unwrap();

    let stripes = eng.known_stripes();
    eng.compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await
        .unwrap();
    eng.flush().await.unwrap();

    // Confirm .wtl.col exists AND aux_needed_for_an == Some(false).
    let (win, _) = WindowId::from_linear_pos(CHR1, pos);
    let sref = eng
        .partitions()
        .tile_stripe_ref(win, SubjectStripeId(0))
        .unwrap();
    assert!(sref.aux_column_key.is_some());
    assert_eq!(sref.aux_needed_for_an, Some(false));
    assert!(!sref.needs_aux_for_an());

    // Reopen via open_readonly_uri: skips cs/ and pack/, zero eager tile/aux fetches.
    let uri = StoreUri::Local(dir.path().to_path_buf());
    let ro = WarptileEngine::open_readonly_uri(&uri, cfg).await.unwrap();
    assert!(ro.partitions().callsets.is_empty());
    assert!(ro.partitions().blob_packs.is_empty());
    assert_eq!(ro.cold_tile_fetches(), 0);
    assert_eq!(ro.cold_aux_fetches(), 0);

    // alleles_at_pos reads directly from .wtl header with ZERO .wtl.col fetch!
    let found_alleles = ro.alleles_at_pos(CHR1, pos).unwrap();
    assert_eq!(found_alleles.len(), 2);
    assert!(found_alleles.contains(&uid_c));
    assert!(found_alleles.contains(&uid_g));
    assert_eq!(ro.cold_tile_fetches(), 1);
    assert_eq!(ro.cold_aux_fetches(), 0);

    // Empty position returns empty vec without error.
    assert_eq!(ro.alleles_at_pos(CHR1, pos + 5).unwrap(), Vec::new());

    // query_locus_an MUST NOT fetch .wtl.col!
    let q = LocusQuery::at(CHR1, pos, VariantClass::Snv).with_allele(uid_c);
    let an_res = ro.query_locus_an(&q).unwrap();
    assert_eq!(an_res.ac, 3);
    assert_eq!(an_res.ac_pass, 3);
    assert_eq!(an_res.an.an_non_star, 8);
    assert_eq!(an_res.an.callable_subjects, 4);
    assert_eq!(an_res.carrier_subjects, 2);
    assert_eq!(an_res.hom_alt_subjects, 1);
    assert_eq!(ro.cold_tile_fetches(), 1);
    assert_eq!(ro.cold_aux_fetches(), 0);

    // query_carriers lazily loads .wtl.col and returns exact unquantized GQs (42, 99).
    let carriers = ro.query_carriers(&q).unwrap();
    assert_eq!(carriers.len(), 2);
    assert_eq!(carriers[0].subject, subj(0, 1));
    assert_eq!(carriers[0].gq, 42);
    assert_eq!(carriers[1].subject, subj(0, 2));
    assert_eq!(carriers[1].gq, 99);
    assert_eq!(ro.cold_tile_fetches(), 1);
    assert_eq!(ro.cold_aux_fetches(), 1);

    // Second allele carrier query hits cached .wtl.col (aux fetches stays 1) and returns GQ 37.
    let q_g = LocusQuery::at(CHR1, pos, VariantClass::Snv).with_allele(uid_g);
    let carriers_g = ro.query_carriers(&q_g).unwrap();
    assert_eq!(carriers_g.len(), 1);
    assert_eq!(carriers_g[0].gq, 37);
    assert_eq!(ro.cold_aux_fetches(), 1);
}

#[tokio::test]
async fn region_summary_matches_locus_an_across_windows_modalities_stripes_stars_and_common_plane()
{
    let dir = TempDir::new().unwrap();
    let cfg = EngineConfig {
        policy: QueryPolicy {
            min_ref_band: CallabilityBand::Band3HighPass,
            min_dp: 1,
        },
        ..EngineConfig::default()
    };
    let mut eng = WarptileEngine::open_local(dir.path(), cfg.clone())
        .await
        .unwrap();

    // Three 64 kb windows: w0 (~100), w1 (~65_600), w2 (~131_200).
    let p_w0_a = 100_u32;
    let p_w0_common = 200_u32;
    let p_w1 = 65_600_u32;
    let p_w2 = 131_200_u32;

    let mut next_cid = 1_u64;

    // 520 subjects in stripe 0 so p_w0_common crosses the Common Plane threshold (>= 512).
    for local in 0..520_u16 {
        let mut sub = CallsetSubmission::new(
            CallsetId(next_cid),
            subj(0, local),
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        next_cid += 1;
        let gt_common = if local % 5 == 0 { gt_hom() } else { gt_het() };
        sub.records.push(snv_rec(
            CHR1,
            p_w0_common,
            b"T",
            gt_common,
            43,
            local % 7 != 0,
        ));
        if local < 10 {
            sub.records
                .push(snv_rec(CHR1, p_w0_a, b"C", gt_het(), 51, true));
        }
        if local == 5 || local == 6 {
            sub.records
                .push(snv_rec(CHR1, p_w0_a, b"G", gt_het(), 55, false));
        }
        if local < 4 {
            sub.spanning_deletions.push(SpanningDeletionInterval {
                contig: CHR1,
                start_0based: p_w0_a,
                end_0based_excl: p_w0_a + 10,
                is_hom: local == 0,
                origin_allele: snv_uid(CHR1, p_w0_a - 5, b"G"),
                called_ploidy: None,
            });
        }
        if local < 6 {
            sub.records
                .push(snv_rec(CHR1, p_w1, b"G", gt_hom(), 61, true));
        }
        if local == 12 {
            sub.records
                .push(snv_rec(CHR1, p_w2, b"C", gt_het(), 33, true));
        }
        let band = if local == 11 {
            CallabilityBand::Band1Low
        } else {
            CallabilityBand::Band3HighPass
        };
        sub.ref_blocks
            .push(ref_block(CHR1, p_w0_a - 20, p_w0_common + 20, band));
        sub.ref_blocks
            .push(ref_block(CHR1, p_w1 - 20, p_w1 + 20, band));
        sub.ref_blocks
            .push(ref_block(CHR1, p_w2 - 20, p_w2 + 20, band));
        if local == 2 {
            sub.ploidy_exceptions.push(PloidyInterval {
                contig: CHR1,
                start_0based: p_w0_a,
                end_0based_excl: p_w0_common + 5,
                exception: PloidyException::Haploid,
            });
        }
        if local == 3 {
            sub.ploidy_exceptions.push(PloidyInterval {
                contig: CHR1,
                start_0based: p_w0_a,
                end_0based_excl: p_w0_common + 5,
                exception: PloidyException::ZeroCopy,
            });
        }
        eng.ingest_callset(sub).await.unwrap();
    }

    // Higher-precedence modality (HiFiWgs) overlapping subjects 0..5 in stripe 0 with discordant
    // genotypes to exercise ANDNOT cascade precedence!
    for local in 0..5_u16 {
        let mut sub = CallsetSubmission::new(
            CallsetId(next_cid),
            subj(0, local),
            ModalitySlot::HiFiWgs,
            PartitionKind::GermlineDiploid,
        );
        next_cid += 1;
        if local == 1 {
            sub.records
                .push(snv_rec(CHR1, p_w0_a, b"C", gt_hom(), 77, true));
        }
        sub.ref_blocks.push(ref_block(
            CHR1,
            p_w0_a - 20,
            p_w0_common + 20,
            CallabilityBand::Band3HighPass,
        ));
        sub.ref_blocks.push(ref_block(
            CHR1,
            p_w1 - 20,
            p_w1 + 20,
            CallabilityBand::Band3HighPass,
        ));
        eng.ingest_callset(sub).await.unwrap();
    }

    // Stripe 1: reference-only at w0/w1, plus a stripe-1-private variant at w2.
    for local in 0..8_u16 {
        let mut sub = CallsetSubmission::new(
            CallsetId(next_cid),
            subj(1, local),
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        next_cid += 1;
        if local < 2 {
            sub.records
                .push(snv_rec(CHR1, p_w2, b"T", gt_het(), 44, true));
        }
        sub.ref_blocks.push(ref_block(
            CHR1,
            p_w0_a - 20,
            p_w0_common + 20,
            CallabilityBand::Band3HighPass,
        ));
        sub.ref_blocks.push(ref_block(
            CHR1,
            p_w1 - 20,
            p_w1 + 20,
            CallabilityBand::Band3HighPass,
        ));
        sub.ref_blocks.push(ref_block(
            CHR1,
            p_w2 - 20,
            p_w2 + 20,
            CallabilityBand::Band3HighPass,
        ));
        eng.ingest_callset(sub).await.unwrap();
    }

    let stripes = eng.known_stripes();
    eng.compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await
        .unwrap();
    eng.flush().await.unwrap();

    // Reopen read-only and run multi-window parallel query_region_summary!
    let uri = StoreUri::Local(dir.path().to_path_buf());
    let ro = WarptileEngine::open_readonly_uri(&uri, cfg.clone())
        .await
        .unwrap();
    let rows = ro
        .query_region_summary(CHR1, 50, p_w2 + 100, VariantClass::Snv)
        .unwrap();
    assert_eq!(rows.len(), 6);
    assert_eq!(ro.cold_aux_fetches(), 0);

    for row in &rows {
        assert_row_matches_locus_an(&ro, CHR1, VariantClass::Snv, row);
    }
    let common_row = rows.iter().find(|r| r.pos_0based == p_w0_common).unwrap();
    assert!(common_row.carrier_subjects >= 510);
    assert!(common_row.callable_subjects > 520);

    // Hybrid cold + uncommitted MemWAL overlay on eng directly.
    let p_wal = p_w1 + 10;
    let uid_wal = snv_uid(CHR1, p_wal, b"C");
    let mut wal_sub = CallsetSubmission::new(
        CallsetId(next_cid),
        subj(1, 50),
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    wal_sub
        .records
        .push(snv_rec(CHR1, p_wal, b"C", gt_het(), 60, true));
    wal_sub.ref_blocks.push(ref_block(
        CHR1,
        p_w1 - 20,
        p_w1 + 20,
        CallabilityBand::Band3HighPass,
    ));
    eng.ingest_callset(wal_sub).await.unwrap();

    assert_eq!(eng.alleles_at_pos(CHR1, p_wal).unwrap(), vec![uid_wal]);

    let hybrid_rows = eng
        .query_region_summary(CHR1, p_w1 - 10, p_w1 + 20, VariantClass::Snv)
        .unwrap();
    assert_eq!(hybrid_rows.len(), 2);
    for row in &hybrid_rows {
        assert_row_matches_locus_an(&eng, CHR1, VariantClass::Snv, row);
    }
}

#[tokio::test]
async fn region_summary_and_locus_an_parity_for_band0_and_chrx_karyotypes() {
    let dir = TempDir::new().unwrap();
    let mut contig_kinds = BTreeMap::new();
    contig_kinds.insert(CHRX, ContigPloidyKind::ChrX);
    let cfg = EngineConfig {
        contig_kinds,
        policy: QueryPolicy {
            min_ref_band: CallabilityBand::Band0Uncallable,
            min_dp: 1,
        },
        ..EngineConfig::default()
    };
    let mut eng = WarptileEngine::open_local(dir.path(), cfg.clone())
        .await
        .unwrap();

    let pos_non_par = 5_000_000_u32;
    let pos_par = 100_000_u32;

    eng.register_subject_karyotype(subj(0, 1), SexKaryotype::XX)
        .unwrap();
    eng.register_subject_karyotype(subj(0, 2), SexKaryotype::XY)
        .unwrap();
    eng.register_subject_karyotype(subj(0, 3), SexKaryotype::XY)
        .unwrap();

    // Subject 1 (XX): Band0 explicit interval at pos_non_par, Het at pos_par.
    let mut s1 = CallsetSubmission::new(
        CallsetId(1),
        subj(0, 1),
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    s1.records
        .push(snv_rec(CHRX, pos_par, b"G", gt_het(), 42, true));
    s1.ref_blocks.push(ref_block(
        CHRX,
        pos_non_par - 10,
        pos_non_par + 10,
        CallabilityBand::Band0Uncallable,
    ));
    eng.ingest_callset(s1).await.unwrap();

    // Subject 2 (XY): HomAlt at pos_non_par (clamped to haploid dosage 1!) & Band3 at pos_par.
    let mut s2 = CallsetSubmission::new(
        CallsetId(2),
        subj(0, 2),
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    s2.records
        .push(snv_rec(CHRX, pos_non_par, b"T", gt_hom(), 52, true));
    s2.ref_blocks.push(ref_block(
        CHRX,
        pos_par - 10,
        pos_par + 10,
        CallabilityBand::Band3HighPass,
    ));
    eng.ingest_callset(s2).await.unwrap();

    // Subject 3 (XY): Band0 explicit at pos_par, uncovered at pos_non_par.
    let mut s3 = CallsetSubmission::new(
        CallsetId(3),
        subj(0, 3),
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    s3.ref_blocks.push(ref_block(
        CHRX,
        pos_par - 10,
        pos_par + 10,
        CallabilityBand::Band0Uncallable,
    ));
    eng.ingest_callset(s3).await.unwrap();

    let stripes = eng.known_stripes();
    eng.compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await
        .unwrap();
    eng.flush().await.unwrap();

    let uri = StoreUri::Local(dir.path().to_path_buf());
    let ro = WarptileEngine::open_readonly_uri(&uri, cfg).await.unwrap();

    let rows = ro
        .query_region_summary(CHRX, 0, pos_non_par + 100, VariantClass::Snv)
        .unwrap();
    assert_eq!(rows.len(), 2);
    for row in &rows {
        assert_row_matches_locus_an(&ro, CHRX, VariantClass::Snv, row);
    }

    let non_par_row = rows.iter().find(|r| r.pos_0based == pos_non_par).unwrap();
    assert_eq!(non_par_row.an_non_star, 3);
    assert_eq!(non_par_row.ac, 1);
    assert_eq!(non_par_row.carrier_subjects, 1);
    assert_eq!(non_par_row.hom_alt_subjects, 0);

    // Direct parity check for SuperTileView::alleles_in_range and decode_locus_section_slice.
    let (win_par, _) = WindowId::from_linear_pos(CHRX, pos_par);
    let view = ro
        .load_super_tile_view(win_par, SubjectStripeId(0))
        .unwrap()
        .unwrap();
    let in_range = view.alleles_in_range(pos_par - 10, pos_par + 10).unwrap();
    assert_eq!(in_range.len(), 1);
    let idx = in_range[0].0;
    let slice = view.parts()[0]
        .decode_locus_section_slice(
            SubjectStripeId(0),
            ModalitySlot::SrsWgs,
            pos_par,
            CallabilityBand::Band3HighPass,
            &[idx],
        )
        .unwrap()
        .unwrap();
    let full = view
        .decode_section(SubjectStripeId(0), ModalitySlot::SrsWgs)
        .unwrap()
        .unwrap();
    assert_eq!(
        slice.ref_pass,
        full.callability
            .ref_pass_mask(pos_par, CallabilityBand::Band3HighPass)
            .unwrap()
    );
    let full_site = full.site(idx).unwrap();
    let lazy_site = slice.site(idx).unwrap();
    assert_eq!(&lazy_site.carriers, full_site.carriers());
    assert_eq!(&lazy_site.hom_alt, full_site.hom_alt());
    assert_eq!(&lazy_site.pass, full_site.pass());
}
