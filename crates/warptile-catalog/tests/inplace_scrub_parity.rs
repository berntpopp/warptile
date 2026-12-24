//! Differential parity test verifying direct in-place `.wtl` GDPR scrubbing
//! (`shred_and_scrub_subject_with_report` / `shred_and_scrub_subject`) matches the full
//! `compact_stripe` oracle 100% bit-for-bit across Rare + Common sites, Common->Rare demotion,
//! orphan allele pruning, empty-window removal, multi-modality precedence, spanning deletions `*`,
//! sub-threshold witnesses, somatic hits, `chrX` PAR/non-PAR karyotypes, and `.wtl.col` exact GQs.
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
use warptile_catalog::{
    CallsetSubmission, CompactionOptions, EngineConfig, LocusQuery, PloidyInterval, QueryPolicy,
    WarptileEngine,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, ContigPloidyKind, CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocalSubjectId,
    LocusAnchor, LogMicroVaf, ModalitySlot, PartitionKind, PhaseInfo, PloidyException,
    ReferenceBlockInterval, SexKaryotype, SpanningDeletionInterval, SubjectStripeId,
    SubthresholdWitness, VariantClass, WindowId,
};

const CHR1: ContigId = ContigId(1);
const CHRX: ContigId = ContigId(23);

fn gt_het() -> GenotypeCall {
    GenotypeCall::diploid(Some(0), Some(1), false)
}

fn gt_hom() -> GenotypeCall {
    GenotypeCall::diploid(Some(1), Some(1), false)
}

fn subj(local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(local))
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
        CoordSystemDigest::from_descriptor("GRCh38-scrub-parity"),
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
    somatic: Option<LogMicroVaf>,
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
        partition: if somatic.is_some() {
            PartitionKind::SomaticDisjoint
        } else {
            PartitionKind::GermlineDiploid
        },
        gt,
        phase: PhaseInfo::default(),
        filter: if pass {
            vec!["PASS".to_owned()]
        } else {
            vec!["LowQual".to_owned()]
        },
        gq,
        dp: 35,
        alt_depth: Some(15),
        somatic_vaf: somatic,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: Some(95.0),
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

struct FixtureLoci {
    pos_common_stay: u32,
    pos_common_demote: u32,
    pos_rare_shared: u32,
    pos_orphan: u32,
    pos_witness: u32,
    pos_solo_win: u32,
    pos_chrx_par: u32,
    pos_chrx_nonpar: u32,
    uid_common_stay: AlleleUid,
    uid_common_demote: AlleleUid,
    uid_rare_shared: AlleleUid,
    uid_orphan: AlleleUid,
    uid_witness: AlleleUid,
    uid_solo_win: AlleleUid,
    uid_chrx_par: AlleleUid,
    uid_chrx_nonpar: AlleleUid,
}

fn fixture_loci() -> FixtureLoci {
    let pos_common_stay = 1_000;
    let pos_common_demote = 1_200;
    let pos_rare_shared = 1_500;
    let pos_orphan = 1_800;
    let pos_witness = 2_000;
    let pos_solo_win = 131_500; // window 2, exclusively carried by shredded subject
    let pos_chrx_par = 100_000;
    let pos_chrx_nonpar = 5_000_000;
    FixtureLoci {
        pos_common_stay,
        pos_common_demote,
        pos_rare_shared,
        pos_orphan,
        pos_witness,
        pos_solo_win,
        pos_chrx_par,
        pos_chrx_nonpar,
        uid_common_stay: snv_uid(CHR1, pos_common_stay, b"C"),
        uid_common_demote: snv_uid(CHR1, pos_common_demote, b"G"),
        uid_rare_shared: snv_uid(CHR1, pos_rare_shared, b"T"),
        uid_orphan: snv_uid(CHR1, pos_orphan, b"G"),
        uid_witness: snv_uid(CHR1, pos_witness, b"C"),
        uid_solo_win: snv_uid(CHR1, pos_solo_win, b"T"),
        uid_chrx_par: snv_uid(CHRX, pos_chrx_par, b"C"),
        uid_chrx_nonpar: snv_uid(CHRX, pos_chrx_nonpar, b"G"),
    }
}

fn engine_config() -> EngineConfig {
    let mut contig_kinds = BTreeMap::new();
    contig_kinds.insert(CHRX, ContigPloidyKind::ChrX);
    EngineConfig {
        contig_kinds,
        policy: QueryPolicy {
            min_ref_band: CallabilityBand::Band2Medium,
            min_dp: 1,
        },
        ..EngineConfig::default()
    }
}

async fn populate_and_compact(eng: &mut WarptileEngine, loc: &FixtureLoci, shredded_local: u16) {
    let mut next_cid = 1_u64;
    // 516 subjects: 0..515 carry pos_common_stay (515 -> 514 after scrub),
    // 0..512 carry pos_common_demote (512 -> 511 Common -> Rare demotion after scrub!).
    for local in 0..516_u16 {
        let s = subj(local);
        let karyotype = if local % 2 == 0 {
            SexKaryotype::XX
        } else {
            SexKaryotype::XY
        };
        eng.register_subject_karyotype(s, karyotype).unwrap();

        let mut sub = CallsetSubmission::new(
            CallsetId(next_cid),
            s,
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        next_cid += 1;

        if local < 515 {
            let gt = if local % 4 == 0 { gt_hom() } else { gt_het() };
            let gq = u8::try_from(41 + (local % 50)).unwrap();
            sub.records.push(snv_rec(
                CHR1,
                loc.pos_common_stay,
                b"C",
                gt,
                gq,
                local % 9 != 0,
                None,
            ));
        }
        if local < 512 {
            sub.records.push(snv_rec(
                CHR1,
                loc.pos_common_demote,
                b"G",
                gt_het(),
                53,
                true,
                None,
            ));
        }
        if local < 10 {
            sub.records.push(snv_rec(
                CHR1,
                loc.pos_rare_shared,
                b"T",
                if local == shredded_local {
                    gt_hom()
                } else {
                    gt_het()
                },
                u8::try_from(62 + local).unwrap(),
                true,
                None,
            ));
        }
        if local == shredded_local {
            sub.records.push(snv_rec(
                CHR1,
                loc.pos_orphan,
                b"G",
                gt_het(),
                77,
                true,
                None,
            ));
            sub.records.push(snv_rec(
                CHR1,
                loc.pos_solo_win,
                b"T",
                gt_hom(),
                83,
                true,
                None,
            ));
            sub.ref_blocks.push(ref_block(
                CHR1,
                loc.pos_solo_win - 50,
                loc.pos_solo_win + 50,
                CallabilityBand::Band3HighPass,
            ));
        }
        if local == shredded_local || local == 1 || local == 2 {
            sub.spanning_deletions.push(SpanningDeletionInterval {
                contig: CHR1,
                start_0based: loc.pos_rare_shared - 5,
                end_0based_excl: loc.pos_rare_shared + 15,
                is_hom: local == shredded_local,
                origin_allele: snv_uid(CHR1, loc.pos_rare_shared - 10, b"C"),
                called_ploidy: None,
            });
        }
        if local == shredded_local || local == 4 {
            sub.witnesses.push(SubthresholdWitness {
                contig: CHR1,
                pos_0based: loc.pos_witness,
                allele_uid: loc.uid_witness,
                ad_alt: 4,
                dp: 40,
                vaf_bps: 1000,
            });
        }
        if local < 12 {
            sub.records.push(snv_rec(
                CHRX,
                loc.pos_chrx_par,
                b"C",
                gt_het(),
                47,
                true,
                None,
            ));
            sub.records.push(snv_rec(
                CHRX,
                loc.pos_chrx_nonpar,
                b"G",
                gt_hom(),
                58,
                true,
                None,
            ));
            sub.ref_blocks.push(ref_block(
                CHRX,
                loc.pos_chrx_par - 50,
                loc.pos_chrx_par + 50,
                CallabilityBand::Band3HighPass,
            ));
            sub.ref_blocks.push(ref_block(
                CHRX,
                loc.pos_chrx_nonpar - 50,
                loc.pos_chrx_nonpar + 50,
                CallabilityBand::Band3HighPass,
            ));
        }
        if local == shredded_local || local == 3 {
            sub.ploidy_exceptions.push(PloidyInterval {
                contig: CHR1,
                start_0based: loc.pos_rare_shared,
                end_0based_excl: loc.pos_rare_shared + 10,
                exception: PloidyException::Haploid,
            });
        }
        sub.ref_blocks.push(ref_block(
            CHR1,
            loc.pos_common_stay - 50,
            loc.pos_witness + 50,
            CallabilityBand::Band3HighPass,
        ));
        eng.ingest_callset(sub).await.unwrap();
    }

    // Second higher-precedence modality (HiFiWgs) overlapping subjects 0..6 including shredded_local.
    for local in 0..6_u16 {
        let mut hifi = CallsetSubmission::new(
            CallsetId(next_cid),
            subj(local),
            ModalitySlot::HiFiWgs,
            PartitionKind::GermlineDiploid,
        );
        next_cid += 1;
        hifi.records.push(snv_rec(
            CHR1,
            loc.pos_rare_shared,
            b"T",
            gt_het(),
            89,
            true,
            None,
        ));
        hifi.ref_blocks.push(ref_block(
            CHR1,
            loc.pos_common_stay - 50,
            loc.pos_witness + 50,
            CallabilityBand::Band3HighPass,
        ));
        eng.ingest_callset(hifi).await.unwrap();
    }

    // Somatic partition calls for both shredded_local and surviving subject 7.
    for local in [shredded_local, 7_u16] {
        let mut som = CallsetSubmission::new(
            CallsetId(next_cid),
            subj(local),
            ModalitySlot::SrsWgs,
            PartitionKind::SomaticDisjoint,
        );
        next_cid += 1;
        som.records.push(snv_rec(
            CHR1,
            loc.pos_rare_shared,
            b"T",
            gt_het(),
            65,
            true,
            Some(LogMicroVaf(120)),
        ));
        eng.ingest_callset(som).await.unwrap();
    }

    let stripes = eng.known_stripes();
    eng.compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await
        .unwrap();
    eng.flush().await.unwrap();
}

fn assert_engines_match(
    inplace: &WarptileEngine,
    oracle: &WarptileEngine,
    loc: &FixtureLoci,
    shredded: GlobalSubjectId,
) {
    assert_eq!(
        inplace.stripe_vector(SubjectStripeId(0)),
        oracle.stripe_vector(SubjectStripeId(0))
    );
    assert_eq!(
        inplace
            .partitions()
            .compacted_windows_of_stripe(SubjectStripeId(0)),
        oracle
            .partitions()
            .compacted_windows_of_stripe(SubjectStripeId(0))
    );
    // Solo window exclusively belonging to shredded subject must be dropped!
    let (solo_win, _) = WindowId::from_linear_pos(CHR1, loc.pos_solo_win);
    assert!(
        inplace
            .partitions()
            .tile_stripe_ref(solo_win, SubjectStripeId(0))
            .is_none()
    );

    let queries = [
        (CHR1, loc.pos_common_stay, loc.uid_common_stay),
        (CHR1, loc.pos_common_demote, loc.uid_common_demote),
        (CHR1, loc.pos_rare_shared, loc.uid_rare_shared),
        (CHR1, loc.pos_orphan, loc.uid_orphan),
        (CHR1, loc.pos_solo_win, loc.uid_solo_win),
        (CHRX, loc.pos_chrx_par, loc.uid_chrx_par),
        (CHRX, loc.pos_chrx_nonpar, loc.uid_chrx_nonpar),
    ];
    for (contig, pos, uid) in queries {
        let q = LocusQuery::at(contig, pos, VariantClass::Snv).with_allele(uid);
        let a_an = inplace.query_locus_an(&q).unwrap();
        let b_an = oracle.query_locus_an(&q).unwrap();
        assert_eq!(a_an, b_an, "query_locus_an mismatch at {contig:?}:{pos}");

        let a_car = inplace.query_carriers(&q).unwrap();
        let b_car = oracle.query_carriers(&q).unwrap();
        assert_eq!(a_car, b_car, "query_carriers mismatch at {contig:?}:{pos}");
        assert!(
            a_car.iter().all(|c| c.subject != shredded),
            "shredded subject survived in carriers at {contig:?}:{pos}"
        );
    }

    // Witnesses must match identically and exclude the shredded subject.
    let w_a = inplace
        .query_subthreshold_witnesses(CHR1, loc.pos_witness, Some(loc.uid_witness))
        .unwrap();
    let w_b = oracle
        .query_subthreshold_witnesses(CHR1, loc.pos_witness, Some(loc.uid_witness))
        .unwrap();
    assert_eq!(w_a, w_b);
    assert_eq!(w_a.len(), 1);
    assert_eq!(w_a[0].subject, subj(4));

    // Region summaries must match across both contigs.
    assert_eq!(
        inplace
            .query_region_summary(CHR1, 0, 200_000, VariantClass::Snv)
            .unwrap(),
        oracle
            .query_region_summary(CHR1, 0, 200_000, VariantClass::Snv)
            .unwrap()
    );
    assert_eq!(
        inplace
            .query_region_summary(CHRX, 0, 6_000_000, VariantClass::Snv)
            .unwrap(),
        oracle
            .query_region_summary(CHRX, 0, 6_000_000, VariantClass::Snv)
            .unwrap()
    );
}

#[tokio::test]
async fn inplace_wtl_scrub_matches_full_compact_stripe_oracle_bit_for_bit() {
    let loc = fixture_loci();
    let shredded_local = 5_u16;
    let shredded = subj(shredded_local);

    let dir_inplace = TempDir::new().unwrap();
    let dir_oracle = TempDir::new().unwrap();
    let cfg = engine_config();

    let mut eng_inplace = WarptileEngine::open_local(dir_inplace.path(), cfg.clone())
        .await
        .unwrap();
    let mut eng_oracle = WarptileEngine::open_local(dir_oracle.path(), cfg.clone())
        .await
        .unwrap();

    populate_and_compact(&mut eng_inplace, &loc, shredded_local).await;
    populate_and_compact(&mut eng_oracle, &loc, shredded_local).await;

    // Engine A: direct in-place `.wtl` GDPR scrub fast path (WAL is clean after compaction).
    let (newly, pruned) = eng_inplace
        .shred_and_scrub_subject_with_report(shredded)
        .await
        .unwrap();
    assert!(newly);
    assert!(
        pruned.contains(&loc.uid_orphan),
        "orphan allele must be reported in pruned_alleles"
    );
    assert!(
        pruned.contains(&loc.uid_solo_win),
        "solo-window allele must be reported in pruned_alleles"
    );
    assert!(!pruned.contains(&loc.uid_common_stay));
    assert!(!pruned.contains(&loc.uid_rare_shared));

    // Engine B: full `compact_stripe` oracle.
    let newly_b = eng_oracle.shred_subject(shredded).unwrap();
    assert!(newly_b);
    eng_oracle
        .compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
        .await
        .unwrap();
    let _ = eng_oracle.gc_unreferenced_objects().await.unwrap();

    // Verify 100% parity in memory immediately after scrub.
    assert_engines_match(&eng_inplace, &eng_oracle, &loc, shredded);

    // Reopen both engines cold from disk and verify 100% persisted parity!
    let ro_inplace = WarptileEngine::open_local(dir_inplace.path(), cfg.clone())
        .await
        .unwrap();
    let ro_oracle = WarptileEngine::open_local(dir_oracle.path(), cfg)
        .await
        .unwrap();
    assert_engines_match(&ro_inplace, &ro_oracle, &loc, shredded);

    // Verify Common -> Rare demotion occurred cleanly on pos_common_demote (512 -> 511).
    let (w0, _) = WindowId::from_linear_pos(CHR1, loc.pos_common_demote);
    let plane = ro_inplace
        .allele_plane(w0, SubjectStripeId(0), &loc.uid_common_demote)
        .unwrap();
    assert_eq!(plane.k_stripe, 511);
    assert_eq!(plane.plane, warptile_catalog::AllelePlane::Rare);
}
