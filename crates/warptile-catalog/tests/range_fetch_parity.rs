//! Differential parity and byte-transfer test for coalesced `GetRange` partial `.wtl` reads.
//!
//! Builds a realistic `> 128 KiB` `.wtl` Super-Tile (`FLAG_SECTION_SUBTOC` set), opens a cold
//! `WarptileEngine`, queries Rare and Common loci, verifies 100% exact equality against a full-tile
//! `SuperTileView` / full-tile `WarptileEngine` oracle, and asserts that partial range fetching
//! transfers strictly less than half the tile byte length (`range_bytes_fetched < byte_len / 2`)
//! with `cold_tile_fetches() == 0`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::too_many_lines
)]

use tempfile::TempDir;
use warptile_catalog::{
    CallsetSubmission, EngineConfig, LocusQuery, PloidyInterval, QueryPolicy, StoreUri,
    WarptileEngine,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocalSubjectId, LocusAnchor,
    ModalitySlot, PartitionKind, PhaseInfo, PloidyException, PrecedenceOrder,
    ReferenceBlockInterval, SpanningDeletionInterval, SubjectStripeId, VariantClass, WindowId,
};
use warptile_stripe::{
    CascadeConfig, KaryotypeMasks, LocusQuery as StripeLocusQuery, StripeBitset,
};

const CHR1: ContigId = ContigId(1);

fn gt_het() -> GenotypeCall {
    GenotypeCall::diploid(Some(0), Some(1), false)
}

fn gt_hom() -> GenotypeCall {
    GenotypeCall::diploid(Some(1), Some(1), false)
}

fn subj(local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(local))
}

fn snv_uid(pos: u32, alt: &[u8]) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig: CHR1,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: alt.to_vec(),
    };
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-range-fetch"),
        &anchor,
        &payload,
    )
}

fn snv_rec(pos: u32, alt: &[u8], gt: GenotypeCall, pass: bool) -> CapsuleVariantRecord {
    let anchor = LocusAnchor::Linear {
        contig: CHR1,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: alt.to_vec(),
    };
    CapsuleVariantRecord {
        allele_uid: snv_uid(pos, alt),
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
        // Multiple of 5 so rare sites need zero aux data while common sites still have
        // aux_needed_for_an == Some(false).
        gq: 45,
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

fn ref_block(start: u32, end: u32, band: CallabilityBand) -> ReferenceBlockInterval {
    ReferenceBlockInterval {
        contig: CHR1,
        start_0based: start,
        end_0based_excl: end,
        band,
        min_dp: 20,
        min_gq: 30,
        attrs: warptile_core::RefBlockAttrs::default(),
    }
}

#[tokio::test]
async fn partial_get_range_matches_full_tile_oracle_and_saves_bandwidth() {
    let dir = TempDir::new().unwrap();
    let cfg = EngineConfig {
        policy: QueryPolicy {
            min_ref_band: CallabilityBand::Band2Medium,
            min_dp: 1,
        },
        durable_wal: false,
        ..EngineConfig::default()
    };
    let mut eng = WarptileEngine::open_local(dir.path(), cfg.clone())
        .await
        .unwrap();

    // Build a realistic > 180 KiB compressed (`WBS3` + `FLAG_BLOCK_ZSTD` `WZB`) `.wtl` tile in
    // window 0 (positions 0..65_536):
    // - 1,200 subjects so Common sites cross >= 512 carriers and WBS3 callability has realistic density,
    // - 500 distinct Rare sites spread across all 16 4-kb sub-blocks (compact ~29 KiB allele prefix),
    // - 64 Common sites with varied carrier patterns across multiple WCMP blocks,
    // - varied per-subject callability transitions across the 16 4-kb BSI sub-blocks,
    // - spanning deletions `*`, ploidy exceptions, and a second modality (HiFiWgs).
    let n_subjects = 1_200_u16;
    let n_rare_sites = 500_u32;
    let n_common_sites = 64_u32;
    let rare_pos = |i: u32| 100 + i * 124; // 100 .. 61_976 across all 16 sub-blocks
    let common_pos = |j: u32| 505 + j * 900; // 505 .. 57_205

    let mut next_cid = 1_u64;
    let mut submissions = Vec::with_capacity(usize::from(n_subjects) + 8);
    for local in 0..n_subjects {
        let mut sub = CallsetSubmission::new(
            CallsetId(next_cid),
            subj(local),
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        next_cid += 1;

        // Deterministic splitmix-style rare site selection: 140 rare sites/subject (~330 carriers/site)
        // plus explicit carriers at rare_pos(450) so that site is always non-trivial.
        let mut used = std::collections::BTreeSet::new();
        if local % 19 == 0 {
            used.insert(450_u32);
        }
        let mut state =
            u64::from(local).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0xA076_1D64_78BD_642F;
        for _ in 0..140_u32 {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            let site_i = ((state >> 20) as u32) % n_rare_sites;
            used.insert(site_i);
        }
        for site_i in used {
            let pos = rare_pos(site_i);
            let gt = if (u32::from(local) + site_i).is_multiple_of(7) {
                gt_hom()
            } else {
                gt_het()
            };
            sub.records
                .push(snv_rec(pos, b"C", gt, !u32::from(local).is_multiple_of(11)));
        }

        // Common sites: ~1,150 carriers each with per-site variation so LD diff lists are realistic.
        for j in 0..n_common_sites {
            let mix = u32::from(local)
                .wrapping_mul(37)
                .wrapping_add(j.wrapping_mul(17));
            if !mix.is_multiple_of(29) {
                let pos = common_pos(j);
                let gt = if (u32::from(local) + j * 3).is_multiple_of(5) {
                    gt_hom()
                } else {
                    gt_het()
                };
                sub.records
                    .push(snv_rec(pos, b"G", gt, !u32::from(local).is_multiple_of(13)));
            }
        }

        // Per-subject 4 kb sub-block callability transitions across the 64 kb window.
        for sb in 0..16_u32 {
            let sb_start = sb * 4096;
            let h = u32::from(local)
                .wrapping_mul(2_654_435_761)
                .wrapping_add(sb.wrapping_mul(224_682_251));
            let mid = sb_start + 256 + (h % 3500);
            let sb_end = sb_start + 4096;
            let band_a = match h % 3 {
                0 => CallabilityBand::Band1Low,
                1 => CallabilityBand::Band2Medium,
                _ => CallabilityBand::Band3HighPass,
            };
            let band_b = match (h >> 8) % 3 {
                0 => CallabilityBand::Band1Low,
                1 => CallabilityBand::Band2Medium,
                _ => CallabilityBand::Band3HighPass,
            };
            sub.ref_blocks.push(ref_block(sb_start, mid, band_a));
            sub.ref_blocks.push(ref_block(mid, sb_end, band_b));
        }

        if local < 6 {
            sub.spanning_deletions.push(SpanningDeletionInterval {
                contig: CHR1,
                start_0based: rare_pos(450) - 5,
                end_0based_excl: rare_pos(450) + 15,
                is_hom: local == 0,
                origin_allele: snv_uid(rare_pos(450) - 10, b"T"),
                called_ploidy: None,
            });
        }
        if local == 3 {
            sub.ploidy_exceptions.push(PloidyInterval {
                contig: CHR1,
                start_0based: rare_pos(450) - 10,
                end_0based_excl: rare_pos(450) + 20,
                exception: PloidyException::Haploid,
            });
        }
        submissions.push(sub);
    }

    // Add a second higher-precedence modality (HiFiWgs) for subjects 0..8.
    for local in 0..8_u16 {
        let mut hifi = CallsetSubmission::new(
            CallsetId(next_cid),
            subj(local),
            ModalitySlot::HiFiWgs,
            PartitionKind::GermlineDiploid,
        );
        next_cid += 1;
        hifi.records
            .push(snv_rec(common_pos(2), b"G", gt_hom(), true));
        hifi.records
            .push(snv_rec(rare_pos(450), b"C", gt_het(), true));
        hifi.ref_blocks
            .push(ref_block(0, 65_536, CallabilityBand::Band3HighPass));
        submissions.push(hifi);
    }

    let _ = eng
        .ingest_bulk_and_compact(submissions, warptile_core::SexKaryotype::Unknown)
        .await
        .unwrap();

    let win = WindowId {
        contig: CHR1,
        window_idx: 0,
    };
    let sref = eng
        .partitions()
        .tile_stripe_ref(win, SubjectStripeId(0))
        .unwrap()
        .clone();
    assert!(
        sref.byte_len > 128 * 1024,
        "expected > 128 KiB realistic .wtl tile, got {} bytes",
        sref.byte_len
    );
    assert!(!sref.needs_aux_for_an());

    // Open TWO cold read-only engines:
    // - `ro_partial`: queries loci via coalesced GetRange partial fetch!
    // - `ro_full`: pre-loads the full `.wtl` SuperTileView as ground-truth oracle!
    let uri = StoreUri::Local(dir.path().to_path_buf());
    let ro_partial = WarptileEngine::open_readonly_uri(&uri, cfg.clone())
        .await
        .unwrap();
    let ro_full = WarptileEngine::open_readonly_uri(&uri, cfg).await.unwrap();
    let full_view = ro_full
        .load_super_tile_view(win, SubjectStripeId(0))
        .unwrap()
        .unwrap();
    assert!(full_view.parts()[0].header().flags & warptile_stripe::FLAG_SECTION_SUBTOC != 0);
    assert_eq!(ro_partial.cold_tile_fetches(), 0);
    assert_eq!(ro_partial.range_fetch_stats(), (0, 0));

    // Query a Rare site (with spanning `*`, ploidy exception, and multi-modality) + a Common site!
    let test_loci = [
        (rare_pos(450), snv_uid(rare_pos(450), b"C")),
        (common_pos(2), snv_uid(common_pos(2), b"G")),
    ];

    for (pos, uid) in test_loci {
        let resolved = ro_partial.alleles_at_pos(CHR1, pos).unwrap();
        assert!(
            resolved.contains(&uid),
            "alleles_at_pos partial prefix lookup missed expected uid at pos {pos}"
        );
        let q = LocusQuery::at(CHR1, pos, VariantClass::Snv).with_allele(uid);
        let got_partial = ro_partial.query_locus_an(&q).unwrap();
        let got_full = ro_full.query_locus_an(&q).unwrap();
        assert_eq!(
            got_partial, got_full,
            "query_locus_an partial vs full mismatch at pos {pos}"
        );
    }

    // Verify zero full-tile GETs and strictly < 50% of tile bytes transferred via GetRange!
    assert_eq!(
        ro_partial.cold_tile_fetches(),
        0,
        "partial fetch path must NOT download the full .wtl tile"
    );
    let (range_reqs, range_bytes) = ro_partial.range_fetch_stats();
    println!(
        "range_fetch_parity (WBS3+WZB): tile_bytes={}, range_reqs={}, range_bytes_fetched={} ({:.1}% of tile)",
        sref.byte_len,
        range_reqs,
        range_bytes,
        100.0 * f64::from(u32::try_from(range_bytes).unwrap())
            / f64::from(u32::try_from(sref.byte_len).unwrap()),
    );
    assert!(range_reqs > 0, "expected coalesced GetRange calls");
    assert!(
        range_bytes < sref.byte_len / 2,
        "expected range_bytes ({range_bytes}) < byte_len/2 ({}) for tile of {} bytes",
        sref.byte_len / 2,
        sref.byte_len
    );

    // Also test direct LruSuperTileCache::query_locus_counts_partial & query_locus_partial
    // on independent fresh cold engines against SuperTileView::query_locus_counts & query_locus_an!
    let ro_direct_counts = WarptileEngine::open_readonly_uri(&uri, EngineConfig::default())
        .await
        .unwrap();
    let ro_direct_full = WarptileEngine::open_readonly_uri(&uri, EngineConfig::default())
        .await
        .unwrap();
    for (pos, uid) in [
        (rare_pos(450), snv_uid(rare_pos(450), b"C")),
        (common_pos(2), snv_uid(common_pos(2), b"G")),
    ] {
        let stripe_q = StripeLocusQuery {
            stripe: SubjectStripeId(0),
            allele_uid: uid,
            min_band: CallabilityBand::Band2Medium,
            active_mask: None,
        };
        let cascade_cfg = CascadeConfig {
            cohort_mask: StripeBitset::full(),
            precedence: PrecedenceOrder::default_for_class(VariantClass::Snv),
            contig_ploidy_kind: warptile_core::ContigPloidyKind::Autosome,
            pos_0based: pos,
            par: warptile_core::ParIntervals::grch38(),
            karyotypes: KaryotypeMasks::default(),
        };
        let expected_counts = full_view
            .query_locus_counts(&stripe_q, &cascade_cfg)
            .unwrap();
        let expected_an = full_view.query_locus_an(&stripe_q, &cascade_cfg).unwrap();

        let partial_counts = ro_direct_counts
            .tile_cache()
            .query_locus_counts_partial(&sref, &stripe_q, &cascade_cfg)
            .unwrap();
        let (partial_counts2, partial_an) = ro_direct_full
            .tile_cache()
            .query_locus_partial(&sref, &stripe_q, &cascade_cfg)
            .unwrap();

        assert_eq!(partial_counts, expected_counts);
        assert_eq!(partial_counts2, expected_counts);
        assert_eq!(partial_an, expected_an);
    }
    for (label, engine) in [
        ("query_locus_counts_partial", &ro_direct_counts),
        ("query_locus_partial", &ro_direct_full),
    ] {
        assert_eq!(engine.cold_tile_fetches(), 0, "{label}: no full-tile GET");
        let (reqs, bytes) = engine.range_fetch_stats();
        assert!(reqs > 0, "{label}: expected range requests");
        assert!(
            bytes < sref.byte_len / 2,
            "{label}: partial bytes ({bytes}) should be < byte_len/2 ({})",
            sref.byte_len / 2
        );
    }
}
