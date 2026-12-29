//! Integration and property tests for direct in-place `.wtl` subject scrubbing
//! ([`SuperTile::scrub_subjects`]) verified against a full from-scratch rebuild oracle.

use proptest::prelude::*;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    AlleleUid, AssayScope, CallabilityBand, ContigId, CoordSystemDigest, LocalSubjectId,
    LogHeteroplasmy, LogMicroVaf, ModalitySlot, PloidyException, PrecedenceOrder, SubjectStripeId,
    SubthresholdWitness, SuperTileId, VariantClass, WINDOW_SIZE_BP, WindowId,
};
use warptile_stripe::{
    BandInterval, BoundaryIndex, BoundarySurrogate, CallabilityPlane, CascadeConfig,
    HeteroplasmyEntry, LocusQuery, ModalitySection, PlaneKind, PloidyExceptionEntry, SitePlane,
    SomaticPlane, SpanningDeletionBuilder, StarEntry, SuperTile, SuperTileBuilder, SuperTileView,
    TargetedResolution, WitnessEntry,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;
type RawSiteSpec = (AlleleUid, u32, Vec<(u32, bool, u8)>);

const WIN: WindowId = WindowId {
    contig: ContigId(1),
    window_idx: 2,
};
const WS: u32 = 2 * WINDOW_SIZE_BP;

fn uid(pos: u32, salt: u8) -> AlleleUid {
    let mut vrs = [0_u8; 24];
    vrs[..4].copy_from_slice(&pos.to_le_bytes());
    vrs[4] = salt;
    let mut skey = [0_u8; 16];
    skey[..4].copy_from_slice(&pos.to_be_bytes());
    skey[4] = salt;
    AlleleUid {
        coord_system: CoordSystemDigest([0x11; 24]),
        anchor_sort_key: skey,
        vrs_digest: vrs,
    }
}

fn build_rich_callability(
    exclude: &Bitmap,
) -> Result<CallabilityPlane, Box<dyn std::error::Error>> {
    let active_hifi = Bitmap::from_range(0..700).andnot(exclude);
    let mut intervals = Vec::new();
    for s in active_hifi.iter() {
        let local = LocalSubjectId(u16::try_from(s).unwrap_or(0));
        intervals.push(BandInterval {
            local,
            start_0based: WS,
            end_0based_excl: WS + 4_096,
            band: if s < 650 {
                CallabilityBand::Band3HighPass
            } else {
                CallabilityBand::Band1Low
            },
        });
        if s < 50 {
            intervals.push(BandInterval {
                local,
                start_0based: WS + 4_096,
                end_0based_excl: WS + 8_192,
                band: CallabilityBand::Band3HighPass,
            });
        }
        if s == 7 || s == 8 {
            intervals.push(BandInterval {
                local,
                start_0based: WS + 8_200,
                end_0based_excl: WS + 8_500,
                band: CallabilityBand::Band2Medium,
            });
        } else if s < 300 {
            intervals.push(BandInterval {
                local,
                start_0based: WS + 8_192,
                end_0based_excl: WS + 16_384,
                band: CallabilityBand::Band3HighPass,
            });
        }
    }
    Ok(CallabilityPlane::build(WIN, &active_hifi, &intervals)?)
}

fn populate_rich_sites(
    b: &mut SuperTileBuilder,
    section: &mut ModalitySection,
    exclude: &Bitmap,
) -> Result<AlleleUid, Box<dyn std::error::Error>> {
    let a0_uid = uid(WS + 100, 0);
    let a1_uid = uid(WS + 4_500, 1);
    let a2_uid = uid(WS + 8_300, 2);
    let a3_uid = uid(WS + 12_500, 3);

    let a0_carriers = Bitmap::from_range(0..600).andnot(exclude);
    let a1_carriers = Bitmap::from_range(0..515).andnot(exclude);
    let a2_raw = [5_u32, 10, 20, 30, 40];
    let a2_gqs = [2_u8, 5, 9, 12, 15];
    let mut a2_carriers = Bitmap::new();
    let mut a2_gq_kept = Vec::new();
    for (&s, &gq) in a2_raw.iter().zip(a2_gqs.iter()) {
        if !exclude.contains(s) {
            a2_carriers.add(s);
            a2_gq_kept.push(gq);
        }
    }
    let a3_carriers = Bitmap::of(&[7, 8]).andnot(exclude);

    let a0_hom = Bitmap::of(&[0, 1, 7, 20]).andnot(exclude);
    let a0_phased = Bitmap::of(&[0, 7, 10, 20]).andnot(exclude);
    if !a0_carriers.is_empty() {
        let idx = b.add_allele(a0_uid, WS + 100)?;
        section.sites.push(SitePlane::new(
            idx,
            a0_carriers.clone(),
            a0_hom,
            a0_phased,
            a0_carriers,
            Vec::new(),
        )?);
    }
    if !a1_carriers.is_empty() {
        let idx = b.add_allele(a1_uid, WS + 4_500)?;
        let hom = Bitmap::of(&[2, 7, 500]).andnot(exclude);
        section.sites.push(SitePlane::new(
            idx,
            a1_carriers.clone(),
            hom,
            Bitmap::new(),
            a1_carriers,
            Vec::new(),
        )?);
    }
    if !a2_carriers.is_empty() {
        let idx = b.add_allele(a2_uid, WS + 8_300)?;
        let hom = Bitmap::of(&[10, 30]).andnot(exclude);
        let pass = a2_carriers.clone();
        section.sites.push(SitePlane::new(
            idx,
            a2_carriers,
            hom,
            Bitmap::new(),
            pass,
            a2_gq_kept,
        )?);
        for &(local_u16, frac) in &[(10_u16, 0.25_f64), (20_u16, 0.5_f64)] {
            if !exclude.contains(u32::from(local_u16)) {
                section.heteroplasmy.push(HeteroplasmyEntry {
                    allele_idx: idx,
                    local: LocalSubjectId(local_u16),
                    level: LogHeteroplasmy::from_fraction(frac),
                });
            }
        }
    }
    if !a3_carriers.is_empty() {
        let idx = b.add_allele(a3_uid, WS + 12_500)?;
        section.sites.push(SitePlane::new(
            idx,
            a3_carriers.clone(),
            Bitmap::new(),
            Bitmap::new(),
            a3_carriers,
            vec![10; 2],
        )?);
    }
    Ok(a0_uid)
}

fn build_rich_tile(exclude: &Bitmap) -> Result<SuperTile, Box<dyn std::error::Error>> {
    let stripe = SubjectStripeId(0);
    let mut b = SuperTileBuilder::new(SuperTileId {
        window: WIN,
        stripe_group: 0,
    });
    let cal = build_rich_callability(exclude)?;
    let mut sdp_b = SpanningDeletionBuilder::new(WIN);
    for (s, start, end, hom) in [
        (7_u16, 50_u32, 5_000_u32, true),
        (20_u16, 50_u32, 9_000_u32, false),
        (40_u16, 4_200_u32, 9_000_u32, true),
    ] {
        if !exclude.contains(u32::from(s)) {
            sdp_b.add_offsets(LocalSubjectId(s), start, end, hom)?;
        }
    }

    let mut section = ModalitySection::new(stripe, ModalitySlot::HiFiWgs, cal)
        .with_spanning_deletions(sdp_b.build()?);
    section.site_qc_fail = Bitmap::of(&[777, 1_234]);
    let a0_uid = populate_rich_sites(&mut b, &mut section, exclude)?;

    let star_het = Bitmap::of(&[7, 25]).andnot(exclude);
    let star_hom = Bitmap::of(&[8]).andnot(exclude);
    if !star_het.is_empty() || !star_hom.is_empty() {
        section.stars.push(StarEntry {
            pos_0based: WS + 100,
            star_het,
            star_hom,
        });
    }
    for (local_u16, exc) in [
        (7_u16, PloidyException::Haploid),
        (25_u16, PloidyException::ZeroCopy),
    ] {
        if !exclude.contains(u32::from(local_u16)) {
            section.ploidy.push(PloidyExceptionEntry {
                local: LocalSubjectId(local_u16),
                start_0based: WS,
                end_0based_excl: WS + 20_000,
                exception: exc,
            });
        }
    }
    let targ = Bitmap::of(&[7, 8, 25]).andnot(exclude);
    if !targ.is_empty() {
        section.targeted.push(TargetedResolution {
            pos_0based: WS + 100,
            resolved: targ,
        });
    }
    for &local_u16 in &[7_u16, 25_u16] {
        if !exclude.contains(u32::from(local_u16)) {
            section.witnesses.push(WitnessEntry {
                local: LocalSubjectId(local_u16),
                witness: SubthresholdWitness {
                    allele_uid: a0_uid,
                    contig: WIN.contig,
                    pos_0based: WS + 100,
                    ad_alt: 4,
                    dp: 40,
                    vaf_bps: 1_000,
                },
            });
        }
    }

    b.add_section(section, &AssayScope::FullGenome)?;

    let som_entries: Vec<(LocalSubjectId, LogMicroVaf)> = [(7_u16, 150_u8), (30_u16, 200_u8)]
        .into_iter()
        .filter(|&(s, _)| !exclude.contains(u32::from(s)))
        .map(|(s, v)| (LocalSubjectId(s), LogMicroVaf(v)))
        .collect();
    if !som_entries.is_empty()
        && let Ok(a0_idx) = b.add_allele(a0_uid, WS + 100)
    {
        b.add_somatic(SomaticPlane::new(
            stripe,
            ModalitySlot::HiFiWgs,
            a0_idx,
            som_entries,
        )?)?;
    }

    Ok(b.build()?)
}

#[test]
fn scrub_subjects_matches_full_rebuild_across_all_planes() -> TestResult {
    let mut tile = build_rich_tile(&Bitmap::new())?;
    let shredded = Bitmap::of(&[1, 3, 5, 7, 8, 9, 10, 11, 12, 13, 999]);
    let expected = build_rich_tile(&shredded)?;

    let report = tile.scrub_subjects(&shredded)?;
    assert_eq!(report.pruned_alleles, vec![uid(WS + 12_500, 3)]);
    assert_eq!(report.remaining_alleles, 3);
    assert_eq!(report.scrubbed_subjects, 10);

    // Check Common -> Rare demotion of a1 and preserved rank-aligned GQ bins on a2.
    let hifi = tile
        .section(SubjectStripeId(0), ModalitySlot::HiFiWgs)
        .ok_or("missing HiFi section")?;
    assert_eq!(hifi.site_qc_fail, Bitmap::of(&[777, 1_234]));
    let a1_idx = tile.allele_index(&uid(WS + 4_500, 1)).ok_or("missing a1")?;
    assert_eq!(
        hifi.site(a1_idx).map(SitePlane::kind),
        Some(PlaneKind::Rare)
    );
    let a2_idx = tile.allele_index(&uid(WS + 8_300, 2)).ok_or("missing a2")?;
    assert_eq!(
        hifi.site(a2_idx).map(SitePlane::gq_bins),
        Some([9_u8, 12, 15].as_slice())
    );

    // Wire round-trip + SuperTileView::open + exact cascade parity vs fresh rebuild!
    let scrubbed_wire = tile.encode_wire()?;
    let decoded = SuperTile::decode_wire(&scrubbed_wire)?;
    assert_eq!(decoded, expected);

    let view_scrubbed = SuperTileView::open(scrubbed_wire.as_slice())?;
    let expected_wire = expected.encode_wire()?;
    let view_expected = SuperTileView::open(expected_wire.as_slice())?;

    for (allele_uid, pos) in [
        (uid(WS + 100, 0), WS + 100),
        (uid(WS + 4_500, 1), WS + 4_500),
        (uid(WS + 8_300, 2), WS + 8_300),
    ] {
        for min_band in [
            CallabilityBand::Band0Uncallable,
            CallabilityBand::Band1Low,
            CallabilityBand::Band2Medium,
            CallabilityBand::Band3HighPass,
        ] {
            let cfg = CascadeConfig::autosomal(
                PrecedenceOrder::default_for_class(VariantClass::Snv),
                pos,
            );
            let q = LocusQuery {
                stripe: SubjectStripeId(0),
                allele_uid,
                min_band,
                active_mask: None,
            };
            assert_eq!(
                view_scrubbed.query_locus_counts(&q, &cfg)?,
                view_expected.query_locus_counts(&q, &cfg)?
            );
            assert_eq!(
                view_scrubbed.query_locus_an(&q, &cfg)?,
                view_expected.query_locus_an(&q, &cfg)?
            );
        }
    }

    // Scrubbing ALL remaining subjects leaves a valid empty-active tile that round-trips cleanly.
    let all = Bitmap::from_range(0..700);
    let report2 = tile.scrub_subjects(&all)?;
    assert_eq!(report2.remaining_alleles, 0);
    assert_eq!(report2.pruned_alleles.len(), 3);
    let empty_wire = tile.encode_wire()?;
    let empty_back = SuperTile::decode_wire(&empty_wire)?;
    assert_eq!(empty_back.alleles().len(), 0);
    Ok(())
}

#[test]
fn scrub_drops_boundary_surrogates_without_a_remaining_carrier() -> TestResult {
    // Subject 1 alone carries deletion A (window offsets 0..50), subject 2 deletion B (0..90).
    // Both deletions start in the previous window.
    let mut stars = SpanningDeletionBuilder::new(WIN);
    stars.add_offsets(LocalSubjectId(1), 0, 50, false)?;
    stars.add_offsets(LocalSubjectId(2), 60, 90, false)?;
    let section = ModalitySection::new(
        SubjectStripeId(0),
        ModalitySlot::HiFiWgs,
        build_rich_callability(&Bitmap::new())?,
    )
    .with_spanning_deletions(stars.build()?);
    let surrogate = |salt, start, end| BoundarySurrogate {
        start_0based: start,
        end_0based_excl: end,
        origin_window: WindowId {
            contig: WIN.contig,
            window_idx: 1,
        },
        allele_uid: uid(start, salt),
        is_spanning_del: true,
    };
    let (a, b) = (
        surrogate(1, WS - 10, WS + 50),
        surrogate(2, WS + 59, WS + 90),
    );
    let mut builder =
        SuperTileBuilder::new(SuperTileId::from_window_and_stripe(WIN, SubjectStripeId(0)));
    builder.add_section(section, &AssayScope::FullGenome)?;
    builder.set_boundary(BoundaryIndex::build(WIN, vec![a, b])?)?;
    let mut tile = builder.build()?;

    tile.scrub_subjects(&Bitmap::of(&[1]))?;
    assert_eq!(tile.boundary().surrogates(), &[b]);
    let needle = a.allele_uid.to_bytes();
    let wire = tile.encode_wire()?;
    assert!(!wire.windows(needle.len()).any(|w| w == needle));
    Ok(())
}

/// A mitochondrial fraction called with `GT=0/0` has no site plane, only a heteroplasmy entry.
#[test]
fn scrub_keeps_heteroplasmy_of_other_subjects_without_a_site_plane() -> TestResult {
    let mut builder =
        SuperTileBuilder::new(SuperTileId::from_window_and_stripe(WIN, SubjectStripeId(0)));
    let mut section = ModalitySection::new(
        SubjectStripeId(0),
        ModalitySlot::HiFiWgs,
        build_rich_callability(&Bitmap::new())?,
    );
    let mut entries = Vec::new();
    for (salt, local) in [(1_u8, 7_u16), (2, 20)] {
        let pos = WS + u32::from(salt);
        entries.push(HeteroplasmyEntry {
            allele_idx: builder.add_allele(uid(pos, salt), pos)?,
            local: LocalSubjectId(local),
            level: LogHeteroplasmy::from_fraction(0.25),
        });
    }
    section.heteroplasmy = entries;
    builder.add_section(section, &AssayScope::FullGenome)?;
    let mut tile = builder.build()?;

    let report = tile.scrub_subjects(&Bitmap::of(&[7]))?;
    assert_eq!(report.pruned_alleles, vec![uid(WS + 1, 1)]);
    let kept = tile.allele_index(&uid(WS + 2, 2)).ok_or("allele lost")?;
    let section = tile
        .section(SubjectStripeId(0), ModalitySlot::HiFiWgs)
        .ok_or("section lost")?;
    let left: Vec<_> = section
        .heteroplasmy
        .iter()
        .map(|h| (h.local.0, h.allele_idx))
        .collect();
    assert_eq!(left, [(20, kept)]);
    Ok(())
}

proptest! {
    #[test]
    fn prop_scrub_matches_rebuild_on_bsi_and_sites(
        shred_mask in prop::collection::vec(0u32..80, 0..35),
        seed in any::<u64>(),
    ) {
        let shredded: Bitmap = shred_mask.into_iter().collect();
        let mut s = seed.wrapping_add(1);
        let mut next = || {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            s
        };

        let active_all = Bitmap::from_range(0..80);
        let mut raw_intervals = Vec::new();
        for subj in 0u16..80 {
            let start = WS + u32::try_from(next() % 12_000).unwrap_or(0);
            let len = 1 + u32::try_from(next() % 4_000).unwrap_or(1);
            let band = CallabilityBand::from_bits(u8::try_from(next() % 4).unwrap_or(0));
            raw_intervals.push(BandInterval {
                local: LocalSubjectId(subj),
                start_0based: start,
                end_0based_excl: (start + len).min(WS + WINDOW_SIZE_BP),
                band,
            });
        }
        let mut raw_sites: Vec<RawSiteSpec> = Vec::new();
        for a in 0u8..5 {
            let pos = WS + u32::from(a) * 2_000 + 10;
            let mut calls = Vec::new();
            for subj in 0u32..80 {
                if next() % 6 == 0 {
                    calls.push((subj, next() % 3 == 0, u8::try_from(next() % 16).unwrap_or(0)));
                }
            }
            raw_sites.push((uid(pos, a), pos, calls));
        }

        let build = |excl: &Bitmap| -> Result<SuperTile, warptile_core::CoreError> {
            let active = active_all.andnot(excl);
            let ivs: Vec<BandInterval> = raw_intervals
                .iter()
                .copied()
                .filter(|iv| !excl.contains(u32::from(iv.local.0)))
                .collect();
            let cal = CallabilityPlane::build(WIN, &active, &ivs)?;
            let mut b = SuperTileBuilder::new(SuperTileId {
                window: WIN,
                stripe_group: 0,
            });
            let mut sec = ModalitySection::new(SubjectStripeId(0), ModalitySlot::HiFiWgs, cal);
            for (auid, pos, calls) in &raw_sites {
                let mut carriers = Bitmap::new();
                let mut hom = Bitmap::new();
                let mut gq = Vec::new();
                for &(subj, is_hom, bin) in calls {
                    if !excl.contains(subj) {
                        carriers.add(subj);
                        if is_hom {
                            hom.add(subj);
                        }
                        gq.push(bin);
                    }
                }
                if !carriers.is_empty() {
                    let idx = b.add_allele(*auid, *pos)?;
                    sec.sites.push(SitePlane::new(
                        idx,
                        carriers.clone(),
                        hom,
                        Bitmap::new(),
                        carriers,
                        gq,
                    )?);
                }
            }
            b.add_section(sec, &AssayScope::FullGenome)?;
            b.build()
        };

        let mut tile = build(&Bitmap::new()).map_err(|e| TestCaseError::fail(e.to_string()))?;
        let rebuilt = build(&shredded).map_err(|e| TestCaseError::fail(e.to_string()))?;
        let _report = tile
            .scrub_subjects(&shredded)
            .map_err(|e| TestCaseError::fail(e.to_string()))?;

        let wire = tile
            .encode_wire()
            .map_err(|e| TestCaseError::fail(e.to_string()))?;
        let decoded = SuperTile::decode_wire(&wire)
            .map_err(|e| TestCaseError::fail(e.to_string()))?;
        prop_assert_eq!(decoded, rebuilt);
    }
}
