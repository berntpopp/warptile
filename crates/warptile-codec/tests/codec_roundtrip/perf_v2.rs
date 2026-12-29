//! Regression, compression-ratio, and scalar-oracle parity tests for Phase 2–3 codec upgrades:
//! * `[C-P0-4]` L1d-resident `FsstSymbolTable` (`compress_into` / `decompress_into`)
//! * `[C-P0-3]` Columnar multi-site `RareMiniBlock` v2 (`<= 4.5 B/carrier` singletons)
//! * `[C-P1-1]` `CommonPlaneBlock` (`LD_ANCHOR_WINDOW = 16`, 1-bit complement LD, `fail = carriers \ pass`, `2W` PBWT)
//! * `[C-P0-2]` Vectorized `LocusPloidyMasks` & `locus_an_summary_masked` vs. scalar oracle
//! * `[C-P2-1]` `AlleleSnvCodec` 24-byte `DEC_LUT` decode parity

use proptest::prelude::*;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{
    AlleleSnvCodec, CommonPlaneBlock, CommonSitePosting, ComplementBsiBuilder, DecodedAllele,
    EscapeTag, FSST_ESCAPE, FsstSymbolTable, LD_ANCHOR_WINDOW, LocusPloidyMasks, Nucleotide,
    PostingEncoding, RARE_CHECKPOINT_STRIDE, RareCarrierCall, RarePlaneCodec, RareSiteEntry,
    SpanningDeletionBuilder, locus_an_summary, locus_an_summary_masked,
};
use warptile_core::{
    AssayScope, CallabilityBand, ContigId, ContigPloidyKind, LocalSubjectId, LocusAnSummary,
    ParIntervals, PloidyException, STRIPE_WIDTH, SexKaryotype, WINDOW_SIZE_BP, WindowId,
    expected_ploidy,
};

use super::Lcg;

#[test]
fn rare_miniblock_v2_singleton_bytes_per_carrier_under_4_5() {
    let mut rng = Lcg::new(0x000C_0DEC_0001);
    let site_count = 512_usize;
    let mut entries = Vec::with_capacity(site_count);
    let mut site_key = 0_u32;
    for i in 0..site_count {
        // Random genomic gaps in 1..=120 bp so keys are non-uniform.
        site_key += 1 + rng.below(120) as u32;
        let subject = LocalSubjectId(rng.below(u64::from(STRIPE_WIDTH)) as u16);
        let call = RareCarrierCall {
            subject,
            hom_alt: i == 333, // exercise non-uniform HOM_ALT bitplane too
            phased: rng.chance(4, 5),
            pass: rng.chance(49, 50),
            gq: 20 + (rng.below(8) as u8) * 10,
        };
        entries.push(RareSiteEntry::new(site_key, &[call]).unwrap());
    }

    assert_eq!(RARE_CHECKPOINT_STRIDE, 32);
    let wire = RarePlaneCodec::encode(&entries).unwrap();
    let bpc = f64::from(u32::try_from(wire.len()).unwrap())
        / f64::from(u32::try_from(site_count).unwrap());
    assert!(
        bpc <= 4.5,
        "singleton bytes/carrier {bpc:.3} exceeded 4.5 B target ({} B for {site_count} sites)",
        wire.len()
    );

    let decoded = RarePlaneCodec::decode(&wire).unwrap();
    assert_eq!(decoded, entries);
    for entry in &entries {
        assert_eq!(
            RarePlaneCodec::lookup(&wire, entry.site_key())
                .unwrap()
                .as_ref(),
            Some(entry)
        );
    }
}

#[test]
fn rare_miniblock_v2_covers_all_cardinality_tiers_and_uniform_planes() {
    let mut rng = Lcg::new(0x000C_0DEC_0002);
    let ks = [1_usize, 2, 3, 7, 15, 16, 31, 64, 250, 511];
    let mut entries = Vec::new();
    for (idx, &k) in ks.iter().enumerate() {
        let mut subjects: Vec<u16> = Vec::with_capacity(k);
        while subjects.len() < k {
            let cand = rng.below(u64::from(STRIPE_WIDTH)) as u16;
            if !subjects.contains(&cand) {
                subjects.push(cand);
            }
        }
        let calls: Vec<RareCarrierCall> = subjects
            .into_iter()
            .map(|s| RareCarrierCall {
                subject: LocalSubjectId(s),
                hom_alt: true, // all-true bitplane mode (1)
                phased: false, // all-false bitplane mode (0)
                pass: true,    // all-true bitplane mode (1)
                gq: 60,        // constant-GQ nibble mode (1)
            })
            .collect();
        // Huge key jump on site 5 exercises varint fallback vs FoR bit-packing.
        let key = if idx >= 5 {
            1_000_000 + (idx as u32) * 17
        } else {
            (idx as u32 + 1) * 9
        };
        entries.push(RareSiteEntry::new(key, &calls).unwrap());
    }

    let wire = RarePlaneCodec::encode(&entries).unwrap();
    assert_eq!(RarePlaneCodec::decode(&wire).unwrap(), entries);
    for e in &entries {
        assert_eq!(
            RarePlaneCodec::lookup(&wire, e.site_key())
                .unwrap()
                .as_ref(),
            Some(e)
        );
    }
}

#[test]
fn fsst_compress_into_and_decompress_into_preserve_prefixes_and_rollback_on_error() {
    assert!(
        std::mem::size_of::<FsstSymbolTable>() <= 64,
        "FsstSymbolTable stack footprint must stay tiny"
    );
    let mut rng = Lcg::new(0xF557);
    let motifs: &[&[u8]] = &[b"CAGCAG", b"GATA", b"TTAGGG", b"ACACAC", b"CTCT"];
    let mut indels = Vec::with_capacity(512);
    for i in 0..512 {
        let motif = motifs[i % motifs.len()];
        let reps = 3 + (rng.below(12) as usize);
        let mut s = Vec::with_capacity(motif.len() * reps + 4);
        s.push(b"ACGT"[(rng.below(4)) as usize]);
        for _ in 0..reps {
            s.extend_from_slice(motif);
        }
        s.push(b"ACGT"[(rng.below(4)) as usize]);
        indels.push(s);
    }
    let refs: Vec<&[u8]> = indels.iter().map(Vec::as_slice).collect();
    let table = FsstSymbolTable::train(&refs);

    let mut comp_buf = b"PREFIX".to_vec();
    let mut decomp_buf = b"HEADER".to_vec();
    for orig in &indels {
        comp_buf.truncate(6);
        table.compress_into(orig, &mut comp_buf);
        assert_eq!(&comp_buf[..6], b"PREFIX");
        assert_eq!(&comp_buf[6..], table.compress(orig).as_slice());

        decomp_buf.truncate(6);
        table
            .decompress_into(&comp_buf[6..], &mut decomp_buf)
            .unwrap();
        assert_eq!(&decomp_buf[..6], b"HEADER");
        assert_eq!(&decomp_buf[6..], orig.as_slice());
    }

    // Error rollback must leave existing prefix intact.
    let small = FsstSymbolTable::from_symbols(vec![b"ACG".to_vec()]).unwrap();
    let mut out = b"KEEP".to_vec();
    assert!(small.decompress_into(&[FSST_ESCAPE], &mut out).is_err());
    assert_eq!(out, b"KEEP");
    assert!(small.decompress_into(&[42], &mut out).is_err());
    assert_eq!(out, b"KEEP");
}

#[test]
fn common_plane_ld_window_16_and_1bit_complement_ld() {
    assert_eq!(LD_ANCHOR_WINDOW, 16);
    let mut rng = Lcg::new(0x1D16);
    let universe = STRIPE_WIDTH;
    let mut block = CommonPlaneBlock::new(universe).unwrap();

    // Site 0: structured founder set (~22,000 carriers).
    let anchor: Bitmap = (0..universe).filter(|s| (s / 64) % 3 == 0).collect();
    block.sites.push(CommonSitePosting {
        site_key: 10,
        pass: anchor.clone(),
        carriers: anchor.clone(),
        hom_alt: Bitmap::new(),
        phased: anchor.clone(),
    });

    // Sites 1..=14: 14 independent random sites (non-difflist Roaring).
    for idx in 1..=14_u32 {
        let noisy: Bitmap = (0..universe).filter(|_| rng.chance(350, 1000)).collect();
        block.sites.push(CommonSitePosting {
            site_key: 10 + idx * 10,
            pass: noisy.clone(),
            carriers: noisy,
            hom_alt: Bitmap::new(),
            phased: Bitmap::new(),
        });
    }

    // Site 15 (distance 15 <= LD_ANCHOR_WINDOW = 16): 1-bit complement of Site 0 with 4 flips!
    let mut yin_yang = Bitmap::from_range(0..universe).andnot(&anchor);
    for flip in [3_u32, 1024, 33_333, 65_500] {
        if yin_yang.contains(flip) {
            yin_yang.remove(flip);
        } else {
            yin_yang.add(flip);
        }
    }
    let mut pass_with_2_fails = yin_yang.clone();
    for fail_id in yin_yang.iter().take(2) {
        pass_with_2_fails.remove(fail_id);
    }
    block.sites.push(CommonSitePosting {
        site_key: 200,
        carriers: yin_yang,
        hom_alt: Bitmap::new(),
        phased: Bitmap::new(),
        pass: pass_with_2_fails,
    });

    let enc = block.encode().unwrap();
    assert_eq!(enc.encodings[15], PostingEncoding::LdDifflist);
    let (decoded, dec_kinds) = CommonPlaneBlock::decode_with_encodings(&enc.bytes).unwrap();
    assert_eq!(decoded, block);
    assert_eq!(dec_kinds, enc.encodings);

    // Encode a block with ONLY Site 0 and Site 15 to verify complement LD + fail = carriers \ pass size.
    let pair = CommonPlaneBlock {
        universe,
        sites: vec![block.sites[0].clone(), block.sites[15].clone()],
    };
    let pair_enc = pair.encode().unwrap();
    assert_eq!(pair_enc.encodings[1], PostingEncoding::LdDifflist);
    // Site 15 has ~43,690 carriers, yet complement LD (4 diffs) + fail (2 fails) takes < 120 bytes!
    let site0_only = CommonPlaneBlock {
        universe,
        sites: vec![block.sites[0].clone()],
    }
    .encode()
    .unwrap();
    let site15_marginal = pair_enc.bytes.len() - site0_only.bytes.len();
    assert!(
        site15_marginal < 120,
        "expected < 120 B for complement-LD + 2-fail site of 43k carriers, got {site15_marginal} B"
    );
    assert_eq!(
        CommonPlaneBlock::decode_wire(&pair_enc.bytes).unwrap(),
        pair
    );
}

#[test]
fn common_plane_2w_phased_haplotype_pbwt_round_trips_diploid_founders() {
    let mut rng = Lcg::new(0x2B77);
    let universe = 4_096_u32;
    // Assign each subject two independent founder haplotypes (maternal f0, paternal f1 in 0..4).
    let mut f0 = vec![0_u8; universe as usize];
    let mut f1 = vec![0_u8; universe as usize];
    for (arr, seed_step) in [(&mut f0, 128_usize), (&mut f1, 96_usize)] {
        let mut pos = 0_usize;
        while pos < arr.len() {
            let founder = rng.below(4) as u8;
            let end = (pos + seed_step + (rng.below(128) as usize)).min(arr.len());
            for slot in &mut arr[pos..end] {
                *slot = founder;
            }
            pos = end;
        }
    }

    let masks: [u8; 8] = [
        0b0011, 0b0110, 0b1100, 0b1001, 0b0101, 0b1010, 0b0111, 0b1110,
    ];
    let mut block = CommonPlaneBlock::new(universe).unwrap();
    for site_idx in 0..16_u32 {
        let m = masks[(site_idx as usize) % masks.len()];
        let mut carriers = Bitmap::new();
        let mut hom_alt = Bitmap::new();
        for s in 0..universe {
            let a0 = ((m >> f0[s as usize]) & 1) == 1;
            let a1 = ((m >> f1[s as usize]) & 1) == 1;
            if a0 || a1 {
                carriers.add(s);
            }
            if a0 && a1 {
                hom_alt.add(s);
            }
        }
        let mut pass = carriers.clone();
        for s in carriers.iter().step_by(97) {
            pass.remove(s);
        }
        block.sites.push(CommonSitePosting {
            site_key: (site_idx + 1) * 25,
            phased: carriers.clone(),
            carriers,
            hom_alt,
            pass,
        });
    }

    let enc = block.encode().unwrap();
    assert!(enc.encodings.contains(&PostingEncoding::PbwtRle));
    let decoded = CommonPlaneBlock::decode_wire(&enc.bytes).unwrap();
    assert_eq!(decoded, block);
}

fn scalar_oracle_an(
    bsi: &warptile_codec::ComplementBsiWindow,
    spanning: Option<&warptile_codec::SpanningDeletionPlane>,
    offset: u16,
    min_band: CallabilityBand,
    active_mask: &Bitmap,
    ploidy: impl Fn(LocalSubjectId) -> u8,
) -> LocusAnSummary {
    let mut total = 0_u64;
    let mut star = 0_u64;
    let mut subjects = 0_u64;
    let (het, hom) = spanning.map_or_else(|| (Bitmap::new(), Bitmap::new()), |p| p.star_at(offset));
    for raw in 0..STRIPE_WIDTH {
        if !active_mask.contains(raw) {
            continue;
        }
        let subj = LocalSubjectId(raw as u16);
        if !bsi.band_of(offset, subj).meets(min_band) || !bsi.active().contains(raw) {
            continue;
        }
        subjects += 1;
        let p = u64::from(ploidy(subj));
        total += p;
        if hom.contains(raw) {
            star += p;
        } else if het.contains(raw) {
            star += p.min(1);
        }
    }
    LocusAnSummary {
        an_non_star: total - star,
        star_ac: star,
        an_total_with_star: total,
        callable_subjects: subjects,
    }
}

fn build_sex_contig_fixture() -> (
    warptile_codec::ComplementBsiWindow,
    warptile_codec::SpanningDeletionPlane,
) {
    let win = WindowId {
        contig: ContigId(23),
        window_idx: 0,
    };
    let active: Bitmap = (0..1_024).collect();
    let mut bsi_b = ComplementBsiBuilder::new(win, &AssayScope::FullGenome, active).unwrap();
    let mut sdp_b = SpanningDeletionBuilder::new(win);
    for s in 0..1_024_u16 {
        let band = match s % 4 {
            0 => CallabilityBand::Band3HighPass,
            1 => CallabilityBand::Band2Medium,
            2 => CallabilityBand::Band1Low,
            _ => CallabilityBand::Band0Uncallable,
        };
        bsi_b
            .add_offsets(LocalSubjectId(s), 0, WINDOW_SIZE_BP, band)
            .unwrap();
        if s % 11 == 0 {
            sdp_b
                .add_offsets(LocalSubjectId(s), 100, 9_000, s % 22 == 0)
                .unwrap();
        }
    }
    (bsi_b.build().unwrap(), sdp_b.build().unwrap())
}

#[test]
fn locus_an_summary_masked_matches_scalar_oracle_across_sex_contigs_and_exceptions() {
    let (bsi, sdp) = build_sex_contig_fixture();

    let karyo_all = [
        SexKaryotype::XX,
        SexKaryotype::XY,
        SexKaryotype::XO,
        SexKaryotype::XXY,
        SexKaryotype::XYY,
        SexKaryotype::Unknown,
    ];
    let mut kt_maps: Vec<(SexKaryotype, Bitmap)> =
        karyo_all.iter().map(|&k| (k, Bitmap::new())).collect();
    for s in 0..1_024_u32 {
        kt_maps[(s as usize) % karyo_all.len()].1.add(s);
    }
    let kt_refs: Vec<(SexKaryotype, &Bitmap)> = kt_maps.iter().map(|(k, b)| (*k, b)).collect();
    let exceptions = vec![
        (LocalSubjectId(0), PloidyException::ZeroCopy),
        (LocalSubjectId(4), PloidyException::Haploid),
        (LocalSubjectId(8), PloidyException::Diploid),
        (LocalSubjectId(22), PloidyException::ZeroCopy),
    ];
    let par = ParIntervals::grch38();
    let active_mask: Bitmap = (0..1_024).filter(|s| s % 7 != 0).collect();

    for (kind, genomic_pos) in [
        (ContigPloidyKind::Autosome, 50_000_u32),
        (ContigPloidyKind::Mitochondrial, 500),
        (ContigPloidyKind::ChrX, 20_000),     // X PAR1
        (ContigPloidyKind::ChrX, 10_000_000), // X non-PAR
        (ContigPloidyKind::ChrY, 10_000_000), // Y non-PAR
    ] {
        let masks_no_exc =
            LocusPloidyMasks::from_karyotypes(kind, genomic_pos, &par, &kt_refs, &[]);
        let oracle_no_exc = |subj: LocalSubjectId| {
            let kt = karyo_all[(subj.0 as usize) % karyo_all.len()];
            expected_ploidy(kt, kind, genomic_pos, &par)
        };
        let masks_exc =
            LocusPloidyMasks::from_karyotypes(kind, genomic_pos, &par, &kt_refs, &exceptions);
        let oracle_exc = |subj: LocalSubjectId| {
            if let Some(&(_, exc)) = exceptions.iter().find(|&&(id, _)| id == subj) {
                exc.copy_count()
            } else {
                oracle_no_exc(subj)
            }
        };

        assert_an_parity(&bsi, &sdp, &active_mask, &masks_no_exc, oracle_no_exc);
        assert_an_parity(&bsi, &sdp, &active_mask, &masks_exc, oracle_exc);
    }
}

fn assert_an_parity(
    bsi: &warptile_codec::ComplementBsiWindow,
    sdp: &warptile_codec::SpanningDeletionPlane,
    active_mask: &Bitmap,
    masks: &LocusPloidyMasks,
    oracle: impl Fn(LocalSubjectId) -> u8 + Copy,
) {
    for min_band in [
        CallabilityBand::Band0Uncallable,
        CallabilityBand::Band1Low,
        CallabilityBand::Band2Medium,
        CallabilityBand::Band3HighPass,
    ] {
        for offset in [50_u16, 500, 8_999] {
            let want = scalar_oracle_an(bsi, Some(sdp), offset, min_band, active_mask, oracle);
            assert_eq!(
                locus_an_summary_masked(bsi, Some(sdp), offset, min_band, active_mask, masks),
                want
            );
            assert_eq!(
                locus_an_summary(bsi, Some(sdp), offset, min_band, active_mask, oracle),
                want
            );
            assert_eq!(
                bsi.allele_number_masked_at(offset, min_band, active_mask, masks),
                bsi.allele_number_at(offset, min_band, active_mask, oracle)
            );
        }
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]

    #[test]
    fn locus_an_masked_from_fn_handles_arbitrary_ploidies(seed in any::<u64>(), offset in 0_u16..4096) {
        let mut rng = Lcg::new(seed);
        let win = WindowId { contig: ContigId(1), window_idx: 0 };
        let active: Bitmap = (0..256_u32).filter(|_| rng.chance(3, 4)).collect();
        let mut bsi_b = ComplementBsiBuilder::new(win, &AssayScope::FullGenome, active.clone()).unwrap();
        let mut sdp_b = SpanningDeletionBuilder::new(win);
        for raw in active.iter() {
            let s = LocalSubjectId(raw as u16);
            let band = CallabilityBand::from_bits(rng.below(4) as u8);
            bsi_b.add_offsets(s, 0, 4096, band).unwrap();
            if rng.chance(1, 5) {
                sdp_b.add_offsets(s, 0, 4096, rng.chance(1, 3)).unwrap();
            }
        }
        let bsi = bsi_b.build().unwrap();
        let sdp = sdp_b.build().unwrap();
        let ploidies: Vec<u8> = (0..256).map(|_| rng.below(5) as u8).collect();
        let oracle = |s: LocalSubjectId| ploidies.get(usize::from(s.0)).copied().unwrap_or(0);
        let masks = LocusPloidyMasks::from_fn(&active, oracle);
        let mask: Bitmap = (0..256_u32).filter(|_| rng.chance(4, 5)).collect();

        let got_masked = locus_an_summary_masked(&bsi, Some(&sdp), offset, CallabilityBand::Band1Low, &mask, &masks);
        let got_fn = locus_an_summary(&bsi, Some(&sdp), offset, CallabilityBand::Band1Low, &mask, oracle);
        let want = scalar_oracle_an(&bsi, Some(&sdp), offset, CallabilityBand::Band1Low, &mask, oracle);
        prop_assert_eq!(got_masked, want);
        prop_assert_eq!(got_fn, want);
    }
}

#[test]
fn allele_snv_lut_exhaustive_parity() {
    for code in 0_u8..16 {
        let key = AlleleSnvCodec([0x12, 0x34, 0x50 | code]);
        assert_eq!(key.offset(), 0x12345);
        assert_eq!(key.code(), code);
        if code < 12 {
            let (r, a) = AlleleSnvCodec::snv_pair(code).unwrap();
            assert_eq!(AlleleSnvCodec::snv_code(r, a).unwrap(), code);
            assert_eq!(
                key.decode(),
                DecodedAllele::Snv {
                    offset: 0x12345,
                    reference: r,
                    alternate: a,
                }
            );
            assert_eq!(
                key.decode_snv().unwrap(),
                (0x12345, r.to_ascii(), a.to_ascii())
            );
        } else {
            assert!(AlleleSnvCodec::snv_pair(code).is_err());
            assert!(key.decode_snv().is_err());
            assert_eq!(
                key.decode(),
                DecodedAllele::Escape {
                    offset: 0x12345,
                    tag: EscapeTag::from_code(code).unwrap(),
                }
            );
        }
    }
    assert_eq!(Nucleotide::ALL.len(), 4);
}
