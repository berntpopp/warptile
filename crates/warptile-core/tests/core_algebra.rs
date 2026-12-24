//! Property and unit tests for `warptile-core` domain algebra: `VCFv4.5` local alleles,
//! GA4GH VRS `AlleleUid` identity, subject-id bijections, log-scaled fractions, and ploidy.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use proptest::prelude::*;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AllelePayload, AlleleUid, CallabilityBand, ContigId, ContigPloidyKind, CoordSystemDigest,
    GenotypeCall, GlobalSubjectId, LocalAlleleProjection, LocalSubjectId, LocusAnchor,
    LogHeteroplasmy, LogMicroVaf, MAX_STRIPES_PER_SUPERTILE, OrientedNodeStep, ParIntervals,
    PloidyException, SexKaryotype, SubjectStripeId, SvClaim, WINDOW_SIZE_BP, WindowId,
    expected_ploidy, sha512t24u, sha512t24u_b64url,
};

// ---------------------------------------------------------------------------------------------
// VCFv4.5 LAA / LAD / LPL
// ---------------------------------------------------------------------------------------------

fn full_pl_len(n_alts: usize) -> usize {
    (n_alts + 1) * (n_alts + 2) / 2
}

#[test]
fn diploid_pl_index_matches_vcf_ordering() {
    let mut expected = 0;
    for b in 0..6 {
        for a in 0..=b {
            assert_eq!(LocalAlleleProjection::diploid_pl_index(a, b), expected);
            assert_eq!(LocalAlleleProjection::diploid_pl_index(b, a), expected);
            expected += 1;
        }
    }
}

#[test]
fn local_allele_projection_worked_example() {
    // GT 0/2 over 3 ALTs with ALT3 read support and a residual PL outside the local subspace.
    let gt = GenotypeCall::diploid(Some(0), Some(2), false);
    let ad = [10, 0, 5, 1];
    let pl: Vec<u16> = (0..full_pl_len(3)).map(|i| (i as u16) * 10).collect();
    let proj = LocalAlleleProjection::derive_from_global(&gt, &ad, &pl).unwrap();
    assert_eq!(proj.laa, vec![2, 3]);
    assert_eq!(proj.lad, vec![10, 5, 1]);
    assert_eq!(proj.lpl.len(), full_pl_len(2));
    // Local (0,0)->g0, (0,2)->g3, (2,2)->g5, (0,3)->g6, (2,3)->g8, (3,3)->g9.
    assert_eq!(proj.lpl, vec![0, 30, 50, 60, 80, 90]);
    // Global entries touching ALT1 are residual: g1, g2, g4, g7.
    assert_eq!(proj.residual_pl, vec![(1, 10), (2, 20), (4, 40), (7, 70)]);
    let (ad2, pl2) = proj.reconstruct_global(3).unwrap();
    assert_eq!(ad2, ad.to_vec());
    assert_eq!(pl2, pl);
}

#[test]
fn local_allele_projection_hom_ref_without_support_is_minimal() {
    let gt = GenotypeCall::hom_ref(true);
    let ad = [30, 0, 0];
    let mut pl = vec![0_u16; full_pl_len(2)];
    pl[0] = 0;
    let proj = LocalAlleleProjection::derive_from_global(&gt, &ad, &pl).unwrap();
    assert_eq!(proj.laa, Vec::<u16>::new());
    assert_eq!(proj.lad, vec![30]);
    assert_eq!(proj.lpl, vec![0]);
    assert_eq!(proj.residual_pl, Vec::<(u16, u16)>::new());
    assert_eq!(proj.reconstruct_global(2).unwrap(), (ad.to_vec(), pl));
}

#[test]
fn reconstruct_rejects_out_of_range_local_allele() {
    let proj = LocalAlleleProjection {
        laa: vec![4],
        lad: vec![1, 2],
        lpl: vec![0, 0, 0],
        residual_pl: vec![],
    };
    assert!(proj.reconstruct_global(3).is_err());
    let zero = LocalAlleleProjection {
        laa: vec![0],
        ..LocalAlleleProjection::default()
    };
    assert!(zero.reconstruct_global(3).is_err());
}

#[test]
fn genotype_call_helpers() {
    let het = GenotypeCall::diploid(Some(1), Some(0), true);
    assert_eq!(het.alt_dosage_for(1), 1);
    assert!(!het.is_hom_ref());
    let hom = GenotypeCall::diploid(Some(2), Some(2), false);
    assert!(hom.is_hom_alt(2));
    assert_eq!(hom.has_spanning_star(Some(2)), 2);
    assert_eq!(hom.has_spanning_star(None), 0);
    let missing = GenotypeCall::diploid(None, Some(1), false);
    assert_eq!(missing.called_ploidy(), 1);
    assert_eq!(GenotypeCall::haploid(Some(1)).called_ploidy(), 1);
}

fn genotype_strategy(n_alts: u16) -> impl Strategy<Value = GenotypeCall> {
    let allele = prop_oneof![1 => Just(None), 6 => (0..=n_alts).prop_map(Some)];
    (prop::collection::vec(allele, 1..=2), any::<bool>())
        .prop_map(|(alleles, phased)| GenotypeCall { alleles, phased })
}

fn projection_case() -> impl Strategy<Value = (u16, GenotypeCall, Vec<u32>, Vec<u16>)> {
    (1_u16..=6).prop_flat_map(|n| {
        let len = usize::from(n) + 1;
        let ad = prop_oneof![
            1 => Just(Vec::new()),
            5 => prop::collection::vec(prop_oneof![3 => Just(0_u32), 2 => 1_u32..60], len),
        ];
        let pl = prop_oneof![
            1 => Just(Vec::new()),
            5 => prop::collection::vec(prop_oneof![1 => Just(0_u16), 3 => 1_u16..900], full_pl_len(usize::from(n))),
        ];
        (Just(n), genotype_strategy(n), ad, pl)
    })
}

proptest! {
    #[test]
    fn laa_lad_lpl_lossless_round_trip((n, gt, ad, pl) in projection_case()) {
        let proj = LocalAlleleProjection::derive_from_global(&gt, &ad, &pl).unwrap();
        // LAA is sorted, unique, 1-based, and covers GT alts and supported ALTs.
        prop_assert!(proj.laa.windows(2).all(|w| w[0] < w[1]));
        prop_assert!(proj.laa.iter().all(|&a| a >= 1 && a <= n));
        for a in gt.alleles.iter().flatten().filter(|&&a| a >= 1) {
            prop_assert!(proj.laa.binary_search(a).is_ok());
        }
        for (idx, &depth) in ad.iter().enumerate().skip(1) {
            if depth > 0 {
                prop_assert!(proj.laa.binary_search(&(idx as u16)).is_ok());
            }
        }
        if ad.is_empty() {
            prop_assert!(proj.lad.is_empty());
        } else {
            prop_assert_eq!(proj.lad.len(), proj.laa.len() + 1);
        }
        if !pl.is_empty() {
            prop_assert_eq!(proj.lpl.len(), full_pl_len(proj.laa.len()));
        }
        let (ad2, pl2) = proj.reconstruct_global(n).unwrap();
        prop_assert_eq!(ad2, ad);
        prop_assert_eq!(pl2, pl);
    }
}

// ---------------------------------------------------------------------------------------------
// GA4GH VRS sha512t24u / AlleleUid
// ---------------------------------------------------------------------------------------------

#[test]
fn sha512t24u_matches_ga4gh_vectors() {
    assert_eq!(
        sha512t24u_b64url(b"ACGT"),
        "aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2"
    );
    assert_eq!(sha512t24u_b64url(b""), "z4PhNX7vuL3xVChQ1m2AB9Yg5AULVxXc");
    assert_eq!(sha512t24u(b"ACGT")[..4], [0x68, 0xa1, 0x78, 0xf7]);
    assert_eq!(sha512t24u_b64url(b"x").len(), 32);
}

fn anchor_strategy() -> impl Strategy<Value = LocusAnchor> {
    prop_oneof![
        (any::<u16>(), any::<u32>(), 0_u32..10_000).prop_map(|(c, p, l)| LocusAnchor::Linear {
            contig: ContigId(c),
            pos_0based: p,
            ref_len: l,
        }),
        (any::<u64>(), any::<bool>(), any::<u64>(), any::<bool>()).prop_map(|(s, sr, e, er)| {
            LocusAnchor::GraphSnarl {
                start_node_id: s,
                start_orient_rev: sr,
                end_node_id: e,
                end_orient_rev: er,
            }
        }),
        (any::<u16>(), any::<u32>(), any::<u32>(), any::<[u8; 8]>()).prop_map(|(c, s, e, m)| {
            LocusAnchor::RegionRepeat {
                contig: ContigId(c),
                start_0based: s,
                end_0based: e,
                motif_digest: m,
            }
        }),
    ]
}

fn payload_strategy() -> impl Strategy<Value = AllelePayload> {
    let bases = prop::collection::vec(prop::sample::select(b"ACGTN*".to_vec()), 1..12);
    prop_oneof![
        (bases.clone(), bases).prop_map(|(r, a)| AllelePayload::LinearAlt {
            ref_bases: r,
            alt_bases: a,
        }),
        prop::collection::vec((any::<u64>(), any::<bool>()), 0..6).prop_map(|steps| {
            AllelePayload::GraphWalk {
                steps: steps
                    .into_iter()
                    .map(|(node_id, reverse)| OrientedNodeStep { node_id, reverse })
                    .collect(),
            }
        }),
        (any::<[u8; 24]>(), any::<u32>()).prop_map(|(d, l)| AllelePayload::NovelAssemblySeq {
            seq_vrs_digest: d,
            length_bp: l,
            inline_preview: vec![b'A'; 4],
        }),
        (any::<u64>(), any::<i32>()).prop_map(|(id, l)| AllelePayload::StructuralClaim {
            claim: SvClaim::Junction,
            sv_cluster_id: id,
            length_bp: l,
        }),
        (
            prop::collection::vec(any::<u16>(), 0..4),
            prop::option::of("[*0-9/]{1,8}")
        )
            .prop_map(|(counts, tag)| AllelePayload::RepeatDiplotype {
                repeat_unit_counts: counts,
                star_allele_tag: tag,
            }),
    ]
}

proptest! {
    #[test]
    fn allele_uid_is_deterministic_and_round_trips(
        anchor in anchor_strategy(),
        payload in payload_strategy(),
        descriptor in "[a-z0-9.]{1,16}",
    ) {
        let coord = CoordSystemDigest::from_descriptor(&descriptor);
        let a = AlleleUid::compute(coord, &anchor, &payload);
        let b = AlleleUid::compute(coord, &anchor, &payload);
        prop_assert_eq!(a, b);
        prop_assert_eq!(a.anchor_sort_key, anchor.sort_key());
        let bytes = a.to_bytes();
        prop_assert_eq!(bytes.len(), AlleleUid::WIRE_LEN);
        prop_assert_eq!(AlleleUid::from_bytes(bytes).unwrap(), a);
        let json = serde_json::to_string(&a).unwrap();
        prop_assert_eq!(serde_json::from_str::<AlleleUid>(&json).unwrap(), a);
    }

    #[test]
    fn linear_sort_key_orders_by_contig_then_position(
        c1 in any::<u16>(), p1 in any::<u32>(), c2 in any::<u16>(), p2 in any::<u32>(),
    ) {
        let k1 = LocusAnchor::Linear { contig: ContigId(c1), pos_0based: p1, ref_len: 1 }.sort_key();
        let k2 = LocusAnchor::Linear { contig: ContigId(c2), pos_0based: p2, ref_len: 1 }.sort_key();
        prop_assert_eq!(k1.cmp(&k2), (c1, p1).cmp(&(c2, p2)));
    }
}

#[test]
fn allele_uid_distinguishes_payloads_and_coordinate_systems() {
    let anchor = LocusAnchor::Linear {
        contig: ContigId(1),
        pos_0based: 1_000,
        ref_len: 1,
    };
    let grch38 = CoordSystemDigest::from_descriptor("GRCh38");
    let chm13 = CoordSystemDigest::from_descriptor("CHM13");
    let snv = |alt: u8| AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: vec![alt],
    };
    let a = AlleleUid::compute(grch38, &anchor, &snv(b'C'));
    let b = AlleleUid::compute(grch38, &anchor, &snv(b'G'));
    let c = AlleleUid::compute(chm13, &anchor, &snv(b'C'));
    assert_ne!(a.vrs_digest, b.vrs_digest);
    assert_ne!(a.vrs_digest, c.vrs_digest);
    assert_eq!(a.anchor_sort_key, b.anchor_sort_key);
    // Inline previews are diagnostic only and never perturb identity.
    let novel = |preview: &[u8]| AllelePayload::NovelAssemblySeq {
        seq_vrs_digest: sha512t24u(b"ACGTACGT"),
        length_bp: 8,
        inline_preview: preview.to_vec(),
    };
    assert_eq!(
        AlleleUid::compute(grch38, &anchor, &novel(b"AC")),
        AlleleUid::compute(grch38, &anchor, &novel(b"ACGT"))
    );
}

// ---------------------------------------------------------------------------------------------
// Subject / window identifiers
// ---------------------------------------------------------------------------------------------

proptest! {
    #[test]
    fn global_subject_id_stripe_local_bijection(id in 0_u64..(1_u64 << 48)) {
        let gid = GlobalSubjectId(id);
        let stripe = gid.stripe_id().unwrap();
        let local = gid.local_id();
        prop_assert_eq!(GlobalSubjectId::from_stripe_and_local(stripe, local), gid);
        prop_assert_eq!(u64::from(stripe.0), id >> 16);
        prop_assert_eq!(u64::from(local.0), id & 0xFFFF);
    }

    #[test]
    fn stripe_and_local_compose_uniquely(stripe in any::<u32>(), local in any::<u16>()) {
        let gid = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(stripe), LocalSubjectId(local));
        prop_assert_eq!(gid.stripe_id().unwrap(), SubjectStripeId(stripe));
        prop_assert_eq!(gid.local_id(), LocalSubjectId(local));
        let s = SubjectStripeId(stripe);
        prop_assert_eq!(
            s.stripe_group() * u32::from(MAX_STRIPES_PER_SUPERTILE) + u32::from(s.offset_in_group()),
            stripe
        );
    }

    #[test]
    fn window_from_linear_pos_round_trips(contig in any::<u16>(), pos in any::<u32>()) {
        let (window, offset) = WindowId::from_linear_pos(ContigId(contig), pos);
        prop_assert_eq!(window.start_pos_0based() + u64::from(offset.0), u64::from(pos));
        prop_assert_eq!(window.end_pos_0based() - window.start_pos_0based(), u64::from(WINDOW_SIZE_BP));
    }

    #[test]
    fn wire_varint_round_trips(values in prop::collection::vec(any::<u64>(), 0..64)) {
        let mut w = WireWriter::new();
        for &v in &values {
            w.write_varint_u64(v);
        }
        let bytes = w.into_bytes();
        let mut cur = WireCursor::new(&bytes);
        for &v in &values {
            prop_assert_eq!(cur.read_varint_u64().unwrap(), v);
        }
        prop_assert!(cur.is_eof());
    }
}

#[test]
fn global_subject_id_rejects_stripe_overflow() {
    assert!(GlobalSubjectId(1_u64 << 48).stripe_id().is_err());
    assert!(GlobalSubjectId(u64::MAX).stripe_id().is_err());
    assert_eq!(GlobalSubjectId(65_537).local_id(), LocalSubjectId(1));
}

// ---------------------------------------------------------------------------------------------
// LogMicroVaf / LogHeteroplasmy
// ---------------------------------------------------------------------------------------------

#[test]
fn log_fraction_edge_cases() {
    let encoders: [fn(f64) -> u8; 2] = [
        |f| LogMicroVaf::from_fraction(f).0,
        |f| LogHeteroplasmy::from_fraction(f).0,
    ];
    for enc in encoders {
        assert_eq!(enc(0.0), 0);
        assert_eq!(enc(-0.5), 0);
        assert_eq!(enc(f64::NAN), 0);
        assert_eq!(enc(f64::INFINITY), 0);
        assert_eq!(enc(1.0), 255);
        assert_eq!(enc(7.0), 255);
        assert_eq!(enc(1e-4), 1);
        assert_eq!(enc(1e-9), 1);
    }
    assert!(LogMicroVaf(0).to_fraction().abs() < f64::EPSILON);
    assert!((LogMicroVaf(255).to_fraction() - 1.0).abs() < 1e-12);
    assert!((LogHeteroplasmy(1).to_fraction() - 1e-4).abs() < 1e-12);
}

proptest! {
    #[test]
    fn log_fractions_bounded_relative_error(f in 1e-4_f64..=1.0) {
        // Half of one log step (10^(4/254)) bounds the relative quantization error.
        let bound = 10_f64.powf(2.0 / 254.0) - 1.0 + 1e-9;
        let vaf = LogMicroVaf::from_fraction(f).to_fraction();
        let het = LogHeteroplasmy::from_fraction(f).to_fraction();
        prop_assert!(((vaf - f) / f).abs() <= bound);
        prop_assert!(((het - f) / f).abs() <= bound);
    }

    #[test]
    fn log_fractions_are_monotone(a in 0.0_f64..=1.0, b in 0.0_f64..=1.0) {
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        prop_assert!(LogMicroVaf::from_fraction(lo) <= LogMicroVaf::from_fraction(hi));
        prop_assert!(LogHeteroplasmy::from_fraction(lo) <= LogHeteroplasmy::from_fraction(hi));
    }

    #[test]
    fn log_codes_are_idempotent(code in 1_u8..=255) {
        prop_assert_eq!(LogMicroVaf::from_fraction(LogMicroVaf(code).to_fraction()).0, code);
        prop_assert_eq!(LogHeteroplasmy::from_fraction(LogHeteroplasmy(code).to_fraction()).0, code);
    }
}

// ---------------------------------------------------------------------------------------------
// PAR / non-PAR sex-karyotype ploidy and callability bands
// ---------------------------------------------------------------------------------------------

#[test]
fn par_boundaries_are_half_open() {
    let par = ParIntervals::grch38();
    assert!(!par.is_x_par(9_999));
    assert!(par.is_x_par(10_000));
    assert!(par.is_x_par(2_781_478));
    assert!(!par.is_x_par(2_781_479));
    assert!(par.is_x_par(155_701_382));
    assert!(!par.is_x_par(156_030_895));
    assert!(par.is_y_par(56_887_902));
    assert!(!par.is_y_par(57_217_415));
}

#[test]
fn expected_ploidy_table() {
    use ContigPloidyKind::{Autosome, ChrX, ChrY, Mitochondrial};
    use SexKaryotype::{Unknown, XO, XX, XXY, XY, XYY};
    let par = ParIntervals::grch38();
    let (in_par, non_par) = (1_000_000, 50_000_000);
    let cases = [
        // (karyotype, chrX PAR, chrX non-PAR, chrY PAR, chrY non-PAR)
        (XX, 2, 2, 0, 0),
        (XY, 2, 1, 1, 1),
        (XO, 1, 1, 0, 0),
        (XXY, 2, 2, 1, 1),
        (XYY, 2, 1, 2, 2),
        (Unknown, 2, 2, 1, 1),
    ];
    for (k, xp, xn, yp, yn) in cases {
        assert_eq!(expected_ploidy(k, Autosome, non_par, &par), 2, "{k:?}");
        assert_eq!(expected_ploidy(k, Mitochondrial, non_par, &par), 1, "{k:?}");
        assert_eq!(expected_ploidy(k, ChrX, in_par, &par), xp, "{k:?} X PAR");
        assert_eq!(
            expected_ploidy(k, ChrX, non_par, &par),
            xn,
            "{k:?} X non-PAR"
        );
        assert_eq!(expected_ploidy(k, ChrY, in_par, &par), yp, "{k:?} Y PAR");
        assert_eq!(
            expected_ploidy(k, ChrY, non_par, &par),
            yn,
            "{k:?} Y non-PAR"
        );
    }
    // Male X flips from diploid to haploid exactly at the PAR1 end.
    assert_eq!(expected_ploidy(XY, ChrX, 2_781_478, &par), 2);
    assert_eq!(expected_ploidy(XY, ChrX, 2_781_479, &par), 1);
    assert_eq!(expected_ploidy(XY, ChrX, 9_999, &par), 1);
}

#[test]
fn ploidy_exceptions_and_callability_bands() {
    assert_eq!(PloidyException::ZeroCopy.copy_count(), 0);
    assert_eq!(PloidyException::Haploid.copy_count(), 1);
    assert_eq!(PloidyException::Diploid.copy_count(), 2);
    // Contract 2: a called genotype is never Band0; missing GQ/DP is not zero.
    let band = CallabilityBand::from_call;
    assert_eq!(band(Some(50), Some(5), 10), CallabilityBand::Band1Low);
    assert_eq!(band(Some(0), Some(50), 10), CallabilityBand::Band1Low);
    assert_eq!(band(Some(19), Some(50), 10), CallabilityBand::Band1Low);
    assert_eq!(band(Some(20), Some(50), 10), CallabilityBand::Band2Medium);
    assert_eq!(band(Some(30), Some(10), 10), CallabilityBand::Band3HighPass);
    assert_eq!(band(None, Some(10), 10), CallabilityBand::Band3HighPass);
    assert_eq!(band(None, None, 10), CallabilityBand::Band3HighPass);
    assert_eq!(band(None, Some(0), 1), CallabilityBand::Band1Low);
    for bits in 0..4_u8 {
        let band = CallabilityBand::from_bits(bits);
        assert_eq!(band as u8, bits);
        assert!(band.meets(CallabilityBand::Band0Uncallable));
        assert_eq!(band.meets(CallabilityBand::Band2Medium), bits >= 2);
    }
}
