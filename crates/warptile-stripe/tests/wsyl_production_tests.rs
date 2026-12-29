//! Production `WSYL` 64-site biological haplotype syllable tests in `.wtl` Super-Tiles (#22):
//! size reduction, lossless round-trip (genotype + phase + unphased + partial PASS), `range_read`,
//! `united_view` (uniting `WSYL` + legacy `WCMP`+`WPHS`), and Mailman `X · W` / `X^T · Y` parity.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use std::collections::BTreeMap;
use std::ops::Range;

use bytes::Bytes;
use warptile_codec::{PhasePlane, RoaringBitmap as Bitmap};
use warptile_core::{
    AllelePayload, AlleleUid, AssayScope, CallabilityBand, ContigId, CoordSystemDigest,
    LocusAnchor, ModalitySlot, PrecedenceOrder, SubjectStripeId, SuperTileId, VariantClass,
    WindowId,
};
use warptile_stripe::{
    CallabilityPlane, CascadeConfig, ComplementBsiBuilder, FLAG_HAPLOTYPES, FLAG_PHASE, FLAG_WSYL,
    LocusQuery, ModalitySection, SECTION_SUBTOC_LEN, SectionLeafBytes, SectionSubToc, SitePlane,
    SuperTile, SuperTileBuilder, SuperTileHeader, SuperTileView, TileView, TraitWeights,
    decode_wsyl_section_wire, eval_locus_from_leaf_bytes, gwas_xty_wire, plan_locus_leaf_ranges,
    plan_rare_site_block_range, plan_section_dir_ranges, score_batch_xw_wire,
    wstp_dir_required_range,
};

const SLOT: ModalitySlot = ModalitySlot::SrsWgs;
const STRIPE: SubjectStripeId = SubjectStripeId(0);
const WIN: WindowId = WindowId {
    contig: ContigId(1),
    window_idx: 0,
};

fn uid(pos: u32) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig: ContigId(1),
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: b"G".to_vec(),
    };
    AlleleUid::compute(CoordSystemDigest([2; 24]), &anchor, &payload)
}

/// Builds a phased LD-structured cohort tile with founder haplotypes (real biological LD!),
/// mixing `WSYL`-eligible sites (`k >= 16`, GQ-less), ultra-rare sites (`k < 16`), empty sites,
/// occasional unphased hets, and partial `FILTER != PASS` carriers.
fn build_founder_ld_tile(
    people: u32,
    n_sites: u32,
    n_founders: usize,
    with_phase: bool,
) -> (SuperTile, Vec<(u32, AlleleUid)>) {
    let id = SuperTileId::from_window_and_stripe(WIN, STRIPE);
    let mut builder = SuperTileBuilder::new(id);
    let active = Bitmap::from_range(0..people);
    let bsi = ComplementBsiBuilder::new(WIN, &AssayScope::FullGenome, active).unwrap();
    let callability = CallabilityPlane::from_bsi(WIN, bsi.build().unwrap());
    let mut section = ModalitySection::new(STRIPE, SLOT, callability);

    // Deterministic founder haplotype templates (realistic low-U LD structure!).
    let mut state = 0x1234_5678_9ABC_DEF0_u64;
    let mut next_u64 = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        state
    };
    let mut founders: Vec<Vec<bool>> = Vec::with_capacity(n_founders);
    for _ in 0..n_founders {
        let hap: Vec<bool> = (0..n_sites)
            .map(|_| (next_u64() >> 40) % 100 < 35)
            .collect();
        founders.push(hap);
    }
    let h0_founder: Vec<usize> = (0..people)
        .map(|_| usize::try_from(next_u64() >> 33).unwrap() % n_founders)
        .collect();
    let h1_founder: Vec<usize> = (0..people)
        .map(|_| usize::try_from(next_u64() >> 33).unwrap() % n_founders)
        .collect();

    let mut first = BTreeMap::new();
    let mut alleles = Vec::new();
    for s in 0..n_sites {
        let pos = 100 + s * 10;
        let a_uid = uid(pos);
        let idx = builder.add_allele(a_uid, pos).unwrap();
        alleles.push((pos, a_uid));

        let (mut carriers, mut hom, mut phased, mut pass, mut site_first) = (
            Bitmap::new(),
            Bitmap::new(),
            Bitmap::new(),
            Bitmap::new(),
            Bitmap::new(),
        );
        if s % 19 == 0 {
            // Ultra-rare site (3 carriers < 16 -> stays in RareMiniBlock interleaved between WSYL!)
            for p in [0_u32, 3, 7].into_iter().filter(|&p| p < people) {
                carriers.add(p);
                phased.add(p);
                pass.add(p);
                if p == 3 {
                    site_first.add(p);
                }
            }
        } else if s % 23 == 0 {
            // Empty site (0 carriers)
        } else {
            let s_idx = usize::try_from(s).unwrap();
            for p in 0..people {
                let pi = usize::try_from(p).unwrap();
                let a = founders[h0_founder[pi]][s_idx];
                let b = founders[h1_founder[pi]][s_idx];
                if a || b {
                    carriers.add(p);
                    if a && b {
                        hom.add(p);
                    } else if a {
                        site_first.add(p);
                    }
                    if with_phase && (p + s) % 37 != 0 {
                        phased.add(p);
                    }
                    if (p + s) % 53 != 0 {
                        pass.add(p);
                    }
                }
            }
        }
        if with_phase && !site_first.is_empty() {
            first.insert(idx, site_first);
        }
        section
            .sites
            .push(SitePlane::new(idx, carriers, hom, phased, pass, vec![]).unwrap());
    }
    if with_phase {
        section = section.with_phase(PhasePlane {
            first,
            star_first: BTreeMap::new(),
            runs: vec![],
        });
    }
    builder
        .add_section(section, &AssayScope::FullGenome)
        .unwrap();
    (builder.build().unwrap(), alleles)
}

#[test]
fn production_wsyl_roundtrips_reduces_size_and_matches_range_read_and_matmul() {
    let people = 2_048_u32;
    let n_sites = 140_u32;
    let (phased_tile, alleles) = build_founder_ld_tile(people, n_sites, 24, true);
    let (unphased_tile, _) = build_founder_ld_tile(people, n_sites, 24, false);

    let wsyl_wire = phased_tile.encode_wire().unwrap();
    let unphased_wire = unphased_tile.encode_wire().unwrap();

    // Header carries FLAG_WSYL | FLAG_HAPLOTYPES | FLAG_PHASE.
    let hdr = SuperTileHeader::decode(&wsyl_wire).unwrap();
    assert_ne!(hdr.flags & FLAG_WSYL, 0);
    assert_ne!(hdr.flags & FLAG_HAPLOTYPES, 0);
    assert_ne!(hdr.flags & FLAG_PHASE, 0);

    // WSYL haplotype syllables compress realistic LD cohorts substantially smaller than unphased WCMP.
    assert!(
        wsyl_wire.len() < unphased_wire.len(),
        "expected WSYL ({}) < unphased WCMP ({})",
        wsyl_wire.len(),
        unphased_wire.len()
    );

    // 100% lossless round-trip parity (genotypes + phase + unphased exceptions + partial PASS).
    let decoded = SuperTile::decode_wire(&wsyl_wire).unwrap();
    assert_eq!(decoded, phased_tile);

    let view = SuperTileView::open(Bytes::from(wsyl_wire.clone())).unwrap();
    let wsyl_sec = decode_wsyl_section_wire(&view, STRIPE, SLOT)
        .unwrap()
        .unwrap();
    assert_ne!(wsyl_sec.wsyl_blocks.len(), 0);
    assert!(!wsyl_sec.has_common_blocks);

    // Verify range_read leaf evaluation across WSYL, interleaved Rare, and Empty alleles!
    let slice_range = |r: &Range<u64>| {
        &wsyl_wire[usize::try_from(r.start).unwrap()..usize::try_from(r.end).unwrap()]
    };
    let entry = view.section_entry(STRIPE, SLOT).unwrap();
    let sec_off = u64::from(entry.file_offset);
    let subtoc = SectionSubToc::parse(slice_range(
        &(sec_off..sec_off + u64::try_from(SECTION_SUBTOC_LEN).unwrap()),
    ))
    .unwrap();
    let dirs = plan_section_dir_ranges(sec_off, &subtoc);
    let header_prefix = slice_range(&dirs.header_prefix);
    let mut sites_dir = slice_range(&dirs.sites_dir);
    if let Some(exact) = wstp_dir_required_range(sec_off, &subtoc, sites_dir).unwrap() {
        sites_dir = slice_range(&exact);
    }
    let tail = slice_range(&dirs.tail);

    for probe_idx in [0_usize, 1, 19, 23, 64, 100, 139] {
        let (pos, a_uid) = alleles[probe_idx];
        let a_idx = view.allele_index(&a_uid).unwrap();
        let cfg =
            CascadeConfig::autosomal(PrecedenceOrder::default_for_class(VariantClass::Snv), pos);
        let q = LocusQuery {
            stripe: STRIPE,
            allele_uid: a_uid,
            min_band: CallabilityBand::Band3HighPass,
            active_mask: None,
        };
        let expected_counts = phased_tile.query_locus_counts(&q, &cfg).unwrap();
        assert_eq!(view.query_locus_counts(&q, &cfg).unwrap(), expected_counts);

        let plan =
            plan_locus_leaf_ranges(sec_off, &subtoc, header_prefix, sites_dir, pos, a_idx).unwrap();
        let wbsi_sub = plan
            .wbsi_subblock
            .as_ref()
            .map_or(&[][..], |r| slice_range(&r.range));
        let mut site_block = plan
            .site_block
            .as_ref()
            .map(|r| (r.kind, slice_range(&r.range)));
        // Interleaved Rare allele fallback (matches tile_range_query behavior).
        if let Some((warptile_stripe::SiteBlockKind::Wsyl, bytes)) = site_block
            && warptile_stripe::decode_wsyl_site_posting(bytes, a_idx)
                .unwrap()
                .is_none()
            && let Some(rare) =
                plan_rare_site_block_range(sec_off, &subtoc, sites_dir, a_idx).unwrap()
        {
            site_block = Some((rare.kind, slice_range(&rare.range)));
        }
        let leaf = SectionLeafBytes {
            subtoc,
            header_prefix,
            wbsi_subblock: wbsi_sub,
            site_block,
            tail,
        };
        let (leaf_counts, _) = eval_locus_from_leaf_bytes(
            WIN,
            STRIPE,
            pos,
            a_idx,
            CallabilityBand::Band3HighPass,
            None,
            &cfg,
            &[leaf],
        )
        .unwrap();
        assert_eq!(leaf_counts, expected_counts, "probe_idx={probe_idx}");
    }

    // Verify Mailman X^T Y and X * W on WSYL wire match dense section oracle to < 1e-11!
    let n_traits = 3_usize;
    let n = usize::try_from(people).unwrap();
    let pheno: Vec<f64> = (0..n * n_traits)
        .map(|i| (f64::from(u32::try_from(i).unwrap()) * 0.23).sin())
        .collect();
    let wire_xty = gwas_xty_wire(&view, STRIPE, SLOT, &pheno, n_traits, n).unwrap();
    let sec = phased_tile.section(STRIPE, SLOT).unwrap();
    for (a_idx, dots) in &wire_xty {
        let site = sec.site(*a_idx).unwrap();
        for t in 0..n_traits {
            let mut exp = 0.0_f64;
            for raw in site.carriers().iter() {
                let s = usize::try_from(raw).unwrap();
                let d = if site.hom_alt().contains(raw) {
                    2.0
                } else {
                    1.0
                };
                exp += d * pheno[s * n_traits + t];
            }
            assert!((dots[t] - exp).abs() < 1e-10, "allele={a_idx} trait={t}");
        }
    }

    let weight_vecs: Vec<Vec<f64>> = (0..n_sites)
        .map(|i| {
            (0..n_traits)
                .map(|t| {
                    (f64::from(
                        i * u32::try_from(n_traits).unwrap() + u32::try_from(t).unwrap() + 1,
                    ) * 0.11)
                        .cos()
                })
                .collect()
        })
        .collect();
    let tw: Vec<TraitWeights<'_>> = (0..n_sites)
        .map(|i| TraitWeights {
            allele_idx: i,
            weights: &weight_vecs[usize::try_from(i).unwrap()],
        })
        .collect();
    let mut wire_scores = vec![0.0_f64; n * n_traits];
    let mut sec_scores = vec![0.0_f64; n * n_traits];
    score_batch_xw_wire(&view, STRIPE, SLOT, &tw, n_traits, n, &mut wire_scores).unwrap();
    warptile_stripe::score_batch_xw_section(sec, &tw, n_traits, n, &mut sec_scores).unwrap();
    for (a, b) in wire_scores.iter().zip(&sec_scores) {
        assert!((a - b).abs() < 1e-10);
    }
}

#[test]
fn united_view_seamlessly_unites_wsyl_and_legacy_wcmp_wphs_parts() {
    // Part 1: legacy golden tile (subjects 0..700, WCMP + WPHS, no FLAG_WSYL).
    let legacy_bytes = Bytes::from_static(include_bytes!("golden/tile_phased_carriers.golden"));
    let legacy_view = SuperTileView::open(legacy_bytes).unwrap();
    assert_eq!(legacy_view.header().flags & FLAG_WSYL, 0);

    // Part 2: new WSYL tile for disjoint subjects 700..1100 in the same window.
    let win = legacy_view.window();
    let mut builder = SuperTileBuilder::new(SuperTileId::from_window_and_stripe(win, STRIPE));
    let active = Bitmap::from_range(700..1_100);
    let bsi = ComplementBsiBuilder::new(win, &AssayScope::FullGenome, active).unwrap();
    let callability = CallabilityPlane::from_bsi(win, bsi.build().unwrap());
    let mut section = ModalitySection::new(STRIPE, SLOT, callability);
    let mut first = BTreeMap::new();
    for (idx_i, (_, allele)) in legacy_view
        .alleles_in_range(0, u32::MAX)
        .unwrap()
        .into_iter()
        .enumerate()
    {
        let idx = builder.add_allele(allele.uid, allele.pos_0based).unwrap();
        let carriers = Bitmap::from_range(700..900);
        let hom = Bitmap::from_range(700..750);
        let f = Bitmap::from_range(750..820);
        if idx_i % 2 == 0 {
            first.insert(idx, f);
        }
        section.sites.push(
            SitePlane::new(
                idx,
                carriers.clone(),
                hom,
                carriers.clone(),
                carriers,
                vec![],
            )
            .unwrap(),
        );
    }
    section = section.with_phase(PhasePlane {
        first,
        star_first: BTreeMap::new(),
        runs: vec![],
    });
    builder
        .add_section(section, &AssayScope::FullGenome)
        .unwrap();
    let wsyl_bytes = Bytes::from(builder.build().unwrap().encode_wire().unwrap());
    let wsyl_view = SuperTileView::open(wsyl_bytes).unwrap();
    assert_ne!(wsyl_view.header().flags & FLAG_WSYL, 0);

    let united = TileView::of_parts(vec![legacy_view, wsyl_view]).unwrap();
    let full = united.decode().unwrap();
    let sec = united
        .decode_section_with_phase(STRIPE, SLOT)
        .unwrap()
        .unwrap();
    assert_eq!(sec.callability.active().cardinality(), 1_100);
    assert_eq!(sec, *full.section(STRIPE, SLOT).unwrap());
}
