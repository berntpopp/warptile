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

/// Golden WSYL v1 wire-format header verification (H4) and duplicate `wsyl_dir` rejection (M3).
#[test]
fn golden_wsyl_wire_header_matches_spec_and_rejects_duplicate_wsyl_dir() {
    let n_subjects = 64_u32;
    let active = Bitmap::from_range(0..n_subjects);
    let bsi = ComplementBsiBuilder::new(WIN, &AssayScope::FullGenome, active).unwrap();
    let cal = CallabilityPlane::from_bsi(WIN, bsi.build().unwrap());
    let mut builder = SuperTileBuilder::new(SuperTileId::from_window_and_stripe(WIN, STRIPE));
    let mut section = ModalitySection::new(STRIPE, SLOT, cal);
    let mut first = BTreeMap::new();
    for i in 0..4_u32 {
        let allele_uid = uid(2_000 + i * 50);
        let idx = builder.add_allele(allele_uid, 2_000 + i * 50).unwrap();
        let mut carriers = Bitmap::new();
        let mut hom = Bitmap::new();
        let mut f = Bitmap::new();
        for s in 0..32_u32 {
            carriers.add(s);
            if s % 4 == 0 {
                hom.add(s);
            } else if (s + i) % 2 == 0 {
                f.add(s);
            }
        }
        first.insert(idx, f);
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
    let tile = builder.build().unwrap();
    let wire = tile.encode_wire().unwrap();

    // Locate the embedded "WSYL" block inside wire bytes and verify exact spec header order:
    // "WSYL" | version(1): u8 | flags(0): u8 | universe(64): u32 LE | site_count(4): u8 | dict_len: u16 LE | bits: u8
    let wsyl_pos = wire.windows(4).position(|w| w == b"WSYL").unwrap();
    assert_eq!(wire[wsyl_pos + 4], 1, "WSYL version == 1");
    assert_eq!(wire[wsyl_pos + 5], 0, "WSYL flags == 0 (all PASS)");
    let universe = u32::from_le_bytes(wire[wsyl_pos + 6..wsyl_pos + 10].try_into().unwrap());
    assert_eq!(universe, n_subjects);
    assert_eq!(wire[wsyl_pos + 10], 4, "WSYL site_count == 4");
    let dict_len = u16::from_le_bytes(wire[wsyl_pos + 11..wsyl_pos + 13].try_into().unwrap());
    assert!(dict_len >= 2);
    let bits = wire[wsyl_pos + 13];
    assert_eq!(
        bits,
        u8::try_from((u32::from(dict_len) - 1).ilog2() + 1).unwrap()
    );

    // M3: Corrupt WSTP split directory to duplicate the single wsyl_dir entry (same [first..=last])
    // and recalculate the tile body CRC32; both SuperTile::decode_wire and gwas_xty_wire MUST fail.
    let wstp_pos = wire.windows(4).position(|w| w == b"WSTP").unwrap();
    let dir_len = usize::try_from(u32::from_le_bytes(
        wire[wstp_pos + 5..wstp_pos + 9].try_into().unwrap(),
    ))
    .unwrap();
    let dir_start = wstp_pos + 9;
    let dir_end = dir_start + dir_len;
    // Last 24 bytes of split dir with 1 WSYL block are: [count=1:u32][entry:16B][payload_len:u32].
    let wsyl_count_off = dir_end - 24;
    assert_eq!(
        u32::from_le_bytes(wire[wsyl_count_off..wsyl_count_off + 4].try_into().unwrap()),
        1
    );
    let entry_bytes = wire[wsyl_count_off + 4..wsyl_count_off + 20].to_vec();
    let mut bad = Vec::with_capacity(wire.len() + 16);
    bad.extend_from_slice(&wire[..wsyl_count_off]);
    bad.extend_from_slice(&2_u32.to_le_bytes()); // duplicate count = 2
    bad.extend_from_slice(&entry_bytes);
    bad.extend_from_slice(&entry_bytes);
    bad.extend_from_slice(&wire[wsyl_count_off + 20..]);
    // Patch outer WSTP u32 len (+16), dir_len (+16), and section u32 len (+16) + CRC32.
    let patch_u32 = |buf: &mut [u8], off: usize, delta: u32| {
        let cur = u32::from_le_bytes(buf[off..off + 4].try_into().unwrap());
        buf[off..off + 4].copy_from_slice(&(cur + delta).to_le_bytes());
    };
    patch_u32(&mut bad, wstp_pos - 4, 16); // WSTP u32 len prefix
    patch_u32(&mut bad, wstp_pos + 5, 16); // WSTP dir_len
    // Locate WSEC sub-TOC to patch tail_off (+16) and section_dir byte_len (+16) if present.
    if let Some(wsec_pos) = bad.windows(4).position(|w| w == b"WSEC") {
        // WSEC layout: tag(4), ver(1), flags(1), res(2), callability_off(4), sites_off(4), tail_off(4), ...
        patch_u32(&mut bad, wsec_pos + 16, 16);
    }
    // Recompute body CRC32 (bytes 64..len-4) so we test WSTP directory validation, not CRC!
    let body_end = bad.len() - 4;
    let mut hasher = warptile_core::wire::WireWriter::new();
    hasher.write_raw(&bad[64..body_end]);
    let new_crc = hasher.crc32();
    bad[body_end..].copy_from_slice(&new_crc.to_le_bytes());
    assert!(SuperTile::decode_wire(&bad).is_err());
    if let Ok(bad_view) = SuperTileView::open(bad.as_slice()) {
        let y = vec![1.0_f64; usize::try_from(n_subjects).unwrap()];
        assert!(
            gwas_xty_wire(
                &bad_view,
                STRIPE,
                SLOT,
                &y,
                1,
                usize::try_from(n_subjects).unwrap()
            )
            .is_err()
        );
    }

    // M-D: Disjoint wsyl_dir ranges ([0..=3] and [4..=7]) aliasing the SAME (off, len) payload
    // must be rejected across SuperTile::decode_wire, decode_wsyl_section_wire, gwas_xty_wire,
    // and score_batch_xw_wire (cannot double-count!).
    let mut aliased_entry = entry_bytes.clone();
    aliased_entry[0..4].copy_from_slice(&4_u32.to_le_bytes());
    aliased_entry[4..8].copy_from_slice(&7_u32.to_le_bytes());
    let mut bad_alias = Vec::with_capacity(wire.len() + 16);
    bad_alias.extend_from_slice(&wire[..wsyl_count_off]);
    bad_alias.extend_from_slice(&2_u32.to_le_bytes());
    bad_alias.extend_from_slice(&entry_bytes);
    bad_alias.extend_from_slice(&aliased_entry);
    bad_alias.extend_from_slice(&wire[wsyl_count_off + 20..]);
    patch_u32(&mut bad_alias, wstp_pos - 4, 16);
    patch_u32(&mut bad_alias, wstp_pos + 5, 16);
    if let Some(wsec_pos) = bad_alias.windows(4).position(|w| w == b"WSEC") {
        patch_u32(&mut bad_alias, wsec_pos + 16, 16);
    }
    let body_end2 = bad_alias.len() - 4;
    let mut hasher2 = warptile_core::wire::WireWriter::new();
    hasher2.write_raw(&bad_alias[64..body_end2]);
    let crc2 = hasher2.crc32();
    bad_alias[body_end2..].copy_from_slice(&crc2.to_le_bytes());
    assert!(SuperTile::decode_wire(&bad_alias).is_err());
    if let Ok(alias_view) = SuperTileView::open(bad_alias.as_slice()) {
        let n_u = usize::try_from(n_subjects).unwrap();
        let y = vec![1.0_f64; n_u];
        assert!(decode_wsyl_section_wire(&alias_view, STRIPE, SLOT).is_err());
        assert!(gwas_xty_wire(&alias_view, STRIPE, SLOT, &y, 1, n_u).is_err());
        let w = [1.0_f64];
        let mut out = vec![0.0_f64; n_u];
        assert!(
            score_batch_xw_wire(
                &alias_view,
                STRIPE,
                SLOT,
                &[TraitWeights {
                    allele_idx: 4,
                    weights: &w,
                }],
                1,
                n_u,
                &mut out,
            )
            .is_err()
        );
    }
}
