//! Integration test for B2: interleaved Common (`WCMP`), `WSYL`, and Rare (`WRAR`) site blocks
//! inside the same allele-index span across all three remote range-read engines
//! (`tile_range_query`, `tile_range_cache`, and 2-RTT `hoisted_range`) vs full `SuperTileView`.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use std::collections::BTreeMap;
use std::sync::Arc;

use object_store::ObjectStoreExt as _;
use object_store::memory::InMemory;
use object_store::path::Path as ObjPath;
use warptile_catalog::{HoistedRangeReader, LruSuperTileCache, encode_hoisted_tile};
use warptile_codec::{PhasePlane, RoaringBitmap as Bitmap};
use warptile_core::{
    AllelePayload, AlleleUid, AssayScope, CallabilityBand, ContigId, CoordSystemDigest,
    LocusAnchor, ModalitySlot, PrecedenceOrder, SubjectStripeId, SuperTileId, VariantClass,
    WindowId,
};
use warptile_stripe::{
    CallabilityPlane, CascadeConfig, ComplementBsiBuilder, FLAG_WSYL, LocusQuery, ModalitySection,
    SitePlane, SuperTileBuilder, SuperTileView,
};

const CHR1: ContigId = ContigId(1);
const WIN0: WindowId = WindowId {
    contig: CHR1,
    window_idx: 0,
};
const STRIPE: SubjectStripeId = SubjectStripeId(0);
const SLOT: ModalitySlot = ModalitySlot::SrsWgs;

fn snv_uid(pos: u32) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig: CHR1,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: b"G".to_vec(),
    };
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-b2-interleave"),
        &anchor,
        &payload,
    )
}

#[tokio::test]
async fn interleaved_common_wsyl_rare_range_reads_match_supertile_view() {
    // Build a > 96 KiB tile with:
    // - Chunk 0 (i in 0..=64, skipping rare i=2): unphased Common (k >= 600) -> WCMP [0..=64]
    //   with interleaved Rare site i=2 (k = 7 < 16) inside WCMP's [0..=64] span!
    // - Chunk 1 (i in 65..=129, skipping rare i=67): phased Common (k >= 600, GQ-less) -> WSYL [65..=129]
    //   with interleaved Rare site i=67 (k = 7 < 16) inside WSYL's [65..=129] span!
    // - Chunks 2..6 (i >= 130): high-entropy unphased Common padding so tile exceeds 96 KiB.
    let n_subjects = 2_048_u32;
    let active = Bitmap::from_range(0..n_subjects);
    let bsi = ComplementBsiBuilder::new(WIN0, &AssayScope::FullGenome, active).unwrap();
    let cal = CallabilityPlane::from_bsi(WIN0, bsi.build().unwrap());
    let mut builder = SuperTileBuilder::new(SuperTileId::from_window_and_stripe(WIN0, STRIPE));
    let mut section = ModalitySection::new(STRIPE, SLOT, cal);
    let mut first = BTreeMap::new();

    let mut uids = Vec::new();
    let total_sites = 420_u32;
    let mut rng = 0xDEAD_BEEF_1357_9BDF_u64;
    let mut next_u64 = || {
        rng = rng
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        rng
    };
    for i in 0..total_sites {
        let pos = 1_000 + i * 150;
        let uid = snv_uid(pos);
        let idx = builder.add_allele(uid, pos).unwrap();
        uids.push((idx, pos, uid));

        if i == 2 || i == 67 {
            // Interleaved Rare (k = 7 < 16): i=2 inside WCMP [0..=64], i=67 inside WSYL [65..=129]!
            let mut carriers = Bitmap::new();
            let mut hom = Bitmap::new();
            for s in [10_u32, 20, 30, 40, 50, 60, 70] {
                carriers.add(s);
                if s == 70 {
                    hom.add(s);
                }
            }
            section.sites.push(
                SitePlane::new(
                    idx,
                    carriers.clone(),
                    hom,
                    Bitmap::new(),
                    carriers,
                    vec![30; 7],
                )
                .unwrap(),
            );
        } else if (65..=129).contains(&i) {
            // Phased Common chunk (64 GQ-less sites) -> routes to WSYL!
            let mut carriers = Bitmap::new();
            let mut hom = Bitmap::new();
            let mut f = Bitmap::new();
            for s in 0..600_u32 {
                if (s + i) % 3 != 0 {
                    carriers.add(s);
                    if s % 5 == 0 {
                        hom.add(s);
                    } else if (s + i) % 2 == 0 {
                        f.add(s);
                    }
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
                    Vec::new(),
                )
                .unwrap(),
            );
        } else {
            // High-entropy unphased Common (k >= 600) so it routes to WCMP and exceeds 96 KiB.
            let mut carriers = Bitmap::new();
            let mut hom = Bitmap::new();
            for s in 0..n_subjects {
                let r = next_u64() >> 32;
                if r & 1 == 0 {
                    carriers.add(s);
                    if (r >> 4).trailing_zeros() >= 2 {
                        hom.add(s);
                    }
                }
            }
            section.sites.push(
                SitePlane::new(
                    idx,
                    carriers.clone(),
                    hom,
                    Bitmap::new(),
                    carriers,
                    Vec::new(),
                )
                .unwrap(),
            );
        }
    }

    section = section.with_phase(PhasePlane {
        first,
        star_first: BTreeMap::new(),
        runs: Vec::new(),
    });
    builder
        .add_section(section, &AssayScope::FullGenome)
        .unwrap();
    let tile = builder.build().unwrap();
    let wire = tile.encode_wire().unwrap();
    assert!(
        wire.len() > 96 * 1024,
        "tile must exceed 96 KiB partial-fetch threshold, got {} B",
        wire.len()
    );
    let view = SuperTileView::open(wire.as_slice()).unwrap();
    assert_ne!(view.header().flags & FLAG_WSYL, 0);

    // 1. Upload tile to InMemory object store and test TileRangeCache (tile_range_cache.rs)
    let store: Arc<dyn object_store::ObjectStore> = Arc::new(InMemory::new());
    let key = "tiles/interleaved.wtl";
    store
        .put(&ObjPath::from(key), bytes::Bytes::from(wire.clone()).into())
        .await
        .unwrap();
    let cache = LruSuperTileCache::new(store.clone(), 16);
    let sref = warptile_catalog::StripeStateRef {
        stripe: STRIPE,
        object_key: key.to_owned(),
        aux_column_key: None,
        generation: 1,
        folded_lsn: 1,
        byte_len: u64::try_from(wire.len()).unwrap(),
        aux_needed_for_an: Some(false),
        window_summary: None,
        parts: Vec::new(),
    };

    // 2. Also build a hoisted WHMD v1 object and test HoistedRangeReader (hoisted_range.rs)
    let hoisted_bytes = encode_hoisted_tile(&wire).unwrap();
    let hoisted_len = u64::try_from(hoisted_bytes.len()).unwrap();
    let hoisted_key = "tiles/interleaved.hoisted.wtl";
    store
        .put(
            &ObjPath::from(hoisted_key),
            bytes::Bytes::from(hoisted_bytes).into(),
        )
        .await
        .unwrap();
    let hoisted_reader = HoistedRangeReader::new(store.clone());

    // Query Common (0), Rare-in-Common (2), WSYL (65), Rare-in-WSYL (67), and WSYL (129)!
    let probes = [0_usize, 2, 65, 67, 129];
    for &p_i in &probes {
        let (idx, pos, uid) = uids[p_i];
        let cfg =
            CascadeConfig::autosomal(PrecedenceOrder::default_for_class(VariantClass::Snv), pos);
        let q = LocusQuery {
            stripe: STRIPE,
            allele_uid: uid,
            min_band: CallabilityBand::Band3HighPass,
            active_mask: None,
        };
        let oracle_counts = view.query_locus_counts(&q, &cfg).unwrap();
        let oracle_full = view.query_locus_an(&q, &cfg).unwrap();
        assert!(oracle_counts.ac > 0, "allele {idx} must have carriers");

        let partial_counts = cache.query_locus_counts_partial(&sref, &q, &cfg).unwrap();
        assert_eq!(
            partial_counts, oracle_counts,
            "LruSuperTileCache counts mismatch at allele {idx}"
        );
        let (partial_c, partial_full) = cache.query_locus_partial(&sref, &q, &cfg).unwrap();
        assert_eq!(partial_c, oracle_counts);
        assert_eq!(
            partial_full, oracle_full,
            "LruSuperTileCache full AN mismatch at allele {idx}"
        );
        let hoisted_counts = hoisted_reader
            .query_locus_counts_2rtt(&ObjPath::from(hoisted_key), hoisted_len, &q, &cfg)
            .await
            .unwrap();
        assert_eq!(
            hoisted_counts,
            Some(oracle_counts),
            "HoistedRangeReader counts mismatch at allele {idx}"
        );
    }

    let slice = view
        .decode_locus_section_slice(
            STRIPE,
            SLOT,
            uids[67].1,
            CallabilityBand::Band3HighPass,
            &[0, 2, 65, 67, 129],
        )
        .unwrap()
        .unwrap();
    for i in [0_u32, 2, 65, 67, 129] {
        let posting = slice.site(i).unwrap();
        assert!(!posting.carriers.is_empty(), "site {i} missing from slice");
    }
    assert_eq!(slice.site(2).unwrap().carriers.cardinality(), 7);
    assert_eq!(slice.site(67).unwrap().carriers.cardinality(), 7);
}
