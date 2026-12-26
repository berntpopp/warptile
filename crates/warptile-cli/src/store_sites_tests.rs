#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use warptile_core::{
    AllelePayload, AlleleUid, CoordSystemDigest, LocusAnchor, VariantClass, WINDOW_SIZE_BP,
};

use super::*;
use crate::store_meta_bin::sort_and_dedup_sites;

fn site(contig: u16, pos_0based: u32, alt: &str, id: Option<&str>) -> CohortVariantSite {
    let anchor = LocusAnchor::Linear {
        contig: ContigId(contig),
        pos_0based,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: alt.as_bytes().to_vec(),
    };
    CohortVariantSite {
        contig: ContigId(contig),
        pos_0based,
        ref_bases: b"A".to_vec(),
        alt_bases: alt.as_bytes().to_vec(),
        allele_uid: AlleleUid::compute(
            CoordSystemDigest::from_descriptor("GRCh38"),
            &anchor,
            &payload,
        ),
        variant_class: VariantClass::Snv,
        record_id: id.map(str::to_owned),
    }
}

fn sites() -> Vec<CohortVariantSite> {
    let mut sites = vec![
        site(1, 5, "C", None),
        site(1, 5, "G", Some("rs5")),
        site(1, WINDOW_SIZE_BP - 1, "T", None),
        site(1, WINDOW_SIZE_BP, "T", None),
        site(1, 9 * WINDOW_SIZE_BP, "C", None),
        site(2, 7, "C", None),
    ];
    // An identifier that does not follow from the alleles.
    sites[3].allele_uid.vrs_digest = [b'x'; 24];
    sort_and_dedup_sites(&mut sites);
    sites
}

#[test]
fn every_way_of_reading_gives_the_same_sites() {
    let sites = sites();
    let bytes = encode(&sites).unwrap();
    assert_eq!(decode(&bytes).unwrap(), sites);

    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("alleles.wmeta");
    std::fs::write(&path, &bytes).unwrap();
    let contig = ContigId(1);
    let range = 5..9 * WINDOW_SIZE_BP;
    for mut source in [
        RegionSites::File(SiteFile::open(&path).unwrap().unwrap()),
        RegionSites::Loaded(&sites),
    ] {
        for pos in [
            0,
            5,
            6,
            WINDOW_SIZE_BP - 1,
            WINDOW_SIZE_BP,
            5 * WINDOW_SIZE_BP,
        ] {
            let here = sites
                .iter()
                .filter(|s| (s.contig, s.pos_0based) == (contig, pos));
            let here: Vec<_> = here.cloned().collect();
            assert_eq!(source.at(contig, pos).unwrap(), here, "{pos}");
        }
        let windows = source.windows(contig, &range);
        // The last site of the contig lies at the excluded end of the range.
        assert_eq!(
            windows.iter().map(|w| w.window_idx).collect::<Vec<_>>(),
            [0, 1]
        );
        let last = WindowId {
            contig,
            window_idx: 9,
        };
        let batch = source.read(windows[0], last).unwrap();
        for window_idx in 0..=9 {
            let window = WindowId { contig, window_idx };
            let block = batch.window(window).unwrap();
            let expected = sites_of(&sites, window);
            assert_eq!(block.sites().unwrap(), expected);
            let uids = expected.iter().map(|s| &s.allele_uid);
            assert_eq!(*block.digest(), allele_list_digest(uids));
            let labels = block.labels().unwrap();
            assert_eq!(labels.len(), expected.len());
            for (label, site) in labels.iter().zip(expected) {
                assert_eq!(label.pos_0based, site.pos_0based);
                assert_eq!(label.alt_bases, site.alt_bases);
            }
        }
    }
}

#[test]
fn older_and_missing_files_are_not_opened_and_truncated_ones_are_errors() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("alleles.wmeta");
    assert!(SiteFile::open(&path).unwrap().is_none());
    let v2 = crate::store_meta_v2::encode_alleles_wmeta_v2(&sites()).unwrap();
    std::fs::write(&path, v2).unwrap();
    assert!(SiteFile::open(&path).unwrap().is_none());

    let bytes = encode(&sites()).unwrap();
    for len in 8..bytes.len() {
        assert!(decode(&bytes[..len]).is_err(), "{len} bytes");
    }
    std::fs::write(&path, &bytes[..20]).unwrap();
    assert!(SiteFile::open(&path).is_err());
}

#[test]
fn added_sites_give_the_file_of_all_sites() {
    let all = sites();
    let whole = encode(&all).unwrap();
    assert_eq!(merge(&whole, &all).unwrap(), None);
    assert_eq!(merge(&whole, &[]).unwrap(), None);
    // Every way to split the sites into those of the file and the added ones.
    for mask in 0..1_u32 << all.len() {
        let is_stored = |n: usize| mask >> n & 1 == 1;
        let part = |stored: bool| {
            let sites = all.iter().enumerate();
            let sites = sites.filter(|(n, _)| is_stored(*n) == stored);
            sites.map(|(_, site)| site.clone()).collect::<Vec<_>>()
        };
        let stored = encode(&part(true)).unwrap();
        let merged = merge(&stored, &part(false)).unwrap();
        assert_eq!(merged.unwrap_or(stored), whole, "{mask:b}");
    }

    // The site in the file keeps its name.
    let mut renamed = all.clone();
    renamed[0].record_id = Some("other".to_owned());
    assert_eq!(merge(&whole, &renamed).unwrap(), None);
    assert!(merge(&whole[..whole.len() - 1], &all).is_err());
    let mut damaged = whole;
    let last = damaged.len() - 1;
    damaged[last] ^= 1;
    assert!(merge(&damaged, &all).is_err());
}
