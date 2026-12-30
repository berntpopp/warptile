#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::{BTreeMap, BTreeSet};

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
        svlen: None,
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

/// Every file of the site index at `path`, by name.
fn files(path: &Path) -> BTreeMap<String, Vec<u8>> {
    let parts = std::fs::read_dir(path.with_file_name(PARTS_DIR)).into_iter();
    let parts = parts.flatten().map(|entry| entry.unwrap().path());
    let all = parts.chain([path.to_owned()]);
    let name = |path: &Path| path.file_name().unwrap().to_str().unwrap().to_owned();
    all.map(|path| (name(&path), std::fs::read(&path).unwrap()))
        .collect()
}

fn write_all(path: &Path, sites: &[CohortVariantSite]) {
    write(path, None, &all_windows(sites).unwrap()).unwrap();
}

fn uids(sites: &[CohortVariantSite]) -> BTreeSet<AlleleUid> {
    sites.iter().map(|s| s.allele_uid).collect()
}

fn change(path: &Path, added: &[CohortVariantSite], removed: &BTreeSet<AlleleUid>) -> usize {
    let mut file = SiteFile::open(path).unwrap().unwrap();
    let changes = edit(&mut file, added, removed).unwrap();
    let windows = changes.len();
    write(path, Some(file), &changes).unwrap();
    windows
}

fn read_all(path: &Path) -> Vec<CohortVariantSite> {
    let mut file = SiteFile::open(path).unwrap().unwrap();
    assert_eq!(
        file.alleles().unwrap().into_iter().collect::<BTreeSet<_>>(),
        uids(&file.sites().unwrap())
    );
    file.sites().unwrap()
}

#[test]
fn a_change_gives_the_files_of_the_sites_after_it() {
    let all = sites();
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("alleles.wmeta");
    write_all(&path, &all);
    let whole = files(&path);
    assert_eq!(read_all(&path), all);
    // Every way to split the sites into those of the store and the added ones, and back.
    for mask in 0..1_u32 << all.len() {
        let part = |stored: bool| {
            let sites = all.iter().enumerate();
            let sites = sites.filter(|(n, _)| (mask >> n & 1 == 1) == stored);
            sites.map(|(_, site)| site.clone()).collect::<Vec<_>>()
        };
        let (stored, other) = (part(true), part(false));
        // Also from the format of older releases.
        std::fs::remove_dir_all(dir.path().join(PARTS_DIR)).ok();
        std::fs::write(&path, encode(&stored).unwrap()).unwrap();
        assert_eq!(read_all(&path), stored);
        change(&path, &other, &BTreeSet::new());
        assert_eq!(files(&path), whole, "{mask:b} added to a v3 file");
        change(&path, &[], &uids(&other));
        let after = files(&path);
        assert_eq!(read_all(&path), stored);
        write_all(&path, &stored);
        assert_eq!(files(&path), after, "{mask:b} removed");
        change(&path, &other, &BTreeSet::new());
        assert_eq!(files(&path), whole, "{mask:b} added");
        let mut file = SiteFile::open(&path).unwrap().unwrap();
        assert_eq!(find(&mut file, &uids(&other)).unwrap(), other);
    }

    // The site in the store keeps its name.
    let mut renamed = all.clone();
    renamed[0].record_id = Some("other".to_owned());
    assert_eq!(change(&path, &renamed, &BTreeSet::new()), 0);
    assert_eq!(files(&path), whole);
}

#[test]
fn only_files_with_changed_sites_are_written() {
    let bases = |n: u32| {
        // So long that some windows have more than fits into one file, and hard to compress.
        let mut state = u64::from(n) + 1;
        let next = |_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            char::from(b"ACGT"[(state >> 40) as usize % 4])
        };
        (0..1_500_000).map(next).collect::<String>()
    };
    let mut all: Vec<_> = (0..24)
        .map(|n| site(1, n * 30 * WINDOW_SIZE_BP, &bases(n), None))
        .collect();
    all.push(site(1, 5000 * WINDOW_SIZE_BP, "C", None));
    all.push(site(2, 5, "C", None));
    sort_and_dedup_sites(&mut all);
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("alleles.wmeta");
    write_all(&path, &all);
    assert_eq!(read_all(&path), all);
    let before = files(&path);
    // The 18 windows in the first 512, those in the second 512, and two far away.
    assert!(before.len() > 5, "{} files", before.len());
    let blocks = 5 << 20;
    assert!(before.values().all(|bytes| bytes.len() < blocks));

    let new = site(1, 5000 * WINDOW_SIZE_BP + 1, "G", None);
    assert_eq!(
        change(&path, std::slice::from_ref(&new), &BTreeSet::new()),
        1
    );
    let after = files(&path);
    let written = after.keys().filter(|name| !before.contains_key(*name));
    assert_eq!(written.count(), 1);
    assert_eq!(after.len(), before.len());
    // A file whose only window has no site any more is gone.
    change(&path, &[], &uids(&all[all.len() - 1..]));
    assert_eq!(files(&path).len(), before.len() - 1);
    all.pop();
    all.push(new.clone());
    assert_eq!(read_all(&path), all);
    change(&path, &[], &uids(&all));
    assert_eq!(files(&path).len(), 1);
    assert_eq!(read_all(&path), []);
}

#[test]
fn a_reader_keeps_its_files_and_damage_is_noticed() {
    let all = sites();
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("alleles.wmeta");
    write_all(&path, &all);
    let mut open = SiteFile::open(&path).unwrap().unwrap();
    change(&path, &[], &uids(&all));
    assert_eq!(open.sites().unwrap(), all);

    write_all(&path, &all);
    let whole = files(&path);
    let list = whole["alleles.wmeta"].clone();
    for len in 1..list.len() {
        std::fs::write(&path, &list[..len]).unwrap();
        let read = SiteFile::open(&path);
        // Less than the version is taken for an older format, which is then refused.
        assert!(read.is_err() || len < 8, "{len} bytes");
    }
    std::fs::write(&path, &list).unwrap();
    for (name, bytes) in whole.iter().filter(|(name, _)| **name != "alleles.wmeta") {
        let part = dir.path().join(PARTS_DIR).join(name);
        for at in 0..bytes.len() {
            let mut damaged = bytes.clone();
            damaged[at] ^= 1;
            std::fs::write(&part, damaged).unwrap();
            let read = SiteFile::open(&path).and_then(|file| file.unwrap().sites());
            assert!(read.is_err(), "byte {at} of {name}");
        }
        std::fs::remove_file(&part).unwrap();
        let error = SiteFile::open(&path).err().unwrap().to_string();
        assert!(
            error.contains(name.as_str()) && error.contains("missing"),
            "{error}"
        );
        std::fs::write(&part, bytes).unwrap();
    }
    assert_eq!(read_all(&path), all);
}
