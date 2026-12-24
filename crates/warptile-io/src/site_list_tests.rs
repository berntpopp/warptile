#![allow(clippy::unwrap_used)]

use warptile_core::{AllelePayload, AlleleUid, CoordSystemDigest, LocusAnchor, VariantClass};

use super::*;

fn site(pos: u32, ref_bases: &str, alts: &[&str]) -> ListedSite {
    ListedSite {
        contig: ContigId(pos_contig(pos)),
        pos_0based: pos % 1_000_000,
        record_id: pos.is_multiple_of(3).then(|| format!("rs{pos}")),
        ref_bases: ref_bases.to_owned(),
        alts: alts.iter().map(|a| Some((*a).to_owned())).collect(),
        qual: pos.is_multiple_of(5).then_some(12.5),
        filter: pos.is_multiple_of(7).then(|| "q10;s50".to_owned()),
        end: pos.is_multiple_of(11).then_some(pos + 100),
        phased_ref: pos.is_multiple_of(2),
    }
}

fn pos_contig(pos: u32) -> u16 {
    u16::try_from(pos / 1_000_000).unwrap()
}

fn encode(sites: &[Option<ListedSite>]) -> Vec<u8> {
    let mut builder = SiteListBuilder::new(77);
    for (i, site) in sites.iter().enumerate() {
        assert_eq!(
            builder.push(site.as_ref()).unwrap(),
            u32::try_from(i).unwrap()
        );
    }
    builder
        .finish(&[CallsetId(900), CallsetId(5)].into())
        .unwrap()
}

fn decode(bytes: &[u8]) -> Vec<Option<ListedSite>> {
    let list = SiteList::open(bytes).unwrap();
    list.blocks().flat_map(Result::unwrap).collect()
}

#[test]
fn lines_survive_across_blocks_and_contigs() {
    let mut sites: Vec<Option<ListedSite>> = (0..10_000)
        .map(|i| Some(site(i * 250, "AC", &["A", "<DEL>", "*"])))
        .collect();
    sites.insert(4_096, None);
    sites.insert(0, None);
    sites.push(Some(site(2_499_999, "G", &[])));
    let bytes = encode(&sites);
    let list = SiteList::open(&bytes).unwrap();
    assert_eq!((list.list_id(), list.lines()), (77, 10_003));
    assert_eq!(list.callsets(), &[CallsetId(5), CallsetId(900)].into());
    assert_eq!(decode(&bytes), sites);
}

#[test]
fn damaged_lists_are_rejected() {
    let bytes = encode(&[Some(site(5, "A", &["G"])), Some(site(9, "A", &["T"]))]);
    for i in 0..bytes.len() {
        let mut bad = bytes.clone();
        *bad.get_mut(i).unwrap() ^= 0x10;
        let ok = SiteList::open(&bad).and_then(|l| l.blocks().collect::<Result<Vec<_>, _>>());
        assert!(ok.is_err(), "byte {i}");
        let short = bytes.get(..i).unwrap();
        let ok = SiteList::open(short).and_then(|l| l.blocks().collect::<Result<Vec<_>, _>>());
        assert!(ok.is_err(), "cut at {i}");
    }
}

#[test]
fn erased_alleles_leave_no_trace() {
    let gone = |pos, ref_bases: &str, alt: &str| CohortVariantSite {
        contig: ContigId(0),
        pos_0based: pos,
        ref_bases: ref_bases.into(),
        alt_bases: alt.into(),
        allele_uid: AlleleUid::compute(
            CoordSystemDigest::from_descriptor("t"),
            &LocusAnchor::Linear {
                contig: ContigId(0),
                pos_0based: pos,
                ref_len: 1,
            },
            &AllelePayload::LinearAlt {
                ref_bases: ref_bases.into(),
                alt_bases: alt.into(),
            },
        ),
        variant_class: VariantClass::Snv,
        record_id: None,
    };
    let bytes = encode(&[
        Some(site(100, "A", &["G"])),
        // `GACT>GATT` is `C>T` two bases further on.
        Some(site(200, "GACT", &["GATT", "G"])),
        Some(site(300, "A", &["c", "*"])),
        Some(site(400, "A", &["T"])),
    ]);
    let list = SiteList::open(&bytes).unwrap();
    let erase = [
        gone(100, "A", "G"),
        gone(202, "C", "T"),
        gone(300, "A", "C"),
    ];
    let after = list
        .without_alleles(&erase, &BTreeSet::new())
        .unwrap()
        .unwrap();
    let mut second = site(200, "GACT", &["", "G"]);
    second.alts = vec![None, Some("G".to_owned())];
    // `ID` and `END` belonged to the erased allele.
    let mut star = site(300, "A", &["", "*"]);
    star.alts = vec![None, Some("*".to_owned())];
    (star.record_id, star.end) = (None, None);
    assert_eq!(
        decode(&after),
        [
            None,
            Some(second.clone()),
            Some(star.clone()),
            Some(site(400, "A", &["T"]))
        ]
    );
    // Nobody calls the `*` at 300 any more either.
    let stars = BTreeSet::from([(ContigId(0), 300)]);
    let without_star = list.without_alleles(&erase, &stars).unwrap().unwrap();
    assert_eq!(
        decode(&without_star),
        [None, Some(second), None, Some(site(400, "A", &["T"]))]
    );
    let list = SiteList::open(&after).unwrap();
    assert_eq!(list.callsets().len(), 2);
    assert!(
        list.without_alleles(&erase, &BTreeSet::new())
            .unwrap()
            .is_none()
    );
}
