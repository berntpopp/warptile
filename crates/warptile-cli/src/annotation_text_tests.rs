#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::unnecessary_wraps
)]

use std::fs;
use std::path::Path;

use warptile_core::{
    AllelePayload, AlleleUid, ContigId, CoordSystemDigest, LocusAnchor, VariantClass, WindowId,
};
use warptile_io::CohortVariantSite;

use super::*;
use crate::annotation_layer::{
    AnnotationLayer, Effect, Gene, LayerHeader, LayerWindow, erase_alleles, share_texts,
    write_layer,
};
use crate::store_sites::SiteBlock;

/// `(site, gene, value)` of one field.
type Said<'a> = &'a [(usize, Option<u32>, &'a str)];

fn row(genes: &[u32]) -> Option<Vec<GeneEffect>> {
    let row = genes.iter().map(|&gene| GeneEffect { gene, effect: 0 });
    Some(row.collect())
}

fn draft(said: Said) -> TextDraft {
    let mut out = TextDraft::default();
    for (site, gene, value) in said {
        out.add(*site, *gene, Arc::from(*value)).unwrap();
    }
    out
}

fn window(rows: &Rows, fields: &[Said]) -> WindowText {
    WindowText::build(rows, fields.iter().map(|f| draft(f)).collect()).unwrap()
}

fn names(count: usize) -> Vec<String> {
    (0..count).map(|i| format!("F{i}")).collect()
}

fn encoded(text: &WindowText, fields: &[TextField]) -> Vec<u8> {
    let mut w = WireWriter::new();
    text.encode(fields, &mut w);
    w.into_bytes()
}

fn decoded(bytes: &[u8], rows: &Rows, fields: &[TextField]) -> Result<WindowText, CoreError> {
    WindowText::decode(&mut WireCursor::new(bytes), rows, fields)
}

#[test]
fn text_stays_with_its_gene_whatever_the_order_of_input() {
    let rows = [row(&[7, 3]), None, row(&[]), row(&[3])];
    let mut said = vec![
        (0, Some(3), "of 3"),
        (0, Some(7), "of 7"),
        (0, None, "of all"),
        (0, Some(7), "of all"),
        (2, None, "b"),
        (2, None, "a"),
        (3, Some(3), "of 3"),
    ];
    let mut first = window(&rows, &[&said]);
    said.reverse();
    let mut second = window(&rows, &[&said]);
    let fields = share_dictionaries(&names(1), &mut [&mut first]);
    assert_eq!(share_dictionaries(&names(1), &mut [&mut second]), fields);
    let bytes = encoded(&first, &fields);
    assert_eq!(encoded(&second, &fields), bytes);

    let known: Vec<&str> = fields[0]
        .known_values()
        .unwrap()
        .iter()
        .map(|v| &**v)
        .collect();
    assert_eq!(known, ["a", "b", "of 3", "of 7", "of all"]);
    let read = decoded(&bytes, &rows, &fields).unwrap();
    let dictionary = read.dictionary(&fields, 0);
    let id = |text| find_text(dictionary, text).unwrap();
    let at = |site, gene| read.indices(0, site, gene).collect::<Vec<_>>();
    assert_eq!(at(0, Some(0)), [id("of all"), id("of 7")]);
    assert_eq!(at(0, Some(1)), [id("of all"), id("of 3")]);
    assert_eq!(at(0, None), [id("of all")]);
    assert_eq!(at(2, None), [id("a"), id("b")]);
    // Beyond the sites, genes and fields there is nothing.
    assert_eq!(at(0, Some(2)), at(0, None));
    assert_eq!(at(2, Some(0)), at(2, None));
    assert!(at(1, None).is_empty() && at(9, Some(0)).is_empty());
    assert_eq!(read.indices(1, 0, None).count(), 0);
    assert_eq!(find_text(dictionary, "of"), None);

    let cell = |site, genes| read.cell(&fields, 0, site, 0..genes);
    assert_eq!(cell(0, 2), "of 7,of all;of 3,of all");
    assert_eq!(cell(2, 0), "a,b");
    assert_eq!(cell(3, 1), "of 3");
}

#[test]
fn cells_can_be_divided_again() {
    let rows = [row(&[0, 1]), row(&[0, 1]), row(&[0])];
    let said: Said = &[
        (0, Some(1), "a,b;c%\t\n"),
        (1, None, "NA"),
        (2, Some(0), "p.Leu5= é"),
    ];
    let mut text = window(&rows, &[said]);
    let fields = share_dictionaries(&names(1), &mut [&mut text]);
    assert_eq!(text.cell(&fields, 0, 0, 0..2), "NA;a%2Cb%3Bc%25%09%0A");
    assert_eq!(text.cell(&fields, 0, 1, 0..2), "%4EA");
    assert_eq!(text.cell(&fields, 0, 2, 0..1), "p.Leu5= é");
}

#[test]
fn large_dictionaries_stay_with_the_windows() {
    let rows: Vec<_> = (0..MAX_SHARED_VALUES).map(|_| row(&[0])).collect();
    let values: Vec<String> = (0..=MAX_SHARED_VALUES).map(|i| format!("p.{i}")).collect();
    let said = |offset: usize| -> Vec<(usize, Option<u32>, &str)> {
        let sites = 0..MAX_SHARED_VALUES;
        sites.map(|s| (s, Some(0), &*values[s + offset])).collect()
    };
    let few: Said = &[(0, None, "x")];
    let mut one = window(&rows, &[&said(0), few]);
    let mut same = window(&rows, &[&said(0), few]);
    let fields = share_dictionaries(&names(2), &mut [&mut one, &mut same]);
    assert_eq!(
        fields[0].known_values().map(<[_]>::len),
        Some(MAX_SHARED_VALUES)
    );

    let mut one = window(&rows, &[&said(0), few]);
    let mut other = window(&rows, &[&said(1), few]);
    let fields = share_dictionaries(&names(2), &mut [&mut one, &mut other]);
    assert!(fields[0].known_values().is_none());
    assert_eq!(fields[1].known_values().map(<[_]>::len), Some(1));
    let read = decoded(&encoded(&other, &fields), &rows, &fields).unwrap();
    assert_eq!(read.dictionary(&fields, 0).len(), MAX_SHARED_VALUES);
    assert_eq!(read.cell(&fields, 0, 5, 0..1), "p.6");
    assert_eq!(read.cell(&fields, 1, 0, 0..1), "x");

    let long = "x".repeat(MAX_SHARED_BYTES + 1);
    let mut text = window(&rows, &[&[(0, None, &*long)]]);
    let fields = share_dictionaries(&names(1), &mut [&mut text]);
    assert!(fields[0].known_values().is_none());
}

#[test]
fn damaged_text_is_an_error() {
    let rows = [row(&[0, 1]), None, row(&[0])];
    let said: Said = &[(0, Some(0), "a"), (0, Some(0), "b"), (2, None, "c")];
    let shared_fields = {
        let mut text = window(&rows, &[said]);
        let fields = share_dictionaries(&names(1), &mut [&mut text]);
        (encoded(&text, &fields), fields)
    };
    let own_field = [TextField {
        name: "F0".to_owned(),
        values: None,
    }];
    let own = encoded(&window(&rows, &[said]), &own_field);
    for (bytes, fields) in [(&shared_fields.0, &shared_fields.1[..]), (&own, &own_field)] {
        assert!(decoded(bytes, &rows, fields).is_ok());
        for len in 0..bytes.len() {
            assert!(decoded(&bytes[..len], &rows, fields).is_err());
        }
        for i in 0..bytes.len() {
            for value in 0..=u8::MAX {
                let mut bad = bytes.clone();
                bad[i] = value;
                // Either an error or content that can be used.
                if let Ok(text) = decoded(&bad, &rows, fields) {
                    let _ = text.cell(fields, 0, 0, 0..2);
                }
            }
        }
    }
    // Counts of five slots, then indices.
    let read = |bytes: &[u8]| decoded(bytes, &rows, &shared_fields.1);
    assert!(read(&[0, 2, 0, 1, 0, 0, 1, 2]).is_ok());
    assert!(read(&[0, 2, 0, 1, 0, 1, 1, 2]).is_err(), "repeated index");
    assert!(read(&[0, 2, 0, 1, 0, 0, 1, 3]).is_err(), "unknown index");
    let huge = [0xff, 0xff, 0xff, 0xff, 0x0f];
    assert!(read(&[&huge[..], &huge, &[0; 9]].concat()).is_err());

    let mut w = WireWriter::new();
    TextField::encode_all(&shared_fields.1, &mut w).unwrap();
    let bytes = w.into_bytes();
    let fields = |bytes: &[u8]| TextField::decode_all(&mut WireCursor::new(bytes));
    assert_eq!(fields(&bytes).unwrap(), shared_fields.1);
    for len in 0..bytes.len() {
        assert!(fields(&bytes[..len]).is_err());
    }
    let unsorted: Vec<u8> = bytes
        .iter()
        .map(|b| if *b == b'a' { b'z' } else { *b })
        .collect();
    assert!(fields(&unsorted).is_err());
}

#[test]
fn text_needs_an_annotated_site_and_gene() {
    let rows = [row(&[0]), None];
    for said in [(0, Some(1), "x"), (1, None, "x"), (2, None, "x")] {
        assert!(WindowText::build(&rows, vec![draft(&[said])]).is_err());
    }
}

fn site(pos_0based: u32, alt: &str) -> CohortVariantSite {
    let contig = ContigId(1);
    let (ref_bases, alt_bases) = (b"A".to_vec(), alt.as_bytes().to_vec());
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: ref_bases.clone(),
        alt_bases: alt_bases.clone(),
    };
    let genome = CoordSystemDigest::from_descriptor("GRCh38");
    CohortVariantSite {
        contig,
        pos_0based,
        ref_bases,
        alt_bases,
        allele_uid: AlleleUid::compute(genome, &anchor, &payload),
        variant_class: VariantClass::Snv,
        record_id: None,
        svlen: None,
    }
}

/// A layer with one site per window, whose only field has the value given for it.
fn write(dir: &Path, sites: &[(u32, &str)]) {
    let mut windows: Vec<(WindowId, LayerWindow)> = sites
        .iter()
        .map(|(pos, value)| {
            let rows = vec![row(&[0])];
            let text = window(&rows, &[&[(0, Some(0), *value)]]);
            let window = LayerWindow {
                sites: SiteBlock::for_storage(&[site(*pos, "G")]).unwrap(),
                rows,
                numbers: Vec::new(),
                text,
            };
            (WindowId::from_linear_pos(ContigId(1), *pos).0, window)
        })
        .collect();
    let header = LayerHeader {
        genes: vec![Gene::default()],
        effects: vec![Effect::default()],
        text_fields: share_texts(&names(1), &mut windows),
        ..LayerHeader::default()
    };
    write_layer(dir, "x", &header, &windows).unwrap();
}

#[test]
fn erasure_leaves_the_file_that_an_import_without_the_alleles_gives() {
    let read = |dir: &tempfile::TempDir| fs::read(dir.path().join("x.wann")).unwrap();
    let all = [
        (10, "aaa_only"),
        (70_000, "shared"),
        (140_000, "shared"),
        (210_000, "zzz"),
    ];
    let erased = tempfile::tempdir().unwrap();
    write(erased.path(), &all);
    let before = read(&erased);
    erase_alleles(erased.path(), &BTreeSet::from([site(10, "T").allele_uid])).unwrap();
    assert_eq!(read(&erased), before, "the allele is not in the layer");

    let gone = [site(10, "G"), site(140_000, "G")].map(|s| s.allele_uid);
    erase_alleles(erased.path(), &BTreeSet::from(gone)).unwrap();
    let without = tempfile::tempdir().unwrap();
    write(without.path(), &[all[1], all[3]]);
    assert_eq!(read(&erased), read(&without));
    let layer = AnnotationLayer::require(erased.path(), "x").unwrap();
    assert_eq!(layer.header.text_field("F0"), Some(0));
    assert_eq!(layer.header.text_field("F1"), None);
    let known = layer.header.text_fields[0].known_values().unwrap();
    assert_eq!(
        known.iter().map(|v| &**v).collect::<Vec<_>>(),
        ["shared", "zzz"]
    );
}

/// `fixtures/wann/version1.wann` was written before there were text fields.
#[test]
fn version_1_is_read_and_written_as_before() {
    let old = include_bytes!("../tests/fixtures/wann/version1.wann");
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("old.wann");
    fs::write(&path, old).unwrap();
    let mut layer = AnnotationLayer::require(dir.path(), "old").unwrap();
    assert_eq!(
        layer.header.column_names(),
        "\tGENE\tGENE_ID\tIMPACT\tLOF\tCONSEQUENCE\tCADD"
    );
    let ids: Vec<WindowId> = layer.windows().map(|(id, _)| id).collect();
    let windows = layer.load(ids[0], ids[ids.len() - 1]).unwrap();
    let mut cells = String::new();
    layer
        .header
        .push_columns(&mut cells, Some(&windows[0].1), Some(0), None);
    assert!(cells.starts_with("\tG1\tE1\tHIGH\tHC\tstop_gained\t31") || cells.starts_with("\tNA"));
    write_layer(dir.path(), "new", &layer.header, &windows).unwrap();
    assert_eq!(fs::read(dir.path().join("new.wann")).unwrap(), old);

    let mut newer = old.to_vec();
    newer[4] = 4;
    fs::write(&path, newer).unwrap();
    let error = AnnotationLayer::open(dir.path(), "old").err().unwrap();
    assert!(
        error
            .to_string()
            .contains("needs at least format 4 of WANL"),
        "{error}"
    );
}

/// Version 2 has the largest number of each field, also where low values count.
#[test]
fn a_layer_without_rules_says_which_fields_are_wrong() {
    let dir = tempfile::tempdir().unwrap();
    let mut header = LayerHeader {
        fields: ["CADD", "SIFT"].map(str::to_owned).to_vec(),
        ignores_rules: true,
        ..LayerHeader::default()
    };
    for (ignores_rules, version) in [(true, 2), (false, 3)] {
        header.ignores_rules = ignores_rules;
        write_layer(dir.path(), "x", &header, &[]).unwrap();
        assert_eq!(fs::read(dir.path().join("x.wann")).unwrap()[4], version);
        let read = AnnotationLayer::require(dir.path(), "x").unwrap().header;
        assert_eq!(read.ignores_rules, ignores_rules);
        let problem = crate::annotation_source::outdated(dir.path(), "x", &read);
        assert_eq!(problem.is_some(), ignores_rules);
        let named = problem.is_none_or(|p| p.contains("largest SIFT, though"));
        assert!(named);
    }
}

#[test]
fn every_changed_byte_of_a_file_is_noticed() {
    let dir = tempfile::tempdir().unwrap();
    write(dir.path(), &[(10, "a"), (70_000, "b")]);
    let path = dir.path().join("x.wann");
    let good = fs::read(&path).unwrap();
    assert_eq!(good[..8], *b"WANL\x02\x00\x00\x00");
    let load = || {
        let mut layer = AnnotationLayer::require(dir.path(), "x")?;
        let ids: Vec<WindowId> = layer.windows().map(|(id, _)| id).collect();
        layer.load(ids[0], ids[ids.len() - 1]).map(|w| w.len())
    };
    assert_eq!(load().unwrap(), 2);
    for i in 0..good.len() {
        let mut bad = good.clone();
        bad[i] ^= 0x10;
        fs::write(&path, bad).unwrap();
        assert!(load().is_err(), "byte {i}");
        fs::write(&path, &good[..i]).unwrap();
        assert!(load().is_err(), "length {i}");
    }
}
