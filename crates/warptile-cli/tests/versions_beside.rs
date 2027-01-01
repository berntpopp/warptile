//! A CNV callset (`--modality sv-rd`) and an SNV callset share one slot. Each can be changed alone: the
//! store then answers like one into which only the remaining files were ingested.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::fs;

use common::Store;
use common::callers::{answers, vcf};

const SAMPLES: [&str; 2] = ["ann", "bob"];
const WES: &str = "srs-wes";
const CNV: &str = "sv-rd";

/// A store with one callset per person, file and `--modality`.
fn store_of(flags: &[&str], common: &[&str], files: &[(&str, &str)]) -> Store {
    let store = Store::init(flags);
    for (text, modality) in files {
        let input = store.write("in.vcf", text);
        let of = ["--input", &input, "--modality", modality, "--subject-id"];
        store.run("ingest", &[&of[..], &["1"], common].concat());
    }
    store
}

/// Every allele with a carrier. `delete` takes alleles off the site list that lost their last carrier,
/// also if another file names them.
fn carried(store: &Store) -> Vec<String> {
    let path = store.path("carried.vcf");
    let args = ["--format", "vcf", "--split-alleles", "--output", &path];
    store.run("export", &args);
    let text = fs::read_to_string(path).unwrap();
    let rows = text
        .lines()
        .filter(|l| !l.contains("\tAC=0;") && !l.contains("\tAC=0,"));
    rows.map(str::to_owned).collect()
}

/// Random files have many calls, positions and bands in common.
#[test]
fn callsets_in_one_slot_change_alone() {
    let mut state = 11;
    for (flags, common) in [
        (&["--plaintext"][..], &["--profile", "clinical-dual"][..]),
        (&[], &["--profile", "clinical-dual"]),
        (
            &["--plaintext"],
            &["--profile", "biobank-dual", "--mode", "lossless"],
        ),
    ] {
        let context = format!("{flags:?} {common:?}");
        let [exome, cnv, other] = std::array::from_fn(|_| vcf(&mut state, &SAMPLES));
        let want = |files: &[(&str, &str)]| answers(&store_of(flags, common, files));
        let both = want(&[(&exome, WES), (&cnv, CNV)]);
        let changed = want(&[(&exome, WES), (&other, CNV)]);
        let start = store_of(flags, common, &[(&exome, WES), (&cnv, CNV)]);
        assert_eq!(answers(&start), both, "{context}");
        // Callsets 1 and 2 are the SNVs of ann and bob, 3 and 4 their CNVs.
        let check = |store: &Store, want: &[String; 3], what: &str| {
            assert!(answers(store) == *want, "{context}: {what}");
            store.run("compact", &["--force"]);
            assert!(answers(store) == *want, "{context}: {what}, compacted");
        };
        for (ids, file) in [(["3", "4"], (&*exome, WES)), (["1", "2"], (&*cnv, CNV))] {
            let store = start.duplicate();
            for id in ids {
                store.run("delete", &["--callset-id", id]);
            }
            let left = carried(&store_of(flags, common, &[file]));
            assert!(carried(&store) == left, "{context}: deleted");
            store.run("compact", &["--force"]);
            assert!(carried(&store) == left, "{context}: deleted, compacted");
            let store = start.duplicate();
            for id in ids {
                store.run("callsets", &["--set-aside", id]);
            }
            check(&store, &want(&[file]), "set aside");
            for id in ids {
                store.run("callsets", &["--use", id]);
            }
            check(&store, &both, "used again");
        }

        let store = start.duplicate();
        let input = store.write("other.vcf", &other);
        let of = ["--input", &input, "--modality", CNV, "--label", "new"];
        store.run("ingest", &[&of[..], &["--keep-current"], common].concat());
        check(&store, &both, "kept");
        store.run("callsets", &["--use-label", "new"]);
        check(&store, &changed, "kept one used");
        store.run("delete", &["--callset-id", "3"]);
        check(&store, &changed, "former one purged");

        let store = start.duplicate();
        store.run("ingest", &[&of[..], &["--make-current"], common].concat());
        check(&store, &changed, "made current");
        store.run("delete", &["--shred-subject", "1"]);
        store.run("delete", &["--callset-id", "6"]);
        store.run("delete", &["--callset-id", "2"]);
        assert_eq!(store.run("inspect", &[])["known_alleles"], 0, "{context}");
    }
}

#[test]
fn a_callset_is_replaced_beside_another_one() {
    let mut state = 23;
    let [exome, cnv, other] = std::array::from_fn(|_| vcf(&mut state, &["ann"]));
    let common = ["--profile", "clinical-dual"];
    for (old, files) in [
        ("1", [(&*other, WES), (&*cnv, CNV)]),
        ("2", [(&*exome, WES), (&*other, CNV)]),
    ] {
        let store = store_of(&["--plaintext"], &common, &[(&exome, WES), (&cnv, CNV)]);
        let input = store.write("other.vcf", &other);
        let args = ["--old-callset-id", old, "--new-callset-id", "9", "--input"];
        store.run("replace", &[&args[..], &[&input]].concat());
        let want = answers(&store_of(&["--plaintext"], &common, &files));
        assert!(answers(&store) == want, "replaced {old}");
    }
}

/// Somatic calls have no bit that hides them, so their facts are removed at once.
#[test]
fn a_somatic_callset_keeps_its_calls_when_the_other_one_is_deleted() {
    let [exome, cnv] = [99, 700].map(|pos| common::one_site_vcf("ann", pos));
    for (profile, id, left) in [
        ("clinical-dual", "1", vec!["700"]),
        ("clinical-dual", "2", vec!["99"]),
        ("locus-bcf", "2", vec!["99", "700"]),
    ] {
        let common = ["--profile", profile, "--partition", "somatic"];
        let store = store_of(&["--plaintext"], &common, &[(&exome, WES), (&cnv, CNV)]);
        let args = ["--callset-id", id];
        if left.len() == 1 {
            store.run("delete", &args);
        } else {
            store.fail("delete", &args);
        }
        let path = store.path("rows.tsv");
        store.run("query", &["--mode", "summary", "--out", &path]);
        let rows = fs::read_to_string(path).unwrap();
        let sites = rows.lines().skip(1).map(|l| l.split('\t').nth(1).unwrap());
        assert_eq!(sites.collect::<Vec<_>>(), left, "{profile} {id}");
    }
}

/// Nothing tells the facts of two callsets apart where only the tiles are stored.
#[test]
fn a_store_without_capsules_refuses_and_names_the_way_out() {
    let mut state = 31;
    let [exome, cnv, other] = std::array::from_fn(|_| vcf(&mut state, &["ann"]));
    let common = ["--profile", "locus-bcf"];
    let store = store_of(&["--plaintext"], &common, &[(&exome, WES), (&cnv, CNV)]);
    let before = answers(&store);
    let input = store.write("other.vcf", &other);
    let of = ["--input", &input, "--modality", CNV, "--make-current"];
    for (command, args) in [
        ("delete", &["--callset-id", "1"][..]),
        ("delete", &["--callset-id", "2"]),
        ("callsets", &["--set-aside", "1"]),
        ("ingest", &[&of[..], &common].concat()),
        (
            "replace",
            &[
                "--old-callset-id",
                "2",
                "--new-callset-id",
                "9",
                "--input",
                &input,
            ],
        ),
    ] {
        let error = store.fail(command, args);
        assert!(error.contains("--shred-subject 1"), "{command}: {error}");
        assert_eq!(answers(&store), before, "{command}");
    }
    store.run("delete", &["--shred-subject", "1"]);
    let input = store.write("again.vcf", &exome);
    let again = ["--input", &input, "--subject-id", "2", "--modality", WES];
    store.run("ingest", &[&again[..], &common].concat());
    let want = answers(&store_of(&["--plaintext"], &common, &[(&exome, WES)]));
    assert_eq!(answers(&store), want);
}

#[test]
#[cfg_attr(not(debug_assertions), ignore = "requires debug crash hooks (#42)")]
fn a_deletion_beside_another_callset_survives_every_crash() {
    let mut state = 43;
    let [exome, cnv] = std::array::from_fn(|_| vcf(&mut state, &["ann"]));
    let common = ["--profile", "clinical-dual"];
    let start = store_of(&["--plaintext"], &common, &[(&exome, WES), (&cnv, CNV)]);
    let before = carried(&start);
    let after = carried(&store_of(&["--plaintext"], &common, &[(&exome, WES)]));
    for point in 1.. {
        let store = start.duplicate();
        let finished = !store.crash("delete", &["--callset-id", "2"], point);
        store.run("compact", &[]);
        let status = store.run("callsets", &["--all", "--json"])["callsets"][1]["status"].clone();
        let want = if status == "deleted" { &after } else { &before };
        assert!(carried(&store) == *want, "point {point}: {status}");
        if finished {
            assert_eq!(status, "deleted");
            break;
        }
    }
}

#[test]
fn the_list_names_the_kind_of_callset() {
    let exome = common::one_site_vcf("ann", 99);
    let store = store_of(
        &["--plaintext"],
        &[],
        &[(&exome, WES), (&exome, CNV), (&exome, "sv-sr")],
    );
    let listed = store.run("callsets", &["--json"]);
    let rows = listed["callsets"].as_array().unwrap().iter();
    let names: Vec<_> = rows.map(|r| r["technology"].as_str().unwrap()).collect();
    assert_eq!(names, [WES, CNV, "sv-sr"]);
}
