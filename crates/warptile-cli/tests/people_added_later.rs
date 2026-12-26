//! A store to which people were added one by one answers like one that was built with all of them.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::fmt::Write as _;
use std::fs;

use common::{HEADER, Store};

const FIRST: usize = 24;
/// Records of the later people: known and new alleles, a missing genotype, a deletion over sites
/// that they do not list, chrX, and a window that the store has no data of.
const LATER: [&str; 4] = [
    "chr1 1000 A G 0/1;chr1 1003 A C 1/1;chr1 1010 A G ./.",
    "chr1 1018 AAAAAAAA A 0/1;chr1 1040 A G 0/0;chrX 50000000 A G 1",
    "chr1 5000000 A T 0/1;chr1 5000000 A C 0/1",
    "chr1 1000 A T 1/1;chrX 50000000 A G 0;chrX 50000010 A C 1",
];

fn records_of_first(person: usize) -> String {
    let mut out = Vec::new();
    for site in 0..12_usize {
        let gt = match (person * 7 + site * 5) % 11 {
            0 => "1/1",
            1 | 2 => "0/1",
            3 => "./.",
            _ => "0/0",
        };
        out.push(format!("chr1 {} A G {gt}", 1_000 + site * 5));
    }
    let gt = if person.is_multiple_of(3) { "1" } else { "0" };
    out.push(format!("chrX 50000000 A G {gt}"));
    out.join(";")
}

fn add(store: &Store, person: usize, id: &str, records: &str) {
    let mut text =
        format!("{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP{person:02}\n");
    for record in records.split(';') {
        let f: Vec<&str> = record.split(' ').collect();
        let _ = writeln!(
            text,
            "{}\t{}\t.\t{}\t{}\t.\tPASS\t.\tGT\t{}",
            f[0], f[1], f[2], f[3], f[4]
        );
    }
    let input = store.write("one.vcf", &text);
    let subject = person.to_string();
    let karyotype = if person.is_multiple_of(2) { "xy" } else { "xx" };
    let mut args = vec!["--input", input.as_str(), "--subject-id", &subject];
    args.extend(["--callset-id", id, "--karyotype", karyotype]);
    store.run("ingest", &args);
}

fn answers(store: &Store) -> String {
    let mut out = String::new();
    let table = store.path("rows.tsv");
    for contig in ["chr1", "chrX"] {
        for filter in [&[][..], &["--where", "af < 0.2"], &["--where", "an < 50"]] {
            let args = ["--mode", "summary", "--contig", contig, "--out", &table];
            store.run("query", &[&args[..], filter].concat());
            let rows = fs::read_to_string(&table).unwrap();
            let _ = writeln!(out, "{contig} {filter:?}\n{rows}");
        }
    }
    out
}

fn summaries(store: &Store) -> Vec<String> {
    let files = common::files_below(std::path::Path::new(&store.path("store/data")));
    let names = files.into_keys();
    names.filter(|name| name.contains("summaries")).collect()
}

#[test]
fn added_people_count_like_those_of_the_first_load() {
    let store = Store::init(&["--plaintext"]);
    for person in 1..=FIRST {
        add(
            &store,
            person,
            &person.to_string(),
            &records_of_first(person),
        );
    }
    let fresh = store.duplicate();
    store.run("compact", &["--force"]);
    assert_eq!(answers(&store), answers(&fresh));
    let before = answers(&store);
    let written = summaries(&store);
    assert_ne!(written.len(), 0);

    // `fresh` has no summaries: it counts the genotypes of everybody.
    for (person, records) in (FIRST + 1..).zip(LATER) {
        for store in [&store, &fresh] {
            add(store, person, &person.to_string(), records);
        }
        assert_eq!(answers(&store), answers(&fresh), "{person} added");
    }
    assert_eq!(summaries(&fresh).len(), 0);
    assert_eq!(summaries(&store), written, "nothing was counted again");

    // New people leave again.
    let (last, all) = ((FIRST + LATER.len()).to_string(), answers(&store));
    for store in [&store, &fresh] {
        store.run("delete", &["--callset-id", &last]);
    }
    assert_eq!(answers(&store), answers(&fresh), "one removed");
    assert_ne!(answers(&store), all);
    for person in FIRST + 1..FIRST + LATER.len() {
        store.run("delete", &["--shred-subject", &person.to_string()]);
    }
    assert_eq!(answers(&store), before, "all removed");
    store.run("compact", &["--force"]);
    assert_eq!(answers(&store), before, "all removed and compacted");
}
