//! Files of several callers about one person: the answer depends neither on the order of the imports
//! nor on when the store was compacted.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::fs;

use common::{HEADER, Store};

const PROFILES: [&str; 4] = ["clinical-dual", "biobank-dual", "locus-bcf", "locus-gt"];
/// Callers whose calls are kept together.
const CALLERS: [&str; 3] = ["srs-wes", "sv-rd", "sv-sr"];
const GENOTYPES: [&str; 8] = ["0/0", "0/1", "1/1", "0/.", "./1", "./.", "0", "1"];

/// Next value below `below` of a linear congruential generator.
fn next(state: &mut u64, below: usize) -> usize {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    usize::try_from(*state >> 33).unwrap() % below
}

/// What one caller says about one person.
struct File {
    person: usize,
    caller: usize,
    text: String,
}

/// `block` is the start and end of a reference block, `calls` are position, allele and genotype.
fn file(
    person: usize,
    caller: usize,
    block: Option<(usize, usize)>,
    calls: &[(usize, &str, &str)],
) -> File {
    let mut text = format!(
        "{HEADER}##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS{person}\n"
    );
    if let Some((start, end)) = block {
        let _ = writeln!(text, "chr1\t{start}\t.\tN\t<*>\t.\t.\tEND={end}\tGT\t0/0");
    }
    for (pos, alt, gt) in calls {
        let _ = writeln!(text, "chr1\t{pos}\t.\tA\t{alt}\t.\tPASS\t.\tGT\t{gt}");
    }
    File {
        person,
        caller,
        text,
    }
}

fn ingest(store: &Store, profile: &str, file: &File) {
    let input = store.write("in.vcf", &file.text);
    let subject = file.person.to_string();
    let callset = (file.person * 10 + file.caller).to_string();
    let ids = ["--subject-id", &subject, "--callset-id", &callset];
    let args = ["--input", &input, "--modality", CALLERS[file.caller]];
    let args = [
        &args[..],
        &ids,
        &["--profile", profile, "--allow-empty-genotypes"],
    ]
    .concat();
    store.run("ingest", &args);
}

/// The lines about alleles in the summary of the store and in its `VCF` export, and the samples.
fn answers(store: &Store) -> BTreeSet<String> {
    let table = store.path("rows.tsv");
    let region = ["--contig", "chr1", "--start", "0", "--end", "10000"];
    let args = [&["--mode", "summary", "--out", &table], &region[..]].concat();
    store.run("query", &args);
    let export = store.path("out.vcf");
    store.run("export", &["--format", "vcf", "--output", &export]);
    let text = [table, export].map(|path| fs::read_to_string(path).unwrap());
    let lines = text.iter().flat_map(|t| t.lines());
    lines
        .filter(|l| !l.starts_with("##"))
        .map(str::to_owned)
        .collect()
}

#[test]
fn a_half_call_of_one_caller_and_no_call_of_another_can_be_compacted() {
    let exome = file(1, 0, Some((3650, 3950)), &[(3700, "G", "0/.")]);
    let depth = file(1, 1, Some((3600, 3900)), &[(3700, "G", "./.")]);
    let [carrier, other] = [2, 3].map(|person| file(person, 0, None, &[(3700, "G", "0/1")]));
    for profile in PROFILES {
        for order in [[&carrier, &exome, &depth], [&carrier, &depth, &exome]] {
            let store = Store::init(&["--plaintext"]);
            for file in order {
                ingest(&store, profile, file);
            }
            let before = answers(&store);
            let is_listed = |line: &String| line.contains("AC=1;AN=2;") && line.contains("\t./.");
            assert!(before.iter().any(is_listed), "{profile}: {before:?}");
            store.run("compact", &["--force"]);
            assert_eq!(answers(&store), before, "{profile}");
            ingest(&store, profile, &other);
            store.run("compact", &["--force"]);
            store.run("delete", &["--shred-subject", "3"]);
            assert_eq!(answers(&store), before, "{profile}");
        }
    }
}

#[test]
fn neither_order_nor_compaction_changes_an_answer() {
    let mut state = 5;
    let mut files = Vec::new();
    for person in 1..=4 {
        for caller in 0..CALLERS.len() {
            let block = (next(&mut state, 4) != 0).then_some((3_500, 4_100));
            let mut calls = Vec::new();
            for pos in (3_600..4_000).step_by(10) {
                for alt in ["G", "T"] {
                    let gt = GENOTYPES[next(&mut state, GENOTYPES.len())];
                    if next(&mut state, 3) != 0 {
                        calls.push((pos, alt, gt));
                    }
                }
            }
            files.push(file(person, caller, block, &calls));
        }
    }
    for profile in PROFILES {
        let mut expected = None;
        for compact_halfway in [false, true] {
            for reversed in [false, true] {
                let store = Store::init(&["--plaintext"]);
                // The callers of a person come in both orders, the people in one.
                let mut files: Vec<&File> = files.iter().collect();
                files.sort_by_key(|f| {
                    let caller = if reversed { 9 - f.caller } else { f.caller };
                    (caller, f.person)
                });
                for (i, file) in files.iter().enumerate() {
                    if compact_halfway && i == files.len() / 2 {
                        store.run("compact", &["--force"]);
                    }
                    ingest(&store, profile, file);
                }
                let what = format!("{profile}, reversed {reversed}, halfway {compact_halfway}");
                let before = answers(&store);
                assert_eq!(
                    *expected.get_or_insert_with(|| before.clone()),
                    before,
                    "{what}"
                );
                store.run("compact", &["--force"]);
                assert_eq!(answers(&store), before, "{what}, compacted");
            }
        }
    }
}
