//! Counts of a store written by an older release are never given without a warning.
//!
//! `fixtures/store_9c19180.json` maps the paths of a store to their bytes in hex. Commit `9c19180`
//! wrote it with `init --plaintext` and `ingest --plaintext --bulk-load --subject-id 1
//! --callset-id 1` from `chr1:100 A>G` (`GT:GQ:DP` `0/1:50:30`, `0/0:10:8`, `0/0:50:30`) and
//! `chr1:200 C>T` (`GT` `0/1`, `0/0`, `0/0`) of alice, bob and carol.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use common::{HEADER, Store};
use serde_json::Value;

fn old_store() -> Store {
    let store = Store::init(&["--plaintext"]);
    let root = store.path("store");
    fs::remove_dir_all(&root).unwrap();
    let files: BTreeMap<String, String> =
        serde_json::from_str(include_str!("fixtures/store_9c19180.json")).unwrap();
    for (name, hex) in files {
        let path = Path::new(&root).join(name);
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        let bytes: Vec<u8> = (0..hex.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
            .collect();
        fs::write(path, bytes).unwrap();
    }
    store
}

/// Runs a command that must succeed. Returns its status and how often it warned about old data and
/// about the saved policy.
fn run(store: &Store, command: &str, args: &[&str]) -> (Value, usize, usize) {
    let out = store.output(command, args);
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(out.status.success(), "{command}: {stderr}");
    let count = |text: &str| stderr.matches(text).count();
    let status = serde_json::from_slice(&out.stdout).unwrap();
    (
        status,
        count("data ingested by an older release"),
        count("the policy saved in this store"),
    )
}

const SUMMARY: [&str; 8] = [
    "--mode", "summary", "--contig", "chr1", "--start", "0", "--end", "1000",
];

#[test]
fn every_report_on_an_old_store_warns_and_states_its_basis() {
    let store = old_store();
    let traits = store.write("traits.tsv", "sample\tt\nalice\t1\nbob\t2\ncarol\t4\n");
    let weights = store.write("weights.tsv", "t\tchr1\t100\tA\tG\t1\n");
    let vcf = store.path("out.vcf");
    let an = ["--contig", "chr1", "--pos", "99"];
    let lax = ["--min-gq", "0"];
    // Command, arguments, smallest GQ, and whether to warn about the policy.
    let cases: [(&str, Vec<&str>, u64, usize); 7] = [
        ("query", SUMMARY.to_vec(), 20, 1),
        ("query", [&SUMMARY[..], &lax].concat(), 0, 0),
        ("an", an.to_vec(), 20, 1),
        ("an", [&an[..], &lax].concat(), 0, 0),
        ("gwas", vec!["--phenotypes", &traits], 20, 1),
        ("prs", vec!["--weights", &weights], 20, 1),
        // An export counts every call whatever the policy says.
        ("export", vec!["--format", "vcf", "--output", &vcf], 0, 0),
    ];
    for (command, args, min_gq, policy_warnings) in cases {
        let (status, data, policy) = run(&store, command, &args);
        assert_eq!((data, policy), (1, policy_warnings), "{command} {args:?}");
        assert_eq!(status["ingest_rules_version"], 0, "{command}: {status}");
        assert_eq!(status["policy"]["min_gq"], min_gq, "{command}: {status}");
        assert_eq!(status["policy"]["min_dp"], 1, "{command}: {status}");
    }
    // At 100 bob has GQ 10; at 200 bob and carol have no GQ, which the old release did not count.
    assert_eq!(run(&store, "query", &SUMMARY).0["total_an"], 4 + 2);
    let every_gq = [&SUMMARY[..], &lax].concat();
    assert_eq!(run(&store, "query", &every_gq).0["total_an"], 6 + 2);
}

#[test]
fn data_added_to_an_old_store_does_not_hide_the_old_data() {
    let store = old_store();
    let vcf = store.write(
        "dave.vcf",
        &format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdave\n\
             chr1\t200\t.\tC\tT\t.\tPASS\t.\tGT\t0/0\n"
        ),
    );
    let args = ["--input", &vcf, "--subject-id", "4", "--callset-id", "4"];
    let (_, data, policy) = run(&store, "ingest", &args);
    assert_eq!((data, policy), (1, 1));
    let every_gq = [&SUMMARY[..], &["--min-gq", "0"]].concat();
    let (status, data, _) = run(&store, "query", &every_gq);
    assert_eq!((status["total_an"].as_u64(), data), (Some(6 + 4), 1));
    store.run("compact", &["--force"]);
    assert_eq!(run(&store, "query", &every_gq).0["ingest_rules_version"], 0);

    // Only new data is left.
    for callset in ["1", "2", "3"] {
        store.run("delete", &["--callset-id", callset]);
    }
    let (status, data, policy) = run(&store, "query", &SUMMARY);
    assert_eq!((data, policy), (0, 1), "{status}");
    assert_eq!(status["ingest_rules_version"], 1);
}

#[test]
fn a_new_store_does_not_warn() {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write(
        "in.vcf",
        &format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\talice\tbob\n\
             chr1\t200\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\t0/0\n"
        ),
    );
    assert_eq!(run(&store, "ingest", &["--input", &vcf]).1, 0);
    let (status, data, policy) = run(&store, "query", &SUMMARY);
    assert_eq!((data, policy), (0, 0));
    assert_eq!(status["total_an"], 4);
    assert_eq!(status["ingest_rules_version"], 1);
    assert_eq!(status["policy"]["min_gq"], 0);
}

/// A store without records of its input files shows them as missing and can be written to.
#[test]
fn callsets_of_an_old_store_have_no_input_file() {
    let store = old_store();
    let rows = |args: &[&str]| {
        let found = store.run("callsets", &[args, &["--json"]].concat());
        let rows = found["callsets"].as_array().unwrap().iter();
        let of = |r: &Value, name: &str| r[name].as_str().unwrap_or("NA").to_owned();
        let rows = rows.map(|r| ["sample", "callset_id", "file", "sha256"].map(|c| of(r, c)));
        rows.map(|r| r.join(" ")).collect::<Vec<_>>()
    };
    assert_eq!(rows(&[]), ["alice 1 NA NA", "bob 2 NA NA", "carol 3 NA NA"]);
    assert_eq!(rows(&["--all"]).len(), 3);
    let vcf = store.write("dave.vcf", &common::one_site_vcf("dave", 100));
    store.run("ingest", &["--input", &vcf, "--subject-id", "4"]);
    store.run("delete", &["--shred-subject", "2"]);
    let found = rows(&[]);
    assert_eq!(found[..2], ["alice 1 NA NA", "carol 3 NA NA"]);
    assert!(found[2].starts_with("dave 4 dave.vcf "), "{found:?}");
}

/// The first change of an old store replaces its records of persons, and nothing is lost.
#[test]
fn an_old_store_gets_compact_records_when_it_changes() {
    let store = old_store();
    let root = store.path("store");
    let has = |part: &str| {
        let files = common::files_below(Path::new(&root)).into_iter();
        let mut contents = files.map(|(_, bytes)| bytes);
        contents.any(|b| b.windows(part.len()).any(|w| w == part.as_bytes()))
    };
    let rows = |store: &Store| store.run("callsets", &["--all", "--json"])["callsets"].clone();
    let before = rows(&store);
    assert!(has("\"callset_id\"") && has("\"sample_name\""));

    // Interrupted at any point, the store has all persons.
    for point in 1.. {
        let copy = store.duplicate();
        let finished = !copy.crash("compact", &[], point);
        assert_eq!(rows(&copy), before, "point {point}");
        copy.run("compact", &[]);
        assert_eq!(rows(&copy), before, "point {point}");
        if finished {
            break;
        }
    }

    store.run("compact", &["--force"]);
    assert_eq!(rows(&store), before);
    store.run("samples", &["--out", &store.path("table.tsv")]);
    let table = fs::read_to_string(store.path("table.tsv")).unwrap();
    assert!(
        ["alice", "bob", "carol"]
            .iter()
            .all(|name| table.contains(name))
    );

    store.run("delete", &["--shred-subject", "2"]);
    assert!(!has("\"callset_id\"") && !has("\"sample_name\""));
    for (name, bytes) in common::contents_below(Path::new(&root)) {
        assert!(!bytes.windows(3).any(|w| w == b"bob"), "{name}");
    }
}
