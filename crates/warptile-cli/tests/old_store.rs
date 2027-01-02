//! Counts of a store written by an older release are never given without a warning.
//!
//! `fixtures/store_9c19180.json` maps the paths of a store to their bytes in hex. Commit `9c19180`
//! wrote it with `init --plaintext` and `ingest --plaintext --bulk-load --subject-id 1
//! --callset-id 1` from `chr1:100 A>G` (`GT:GQ:DP` `0/1:50:30`, `0/0:10:8`, `0/0:50:30`) and
//! `chr1:200 C>T` (`GT` `0/1`, `0/0`, `0/0`) of alice, bob and carol.
//!
//! Commit `0857bac` wrote `fixtures/store_0857bac.json` in the same way from [`FOUR_WINDOWS`]. It is
//! the last one that made files for each window.
//!
//! Commit `b2462c4` (version 0.6.2) wrote `fixtures/store_b2462c4*.json` with `ingest --subject-id 1
//! --callset-id 1` from [`COPY_NUMBERS`], in `clinical-dual` and `locus-bcf`.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use common::{HEADER, Store, files_below};
use serde_json::Value;

fn old_store() -> Store {
    store_of(include_str!("fixtures/store_9c19180.json"))
}

fn store_of(fixture: &str) -> Store {
    let store = Store::init(&["--plaintext"]);
    let root = store.path("store");
    fs::remove_dir_all(&root).unwrap();
    let files: BTreeMap<String, String> = serde_json::from_str(fixture).unwrap();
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
    // Pages of the vectors, by the first letter of their names in hex digits: `s` or `g`.
    let vectors = |kind: &str| {
        let files = files_below(Path::new(&store.path("store")));
        let pages = files.into_keys().filter(|f| f.contains(kind));
        pages.count()
    };
    assert_eq!((vectors("k766563/k73"), vectors("k766563/k67")), (1, 0));
    let (_, data, policy) = run(&store, "ingest", &args);
    assert!(vectors("k766563/k67") > 0);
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
    assert_eq!(status["ingest_rules_version"], 3);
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
    assert_eq!(status["ingest_rules_version"], 3);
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
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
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

/// Windows of the four sites, and the genotypes of alice, bob and carol.
const FOUR_WINDOWS: [(u32, [&str; 3]); 4] = [
    (0, ["0/1", "0/0", "1/1"]),
    (1, ["0/0", "0|1", "0/0"]),
    (300, ["./.", "0/1", "0/0"]),
    (301, ["1/1", "0/0", "0/1"]),
];

/// Reads the counts and the genotypes of a store.
fn everything(store: &Store) -> [String; 2] {
    let [table, export] = ["rows.tsv", "out.vcf"].map(|name| store.path(name));
    store.run("query", &["--mode", "summary", "--out", &table]);
    store.run("export", &["--format", "vcf", "--output", &export]);
    [table, export].map(|path| fs::read_to_string(path).unwrap())
}

/// The first change moves the catalog of a store with files per window to pages of many windows. Tiles
/// stay where they are until they change.
#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn a_store_with_files_per_window_gets_packed_objects() {
    let vcf = |names: &str, dave: bool| {
        let mut text =
            format!("{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{names}\n");
        for (window, calls) in FOUR_WINDOWS {
            let pos = window * 65_536 + 100;
            let calls = calls.iter().zip([":50:30", ":40:20", ":45:25"]);
            let calls = calls.map(|(gt, rest)| format!("\t{gt}{rest}"));
            let calls = if dave {
                "\t0/1:33:21".to_owned()
            } else {
                calls.collect()
            };
            if !dave || window == 300 {
                let site = format!("chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP{calls}\n");
                text.push_str(&site);
            }
        }
        text
    };
    let store = store_of(include_str!("fixtures/store_0857bac.json"));
    let fresh = Store::init(&["--plaintext"]);
    let all = fresh.write("all.vcf", &vcf("alice\tbob\tcarol", false));
    let ids = ["--subject-id", "1", "--callset-id", "1", "--bulk-load"];
    fresh.run("ingest", &[&["--input", all.as_str()][..], &ids].concat());
    let before = everything(&fresh);
    assert_eq!(everything(&store), before);

    let ids = ["--subject-id", "4", "--callset-id", "4", "--bulk-load"];
    let dave = fresh.write("dave.vcf", &vcf("dave", true));
    let add = [&["--input", dave.as_str()][..], &ids].concat();
    fresh.run("ingest", &add);
    let after = everything(&fresh);
    assert_ne!(after, before);
    for point in 1.. {
        let copy = store.duplicate();
        let finished = !copy.crash("ingest", &add, point);
        let found = everything(&copy);
        assert!(found == before || found == after, "point {point}");
        if finished {
            assert_eq!(found, after);
            break;
        }
    }

    store.run("ingest", &add);
    let names = |extension: &str| {
        let files = common::files_below(Path::new(&store.path("store/data"))).into_keys();
        files.filter(|name| name.ends_with(extension)).count()
    };
    assert_eq!((names(".wtl"), names(".wtls")), (3, 1));
    for store in [&store, &fresh] {
        store.run("delete", &["--shred-subject", "2"]);
        store.run("compact", &["--force"]);
    }
    assert_eq!(everything(&store), everything(&fresh));
    assert_eq!(
        (names(".wtl"), names(".wtl.col"), names(".wsum")),
        (0, 0, 0)
    );
}

/// The no-call of alice became `0/1` in version 0.6.2.
const COPY_NUMBERS: &str = include_str!("fixtures/store_b2462c4.vcf");

fn genotypes(store: &Store) -> Vec<String> {
    let out = store.path("out.vcf");
    store.run("export", &["--format", "vcf", "--output", &out]);
    let text = fs::read_to_string(&out).unwrap();
    let rows = text.lines().filter(|l| !l.starts_with('#'));
    let gt = |field: &str| field.split(':').next().unwrap().to_owned();
    rows.map(|l| l.split('\t').skip(9).map(gt).collect::<Vec<_>>().join(" "))
        .collect()
}

/// What the warning and the changelog advise works, also if it is interrupted.
#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn the_same_file_with_make_current_repairs_genotypes_of_older_rules() {
    for fixture in [
        include_str!("fixtures/store_b2462c4.json"),
        include_str!("fixtures/store_b2462c4_locus_bcf.json"),
    ] {
        let store = store_of(fixture);
        let warnings = |store: &Store| {
            let out = store.output("query", &SUMMARY);
            let stderr = String::from_utf8(out.stderr).unwrap();
            stderr
                .matches("ingest each VCF or BCF file again with --make-current")
                .count()
        };
        assert_eq!(genotypes(&store), ["0/1 0/1", "0/1 0/0"]);
        assert_eq!(warnings(&store), 1);
        for point in 1.. {
            let copy = store.duplicate();
            let vcf = copy.write("cn.vcf", COPY_NUMBERS);
            let again = ["--input", vcf.as_str(), "--make-current"];
            let finished = !copy.crash("ingest", &again, point);
            copy.run("ingest", &again);
            assert_eq!(genotypes(&copy), ["./. 0/1", "0/1 0/0"], "point {point}");
            assert_eq!(warnings(&copy), 0, "point {point}");
            if finished {
                let status = copy.run("ingest", &again);
                assert_eq!(status["status"], "unchanged");
                // The former callsets can still become current, with their genotypes.
                copy.run("callsets", &["--use", "1"]);
                assert_eq!(genotypes(&copy), ["0/1 0/1", "0/1 0/0"]);
                break;
            }
        }
    }
}
