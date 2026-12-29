//! End-to-end tests of the commands that show what a store holds.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::fs;
use std::io::Write as _;
use std::path::Path;
use std::process::Output;

use common::{Store, contents_below, files_below, one_site_vcf, warptile};
use serde_json::{Value, json};

/// Standard output of a command that must succeed, as lines.
fn lines(out: &Output) -> Vec<String> {
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{err}");
    let text = String::from_utf8(out.stdout.clone()).unwrap();
    text.lines().map(str::to_owned).collect()
}

/// The cells of a line, which are separated by at least two spaces.
fn cells(line: &str) -> Vec<&str> {
    let cells = line.split("  ").map(str::trim);
    cells.filter(|c| !c.is_empty()).collect()
}

fn ingest_one(store: &Store) {
    let vcf = store.write("a.vcf", &one_site_vcf("alice", 100));
    store.run("ingest", &["--input", &vcf]);
}

#[test]
fn region_sets_are_added_listed_replaced_and_removed() {
    let store = Store::init(&["--plaintext"]);
    ingest_one(&store);
    let table = lines(&store.output("regions", &[]));
    assert!(table[0].starts_with("no region sets"), "{table:?}");

    let text = "1\t150\t250\tb\nchr1\t100\t200\ta\nX\t5\t9\nchrUn_7\t1\t5\n";
    let exome = store.write("exome.bed", text);
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    gz.write_all(b"chr1\t0\t1000\n").unwrap();
    let panel = store.path("panel.bed.gz");
    fs::write(&panel, gz.finish().unwrap()).unwrap();
    let (exome, panel) = (format!("exome_v8={exome}"), format!("panel={panel}"));
    let table = lines(&store.output("regions", &["--add", &exome, "--add", &panel]));
    assert_eq!(
        cells(&table[0]),
        ["NAME", "INTERVALS", "BASES", "CONTIGS", "FILE", "SHA-256"]
    );
    assert_eq!(
        cells(&table[1])[..5],
        ["exome_v8", "2", "154", "2", "exome.bed"]
    );
    assert_eq!(
        cells(&table[2])[..5],
        ["panel", "1", "1,000", "1", "panel.bed.gz"]
    );
    assert_eq!(
        table[3],
        "exome_v8: left out intervals on contigs that the store does not know: chrUn_7 (1)"
    );
    let found = store.run("regions", &["--json"]);
    let first = &found["regions"][0];
    assert_eq!(first["contigs"], json!(["chr1", "chrX"]));
    assert_eq!(first["unknown_contigs"], json!({ "chrUn_7": 1 }));
    assert_eq!(first["sha256"].as_str().unwrap().len(), 64);

    // Nothing changes if one of the files is malformed, and the line is named.
    let bad = store.write("bad.bed", "chr1\t1\t2\nchr1\tx\t2\n");
    let bad = format!("panel={bad}");
    let good = format!("new={}", store.path("exome.bed"));
    let err = store.fail(
        "regions",
        &["--remove", "exome_v8", "--add", &good, "--add", &bad],
    );
    assert!(err.contains("bad.bed line 2"), "{err}");
    assert_eq!(store.run("regions", &["--json"]), found);

    let err = store.fail("regions", &["--remove", "exome"]);
    assert!(err.contains("the store has: exome_v8, panel."), "{err}");
    for add in ["../x=a.bed", "=a.bed", "x"] {
        store.fail("regions", &["--add", add]);
    }
    let again = exome.replace("exome_v8=", "panel=");
    let args = ["--remove", "exome_v8", "--add", &again, "--json"];
    let left = store.run("regions", &args);
    assert_eq!(left["regions"].as_array().unwrap().len(), 1);
    assert_eq!(left["regions"][0]["name"], "panel");
    assert_eq!(left["regions"][0]["bases"], 154);

    // A damaged set is named, and can be added again.
    let file = store.path("store/warptile_meta/regions/panel.wreg");
    let mut bytes = fs::read(&file).unwrap();
    *bytes.last_mut().unwrap() ^= 1;
    fs::write(&file, bytes).unwrap();
    let err = store.fail("regions", &[]);
    assert!(err.contains("panel.wreg is damaged"), "{err}");
    assert_eq!(store.run("regions", &["--add", &again, "--json"]), left);

    // Erasing a subject leaves the sets alone.
    store.run("delete", &["--shred-subject", "1"]);
    assert_eq!(store.run("regions", &["--json"]), left);
}

#[test]
fn a_run_record_names_region_files_without_their_directory() {
    let store = Store::init(&["--plaintext"]);
    let bed = store.write("kit.bed", "chr1\t1\t2\n");
    let record = store.path("record.json");
    let add = format!("kit={bed}");
    store.run(
        "regions",
        &["--add", &add, "--json", "--run-record", &record],
    );
    let text = fs::read_to_string(&record).unwrap();
    assert!(
        text.contains("kit=kit.bed") && !text.contains(&bed),
        "{text}"
    );
    let record: Value = serde_json::from_str(&text).unwrap();
    let graph = record["@graph"].as_array().unwrap();
    assert!(
        graph
            .iter()
            .any(|e| e["@id"] == "kit.bed" && e["sha256"].is_string())
    );
}

/// A store given as a URI, with its metadata in a directory of its own.
#[test]
fn region_sets_are_kept_in_the_local_state_directory() {
    let dir = tempfile::tempdir().unwrap();
    let path = |name: &str| dir.path().join(name).to_str().unwrap().to_owned();
    let uri = format!("file://{}", path("store"));
    let state = path("state");
    let run = |command: &str, args: &[&str]| {
        let access = ["--plaintext", "--store", &uri, "--local-state-dir", &state];
        lines(&warptile(&[&[command], &access[..], args].concat()))
    };
    run("init", &[]);
    fs::write(path("kit.bed"), "chr1\t1\t2\n").unwrap();
    run("regions", &["--add", &format!("kit={}", path("kit.bed"))]);
    assert_eq!(cells(&run("regions", &[])[1])[0], "kit");
    fs::write(path("alice.vcf"), one_site_vcf("alice", 100)).unwrap();
    run(
        "ingest",
        &["--input", &path("alice.vcf"), "--label", "first"],
    );
    assert!(run("callsets", &[])[1].contains("  first  alice.vcf  "));
    assert!(run("fields", &["kit"])[1].contains("1 regions, 1 bases, from kit.bed"));
    assert!(!holds(&path("store"), "alice.vcf"));
    let files = files_below(Path::new(&state));
    assert!(files.contains_key("warptile_meta/regions/kit.wreg"));
    assert!(
        !files_below(Path::new(&path("store")))
            .keys()
            .any(|f| f.contains("wreg"))
    );
}

const TWO: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\talice\tbob\n\
                   chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/1\n";

/// Rows of the tab-separated table, without the header and the date.
fn callsets(store: &Store, args: &[&str]) -> Vec<String> {
    let out = store.path("callsets.tsv");
    store.run("callsets", &[&["--out", &out], args].concat());
    let text = fs::read_to_string(&out).unwrap();
    let rows = text.lines().map(|line| {
        let mut cells: Vec<&str> = line.split('\t').collect();
        assert_eq!(cells.len(), 11, "{line}");
        cells.remove(9);
        cells.join(" ")
    });
    let mut rows: Vec<String> = rows.collect();
    assert_eq!(
        rows.remove(0),
        "subject_id sample callset_id technology partition status replaces label file sha256"
    );
    rows
}

/// SHA-256 as `sha256sum` prints it.
fn sha256(path: &str) -> String {
    let out = std::process::Command::new("sha256sum")
        .arg(path)
        .output()
        .unwrap();
    String::from_utf8(out.stdout).unwrap()[..64].to_owned()
}

#[test]
fn callsets_name_the_file_they_were_read_from() {
    for bulk in [true, false] {
        let store = Store::init(&["--plaintext"]);
        let cohort = store.write("cohort.vcf", &format!("{}{TWO}", common::HEADER));
        let args = [
            "--input",
            &cohort,
            "--modality",
            "srs-wgs",
            "--label",
            "first run",
        ];
        let bulk: &[&str] = if bulk { &["--bulk-load"] } else { &[] };
        store.run("ingest", &[&args, bulk].concat());
        let exome = store.write("exome.vcf", &one_site_vcf("bob", 100));
        let args = [
            "--input",
            &exome,
            "--subject-id",
            "2",
            "--modality",
            "srs-wes",
        ];
        store.run("ingest", &args);
        let redone = store.write("redone.vcf", &one_site_vcf("bob", 200));
        let ids = [
            "--old-callset-id",
            "2",
            "--new-callset-id",
            "7",
            "--input",
            &redone,
        ];
        store.run(
            "replace",
            &[&ids[..], &["--label", "2026-reanalysis"]].concat(),
        );
        store.run("delete", &["--callset-id", "3"]);

        let [first, second, third] = [&cohort, &exome, &redone].map(|f| sha256(f));
        let active = [
            format!("1 alice 1 srs-wgs germline active NA first run cohort.vcf {first}"),
            format!("2 bob 7 srs-wgs germline active 2 2026-reanalysis redone.vcf {third}"),
        ];
        assert_eq!(callsets(&store, &[]), active);
        assert_eq!(callsets(&store, &["--sample", "bob"]), active[1..]);
        assert_eq!(
            callsets(&store, &["--sample", "id:2", "--all"]),
            [
                format!("2 bob 2 srs-wgs germline replaced NA first run cohort.vcf {first}"),
                active[1].clone(),
                format!("2 bob 3 srs-wes germline deleted NA NA exome.vcf {second}"),
            ]
        );
        let err = store.fail("callsets", &["--sample", "carol"]);
        assert!(err.contains("carol"), "{err}");
    }
}

#[test]
fn callsets_are_shown_as_a_table_and_as_json() {
    let store = Store::init(&["--plaintext"]);
    let table = lines(&store.output("callsets", &[]));
    assert!(table[0].starts_with("no callsets"), "{table:?}");
    ingest_one(&store);
    let table = lines(&store.output("callsets", &[]));
    assert_eq!(table.len(), 2);
    assert_eq!(
        cells(&table[0])[..3],
        ["SUBJECT ID", "SAMPLE", "CALLSET ID"]
    );
    let row = cells(&table[1]);
    assert_eq!(
        row[..9],
        [
            "1", "alice", "1", "hifi-wgs", "germline", "active", "-", "-", "a.vcf"
        ]
    );
    let found = store.run("callsets", &["--json"]);
    let first = &found["callsets"][0];
    assert!(first["imported"].as_str().unwrap().starts_with(row[9]));
    assert_eq!(&first["sha256"].as_str().unwrap()[..12], row[10]);
    assert_eq!(first["label"], Value::Null);

    // With standard output taken by the table, the status goes to standard error.
    let out = store.output("callsets", &["--out", "-"]);
    assert!(String::from_utf8_lossy(&out.stderr).contains("\"callsets\": 1"));
    assert!(lines(&out)[0].starts_with("subject_id\tsample\t"));

    let vcf = store.path("a.vcf");
    let err = store.fail("ingest", &["--input", &vcf, "--label", "a\tb"]);
    assert!(err.contains("tabs"), "{err}");
}

#[test]
fn a_damaged_record_of_the_inputs_is_named_and_can_be_done_without() {
    let store = Store::init(&["--plaintext"]);
    ingest_one(&store);
    let file = store.path("store/warptile_meta/callsets.wmeta");
    let mut bytes = fs::read(&file).unwrap();
    bytes[40] ^= 1;
    fs::write(&file, bytes).unwrap();
    let err = store.fail("callsets", &[]);
    assert!(err.contains("callsets.wmeta is damaged"), "{err}");
    fs::remove_file(&file).unwrap();
    let rows = callsets(&store, &[]);
    assert_eq!(rows, ["1 alice 1 hifi-wgs germline active NA NA NA NA"]);
}

/// Whether a file below `dir` contains `text`.
fn holds(dir: &str, text: &str) -> bool {
    let files = contents_below(Path::new(dir));
    let mut contents = files.values();
    contents.any(|b| b.windows(text.len()).any(|w| w == text.as_bytes()))
}

/// Erases a subject whose name is in a file name and a label, with a crash at every point.
#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn erasure_removes_file_names_and_labels() {
    let full = Store::init(&["--plaintext"]);
    ingest_one(&full);
    let vcf = full.write("Zoe_Example.vcf", &one_site_vcf("p2", 100));
    let args = ["--input", &vcf, "--subject-id", "2", "--label", "Zoe E."];
    full.run("ingest", &args);
    let vcf = full.write("Zoe_Example2.vcf", &one_site_vcf("p2", 200));
    let args = [
        "--old-callset-id",
        "2",
        "--new-callset-id",
        "3",
        "--input",
        &vcf,
    ];
    full.run("replace", &args);
    let known = callsets(&full, &["--sample", "id:1"]);
    assert!(holds(&full.path("store"), "Zoe_Example"));
    assert!(holds(&full.path("store"), "Zoe E."));

    let mut crashes = 0;
    for point in 1.. {
        let store = full.duplicate();
        let shred = ["--shred-subject", "2"];
        if !store.crash("delete", &shred, point) {
            break;
        }
        crashes = point;
        let pending = store.path("store/warptile_meta/pending_erasure.bin");
        if Path::new(&pending).exists() {
            store.run("compact", &[]);
        } else {
            store.run("delete", &shred);
        }
        // Three letters alone also occur by chance in compressed data.
        for name in ["Zoe_Example", "Zoe E."] {
            assert!(
                !holds(&store.path("store"), name),
                "{name} at point {point}"
            );
        }
        let erased = |id: u8| format!("2 NA {id} hifi-wgs germline erased");
        let rows = callsets(&store, &["--all"]);
        assert_eq!(rows[0], known[0]);
        for (row, id) in rows[1..].iter().zip([2, 3]) {
            assert_eq!(*row, format!("{} NA NA NA NA", erased(id)));
        }
    }
    assert!(crashes > 10, "only {crashes} crash points");
}

/// Whatever callsets an interrupted replacement leaves have the record of their own file.
#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn an_interrupted_replacement_keeps_the_right_records() {
    let full = Store::init(&["--plaintext"]);
    ingest_one(&full);
    let vcf = full.write("b.vcf", &one_site_vcf("alice", 200));
    let replace = [
        "--old-callset-id",
        "1",
        "--new-callset-id",
        "2",
        "--input",
        &vcf,
    ];
    let mut outcomes = std::collections::BTreeSet::new();
    for point in 1.. {
        let store = full.duplicate();
        if !store.crash("replace", &replace, point) {
            break;
        }
        for finished in [false, true] {
            if finished {
                store.run("compact", &[]);
            }
            let rows = callsets(&store, &[]);
            assert_eq!(rows.len(), 1);
            let row: Vec<&str> = rows[0].split(' ').collect();
            assert!(
                matches!((row[2], row[8]), ("1", "a.vcf") | ("2", "b.vcf")),
                "point {point}: {row:?}"
            );
            outcomes.insert(row[2].to_owned());
        }
    }
    assert_eq!(outcomes.len(), 2);
}
