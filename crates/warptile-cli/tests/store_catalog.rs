//! End-to-end tests of the commands that show what a store holds.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::fs;
use std::io::Write as _;
use std::path::Path;
use std::process::Output;

use common::{Store, files_below, one_site_vcf, warptile};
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
    let files = files_below(Path::new(&state));
    assert!(files.contains_key("warptile_meta/regions/kit.wreg"));
    assert!(
        !files_below(Path::new(&path("store")))
            .keys()
            .any(|f| f.contains("wreg"))
    );
}
