//! End-to-end tests of `warptile samples` and of the traits and covariates it stores.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

#[path = "common/samples.rs"]
mod samples;

use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

use serde_json::{Value, json};

struct Store {
    dir: tempfile::TempDir,
}

const PEOPLE: usize = 60;

impl Store {
    fn new() -> Self {
        let store = Self {
            dir: tempfile::tempdir().unwrap(),
        };
        store.run("init", &[]);
        let mut vcf = String::from(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
        );
        for i in 0..PEOPLE {
            let _ = write!(vcf, "\tP{i}");
        }
        for (pos, step) in [(100, 3), (200, 4), (300, 7)] {
            let _ = write!(vcf, "\nchr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
            for i in 0..PEOPLE {
                vcf.push_str(if i % step == 0 { "\t0/1" } else { "\t0/0" });
            }
        }
        let vcf = store.write("cohort.vcf", &(vcf + "\n"));
        store.run("ingest", &["--input", &vcf, "--bulk-load"]);
        store
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    fn write(&self, name: &str, text: &str) -> String {
        fs::write(self.path(name), text).unwrap();
        self.path(name).to_str().unwrap().to_owned()
    }

    fn output(&self, command: &str, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_warptile"))
            .args([command, "--plaintext", "--store"])
            .arg(self.path("store"))
            .args(args)
            .output()
            .unwrap()
    }

    fn run(&self, command: &str, args: &[&str]) -> Value {
        let out = self.output(command, args);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{command} {args:?}: {err}");
        serde_json::from_slice(&out.stdout).unwrap()
    }

    fn error(&self, command: &str, args: &[&str]) -> String {
        let out = self.output(command, args);
        assert!(!out.status.success(), "{command} {args:?} succeeded");
        String::from_utf8_lossy(&out.stderr).into_owned()
    }

    fn table(&self) -> Vec<String> {
        let out = self.path("samples.out");
        self.run("samples", &["--out", out.to_str().unwrap()]);
        let text = fs::read_to_string(&out).unwrap();
        text.lines().map(|l| l.replace('\t', " ")).collect()
    }

    /// Result table of `gwas`.
    fn gwas(&self, args: &[&str]) -> String {
        let out = self.path("gwas.out");
        self.run("gwas", &[args, &["--out", out.to_str().unwrap()]].concat());
        fs::read_to_string(&out).unwrap()
    }
}

/// Case status, batch and depth of everyone.
fn attributes() -> String {
    let mut text = String::from("sample\tstatus\tbatch\tdepth\n");
    for i in 0..PEOPLE {
        let status = if i % 5 < 2 { "case" } else { "control" };
        let batch = ["b1", "b2", "b1", "b3"][i % 4];
        let _ = writeln!(text, "P{i}\t{status}\t{batch}\t{}", 30 + i * 13 % 17);
    }
    text
}

#[test]
fn columns_are_added_changed_and_removed() {
    let store = Store::new();
    let input = store.write(
        "a.tsv",
        "sample\tkit\tdepth\nP1\tidt\t31.5\nid:3\ttwist\tNA\n",
    );
    let done = store.run("samples", &["--input", &input]);
    assert_eq!(done["updated_samples"], 2);
    assert_eq!(
        done["columns"]["depth"],
        json!({"samples": 1, "min": 31.5, "max": 31.5})
    );
    assert_eq!(
        done["columns"]["kit"]["values"],
        json!({"idt": 1, "twist": 1})
    );
    let rows = store.table();
    assert_eq!(rows[0], "sample subject_id sex depth kit");
    assert_eq!(
        rows[1..4],
        ["P0 1 NA NA NA", "P1 2 NA 31.5 idt", "P2 3 NA NA twist"]
    );

    // Other samples and columns stay, and a missing value removes the old one.
    let input = store.write("b.tsv", "sample\tkit\nP1\tNA\nP5\tidt\n");
    store.run("samples", &["--input", &input]);
    let rows = store.table();
    assert!(rows.contains(&"P5 6 NA NA idt".to_owned()), "{rows:?}");
    assert!(rows.contains(&"P1 2 NA 31.5 NA".to_owned()), "{rows:?}");
    store.run("samples", &["--remove", "kit"]);
    assert_eq!(store.table()[0], "sample subject_id sex depth");
}

#[test]
fn wrong_tables_change_nothing() {
    let store = Store::new();
    let good = store.write("a.tsv", "sample\tkit\nP1\tidt\n");
    store.run("samples", &["--input", &good]);
    let before = store.table();
    for (text, message) in [
        ("sample\tkit\nP1\tx\nNOBODY\ty\n", "NOBODY"),
        ("sample\tkit\nP1\tx\nP1\ty\n", "more than once"),
        ("sample\tkit\tkit\nP1\tx\ty\n", "more than once"),
        ("sample\tsex\nP1\tM\n", "warptile ingest"),
        ("sample\tkit\nP1\tx\ty\n", "columns"),
    ] {
        let input = store.write("bad.tsv", text);
        let err = store.error("samples", &["--input", &input]);
        assert!(err.contains(message), "{text}: {err}");
    }
    let err = store.error("samples", &["--remove", "nothing"]);
    assert!(err.contains("nothing"), "{err}");
    assert_eq!(store.table(), before);
}

#[test]
fn stored_traits_equal_those_of_files() {
    let store = Store::new();
    let input = store.write("all.tsv", &attributes());
    store.run("samples", &["--input", &input]);
    let mut traits = String::from("sample\tstatus\n");
    let mut covariates = String::from("sample\tb2\tb3\tdepth\n");
    for line in attributes().lines().skip(1) {
        let cells: Vec<&str> = line.split('\t').collect();
        let is = |text: &str| u8::from(cells[2] == text);
        let _ = writeln!(traits, "{}\t{}", cells[0], u8::from(cells[1] == "case"));
        let _ = writeln!(
            covariates,
            "{}\t{}\t{}\t{}",
            cells[0],
            is("b2"),
            is("b3"),
            cells[3]
        );
    }
    let traits = store.write("traits.tsv", &traits);
    let covariates = store.write("covariates.tsv", &covariates);
    let stored = store.gwas(&[
        "--traits",
        "status",
        "--case-control",
        "--covar-names",
        "batch,depth",
    ]);
    let files = ["--phenotypes", &traits, "--covariates", &covariates];
    let files = store.gwas(&[&files[..], &["--case-control"]].concat());
    assert_eq!(stored, files);
    assert_eq!(stored.lines().count(), 4);
}

#[test]
fn a_batch_of_only_cases_is_named() {
    let store = Store::new();
    let text = attributes().replace("\tb3\t", "\tb1\t");
    let text = text.replace("P0\tcase\tb1", "P0\tcase\tb9");
    let input = store.write("all.tsv", &text);
    store.run("samples", &["--input", &input]);
    let args = ["--traits", "status", "--case-control", "--covar-names"];
    let err = store.error("gwas", &[&args[..], &["batch"]].concat());
    assert!(err.contains("batch=b9 (cases: 1, controls: 0)"), "{err}");
    store.run("gwas", &[&args[..], &["depth"]].concat());
    let err = store.error("gwas", &[&args[..], &["centre"]].concat());
    assert!(err.contains("batch, depth, status, sex"), "{err}");
}

#[test]
fn attributes_go_with_the_subject() {
    let store = Store::new();
    let input = store.write("a.tsv", "sample\tstatus\nP1\tsecret-status\nP2\tother\n");
    store.run("samples", &["--input", &input]);
    store.run("delete", &["--shred-subject", "2"]);
    let file = samples::samples_text(&store.path("store"));
    assert!(!file.contains("secret-status") && file.contains("other"));
}

#[test]
fn a_run_record_names_what_was_used_and_no_path() {
    let store = Store::new();
    let input = store.write("all.tsv", &attributes());
    let record = store.path("samples-ro-crate-metadata.json");
    let record = record.to_str().unwrap();
    store.run("samples", &["--input", &input, "--run-record", record]);
    let out = store.path("gwas.tsv");
    let gwas = store.path("gwas-ro-crate-metadata.json");
    let options = ["--traits", "depth", "--out", out.to_str().unwrap()];
    let options = [&options[..], &["--run-record", gwas.to_str().unwrap()]].concat();
    store.run("gwas", &options);
    for (record, action, file) in [
        (record, "object", "all.tsv"),
        (gwas.to_str().unwrap(), "result", "gwas.tsv"),
    ] {
        let text = fs::read_to_string(record).unwrap();
        assert!(!text.contains(store.dir.path().to_str().unwrap()), "{text}");
        let json: Value = serde_json::from_str(&text).unwrap();
        let graph = json["@graph"].as_array().unwrap();
        let entity = |id: &str| graph.iter().find(|e| e["@id"] == id).unwrap();
        let size = fs::metadata(store.path(file)).unwrap().len().to_string();
        assert_eq!(entity(file)["contentSize"], size);
        assert_eq!(entity(file)["sha256"].as_str().unwrap().len(), 64);
        let links = entity("#run")[action].as_array().unwrap();
        assert!(links.contains(&json!({ "@id": file })), "{links:?}");
    }
    let text = fs::read_to_string(&gwas).unwrap();
    // Defaults are recorded too.
    assert!(
        text.contains("\"--format\"") && text.contains("\"tsv\""),
        "{text}"
    );
}

#[test]
fn a_table_changes_only_the_files_of_its_persons() {
    let store = Store::new();
    let header = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
                  ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
                  #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tfar\n";
    let far = format!("{header}chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n");
    let far = store.write("far.vcf", &far);
    let ids = ["--subject-id", "70000", "--callset-id", "70000"];
    store.run("ingest", &[&["--input", &far][..], &ids].concat());
    let written = || {
        let files = fs::read_dir(store.path("store/warptile_meta/samples")).unwrap();
        let files = files.map(|f| f.unwrap());
        let files = files.map(|f| (f.file_name(), f.metadata().unwrap().modified().unwrap()));
        files.collect::<std::collections::BTreeMap<_, _>>()
    };
    let before = written();
    assert_eq!(before.len(), 2);

    let input = store.write("a.tsv", "sample\tbatch\nfar\tb9\n");
    store.run("samples", &["--input", &input]);
    let after = written();
    let kept: Vec<_> = before
        .iter()
        .filter(|(f, t)| after.get(*f) == Some(t))
        .collect();
    assert_eq!(kept.len(), 1);
    assert_eq!(after.len(), 2);

    // The same values again write nothing.
    store.run("samples", &["--input", &input]);
    assert_eq!(written(), after);
}
