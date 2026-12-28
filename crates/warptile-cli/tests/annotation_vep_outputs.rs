//! `warptile annotate` with the outputs of VEP other than `VCF`.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::fs;

use common::Store;

fn fixture(name: &str) -> String {
    let dir = env!("CARGO_MANIFEST_DIR");
    format!("{dir}/tests/fixtures/vep_rs/outputs.{name}")
}

fn store() -> Store {
    let store = Store::init(&["--plaintext"]);
    let input = fixture("input.vcf");
    store.run("ingest", &["--input", &input, "--subject-id", "1"]);
    store
}

const FIELDS: [&str; 4] = [
    "--fields",
    "DISTANCE,STRAND",
    "--text-fields",
    "HGVSc,HGVSp,Codons",
];

/// All that a query says about the alleles after an import of `file`.
fn annotated(store: &Store, file: &str, options: &[&str]) -> String {
    let (input, out) = (fixture(file), store.path("out.tsv"));
    let import = ["--input", &input];
    store.run("annotate", &[&import[..], &FIELDS, options].concat());
    let args = [
        "--mode",
        "summary",
        "--annotation",
        "default",
        "--out",
        &out,
    ];
    store.run("query", &args);
    fs::read_to_string(&out).unwrap()
}

#[test]
fn all_outputs_of_vep_say_the_same() {
    let store = store();
    let all = annotated(&store, "vcf.gz", &[]);
    for text in [
        "feature_truncation",
        "transcript_amplification",
        "ENST00000000002",
    ] {
        assert!(all.contains(text), "{text}: {all}");
    }
    for options in [&[][..], &["--transcripts-with", "HGVSc"]] {
        let vcf = annotated(&store, "vcf.gz", options);
        assert!(vcf.contains("frameshift_variant"), "{vcf}");
        for file in ["json.gz", "tab.gz", "parquet", "parquet/part-00000.parquet"] {
            assert_eq!(annotated(&store, file, options), vcf, "{file} {options:?}");
        }
    }
}

#[test]
fn a_table_must_state_the_alleles() {
    let store = store();
    let named = fixture("named.tab.gz");
    let error = store.fail("annotate", &["--input", &named]);
    assert!(error.contains("--uploaded_allele"), "{error}");
}

#[test]
fn a_field_without_values_is_named() {
    let store = store();
    let json = fixture("json.gz");
    let out = store.output(
        "annotate",
        &["--input", &json, "--fields", "CADD_PHRED,DISTANCE"],
    );
    let log = String::from_utf8(out.stderr).unwrap();
    assert!(
        out.status.success() && log.contains("no value of CADD_PHRED"),
        "{log}"
    );
}

/// A program that takes the options of VEP, keeps its input as `seen.vcf` and writes `end`.
#[cfg(unix)]
fn program(store: &Store, end: &str) -> String {
    use std::os::unix::fs::PermissionsExt as _;
    let path = store.write(
        "vep.sh",
        &format!(
            "#!/bin/sh\nout=$(dirname \"$0\")\necho \"$@\" > $out/seen.txt\n\
             while [ \"$1\" != --input_file ]; do shift; done\ncp \"$2\" $out/seen.vcf\n\
             gzip -dc {}\n{end}\n",
            fixture("vcf.gz")
        ),
    );
    fs::set_permissions(&path, fs::Permissions::from_mode(0o755)).unwrap();
    path
}

#[cfg(unix)]
#[test]
fn a_program_annotates_the_alleles_of_the_store() {
    let store = store();
    let expected = annotated(&store, "vcf.gz", &[]);
    let vep = program(&store, "exit 0");
    let options = ["--vep", &vep, "--", "--cache", "--dir", "my cache"];
    let status = store.run("annotate", &[&FIELDS[..], &options].concat());
    assert_eq!(status["origin"]["vep"]["program"], vep.as_str());
    let out = store.path("out.tsv");
    let query = [
        "--mode",
        "summary",
        "--annotation",
        "default",
        "--out",
        &out,
    ];
    store.run("query", &query);
    assert_eq!(fs::read_to_string(&out).unwrap(), expected);

    let seen = fs::read_to_string(store.path("seen.txt")).unwrap();
    assert!(
        seen.starts_with("--cache --dir my cache --input_file "),
        "{seen}"
    );
    // One line per allele of the store.
    let seen = fs::read_to_string(store.path("seen.vcf")).unwrap();
    let lines: Vec<&str> = seen.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(status["alleles_in_store"], lines.len());
    for line in [
        "chr21\t11000\t.\tA\t<DEL>\t.\t.\tSVTYPE=DEL;END=16000",
        "chr21\t15120\t.\tTCC\tT\t.\t.\t.",
        "chr21\t15120\t.\tT\tTTT\t.\t.\t.",
        "chr21\t33050\t.\tA\tA[chr21:40000[\t.\t.\tSVTYPE=BND",
    ] {
        assert!(lines.contains(&line), "{line}: {seen}");
    }

    // A store does not decide what runs.
    let error = store.fail("annotate", &["--refresh"]);
    assert!(
        error.contains(&format!("--vep {vep} -- --cache --dir 'my cache'")),
        "{error}"
    );
    assert!(
        error.contains("--text-fields HGVSc,HGVSp,Codons"),
        "{error}"
    );
}

#[cfg(unix)]
#[test]
fn a_program_that_fails_changes_nothing() {
    let store = store();
    let before = annotated(&store, "vcf.gz", &[]);
    let failing = program(&store, "exit 3");
    let error = store.fail("annotate", &["--vep", &failing]);
    assert!(error.contains("failed (exit status: 3)"), "{error}");
    let silent = store.write("vep.sh", "#!/bin/sh\nexit 4\n");
    let error = store.fail("annotate", &["--vep", &silent]);
    assert!(error.contains("failed (exit status: 4)"), "{error}");
    // The first lines tell that a field is missing, so nobody waits for the rest.
    let endless = program(&store, "exec sleep 600");
    let error = store.fail("annotate", &["--fields", "X", "--vep", &endless]);
    assert!(error.contains("\"X\""), "{error}");
    let error = store.fail("annotate", &["--vep", "/no/vep"]);
    assert!(error.contains("cannot be started"), "{error}");
    let out = store.path("out.tsv");
    let query = [
        "--mode",
        "summary",
        "--annotation",
        "default",
        "--out",
        &out,
    ];
    store.run("query", &query);
    assert_eq!(fs::read_to_string(&out).unwrap(), before);
}
