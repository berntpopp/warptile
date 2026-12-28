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
        for file in ["json.gz", "tab.gz"] {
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
