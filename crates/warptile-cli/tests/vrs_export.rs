//! `warptile export --format vrs` against the reference library of GA4GH.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeSet;
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

fn warptile(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args(args)
        .arg("--plaintext")
        .output()
        .unwrap()
}

#[test]
fn identifiers_equal_the_reference_library() {
    let fixtures = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/vrs");
    let file = |name: &str| fixtures.join(name).to_str().unwrap().to_owned();
    let dir = tempfile::tempdir().unwrap();
    let path = |name: &str| dir.path().join(name).to_str().unwrap().to_owned();
    let (store, out, genome) = (path("s"), path("o.tsv"), file("genome.fa"));
    assert!(warptile(&["init", "--store", &store]).status.success());
    let vcf = file("alleles.vcf");
    let ingest = ["ingest", "--store", &store, "--input", &vcf, "--bulk-load"];
    assert!(warptile(&ingest).status.success());
    let export = |reference: &str| {
        let format = ["export", "--store", &store, "--format", "vrs"];
        let files = ["--reference", reference, "--output", &out];
        warptile(&[&format[..], &files].concat())
    };
    let done = export(&genome);
    assert!(
        done.status.success(),
        "{}",
        String::from_utf8_lossy(&done.stderr)
    );
    let text = fs::read_to_string(&out).unwrap();
    let ours: BTreeSet<String> = text
        .lines()
        .skip(1)
        .map(|line| {
            let c: Vec<&str> = line.split('\t').collect();
            [c[5], c[7], c[8], c[10], c[11]].join("\t")
        })
        .collect();
    let expected = fs::read_to_string(file("expected.tsv")).unwrap();
    let expected: BTreeSet<String> = expected.lines().map(ToOwned::to_owned).collect();
    assert!(expected.len() > 200);
    assert_eq!(ours, expected);

    // Another genome is refused, and the earlier output stays.
    let bases = fs::read_to_string(&genome).unwrap();
    let other = bases.replace('A', "x").replace('C', "A").replace('x', "C");
    fs::write(path("other.fa"), other).unwrap();
    let refused = export(&path("other.fa"));
    assert!(!refused.status.success());
    let message = String::from_utf8_lossy(&refused.stderr).into_owned();
    assert!(message.contains("does not fit the store"), "{message}");
    assert_eq!(fs::read_to_string(&out).unwrap(), text);
}
