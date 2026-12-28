//! `warptile gwas --model` and `--condition` against PLINK 2.
//!
//! `tests/fixtures/gwas_models/plink2.tsv` holds results of PLINK v2.0.0-b.1.4 with `--glm hide-covar
//! omit-ref` and `dominant`, `recessive`, `hetonly` or `--condition-list`, with `firth` for the
//! case-control trait `C`. PLINK 2 skips chrX with other models than the additive one, so its input
//! for these had chrX as an autosome, where men had two equal copies. `--condition-list` had
//! `--xchr-model 1`, and half-called genotypes were missing.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use common::Store;
use serde_json::{Value, json};

/// The site with half-called genotypes, one copy of which counts in the additive model.
const HALF_CALLED: &str = "1400";
const CONDITION: &str = "chr1:1300:A:G,chrX:50001100:A:G,chrX:50001200:A:G";

type Rows = Vec<BTreeMap<String, String>>;

fn fixture(name: &str) -> PathBuf {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    tests.join("fixtures").join("gwas_models").join(name)
}

fn read(path: &Path) -> Rows {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines().map(|l| l.split('\t').map(ToOwned::to_owned));
    let header: Vec<String> = lines.next().unwrap().collect();
    lines
        .map(|l| header.iter().cloned().zip(l).collect())
        .collect()
}

fn store_of(vcf: &Path) -> Store {
    let store = Store::init(&["--plaintext"]);
    let samples = fixture("samples.tsv");
    let paths = [vcf, &samples].map(|p| p.to_str().unwrap());
    store.run(
        "ingest",
        &["--input", paths[0], "--samples", paths[1], "--bulk-load"],
    );
    store
}

fn gwas(store: &Store, trait_name: &str, options: &[&str]) -> (Value, Rows) {
    let table = if trait_name == "Q" {
        "traits.tsv"
    } else {
        "status.tsv"
    };
    let (table, covariates) = (fixture(table), fixture("covariates.tsv"));
    let folder = tempfile::tempdir().unwrap();
    let out = folder.path().join("out.tsv");
    let paths = [&table, &covariates, &out].map(|p| p.to_str().unwrap());
    let mut all = vec![
        "--phenotypes",
        paths[0],
        "--covariates",
        paths[1],
        "--out",
        paths[2],
    ];
    all.extend(options);
    if trait_name == "C" {
        all.push("--case-control");
    }
    let status = store.run("gwas", &all);
    (status, read(&out))
}

fn assert_equal(ours: &str, expected: &str, precision: f64, what: &str) {
    if ours == "NA" || expected == "NA" {
        assert_eq!(ours, expected, "{what}");
        return;
    }
    let [ours, expected] = [ours, expected].map(|text| text.parse::<f64>().unwrap());
    let difference = (ours - expected).abs();
    assert!(
        difference <= precision * expected.abs(),
        "{what}: {ours} {expected}"
    );
}

#[test]
fn models_and_conditions_equal_plink2() {
    let store = store_of(&fixture("cohort.vcf"));
    let plink = read(&fixture("plink2.tsv"));
    let mut compared = 0;
    for model in ["dominant", "recessive", "hetonly", "condition"] {
        for trait_name in ["Q", "C"] {
            let is_condition = model == "condition";
            let options = if is_condition {
                ["--condition", CONDITION]
            } else {
                ["--model", model]
            };
            let (status, ours) = gwas(&store, trait_name, &options);
            assert_eq!(ours.len(), 15);
            if is_condition {
                assert_eq!(status["condition"].as_array().unwrap().len(), 3);
                assert_eq!(status["subjects_with_condition"], 116);
            } else {
                assert_eq!(status["genetic_model"], model);
            }
            for row in &ours {
                let is_same = |p: &&BTreeMap<String, String>| {
                    p["MODEL"] == model && p["TRAIT"] == trait_name && p["POS"] == row["POS"]
                };
                let expected = plink.iter().find(is_same).unwrap();
                if is_condition && row["POS"] == HALF_CALLED {
                    continue;
                }
                // Firth's test has a likelihood ratio here and a Wald statistic in PLINK 2.
                let mut columns = vec!["N", "BETA", "SE"];
                if trait_name == "Q" {
                    columns.extend(["T_STAT", "P"]);
                }
                // PLINK 2 has other copies on chrX, and miscounts those of `A1` with a condition.
                if is_condition {
                    columns.push("AN");
                } else if row["CHROM"] == "chr1" {
                    columns.extend(["AC", "AN"]);
                }
                for column in columns {
                    let what = format!("{model} {trait_name} {} {column}", row["POS"]);
                    // PLINK 2 prints six digits.
                    assert_equal(&row[column], &expected[column], 5.1e-6, &what);
                    compared += 1;
                }
            }
        }
    }
    // 3 models x (15 x 5 + 15 x 3 + 2 x 10 x 2), and 14 x 6 + 14 x 4 for the condition.
    assert_eq!(compared, 620);
}

/// Codes all genotypes of chr1 as the model does, as heterozygous or homozygous for the reference.
fn recoded(coded: [&str; 3]) -> String {
    let text = fs::read_to_string(fixture("cohort.vcf")).unwrap();
    let mut out = String::new();
    for line in text.lines().filter(|l| !l.starts_with("chrX")) {
        let line = if line.starts_with('#') {
            line.to_owned()
        } else {
            let of = |text: &str| match text {
                "0/0" => coded[0].to_owned(),
                "0/1" | "1/0" => coded[1].to_owned(),
                "1/1" => coded[2].to_owned(),
                "./1" | "0/." => "./.".to_owned(),
                _ => text.to_owned(),
            };
            line.split('\t').map(of).collect::<Vec<_>>().join("\t")
        };
        out += &(line + "\n");
    }
    out
}

#[test]
fn models_account_for_relatives() {
    let folder = tempfile::tempdir().unwrap();
    let kinship = folder.path().join("related.tsv");
    let mut pairs = "ID1\tID2\tKINSHIP\n".to_owned();
    for nth in (0..120).step_by(3) {
        writeln!(pairs, "S{nth}\tS{}\t0.25", nth + 1).unwrap();
    }
    fs::write(&kinship, pairs).unwrap();
    let kinship = kinship.to_str().unwrap();
    let store = store_of(&fixture("cohort.vcf"));
    for (model, coded) in [
        ("dominant", ["0/0", "0/1", "0/1"]),
        ("recessive", ["0/0", "0/0", "0/1"]),
        ("hetonly", ["0/0", "0/1", "0/0"]),
    ] {
        let vcf = folder.path().join("recoded.vcf");
        fs::write(&vcf, recoded(coded)).unwrap();
        let by_hand = store_of(&vcf);
        for trait_name in ["Q", "C"] {
            let options = ["--related", kinship, "--contig", "chr1", "--model", model];
            let (_, ours) = gwas(&store, trait_name, &options);
            let (_, expected) = gwas(&by_hand, trait_name, &options[..4]);
            assert_eq!(ours.len(), 10);
            assert!(expected.len() >= 7);
            for row in &ours {
                // Nobody has two copies at some sites, so that the other store has no carrier there.
                let Some(expected) = expected.iter().find(|e| e["POS"] == row["POS"]) else {
                    assert_eq!((row["BETA"].as_str(), row["P"].as_str()), ("NA", "NA"));
                    continue;
                };
                for column in ["N", "BETA", "SE", "P", "XTY"]
                    .iter()
                    .filter(|c| row.contains_key(**c))
                {
                    let what = format!("{model} {trait_name} {} {column}", row["POS"]);
                    assert_equal(&row[*column], &expected[*column], 1e-9, &what);
                }
            }
        }
    }
}

#[test]
fn impossible_conditions_and_formats_are_refused() {
    let store = store_of(&fixture("cohort.vcf"));
    let traits = fixture("traits.tsv");
    let folder = tempfile::tempdir().unwrap();
    let out = folder.path().join("out.tsv");
    let paths = [&traits, &out].map(|p| p.to_str().unwrap());
    let common = ["--phenotypes", paths[0], "--out", paths[1]];
    for (options, message) in [
        (["--condition", "chr1:1300:A:T"], "chr1:1300:A:T"),
        (["--condition", "chr1:1300"], "chr:pos:ref:alt"),
        (["--condition", "chr1:0:A:G"], "chr1:0:A:G"),
    ] {
        let error = store.fail("gwas", &[&common[..], &options].concat());
        assert!(error.contains(message), "{error}");
    }
    let options = ["--model", "recessive", "--format", "gwas-ssf"];
    let error = store.fail("gwas", &[&common[..], &options].concat());
    assert!(error.contains("--model additive"), "{error}");
    let (status, _) = gwas(&store, "Q", &["--model", "additive"]);
    assert_eq!(status.get("genetic_model"), None, "{}", json!(status));
}
