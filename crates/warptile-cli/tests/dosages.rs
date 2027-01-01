//! End-to-end tests of imputed dosages: `ingest --dosages`, `gwas` and `prs`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::format_push_string
)]

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::process::Command;

use common::callers::next;
use common::{Store, files_below};
use serde_json::{Value, json};

type Rows = Vec<BTreeMap<String, String>>;

/// The files of 70 people that `plink2` read, too: `chr1`, `chrX` with men of one copy, and missing
/// genotypes.
fn fixture(name: &str) -> String {
    format!(
        "{}/tests/fixtures/dosages/{name}",
        env!("CARGO_MANIFEST_DIR")
    )
}

fn rows(text: &str) -> Rows {
    let mut lines = text.lines();
    let names: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let row = |line: &str| {
        let cells = names.iter().zip(line.split('\t'));
        cells
            .map(|(n, c)| ((*n).to_owned(), c.to_owned()))
            .collect()
    };
    lines.map(row).collect()
}

fn ingest(store: &Store, input: &str, more: &[&str]) -> Value {
    let samples = fixture("samples.tsv");
    let args = ["--input", input, "--samples", &samples];
    store.run("ingest", &[&args, more].concat())
}

/// Table of a command that writes one.
fn table(store: &Store, command: &str, args: &[&str]) -> String {
    let out = store.path("out.tsv");
    store.run(command, &[args, &["--out", &out]].concat());
    fs::read_to_string(&out).unwrap()
}

/// Whether two numbers agree in five significant digits. `plink2` writes six.
fn assert_close(found: &str, expected: &str, context: &str) {
    if expected == "NA" {
        assert_eq!(found, "NA", "{context}");
        return;
    }
    let (a, b): (f64, f64) = (found.parse().unwrap(), expected.parse().unwrap());
    assert!((a - b).abs() <= 5e-6 * b.abs(), "{context}: {a} and {b}");
}

/// `plink2 --glm` and `--score` with `--vcf genotypes.vcf dosage=DS` and `--xchr-model 1`. P-values of
/// case-control tests come from a separate calculation, as `plink2` has Wald's there; it has no alleles
/// without a whole copy, which `tests/genetic_models.rs` compares. `NO_MEAN` had `no-mean-imputation`.
#[test]
fn results_are_those_of_plink2() {
    let covariates = fixture("covariates.tsv");
    let expected = rows(&fs::read_to_string(fixture("plink2_glm.tsv")).unwrap());
    for how in [&["--bulk-load", "--dosages"][..], &["--dosages"]] {
        let store = Store::init(&["--plaintext"]);
        ingest(&store, &fixture("genotypes.vcf"), how);
        let linear = [
            "--phenotypes",
            &fixture("phenotypes.tsv"),
            "--covariates",
            &covariates,
        ];
        let firth = [
            "--phenotypes",
            &fixture("cases.tsv"),
            "--covariates",
            &covariates,
            "--case-control",
            "--exact-firth",
        ];
        let linear = rows(&table(&store, "gwas", &linear));
        let firth = rows(&table(&store, "gwas", &firth));
        let has_copies = |row: &BTreeMap<_, _>| expected.iter().any(|e| e["POS"] == row["POS"]);
        let [linear, firth] = [linear, firth].map(|mut table: Rows| {
            assert_eq!(table.len(), 16);
            table.retain(&has_copies);
            assert_eq!(table.len(), expected.len());
            table
        });
        for ((want, linear), firth) in expected.iter().zip(&linear).zip(&firth) {
            assert_eq!(want["POS"], linear["POS"]);
            assert_eq!(want["POS"], firth["POS"]);
            for column in ["N", "ALT_FREQ", "R2", "BETA", "SE", "P"] {
                let context = format!("{column} at {}", want["POS"]);
                assert_close(&linear[column], &want[column], &context);
            }
            assert_eq!(firth["TEST"], "FIRTH");
            for (column, of_plink) in [("BETA", "FIRTH_BETA"), ("SE", "FIRTH_SE"), ("P", "FIRTH_P")]
            {
                // The smallest effect, 0.005, is known to five digits only.
                if want["POS"] != "5006839" || column == "P" {
                    let context = format!("{of_plink} at {}", want["POS"]);
                    assert_close(&firth[column], &want[of_plink], &context);
                }
            }
        }
        let weights = fixture("weights.tsv");
        let want = rows(&fs::read_to_string(fixture("plink2_scores.tsv")).unwrap());
        for (column, more) in [
            ("SCORE1_SUM", &[][..]),
            ("NO_MEAN", &["--no-mean-imputation"]),
        ] {
            let args = [&["--weights", &weights], more].concat();
            let scores = rows(&table(&store, "prs", &args));
            assert_eq!(scores.len(), 70);
            for (want, score) in want.iter().zip(&scores) {
                assert_eq!(want["SAMPLE"], score["SAMPLE"]);
                assert_close(&score["T"], &want[column], &want["SAMPLE"]);
            }
        }
    }
}

const PEOPLE: usize = 90;

/// A cohort in which every dosage is a whole number, but often not that of the genotype. In the second
/// text the genotypes are these numbers.
fn whole_numbers(state: &mut u64) -> (String, String) {
    let names: Vec<String> = (0..PEOPLE).map(|p| format!("S{p}")).collect();
    let mut texts = [
        "##FORMAT=<ID=DS,Number=A,Type=Float,Description=\"\">\n",
        "",
    ]
    .map(|format| {
        format!(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
             ##contig=<ID=chr2,length=242193529>\n##contig=<ID=chrX,length=156040895>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"\">\n{format}\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
            names.join("\t")
        )
    });
    for site in 0..45_usize {
        let contig = ["chr1", "chr2", "chrX"][site / 15];
        let line = format!("{contig}\t{}\t.\tA\tC\t.\t.\t.", 5_000_000 + site * 9_000);
        texts[0] += &format!("{line}\tGT:DS");
        texts[1] += &format!("{line}\tGT");
        for person in 0..PEOPLE {
            // Even people are men.
            let copies = if contig == "chrX" && person % 2 == 0 {
                1
            } else {
                2
            };
            let mut draw = || {
                (0..copies)
                    .filter(|_| next(state, 40) < 2 + site % 13)
                    .count()
            };
            let (genotype, dosage) = (draw(), draw());
            let dosage = if next(state, 3) == 0 {
                dosage
            } else {
                genotype
            };
            let text = |count: usize| match (copies, count) {
                (1, n) => n.to_string(),
                (_, n) => ["0|0", "0|1", "1|1"][n].to_owned(),
            };
            if next(state, 25) == 0 {
                let missing = if copies == 1 { "." } else { "./." };
                texts[0] += &format!("\t{missing}:.");
                texts[1] += &format!("\t{missing}");
            } else {
                texts[0] += &format!("\t{}:{dosage}", text(genotype));
                texts[1] += &format!("\t{}", text(dosage));
            }
        }
        for text in &mut texts {
            text.push('\n');
        }
    }
    let [a, b] = texts;
    (a, b)
}

/// Store with traits, covariates, relatives and weights for a cohort of [`whole_numbers`].
fn cohort(state: &mut u64, input: &str, dosages: bool) -> Store {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("in.vcf", input);
    let mut files = [
        "sample\tsubject_id\tsex\n",
        "SAMPLE\tY\tZ\n",
        "SAMPLE\tC\n",
        "SAMPLE\tage\n",
    ]
    .map(str::to_owned);
    for p in 0..PEOPLE {
        let mut number = || next(state, 100_000);
        files[0] += &format!("S{p}\t{}\t{}\n", p + 1, ["M", "F"][p % 2]);
        files[1] += &format!("S{p}\t{}\t{}\n", number(), number());
        files[2] += &format!("S{p}\t{}\n", usize::from(number() < 25_000));
        files[3] += &format!("S{p}\t{}\n", number());
    }
    for (name, text) in ["sex", "y", "c", "age"].iter().zip(&files) {
        store.write(name, text);
    }
    let related = "#IID1\tIID2\tKINSHIP\nS1\tS2\t0.25\nS5\tS9\t0.25\nS30\tS31\t0.125\n";
    store.write("related", related);
    let mut args = vec!["--bulk-load", "--input", &vcf];
    if dosages {
        args.push("--dosages");
    }
    let sex = store.path("sex");
    store.run("ingest", &[&args[..], &["--samples", &sex]].concat());
    store
}

/// Whole copies take paths that other tests cover. So all methods can be checked against them: also
/// those that `plink2` does not have.
#[test]
fn every_method_treats_dosages_like_copies() {
    let mut state = 11;
    let (with_dosages, with_copies) = whole_numbers(&mut state);
    let mut weights = String::new();
    for site in 0..45 {
        let contig = ["chr1", "chr2", "chrX"][site / 15];
        let pos = 5_000_000 + site * 9_000;
        weights += &format!(
            "T\t{contig}\t{pos}\tA\tC\t0.{}\n",
            next(&mut state, 1000) + 1
        );
    }
    let of = |input: &str, dosages: bool| cohort(&mut 5, input, dosages);
    let [dosages, copies] = [of(&with_dosages, true), of(&with_copies, false)];
    let run = |store: &Store, more: &[&str]| {
        let (y, c) = (store.path("y"), store.path("c"));
        let (age, related) = (store.path("age"), store.path("related"));
        let mut args = vec![
            "--phenotypes",
            if more.contains(&"--case-control") {
                &c
            } else {
                &y
            },
        ];
        for option in more {
            args.push(option);
            match *option {
                "--covariates" => args.push(&age),
                "--related" => args.push(&related),
                _ => {}
            }
        }
        rows(&table(store, "gwas", &args))
    };
    let methods: [&[&str]; 8] = [
        &[],
        &["--covariates"],
        &["--rank-normalize", "--covariates"],
        &["--related", "--covariates"],
        &["--case-control"],
        &["--case-control", "--covariates", "--exact-firth"],
        &["--case-control", "--covariates", "--fast-firth"],
        &["--case-control", "--related", "--covariates"],
    ];
    let mut tests = 0;
    for method in methods {
        let (found, want) = (run(&dosages, method), run(&copies, method));
        assert_ne!(found, want, "the numbers of copies differ");
        let want: BTreeMap<_, _> = want
            .iter()
            .map(|r| ((&r["CHROM"], &r["POS"], &r["TRAIT"]), r))
            .collect();
        for row in &found {
            // An allele without a copy of either kind is in one store only.
            let Some(want) = want.get(&(&row["CHROM"], &row["POS"], &row["TRAIT"])) else {
                continue;
            };
            let columns = ["N", "BETA", "SE", "P", "TEST", "N_CASES", "P_MISSING"];
            for column in columns.iter().filter(|c| want.contains_key(**c)) {
                let (a, b) = (&row[*column], &want[*column]);
                if let (Ok(a), Ok(b)) = (a.parse::<f64>(), b.parse::<f64>()) {
                    let context = format!("{method:?} {column} at {}: {a} and {b}", row["POS"]);
                    assert!((a - b).abs() <= 1e-6 * b.abs().max(1e-3), "{context}");
                } else {
                    assert_eq!(a, b, "{method:?} {column} at {}", row["POS"]);
                }
            }
            let frequency: f64 = row["ALT_FREQ"].parse().unwrap();
            let [ac, an] = ["AC", "AN"].map(|c| want[c].parse::<f64>().unwrap());
            assert!((frequency - ac / an).abs() < 1e-9);
            tests += 1;
        }
    }
    assert!(tests > 400, "{tests}");
    for more in [&[][..], &["--no-mean-imputation"]] {
        let score = |store: &Store| {
            let weights = store.write("weights", &weights);
            rows(&table(
                store,
                "prs",
                &[&["--weights", &weights], more].concat(),
            ))
        };
        for (a, b) in score(&dosages).iter().zip(&score(&copies)) {
            let [x, y] = [a, b].map(|r| r["T"].parse::<f64>().unwrap());
            assert!((x - y).abs() < 1e-9, "{x} and {y}");
        }
    }
}

/// `--loco` and other commands work with a layer, and say what they do with it.
#[test]
fn commands_say_whether_they_use_dosages() {
    let mut state = 3;
    let (text, _) = whole_numbers(&mut state);
    let store = cohort(&mut state, &text, true);
    let y = store.path("y");
    let loco = store.output("gwas", &["--phenotypes", &y, "--loco"]);
    let message = String::from_utf8(loco.stderr).unwrap();
    assert!(loco.status.success(), "{message}");
    assert!(message.contains("--loco predicts from whole copies"));
    let export = store.path("out.vcf");
    let kinship = store.path("kinship.tsv");
    for (command, args) in [
        ("export", vec!["--format", "vcf", "--output", &export]),
        ("relatedness", vec!["--out", &kinship]),
    ] {
        let out = store.output(command, &args);
        let message = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{message}");
        assert!(message.contains("used only by gwas and prs"), "{message}");
    }
    let hard = store.run("gwas", &["--phenotypes", &y, "--hard-calls"]);
    assert_eq!(hard["dosages"], Value::Null);
    let soft = store.run("gwas", &["--phenotypes", &y]);
    let used = json!({ "samples_with_dosages": PEOPLE, "fields": ["DS"] });
    assert_eq!(soft["dosages"], used);
    assert_eq!(store.run("inspect", &[])["dosages"]["files"], 1);
}

#[test]
fn dosages_of_the_genotypes_change_nothing() {
    let mut state = 23;
    let (_, copies) = whole_numbers(&mut state);
    let mut text = String::new();
    for line in copies.lines() {
        if line.starts_with("#CHROM") {
            text += "##FORMAT=<ID=DS,Number=A,Type=Float,Description=\"\">\n";
        }
        if line.starts_with('#') {
            text += line;
        } else {
            let line = line.replacen("\tGT\t", "\tGT:DS\t", 1);
            let (site, cells) = line.split_at(line.find("GT:DS").unwrap() + 5);
            text += site;
            for cell in cells.split('\t').skip(1) {
                let dosage = if cell.starts_with('.') {
                    ".".to_owned()
                } else {
                    cell.matches('1').count().to_string()
                };
                text += &format!("\t{cell}:{dosage}");
            }
        }
        text += "\n";
    }
    let of = |input: &str, dosages: bool| cohort(&mut 5, input, dosages);
    let [dosages, plain] = [of(&text, true), of(&copies, false)];
    for case_control in [false, true] {
        let run = |store: &Store| {
            let traits = store.path(if case_control { "c" } else { "y" });
            let mut args = vec!["--phenotypes", &traits];
            if case_control {
                args.push("--case-control");
            }
            table(store, "gwas", &args)
        };
        assert_eq!(run(&dosages), run(&plain));
    }
}

/// `BCF`, probabilities in place of dosages, and refused files.
#[test]
fn input_is_read_or_refused() {
    let store = Store::init(&["--plaintext"]);
    let path = fixture("genotypes.vcf");
    let text = fs::read_to_string(&path).unwrap();
    // The hint, and nothing stored.
    let samples = fixture("samples.tsv");
    let plain = ["--input", &path, "--samples", &samples];
    let out = store.output("ingest", &plain);
    assert!(out.status.success());
    let message = String::from_utf8(out.stderr).unwrap();
    assert!(message.contains("FORMAT/DS") && message.contains("add --dosages"));
    assert_eq!(store.run("inspect", &[])["dosages"]["files"], 0);

    let before = |store: &Store| files_below(Path::new(&store.path("")));
    for (from, to, expected) in [
        ("ID=DS,", "ID=DX,", "neither FORMAT/DS nor FORMAT/GP"),
        ("0|0:0.0", "0|0:3.0", "not between 0 and 2"),
        ("0|0:0.0", "0|0:0.1,0.", "instead of 1 values"),
    ] {
        let store = Store::init(&["--plaintext"]);
        let untouched = before(&store);
        let bad = store.write("bad.vcf", &text.replacen(from, to, 1));
        let args = ["--input", &bad, "--samples", &samples, "--dosages"];
        let message = store.fail("ingest", &args);
        assert!(message.contains(expected), "{message}");
        assert_eq!(store.run("inspect", &[])["active_callsets"], 0);
        let new = before(&store)
            .into_keys()
            .filter(|k| !untouched.contains_key(k));
        let new: Vec<String> = new.filter(|k| k.contains("dosages")).collect();
        assert!(new.is_empty(), "{new:?}");
    }
    let twice = format!("{text}{}\n", text.lines().last().unwrap());
    let store = Store::init(&["--plaintext"]);
    let twice = store.write("twice.vcf", &twice);
    let args = ["--input", &twice, "--samples", &samples, "--dosages"];
    assert!(store.fail("ingest", &args).contains("more than once"));
}

/// One person with a genotype and a dosage at each of three sites.
fn person(name: &str, cells: [&str; 3]) -> String {
    let sites = cells
        .iter()
        .zip(1..)
        .map(|(cell, n)| format!("chr1\t{}\t.\tA\tC\t.\t.\t.\tGT:DS\t{cell}\n", n * 100));
    format!(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"\">\n\
         ##FORMAT=<ID=DS,Number=A,Type=Float,Description=\"\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name}\n{}",
        sites.collect::<String>()
    )
}

/// Scores with the weights 1, 10 and 100, by person.
fn scores(store: &Store, more: &[&str]) -> Vec<f64> {
    let weights = "T\tchr1\t100\tA\tC\t1\nT\tchr1\t200\tA\tC\t10\nT\tchr1\t300\tA\tC\t100\n";
    let weights = store.write("weights", weights);
    let args = [&["--weights", &weights], more].concat();
    let table = rows(&table(store, "prs", &args));
    let sum = |r: &BTreeMap<String, String>| r["T"].parse::<f64>().unwrap();
    // Dosages are rounded to 1/16384.
    table
        .iter()
        .map(|r| (sum(r) * 100.0).round() / 100.0)
        .collect()
}

fn add(store: &Store, file: &str, subject: &str, more: &[&str]) -> Value {
    let args = ["--input", file, "--subject-id", subject];
    store.run("ingest", &[&args, more].concat())
}

const FIRST: [&str; 3] = ["0|1:1.5", "0|1:1", "1|1:1.75"];
const SECOND: [&str; 3] = ["0|1:0.75", "1|1:2", "0|1:1"];
const OTHER: [&str; 3] = ["0|1:1.25", "0|1:1", "0|1:1"];

#[test]
fn dosages_belong_to_the_current_callset() {
    for profile in ["clinical-dual", "locus-gt"] {
        let store = Store::init(&["--plaintext"]);
        let first = store.write("a.vcf", &person("A", FIRST));
        let second = store.write("a2.vcf", &person("A", SECOND));
        let other = store.write("b.vcf", &person("B", OTHER));
        add(&store, &first, "1", &["--dosages", "--profile", profile]);
        add(&store, &other, "2", &["--dosages"]);
        assert_eq!(scores(&store, &[]), [186.5, 111.25]);
        assert_eq!(scores(&store, &["--hard-calls"]), [211.0, 111.0]);

        // Without --dosages, the second file has whole copies once it is used.
        let version = ["--input", &second, "--keep-current"];
        store.run("ingest", &version);
        assert_eq!(scores(&store, &[]), [186.5, 111.25]);
        store.run("callsets", &["--use", "3"]);
        assert_eq!(scores(&store, &[]), [121.0, 111.25]);
        // The dosages of a file that is stored can be added.
        let report = store.run("ingest", &[&version[..], &["--dosages"]].concat());
        assert_eq!(report["status"], "unchanged");
        assert_eq!(scores(&store, &[]), [120.75, 111.25]);
        store.run("callsets", &["--use", "1"]);
        assert_eq!(scores(&store, &[]), [186.5, 111.25]);
        store.run("compact", &["--force"]);
        assert_eq!(scores(&store, &[]), [186.5, 111.25]);

        // Erasing a version, then the person.
        store.run("delete", &["--callset-id", "3"]);
        let described = &store.run("inspect", &[])["dosages"];
        assert_eq!(described["callsets_with_dosages"], 2);
        store.run("delete", &["--shred-subject", "1"]);
        let described = &store.run("inspect", &[])["dosages"];
        assert_eq!(described["samples_with_dosages"], 1);
        assert_eq!(described["files"], 1);
        assert_eq!(scores(&store, &[]), [111.25]);
    }
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn a_replacement_has_its_own_dosages() {
    for dosages in [false, true] {
        let store = Store::init(&["--plaintext"]);
        let first = store.write("a.vcf", &person("A", FIRST));
        let second = store.write("a2.vcf", &person("A", SECOND));
        add(&store, &first, "1", &["--dosages"]);
        let mut args = vec!["--old-callset-id", "1", "--new-callset-id", "2"];
        args.extend(["--input", &second]);
        if dosages {
            args.push("--dosages");
        }
        // An interrupted replacement can be repeated, and does not mix the two.
        for point in 1.. {
            let copy = store.duplicate();
            if !copy.crash("replace", &args, point) {
                break;
            }
            // Commands may first ask to finish the replacement.
            let weights = copy.write("weights", "T\tchr1\t100\tA\tC\t1\n");
            let out = copy.path("out.tsv");
            let prs = ["--weights", &weights, "--out", &out];
            if copy.output("prs", &prs).status.success() {
                let sum = &rows(&fs::read_to_string(&out).unwrap())[0]["T"];
                let new = if dosages { "0.75" } else { "1" };
                assert!([new, "1.5"].contains(&sum.as_str()), "{point}: {sum}");
            }
        }
        store.run("replace", &args);
        let expected = if dosages { 120.75 } else { 121.0 };
        assert_eq!(scores(&store, &[]), [expected]);
    }
}

#[test]
fn genotypes_of_two_technologies_need_a_choice() {
    let store = Store::init(&["--plaintext"]);
    let first = store.write("a.vcf", &person("A", FIRST));
    let second = store.write("a2.vcf", &person("A", SECOND));
    add(&store, &first, "1", &["--dosages", "--modality", "srs-wgs"]);
    add(&store, &second, "1", &["--modality", "hifi-wgs"]);
    let weights = store.write("weights", "T\tchr1\t100\tA\tC\t1\n");
    let message = store.fail("prs", &["--weights", &weights]);
    assert!(message.contains("--modality") && message.contains("subject 1"));
    let array = ["--modality", "srs-wgs"];
    assert_eq!(scores(&store, &array), [186.5]);
    assert_eq!(scores(&store, &["--modality", "hifi-wgs"]), [121.0]);
}

#[test]
fn damaged_layers_stop_an_analysis() {
    let store = Store::init(&["--plaintext"]);
    let first = store.write("a.vcf", &person("A", FIRST));
    add(&store, &first, "1", &["--dosages"]);
    let all = files_below(Path::new(&store.path("")));
    let (name, bytes) = all.iter().find(|(n, _)| n.contains("dosages/")).unwrap();
    let path = Path::new(&store.path("")).join(name);
    let weights = store.write("weights", "T\tchr1\t100\tA\tC\t1\n");
    let mut damaged = bytes.clone();
    *damaged.last_mut().unwrap() ^= 1;
    fs::write(&path, &damaged).unwrap();
    store.fail("prs", &["--weights", &weights]);
    let mut newer = bytes.clone();
    newer[4] = 2;
    fs::write(&path, &newer).unwrap();
    store.fail("prs", &["--weights", &weights]);
    fs::write(&path, bytes).unwrap();
    assert_eq!(scores(&store, &[]), [186.5]);
}

/// A man with two equal alleles on `chrX`, as many imputation servers write it.
#[test]
fn men_with_two_alleles_on_x_keep_their_genotypes() {
    let store = Store::init(&["--plaintext"]);
    let text = person("A", ["1|1:1.5", "0|0:0.5", "1|1:2"]).replace("chr1", "chrX");
    let text = text
        .replace("\t100\t", "\t5000100\t")
        .replace("\t200\t", "\t5000200\t");
    let input = store.write("a.vcf", &text.replace("\t300\t", "\t5000300\t"));
    add(&store, &input, "1", &["--dosages", "--karyotype", "xy"]);
    let weights = "T\tchrX\t5000100\tA\tC\t1\nT\tchrX\t5000300\tA\tC\t10\n";
    let weights = store.write("weights", weights);
    let run = |more: &[&str]| {
        let args = [&["--weights", &weights], more].concat();
        let table = rows(&table(&store, "prs", &args));
        table[0]["T"].parse::<f64>().unwrap()
    };
    let whole = run(&["--hard-calls"]);
    let ratio = whole / 22.0;
    assert_eq!(run(&[]), 21.5 * ratio);
}

#[test]
fn bcf_and_probabilities_give_the_same() {
    let store = Store::init(&["--plaintext"]);
    let text = person("A", ["0|1:0,0.5,0.5", "0|1:0,1,0", "1|1:0,0.25,0.75"]);
    let text = text
        .replace("ID=DS,Number=A", "ID=GP,Number=G")
        .replace("GT:DS", "GT:GP");
    let input = store.write("a.vcf", &text);
    let report = add(&store, &input, "1", &["--dosages"]);
    assert_eq!(report["dosages"]["field"], "GP");
    assert_eq!(scores(&store, &[]), [186.5]);
    // `bcftools` is not everywhere; the reader has a test of its own.
    let bcf = store.path("a.bcf");
    let made = Command::new("bcftools")
        .args(["view", "-Ob", "-o", &bcf, &input])
        .status();
    if made.is_ok_and(|s| s.success()) {
        let store = Store::init(&["--plaintext"]);
        add(&store, &bcf, "1", &["--dosages"]);
        assert_eq!(scores(&store, &[]), [186.5]);
    }
}
