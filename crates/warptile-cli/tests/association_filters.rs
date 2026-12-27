//! People, genotypes and results that `warptile gwas` and `gene-test` leave out.
//!
//! `scripts/filter_oracle/compare_associations.py` compares random combinations with an independent
//! calculation.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;

use common::{HEADER, Store};
use serde_json::{Value, json};

/// Genotype, quality, depth and reads of the allele. `A` to `D` are cases.
const SITES: [(u32, &str, [&str; 8]); 3] = [
    (
        1_000,
        "G",
        [
            "0/1:50:20:10,10",
            "0/1:15:20:10,10",
            "0/1:50:20:18,2",
            "1/1:50:8:0,8",
            "0/1:50:20:10,10",
            "0/0:50:20:20,0",
            "0/0:5:3:3,0",
            "./.:.:.:.",
        ],
    ),
    // `T` of `A` fails a limit on the fraction of reads, and `G` one from above.
    (
        2_000,
        "G,T",
        [
            "1/2:50:30:0,27,3",
            "0/1:50:30:15,15,0",
            "0/2:50:30:15,0,15",
            "0/0:50:30:30,0,0",
            "0/0:50:30:30,0,0",
            "0/2:50:30:15,0,15",
            "0/0:50:30:30,0,0",
            "0/0:50:30:30,0,0",
        ],
    ),
    (
        140_000,
        "G",
        [
            "0/0:50:20:20,0",
            "0/1:50:20:10,10",
            "0/0:50:20:20,0",
            "0/0:50:20:20,0",
            "0/0:50:20:20,0",
            "0/1:50:20:10,10",
            "0/0:50:20:20,0",
            "0/0:50:20:20,0",
        ],
    ),
];

type Rows = BTreeMap<String, Vec<String>>;

fn store(profile: &str) -> Store {
    let store = Store::init(&["--plaintext"]);
    let ad = "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n";
    let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    let mut vcf = format!("{HEADER}{ad}{columns}\tA\tB\tC\tD\tE\tF\tG\tH\n");
    for (pos, alt, calls) in SITES {
        let calls = calls.join("\t");
        let _ = writeln!(
            vcf,
            "chr1\t{pos}\t.\tA\t{alt}\t.\tPASS\t.\tGT:GQ:DP:AD\t{calls}"
        );
    }
    let vcf = store.write("cohort.vcf", &vcf);
    store.run("ingest", &["--input", &vcf, "--profile", profile]);
    let table = "sample\tstatus\tage\tbatch\ttrait\nA\t1\t70\t1\t1.5\nB\t1\t30\t2\t2\nC\t1\tNA\t1\t0.5\n\
                 D\t1\t61\t3\t4\nE\t0\t65\t1\t1\nF\t0\t80\t2\tNA\nG\t0\t20\t1\t3\nH\t0\t62\t1\t2.5\n";
    let table = store.write("samples.tsv", table);
    store.run("samples", &["--input", &table]);
    store
}

/// Lines as `POS:ALT` with the given columns, and the status.
fn gwas(store: &Store, args: &[&str], columns: &[&str]) -> (Rows, Value) {
    let out = store.path("gwas.tsv");
    let status = store.run("gwas", &[args, &["--out", &out]].concat());
    let text = fs::read_to_string(out).unwrap();
    let mut lines = text.lines().map(|l| l.split('\t').collect::<Vec<_>>());
    let header = lines.next().unwrap();
    let at = |name: &str| header.iter().position(|h| *h == name).unwrap();
    let rows = lines.map(|row| {
        let cells = columns.iter().map(|c| row[at(c)].to_owned()).collect();
        (format!("{}:{}", row[1], row[3]), cells)
    });
    (rows.collect(), status)
}

fn counts(rows: &Rows, allele: &str) -> String {
    rows[allele].join(" ")
}

#[test]
fn people_are_chosen_by_their_attributes() {
    let store = store("clinical-dual");
    let keep = store.write("keep.txt", "A\nB\nC\nD\nE\nF\nG\n");
    let columns = ["N", "AC", "AN"];
    let base = ["--traits", "trait"];
    let run = |args: &[&str]| gwas(&store, &[&base, args].concat(), &columns);
    // C has no age and F no trait.
    let (rows, status) = run(&["--samples", "age >= 60 and batch != 2"]);
    assert_eq!(counts(&rows, "1000:G"), "3 4 6");
    let people = &status["people"];
    assert_eq!(people["tested"], 4);
    assert_eq!(people["unknown_in_samples"], 1);
    assert_eq!(people["missing_attributes"], json!({ "age": 1 }));
    let (rows, status) = run(&["--samples", "age >= 60 and batch != 2", "--keep", &keep]);
    assert_eq!(counts(&rows, "140000:G"), "3 0 6");
    assert_eq!(status["people"]["not_in_keep"], 1);
    // The same people by names of groups.
    let by_group = ["--group", "old=age >= 60", "--samples", "old and controls"];
    let (rows, status) = run(&by_group);
    assert_eq!(counts(&rows, "2000:T"), "2 0 4");
    assert_eq!(status["people"]["without_trait"], 1);
    let none = store.output("gwas", &[&base[..], &["--samples", "age > 200"]].concat());
    assert!(!none.status.success());
}

#[test]
fn numbers_of_the_tested_people_select_alleles() {
    let store = store("clinical-dual");
    let run = |args: &[&str]| {
        let base = ["--traits", "status", "--case-control"];
        let (rows, _) = gwas(&store, &[&base, args].concat(), &["AC"]);
        rows.into_keys().collect::<Vec<_>>()
    };
    assert_eq!(
        run(&["--where", "callrate(tested) >= 0.9"]),
        ["140000:G", "2000:G", "2000:T"]
    );
    assert_eq!(run(&["--where", "callrate(tested) < 0.9"]), ["1000:G"]);
    let young = ["--samples", "age < 65", "--where", "ac(tested) == 0"];
    assert_eq!(run(&young), ["2000:T"]);
    assert_eq!(
        run(&["--where", "ac(tested_controls) == 0 and hwe(tested) > 0"]),
        ["2000:G"]
    );
    let refused = |command: &str, args: &[&str]| {
        let out = store.output(command, args);
        assert!(!out.status.success(), "{args:?}");
        String::from_utf8(out.stderr).unwrap()
    };
    let out = store.path("refused.tsv");
    let where_tested = ["--where", "af(tested) > 0", "--out", &out];
    assert!(refused("query", &where_tested).contains("tested"));
    let quantitative = ["--traits", "trait", "--where", "af(tested_cases) > 0"];
    assert!(refused("gwas", &quantitative).contains("tested_cases"));
}

#[test]
fn failing_genotypes_are_missing() {
    let store = store("clinical-dual");
    let columns = [
        "AC_CASES",
        "AN_CASES",
        "MISSING_CASES",
        "AC_CONTROLS",
        "AN_CONTROLS",
        "MISSING_CONTROLS",
    ];
    let run = |args: &[&str]| {
        let base = ["--traits", "status", "--case-control"];
        gwas(&store, &[&base, args].concat(), &columns)
    };
    let (rows, _) = run(&[]);
    assert_eq!(counts(&rows, "1000:G"), "5 8 0 1 6 1");
    // B fails. G keeps its genotype without the allele, whose quality is unknown.
    let (rows, status) = run(&["--genotypes", "gq >= 20"]);
    assert_eq!(counts(&rows, "1000:G"), "4 6 1 1 6 1");
    assert_eq!(status["calls_set_missing"], 1);
    let balanced = "dp >= 10 and (hom or 0.25 <= ab <= 0.75)";
    let (rows, status) = run(&["--genotypes", balanced]);
    assert_eq!(counts(&rows, "1000:G"), "2 4 2 1 6 1");
    // Each allele of A fails by itself.
    assert_eq!(counts(&rows, "2000:G"), "1 6 1 0 8 0");
    assert_eq!(counts(&rows, "2000:T"), "1 6 1 1 8 0");
    assert_eq!(status["calls_set_missing"], 3);
    // `ab` belongs to one allele, so that G stays; `dp` rules the whole genotype out.
    let (rows, status) = run(&["--genotypes", "ab >= 0.25"]);
    assert_eq!(counts(&rows, "2000:G"), "2 8 0 0 8 0");
    assert_eq!(counts(&rows, "2000:T"), "1 6 1 1 8 0");
    assert_eq!(status["calls_set_missing"], 2);
    let (rows, _) = run(&["--genotypes", "ab >= 0.25 and dp > 30"]);
    assert_eq!(counts(&rows, "2000:G"), "0 2 3 0 6 1");
    assert_eq!(counts(&rows, "2000:T"), "0 2 3 0 6 1");
    let (rows, _) = run(&["--genotypes", balanced]);
    // Definitions can be used, and filters see the same genotypes.
    let named = [
        "--define",
        &format!("good={balanced}"),
        "--genotypes",
        "good",
    ];
    assert_eq!(run(&named).0, rows);
    let (rows, _) = run(&[&named[..], &["--where", "ac == 1"]].concat());
    assert_eq!(rows.into_keys().collect::<Vec<_>>(), ["2000:G"]);
}

#[test]
fn values_that_a_store_lacks_are_an_error() {
    for (profile, text, is_known) in [
        ("biobank-dual", "ab >= 0.25 and gq >= 20", true),
        ("locus-bcf", "gq >= 20", true),
        ("locus-bcf", "dp >= 10", false),
        ("locus-gt", "gq >= 20", false),
        ("locus-gt", "ab >= 0.25", false),
        ("clinical-dual", "depth >= 10", false),
        ("clinical-dual", "impact >= HIGH", false),
    ] {
        let store = store(profile);
        let out = store.output("gwas", &["--traits", "trait", "--genotypes", text]);
        assert_eq!(out.status.success(), is_known, "{profile} {text}");
        let error = String::from_utf8(out.stderr).unwrap();
        assert!(is_known || error.contains("--genotypes") || error.contains(profile));
    }
}

#[test]
fn large_p_values_are_counted_but_not_written() {
    let store = store("clinical-dual");
    let base = ["--traits", "trait,age"];
    let out = [store.path("all.tsv"), store.path("few.tsv")];
    store.run("gwas", &[&base[..], &["--out", &out[0]]].concat());
    let few = ["--max-p", "0.5", "--out", &out[1]];
    let status = store.run("gwas", &[&base[..], &few].concat());
    let [all, few] = out.map(|path| fs::read_to_string(path).unwrap());
    let p = |line: &str| line.split('\t').nth(12).unwrap().parse::<f64>().ok();
    let expected = all.lines().take(1);
    let small = all
        .lines()
        .skip(1)
        .filter(|l| p(l).is_some_and(|p| p <= 0.5));
    let expected: Vec<&str> = expected.chain(small).collect();
    assert_eq!(few.lines().collect::<Vec<_>>(), expected);
    assert!(expected.len() > 1 && expected.len() < all.lines().count());
    assert_eq!(status["lines_written"], expected.len() - 1);
    assert_eq!(status["sites"], 4);
    for (nth, name) in ["trait", "age"].into_iter().enumerate() {
        let of_trait = all.lines().filter(|l| l.contains(&format!("\t{name}\t")));
        let defined = of_trait.filter(|l| p(l).is_some()).count();
        let summary = &status["all_tests"][nth];
        assert_eq!(summary["trait"], name);
        assert_eq!(summary["tests"], defined);
        assert_eq!(summary["undefined"], 4 - defined);
        assert!(summary["lambda_gc"].as_f64().unwrap() > 0.0);
    }
    let preview = store.run("gwas", &[&base[..], &["--max-p", "0.5"]].concat());
    let sites = preview["preview"].as_array().unwrap().iter();
    let lines: usize = sites.map(|s| s["results"].as_array().unwrap().len()).sum();
    assert_eq!(lines, expected.len() - 1);
}
