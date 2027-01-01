//! A bulk load joins equal calls of neighbouring lines, which says nothing about the positions between
//! them: together with files of another caller it answers like the same file imported without it.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::fs;

use common::{HEADER, Store};

const PROFILES: [&str; 4] = ["clinical-dual", "biobank-dual", "locus-bcf", "locus-gt"];
const GENOTYPES: [&str; 8] = ["0/0", "0/1", "1/1", "0/.", "./1", "./.", "0", "1"];

/// Next value below `below` of a linear congruential generator.
fn next(state: &mut u64, below: usize) -> usize {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    usize::try_from(*state >> 33).unwrap() % below
}

/// `VCF` text with one line `A>G` per entry of `lines`.
fn vcf(samples: &str, lines: &[(usize, String)]) -> String {
    let mut out =
        format!("{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n");
    for (pos, genotypes) in lines {
        let _ = writeln!(out, "chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t{genotypes}");
    }
    out
}

/// A file of several people, and one file per person of another caller.
struct Files {
    cohort: String,
    others: Vec<String>,
}

fn ingest(store: &Store, profile: &str, text: &str, ids: [usize; 2], more: &[&str]) {
    let input = store.write("in.vcf", text);
    let [subject, callset] = ids.map(|id| id.to_string());
    let ids = ["--subject-id", &subject, "--callset-id", &callset];
    let args = ["--input", &input, "--profile", profile];
    let args = [&args[..], &ids, &["--allow-empty-genotypes"], more].concat();
    store.run("ingest", &args);
}

/// The lines about alleles in the summary of the store and in its `VCF` export.
fn answers(store: &Store) -> BTreeSet<String> {
    let table = store.path("rows.tsv");
    let region = ["--contig", "chr1", "--start", "0", "--end", "10000"];
    let args = [&["--mode", "summary", "--out", &table], &region[..]].concat();
    store.run("query", &args);
    let export = store.path("out.vcf");
    store.run("export", &["--format", "vcf", "--output", &export]);
    let text = [table, export].map(|path| fs::read_to_string(path).unwrap());
    let lines = text.iter().flat_map(|t| t.lines());
    let lines = lines.filter(|l| !l.starts_with("##"));
    lines.map(str::to_owned).collect()
}

/// Answers of a store with all `files` before and after a compaction.
fn imported(files: &Files, profile: &str, bulk: bool, cohort_first: bool) -> [BTreeSet<String>; 2] {
    let store = Store::init(&["--plaintext"]);
    let add_cohort = || {
        let more = ["--modality", "srs-wes", "--bulk-load"];
        let more = &more[..if bulk { 3 } else { 2 }];
        ingest(&store, profile, &files.cohort, [1, 1], more);
    };
    if cohort_first {
        add_cohort();
    }
    for (i, text) in files.others.iter().enumerate() {
        let ids = [i + 1, i + 101];
        ingest(&store, profile, text, ids, &["--modality", "sv-rd"]);
    }
    if !cohort_first {
        add_cohort();
    }
    let before = answers(&store);
    store.run("compact", &["--force"]);
    [before, answers(&store)]
}

fn assert_same(answers: &BTreeSet<String>, expected: &BTreeSet<String>, what: &str) {
    let (more, less) = (answers - expected, expected - answers);
    assert!(
        more.is_empty() && less.is_empty(),
        "{what}: {more:#?}, not {less:#?}"
    );
}

fn compare(files: &Files) {
    for profile in PROFILES {
        let [expected, compacted] = imported(files, profile, false, true);
        assert_same(
            &compacted,
            &expected,
            &format!("{profile}, without bulk load"),
        );
        for cohort_first in [true, false] {
            let what = format!("{profile}, cohort first: {cohort_first}");
            let [before, after] = imported(files, profile, true, cohort_first);
            assert_same(&before, &expected, &what);
            assert_same(&after, &expected, &format!("{what}, compacted"));
        }
    }
}

#[test]
fn half_calls_of_a_bulk_load_do_not_reach_between_its_lines() {
    let line = |pos, genotypes: &str| (pos, genotypes.to_owned());
    let files = Files {
        cohort: vcf(
            "S1\tS2\tS3\tS4",
            &[line(100, "0/.\t0/.\t./.\t0"), line(300, "0/.\t0/.\t./.\t0")],
        ),
        others: ["1/0", "1/1", "1/1", "1/1"]
            .iter()
            .enumerate()
            .map(|(i, gt)| vcf(&format!("S{}", i + 1), &[line(200, gt)]))
            .collect(),
    };
    let [answers, _] = imported(&files, "clinical-dual", true, true);
    let is_exact = |l: &String| l.starts_with("chr1\t200\t") && l.contains("AC=7;AN=8;");
    assert!(answers.iter().any(is_exact), "{answers:?}");
    compare(&files);
}

#[test]
fn a_bulk_load_answers_like_an_import_beside_another_caller() {
    let mut state = 7;
    let people = 8;
    let mut genotypes = vec![GENOTYPES[3]; people];
    let mut lines = Vec::new();
    for i in 1..40 {
        for genotype in &mut genotypes {
            // Equal genotypes follow each other.
            if next(&mut state, 4) == 0 {
                *genotype = GENOTYPES[next(&mut state, GENOTYPES.len())];
            }
        }
        lines.push((100 * i, genotypes.join("\t")));
    }
    let names: Vec<String> = (1..=people).map(|i| format!("S{i}")).collect();
    let mut others = Vec::new();
    for name in &names {
        let mut own = Vec::new();
        for pos in (50..4_000).step_by(50) {
            if next(&mut state, 3) == 0 {
                let genotype = GENOTYPES[next(&mut state, GENOTYPES.len())];
                own.push((pos, genotype.to_owned()));
            }
        }
        others.push(vcf(name, &own));
    }
    compare(&Files {
        cohort: vcf(&names.join("\t"), &lines),
        others,
    });
}
