//! A bulk load joins equal calls of neighbouring lines, which says nothing about the positions between
//! them: together with files of another caller it answers like the same file imported without it.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::fs;

use common::{HEADER, Store};

const PROFILES: [&str; 4] = ["clinical-dual", "biobank-dual", "locus-bcf", "locus-gt"];
const END: &str = "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n";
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
    // Reference blocks, which reach over a line and end before the next one.
    let mut cohort = vcf(&names.join("\t"), &lines);
    for i in (4..40).step_by(8) {
        let block = names
            .iter()
            .map(|_| GENOTYPES[[0, 3, 5, 6][next(&mut state, 4)]]);
        let (block, line) = (
            block.collect::<Vec<_>>().join("\t"),
            format!("chr1\t{}\t", 100 * i),
        );
        let (start, end) = (100 * i - 30, 100 * i + 60);
        let text = format!("chr1\t{start}\t.\tN\t<*>\t.\t.\tEND={end}\tGT\t{block}\n{line}");
        cohort = cohort.replacen(&line, &text, 1);
    }
    compare(&Files {
        cohort: cohort.replacen(HEADER, &format!("{HEADER}{END}"), 1),
        others,
    });
}

/// The genotype of the only sample at each position of the export.
fn genotypes(store: &Store) -> Vec<(String, String)> {
    let export = store.path("out.vcf");
    store.run("export", &["--format", "vcf", "--output", &export]);
    let text = fs::read_to_string(export).unwrap();
    let lines = text.lines().filter(|l| !l.starts_with('#'));
    let fields = lines.map(|l| l.split('\t').collect::<Vec<_>>());
    let genotype = |f: &Vec<&str>| (f[1].to_owned(), f[9].split(':').next().unwrap().to_owned());
    fields.map(|f| genotype(&f)).collect()
}

#[test]
fn phased_runs_of_two_callers_end_at_their_own_unphased_call() {
    let lines = |calls: &[(usize, &str)]| {
        let calls = calls.iter().map(|&(pos, gt)| (pos, gt.to_owned()));
        vcf("S1", &calls.collect::<Vec<_>>())
    };
    let exome = lines(&[(100, "0|."), (300, "0|."), (500, ".|1"), (700, "1|.")]);
    let depth = lines(&[(200, "1|0"), (1_000, "0|."), (1_200, "0/.")]);
    for profile in PROFILES {
        for bulk in [false, true] {
            for exome_first in [false, true] {
                let store = Store::init(&["--plaintext"]);
                let add_exome = || {
                    let more = ["--modality", "srs-wes", "--bulk-load"];
                    ingest(
                        &store,
                        profile,
                        &exome,
                        [1, 1],
                        &more[..if bulk { 3 } else { 2 }],
                    );
                };
                if exome_first {
                    add_exome();
                }
                ingest(&store, profile, &depth, [1, 2], &["--modality", "sv-rd"]);
                if !exome_first {
                    add_exome();
                }
                let what = format!("{profile}, bulk {bulk}, exome first {exome_first}");
                let expected = ("1200".to_owned(), "0/.".to_owned());
                assert!(
                    genotypes(&store).contains(&expected),
                    "{what}: {:?}",
                    genotypes(&store)
                );
                store.run("compact", &["--force"]);
                assert!(genotypes(&store).contains(&expected), "{what}, compacted");
            }
        }
    }
}

#[test]
fn a_run_does_not_bridge_over_the_rest_of_a_half_called_block() {
    let header = HEADER.to_owned() + END;
    let text = vcf(
        "S1\tS2",
        &[
            (1_950, "0|0\t0|0".to_owned()),
            (2_301, "0|0\t0|0".to_owned()),
        ],
    );
    let block = "\nchr1\t1651\t.\tN\t<*>\t.\t.\tEND=1951\tGT\t0/.\t0/0\nchr1\t1950";
    let text = text
        .replace(HEADER, &header)
        .replacen("\nchr1\t1950", block, 1);
    let other = vcf("S3", &[(1_951, "0/1".to_owned())]);
    for profile in PROFILES {
        for more in [
            &["--modality", "srs-wes"][..],
            &["--modality", "srs-wes", "--bulk-load"],
        ] {
            let store = Store::init(&["--plaintext"]);
            ingest(&store, profile, &text, [1, 1], more);
            ingest(&store, profile, &other, [3, 3], &["--modality", "srs-wes"]);
            let is_half = |line: &String| {
                line.starts_with("chr1\t1951")
                    && line.contains("AC=1;AN=5;")
                    && line.contains("\t0/.")
            };
            let found = answers(&store);
            assert!(found.iter().any(is_half), "{profile}, {more:?}: {found:#?}");
        }
    }
}
