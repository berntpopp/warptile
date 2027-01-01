//! Files of several callers about one person: the answer depends neither on the order of the imports
//! nor on when the store was compacted.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::fs;

use common::{HEADER, Store};

const PROFILES: [&str; 4] = ["clinical-dual", "biobank-dual", "locus-bcf", "locus-gt"];
/// Callers whose calls are kept together.
const CALLERS: [&str; 3] = ["srs-wes", "sv-rd", "sv-sr"];
const GENOTYPES: [&str; 8] = ["0/0", "0/1", "1/1", "0/.", "./1", "./.", "0", "1"];

/// Next value below `below` of a linear congruential generator.
fn next(state: &mut u64, below: usize) -> usize {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    usize::try_from(*state >> 33).unwrap() % below
}

/// What one caller says about one person.
struct File {
    person: usize,
    caller: usize,
    text: String,
}

/// `block` is the start and end of a reference block, `calls` are position, allele and genotype.
fn file(
    person: usize,
    caller: usize,
    block: Option<(usize, usize)>,
    calls: &[(usize, &str, &str)],
) -> File {
    let mut text = format!(
        "{HEADER}##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS{person}\n"
    );
    if let Some((start, end)) = block {
        let _ = writeln!(text, "chr1\t{start}\t.\tN\t<*>\t.\t.\tEND={end}\tGT\t0/0");
    }
    for (pos, alt, gt) in calls {
        let _ = writeln!(text, "chr1\t{pos}\t.\tA\t{alt}\t.\tPASS\t.\tGT\t{gt}");
    }
    File {
        person,
        caller,
        text,
    }
}

fn ingest(store: &Store, profile: &str, file: &File) {
    ingest_with(store, profile, file, false);
}

fn ingest_with(store: &Store, profile: &str, file: &File, bulk: bool) {
    let input = store.write("in.vcf", &file.text);
    let subject = file.person.to_string();
    let callset = (file.person * 10 + file.caller).to_string();
    let ids = ["--subject-id", &subject, "--callset-id", &callset];
    let args = ["--input", &input, "--modality", CALLERS[file.caller]];
    let args = [
        &args[..],
        &ids,
        &["--profile", profile, "--allow-empty-genotypes"],
        if bulk { &["--bulk-load"] } else { &[] },
    ]
    .concat();
    store.run("ingest", &args);
}

/// The lines about alleles in the summary of the store and in its `VCF` export, and the samples.
fn answers(store: &Store) -> BTreeSet<String> {
    let table = store.path("rows.tsv");
    let region = ["--contig", "chr1", "--start", "0", "--end", "10000"];
    let args = [&["--mode", "summary", "--out", &table], &region[..]].concat();
    store.run("query", &args);
    let export = store.path("out.vcf");
    store.run("export", &["--format", "vcf", "--output", &export]);
    let text = [table, export].map(|path| fs::read_to_string(path).unwrap());
    let lines = text.iter().flat_map(|t| t.lines());
    lines
        .filter(|l| !l.starts_with("##"))
        .map(str::to_owned)
        .collect()
}

#[test]
fn a_half_call_of_one_caller_and_no_call_of_another_can_be_compacted() {
    let exome = file(1, 0, Some((3650, 3950)), &[(3700, "G", "0/.")]);
    let depth = file(1, 1, Some((3600, 3900)), &[(3700, "G", "./.")]);
    let [carrier, other] = [2, 3].map(|person| file(person, 0, None, &[(3700, "G", "0/1")]));
    for profile in PROFILES {
        for order in [[&carrier, &exome, &depth], [&carrier, &depth, &exome]] {
            let store = Store::init(&["--plaintext"]);
            for file in order {
                ingest(&store, profile, file);
            }
            let before = answers(&store);
            let is_listed = |line: &String| line.contains("AC=1;AN=3;") && line.contains("\t0/.");
            assert!(before.iter().any(is_listed), "{profile}: {before:?}");
            store.run("compact", &["--force"]);
            assert_eq!(answers(&store), before, "{profile}");
            ingest(&store, profile, &other);
            store.run("compact", &["--force"]);
            store.run("delete", &["--shred-subject", "3"]);
            assert_eq!(answers(&store), before, "{profile}");
        }
    }
}

fn assert_same(answers: &BTreeSet<String>, expected: &BTreeSet<String>, what: &str) {
    let (more, less) = (answers - expected, expected - answers);
    assert!(
        more.is_empty() && less.is_empty(),
        "{what}: {more:#?}, not {less:#?}"
    );
}

/// The genotype of a person for whom one caller says `a` and another `b`.
fn joined(a: &'static str, b: &'static str) -> &'static str {
    const WEAK_TO_STRONG: [&str; 8] = ["./.", "0/.", "0/0", "0", "./1", "0/1", "1/1", "1"];
    let is_called = a != "./." && b != "./.";
    if ["0", "1"].iter().any(|gt| [a, b].contains(gt)) && is_called {
        return if a.contains('1') || b.contains('1') {
            "1"
        } else {
            "0"
        };
    }
    let rank = |gt: &str| WEAK_TO_STRONG.iter().position(|g| *g == gt);
    if rank(a) >= rank(b) { a } else { b }
}

/// The genotype of the first sample at each position of the `VCF` export.
fn exported(store: &Store) -> Vec<(usize, String)> {
    let export = store.path("out.vcf");
    store.run("export", &["--format", "vcf", "--output", &export]);
    let text = fs::read_to_string(export).unwrap();
    let lines = text.lines().filter(|l| !l.starts_with('#'));
    lines
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let gt = fields[9].split(':').next().unwrap();
            (fields[1].parse().unwrap(), gt.to_owned())
        })
        .collect()
}

#[test]
fn a_call_of_two_callers_with_the_allele_wins_then_the_more_complete_one() {
    let pairs = GENOTYPES.iter().flat_map(|a| GENOTYPES.map(|b| (*a, b)));
    let pairs: Vec<(usize, &str, &str)> = (1_000..)
        .step_by(10)
        .zip(pairs)
        .map(|(p, (a, b))| (p, a, b))
        .collect();
    let calls = |second: bool| -> Vec<(usize, &str, &str)> {
        let calls = pairs
            .iter()
            .map(|&(p, a, b)| (p, "G", if second { b } else { a }));
        calls.collect()
    };
    let everywhere: Vec<(usize, &str, &str)> = pairs.iter().map(|p| (p.0, "G", "0/1")).collect();
    // A carrier keeps the lines of all alleles in the export.
    let carrier = file(2, 0, None, &everywhere);
    let genotypes = |choose: &dyn Fn(&'static str, &'static str) -> &'static str| {
        let all = GENOTYPES
            .iter()
            .flat_map(|a| GENOTYPES.map(|b| choose(a, b).to_owned()));
        (1_000..)
            .step_by(10)
            .zip(all)
            .collect::<Vec<(usize, String)>>()
    };
    for profile in PROFILES {
        for block in [None, Some((900, 1_800))] {
            let files = [
                file(1, 0, block, &calls(false)),
                file(1, 1, block, &calls(true)),
            ];
            for (reversed, bulk) in [(false, false), (true, false), (false, true), (true, true)] {
                let store = Store::init(&["--plaintext"]);
                ingest(&store, profile, &carrier);
                let order = if reversed { [1, 0] } else { [0, 1] };
                ingest_with(&store, profile, &files[order[0]], bulk);
                ingest_with(&store, profile, &files[order[1]], false);
                let what = format!("{profile}, {block:?}, reversed {reversed}, bulk {bulk}");
                assert_eq!(exported(&store), genotypes(&joined), "{what}");
                store.run("compact", &["--force"]);
                assert_eq!(exported(&store), genotypes(&joined), "{what}, compacted");
                if bulk || profile.starts_with("locus") {
                    continue;
                }
                store.run("delete", &["--callset-id", "11"]);
                assert_eq!(exported(&store), genotypes(&|a, _| a), "{what}, alone");
            }
        }
    }
}

/// Sample, position and allele of every genotype of a `VCF` with one allele per line that has it.
fn carried(vcf: &str) -> BTreeSet<[String; 3]> {
    let rows: Vec<Vec<&str>> = vcf
        .lines()
        .filter(|l| !l.starts_with("##"))
        .map(|l| l.split('\t').collect())
        .collect();
    let mut out = BTreeSet::new();
    for row in &rows[1..] {
        for (name, gt) in rows[0].iter().zip(row).skip(9) {
            if gt.split(':').next().unwrap().contains('1') {
                out.insert([*name, row[1], row[4]].map(str::to_owned));
            }
        }
    }
    out
}

#[test]
fn neither_order_nor_compaction_changes_an_answer() {
    let mut state = 5;
    let mut files = Vec::new();
    for person in 1..=4 {
        for caller in 0..CALLERS.len() {
            let block = (next(&mut state, 4) != 0).then_some((3_500, 4_100));
            let mut calls = Vec::new();
            for pos in (3_600..4_000).step_by(10) {
                for alt in ["G", "T"] {
                    let gt = GENOTYPES[next(&mut state, GENOTYPES.len())];
                    if next(&mut state, 3) != 0 {
                        calls.push((pos, alt, gt));
                    }
                }
            }
            files.push(file(person, caller, block, &calls));
        }
    }
    let of_files: BTreeSet<_> = files.iter().flat_map(|f| carried(&f.text)).collect();
    for profile in PROFILES {
        let mut expected = None;
        for compact_halfway in [false, true] {
            for reversed in [false, true] {
                let store = Store::init(&["--plaintext"]);
                // The callers of a person come in both orders, the people in one.
                let mut files: Vec<&File> = files.iter().collect();
                files.sort_by_key(|f| {
                    let caller = if reversed { 9 - f.caller } else { f.caller };
                    (caller, f.person)
                });
                for (i, file) in files.iter().enumerate() {
                    if compact_halfway && i == files.len() / 2 {
                        store.run("compact", &["--force"]);
                    }
                    ingest(&store, profile, file);
                }
                let what = format!("{profile}, reversed {reversed}, halfway {compact_halfway}");
                let before = answers(&store);
                let expected = expected.get_or_insert_with(|| before.clone());
                assert_same(&before, expected, &what);
                store.run("compact", &["--force"]);
                assert_same(&answers(&store), expected, &format!("{what}, compacted"));
                let export = store.path("split.vcf");
                let args = ["--split-alleles", "--format", "vcf", "--output", &export];
                store.run("export", &args);
                let of_store = carried(&fs::read_to_string(export).unwrap());
                assert_eq!(of_store, of_files, "{what}: no carried allele gets lost");
            }
        }
    }
}
