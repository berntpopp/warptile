//! A store that people were added to in batches is the store of one import of everybody.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

#[path = "../../warptile-core/tests/support/pieces.rs"]
mod pieces;

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use common::{HEADER, Store};

/// Enough that alleles become common, with 512 carriers, by a later batch.
const PEOPLE: usize = 620;
/// First person of every batch.
const BATCHES: [usize; 5] = [0, 200, 201, 560, PEOPLE];
const PROFILES: [&str; 4] = ["clinical-dual", "biobank-dual", "locus-bcf", "locus-gt"];

/// Next value below `below` of a linear congruential generator.
fn next(state: &mut u64, below: usize) -> usize {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    usize::try_from(*state >> 33).unwrap() % below
}

struct Line {
    /// The columns up to `FORMAT`.
    site: String,
    calls: Vec<String>,
}

/// Records with every kind of call. Some people have nothing but missing calls at some records.
fn records(state: &mut u64) -> Vec<Line> {
    let mut out = Vec::new();
    let mut pos = 60_000;
    for n in 0..90 {
        // Every fifth record is a long deletion, and the next one mostly lies inside it.
        pos += if n % 5 == 1 {
            1 + next(state, 28)
        } else {
            40 + next(state, 400)
        };
        let contig = if n < 70 { "chr1" } else { "chrX" };
        let (reference, alt) = match n % 5 {
            0 => ("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA", "A"),
            1 => ("C", "G,*"),
            2 => ("A", "G,T"),
            _ => ("A", "G"),
        };
        let alleles = 1 + alt.split(',').count();
        let share = [2, 30, 400, 950][next(state, 4)];
        // Without the record inside the deletion, its carriers would have a `*` there.
        let without = (n % 7 == 3 && n % 5 != 1).then(|| next(state, BATCHES.len() - 1));
        let calls = (0..PEOPLE).map(|person| {
            let is_out = without.is_some_and(|b| (BATCHES[b]..BATCHES[b + 1]).contains(&person));
            if is_out || next(state, 40) == 0 {
                return "./.:.:.".to_owned();
            }
            let mut copy = || {
                let carried = next(state, 1_000) < share;
                if carried {
                    1 + next(state, alleles - 1)
                } else {
                    0
                }
            };
            let (a, b) = (copy(), copy());
            let one_copy = contig == "chrX" && person % 2 == 0;
            let sep = if next(state, 4) == 0 { '/' } else { '|' };
            let gt = if one_copy {
                a.to_string()
            } else {
                format!("{a}{sep}{b}")
            };
            format!("{gt}:{}:{}", next(state, 99), 5 + next(state, 60))
        });
        let calls = calls.collect();
        let filter = if n % 11 == 0 { "LowQual" } else { "PASS" };
        out.push(Line {
            site: format!("{contig}\t{pos}\t.\t{reference}\t{alt}\t.\t{filter}\t.\tGT:GQ:DP"),
            calls,
        });
        if n % 6 == 0 {
            // A block without variants.
            pos += 40;
            let end = pos + 50 + next(state, 9_000);
            let calls = (0..PEOPLE).map(|_| format!("0/0:{}:20", next(state, 60)));
            out.push(Line {
                calls: calls.collect(),
                site: format!("{contig}\t{pos}\t.\tA\t<NON_REF>\t.\tPASS\tEND={end}\tGT:GQ:DP"),
            });
            pos = end;
        }
    }
    out
}

/// `VCF` text of the people `from..to`. `skip` leaves out records where all their calls are missing.
fn vcf(records: &[Line], from: usize, to: usize, skip: bool) -> String {
    let mut out = HEADER.to_owned();
    out.push_str("##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n");
    out.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for person in from..to {
        let _ = write!(out, "\tP{person:03}");
    }
    out.push('\n');
    for line in records {
        let calls = &line.calls[from..to];
        if skip && calls.iter().all(|call| call.starts_with("./.")) {
            continue;
        }
        let _ = writeln!(out, "{}\t{}", line.site, calls.join("\t"));
    }
    out
}

fn add(store: &Store, text: &str, profile: &str, first: usize) {
    let input = store.write("in.vcf", text);
    let id = (first + 1).to_string();
    let args = ["--input", &input, "--profile", profile, "--bulk-load"];
    let ids = ["--subject-id", id.as_str(), "--callset-id", id.as_str()];
    store.run("ingest", &[&args[..], &ids].concat());
}

/// Counts of every allele, and the genotypes of all people.
fn answers(store: &Store) -> String {
    let mut out = String::new();
    let table = store.path("rows.tsv");
    for contig in ["chr1", "chrX"] {
        let args = ["--mode", "summary", "--contig", contig, "--out", &table];
        store.run("query", &args);
        out.push_str(&fs::read_to_string(&table).unwrap());
    }
    let export = store.path("out.vcf");
    store.run("export", &["--format", "vcf", "--output", &export]);
    out + &fs::read_to_string(export).unwrap()
}

/// Contents of the tiles that are not outdated, if each has an object of its own.
fn tiles(store: &Store) -> BTreeSet<Vec<u8>> {
    store.run("cleanup", &[]);
    let files = pieces::pieces_below(Path::new(&store.path("store/data")));
    let tiles = files.into_iter().filter(|(name, _)| name.contains(".wtl"));
    let tiles: BTreeSet<_> = tiles.map(|(_, content)| content).collect();
    assert!(!tiles.is_empty());
    tiles
}

/// Puts another version in the place of the callset of person 7.
fn replace(store: &Store, lines: &[Line]) {
    let same = Line {
        site: lines[2].site.clone(),
        calls: vec!["0|1:33:21".to_owned(); 8],
    };
    let input = store.write("new.vcf", &vcf(&[same], 7, 8, false));
    let ids = ["--old-callset-id", "8", "--new-callset-id", "9000"];
    store.run("replace", &[&ids[..], &["--input", &input]].concat());
}

fn assert_same(found: &str, expected: &str, context: &str) {
    for (found, expected) in found.lines().zip(expected.lines()) {
        let columns = found.split('\t').zip(expected.split('\t')).enumerate();
        let differing: Vec<_> = columns.filter(|(_, (f, e))| f != e).take(8).collect();
        let line: String = expected.chars().take(120).collect();
        assert!(differing.is_empty(), "{context}: {differing:?} in {line}");
    }
    assert!(found == expected, "{context}: number of lines or columns");
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn batches_give_the_store_of_one_import() {
    let mut state = 5;
    for (profile, skip) in PROFILES.into_iter().flat_map(|p| [(p, false), (p, true)]) {
        let lines = records(&mut state);
        let context = format!("{profile} {skip}");
        let whole = Store::init(&["--plaintext"]).with_object_per_tile();
        add(&whole, &vcf(&lines, 0, PEOPLE, false), profile, 0);
        let batches = Store::init(&["--plaintext"]).with_object_per_tile();
        // The second and the last batch become parts of their own.
        let parts = Store::init(&["--plaintext"])
            .with_object_per_tile()
            .with_small_parts();
        let versions = Store::init(&["--plaintext"])
            .with_object_per_tile()
            .with_small_parts();
        for (n, range) in BATCHES.windows(2).enumerate() {
            let text = vcf(&lines, range[0], range[1], skip);
            add(&batches, &text, profile, range[0]);
            add(&parts, &text, profile, range[0]);
            add(&versions, &text, profile, range[0]);
            if n == 1 {
                replace(&versions, &lines);
            }
        }
        let expected = answers(&whole);
        assert_same(&answers(&batches), &expected, &context);
        assert_same(&answers(&parts), &expected, &format!("{context} parts"));
        assert!(tiles(&parts).len() > tiles(&batches).len(), "{context}");
        let sites = |store: &Store| {
            let files = common::files_below(Path::new(&store.path("store/warptile_meta")));
            let files = files
                .into_iter()
                .filter(|(name, _)| name.starts_with("alleles"));
            files.collect::<Vec<_>>()
        };
        assert!(sites(&whole).len() > 1, "{context} files of sites");
        for store in [&batches, &parts] {
            assert!(sites(store) == sites(&whole), "{context} sites");
        }
        for store in [&whole, &batches, &parts] {
            store.run("compact", &["--force"]);
        }
        assert_same(
            &answers(&batches),
            &expected,
            &format!("{context} compacted"),
        );
        let context_parts = format!("{context} parts compacted");
        assert_same(&answers(&parts), &expected, &context_parts);
        // The number of compactions is in the tiles.
        for _ in 2..BATCHES.len() {
            whole.run("compact", &["--force"]);
        }
        if !skip {
            assert!(tiles(&batches) == tiles(&whole), "{context} tiles");
            assert!(tiles(&parts) == tiles(&whole), "{context} tiles of parts");
        }

        replace(&whole, &lines);
        let expected = answers(&whole);
        assert_same(
            &answers(&versions),
            &expected,
            &format!("{context} versions"),
        );
        versions.run("compact", &["--force"]);
        assert!(
            answers(&versions) == expected,
            "{context} versions compacted"
        );
    }
}

/// What stores without capsules tell must not depend on whether a file was imported at once, as those
/// with many samples are, or one person after the other, as with `--keep-current`.
#[test]
fn an_import_at_once_is_one_person_after_the_other() {
    let mut state = 11;
    for profile in ["locus-bcf", "locus-gt"] {
        let lines = records(&mut state);
        let [at_once, one_by_one] = [(); 2].map(|()| Store::init(&["--plaintext"]));
        for (from, to) in [(0, 90), (90, 100), (100, 160)] {
            let text = vcf(&lines, from, to, false);
            let id = (from + 1).to_string();
            for (store, single) in [(&at_once, false), (&one_by_one, true)] {
                let input = store.write("in.vcf", &text);
                let args = ["--input", &input, "--profile", profile];
                let ids = ["--subject-id", id.as_str(), "--callset-id", id.as_str()];
                let single: &[&str] = if single { &["--keep-current"] } else { &[] };
                let report = store.run("ingest", &[&args[..], &ids, single].concat());
                let is_at_once = report.get("bulk_load").is_some();
                assert_eq!(
                    is_at_once,
                    !single.contains(&"--keep-current") && to - from > 16
                );
                let callsets = report["callsets"].as_array().unwrap();
                assert_eq!(callsets.len(), to - from, "{report}");
                assert_eq!(callsets[1]["sample_name"], format!("P{:03}", from + 1));
                assert_eq!(callsets[1]["callset_id"], from + 2);
            }
            let reads = |store: &Store| {
                // A store of genotypes alone refuses filters on reads.
                if profile == "locus-gt" {
                    return answers(store);
                }
                let table = store.path("reads.tsv");
                let few = "count(everyone, noncarrier and ad < 2) >= 1";
                store.run("query", &["--where", few, "--out", &table]);
                answers(store) + &fs::read_to_string(table).unwrap()
            };
            assert_same(
                &reads(&at_once),
                &reads(&one_by_one),
                &format!("{profile} {to}"),
            );
        }
        for store in [&at_once, &one_by_one] {
            store.run("compact", &["--force"]);
        }
        assert_same(
            &answers(&at_once),
            &answers(&one_by_one),
            &format!("{profile} compacted"),
        );
    }
}
