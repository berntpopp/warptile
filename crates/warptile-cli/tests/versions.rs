//! Several stored callsets per person and technology, one of them current: the store answers like
//! one into which only the current ones were ingested.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::fmt::Write as _;
use std::fs;

use common::{HEADER, Store, files_below};
use serde_json::Value;

/// Next value below `below` of a linear congruential generator.
fn next(state: &mut u64, below: usize) -> usize {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    usize::try_from(*state >> 33).unwrap() % below
}

/// `VCF` of the same samples from another caller: sites come and go, genotypes differ, alleles are
/// split over lines, deleted, starred, missing, half-called and haploid.
fn vcf(state: &mut u64, samples: &[&str]) -> String {
    let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    let mut out = format!("{HEADER}{columns}\t{}\n", samples.join("\t"));
    for (contig, step) in [("chr1", 900), ("chrX", 90_000)] {
        for site in 0..40_u32 {
            if next(state, 4) == 0 {
                continue;
            }
            let pos = 1_000 + site * step;
            let (ref_bases, alt) = match site % 6 {
                0 => ("A", "G,T"),
                1 => ("ACGT", "A"),
                2 => ("C", "T,*"),
                _ => ("A", ["C", "G", "T"][next(state, 3)]),
            };
            let alleles = 2 + alt.matches(',').count();
            let filter = ["PASS", "PASS", "LowQual"][next(state, 3)];
            let _ = write!(
                out,
                "{contig}\t{pos}\t.\t{ref_bases}\t{alt}\t.\t{filter}\t.\tGT:GQ:DP"
            );
            for _ in samples {
                let mut allele = || {
                    let n = next(state, 3 * alleles + 1);
                    match n.checked_sub(2 * alleles) {
                        None => "0".to_owned(),
                        Some(n) if n < alleles => n.to_string(),
                        Some(_) => ".".to_owned(),
                    }
                };
                let gt = match (allele(), allele()) {
                    (a, _) if contig == "chrX" && site % 2 == 0 => a,
                    (a, b) if site % 5 == 0 => format!("{a}|{b}"),
                    (a, b) => format!("{a}/{b}"),
                };
                let _ = write!(out, "\t{gt}:{}:{}", next(state, 99), 5 + next(state, 300));
            }
            out.push('\n');
        }
    }
    out
}

/// Everything readers can ask: genotypes with their qualities, counts and carriers.
fn answers(store: &Store) -> [String; 3] {
    let export = store.path("out.vcf");
    store.run("export", &["--format", "vcf", "--output", &export]);
    let table = store.path("rows.tsv");
    let mut rows = String::new();
    for contig in ["chr1", "chrX"] {
        let args = ["--mode", "summary", "--contig", contig, "--out", &table];
        store.run("query", &args);
        rows += &fs::read_to_string(&table).unwrap();
    }
    let alleles = store.run("inspect", &[])["known_alleles"].to_string();
    [fs::read_to_string(export).unwrap(), rows, alleles]
}

const SAMPLES: [&str; 3] = ["ann", "bob", "cas"];

fn store_with(flags: &[&str], ingest: &[&str], text: &str) -> Store {
    let store = Store::init(flags);
    let input = store.write("first.vcf", text);
    store.run("ingest", &[&["--input", input.as_str()], ingest].concat());
    store
}

fn statuses(store: &Store) -> Vec<String> {
    let listed = store.run("callsets", &["--all", "--json"]);
    let rows = listed["callsets"].as_array().unwrap().iter();
    rows.map(|r| {
        format!(
            "{}:{}",
            r["callset_id"].as_str().unwrap(),
            r["status"].as_str().unwrap()
        )
    })
    .collect()
}

#[test]
fn the_current_version_answers_like_a_store_that_only_has_it() {
    let mut state = 5;
    for (flags, first, profile) in [
        (vec!["--plaintext"], vec![], "clinical-dual"),
        (vec!["--plaintext"], vec!["--bulk-load"], "clinical-dual"),
        (vec![], vec![], "clinical-dual"),
        (
            vec!["--plaintext"],
            vec!["--mode", "lossless"],
            "biobank-dual",
        ),
    ] {
        let context = format!("{flags:?} {first:?} {profile}");
        let [old, new] = [vcf(&mut state, &SAMPLES), vcf(&mut state, &SAMPLES)];
        let args = [&first[..], &["--profile", profile, "--label", "gatk"]].concat();
        let store = store_with(&flags, &args, &old);
        let want_old = answers(&store);
        // The expected answers for the new file come from a store without the old one.
        let plain = ["--profile", profile, "--mode", "lossless"];
        let want_new = answers(&store_with(&flags, &plain, &new));
        assert_ne!(want_old, want_new);

        let input = store.write("second.vcf", &new);
        let keep = [
            "--input",
            &input,
            "--keep-current",
            "--label",
            "deepvariant",
        ];
        let kept = store.run("ingest", &keep);
        assert_eq!(kept["callsets"].as_array().unwrap().len(), 3, "{context}");
        assert_eq!(answers(&store), want_old, "{context}: only kept");
        assert_eq!(store.run("ingest", &keep)["status"], "unchanged");

        let used = store.run("callsets", &["--use-label", "deepvariant"]);
        assert_eq!(used["current"].as_array().unwrap().len(), 3);
        assert_eq!(answers(&store), want_new, "{context}: used");
        store.run("compact", &["--force"]);
        assert_eq!(answers(&store), want_new, "{context}: used and compacted");
        let again = store.run("callsets", &["--use-label", "deepvariant"]);
        assert_eq!(again["status"], "unchanged");
        assert_eq!(
            statuses(&store),
            [
                "1:kept", "4:active", "2:kept", "5:active", "3:kept", "6:active"
            ]
        );

        // One person after the other, back to the first file.
        for id in ["1", "2", "3"] {
            store.run("callsets", &["--use", id]);
        }
        assert_eq!(answers(&store), want_old, "{context}: back");
        store.run("compact", &["--force"]);

        // Every version can be exported as before, and its erasure leaves the others.
        for id in ["1", "4"] {
            let export = store.path("one.vcf");
            store.run(
                "export",
                &["--format", "vcf", "--callset-id", id, "--output", &export],
            );
        }
        let before = answers(&store);
        store.run("delete", &["--callset-id", "4"]);
        assert_eq!(answers(&store), before, "{context}: purged");
        assert!(
            store
                .fail("callsets", &["--use", "4"])
                .contains("was deleted")
        );
        let gone = ["--format", "vcf", "--callset-id", "4", "--output", "-"];
        store.fail("export", &gone);
        let listed = store.run("callsets", &["--all", "--json"]).to_string();
        assert_eq!(listed.matches("second.vcf").count(), 2, "{context}");
    }
}

/// Position, bases and the other fields of every `ALT` copy in a `VCF` of one sample.
fn carried(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.split('\t').collect();
        let (gt, rest) = f[9].split_once(':').unwrap();
        for n in gt.split(['/', '|']).filter_map(|n| n.parse::<usize>().ok()) {
            if let Some(alt) = n.checked_sub(1).and_then(|n| f[4].split(',').nth(n)) {
                out.push(format!("{} {} {} {alt} {} {rest}", f[0], f[1], f[3], f[6]));
            }
        }
    }
    out
}

#[test]
fn every_version_stays_exactly_exportable() {
    let mut state = 77;
    for first in [vec![], vec!["--bulk-load"]] {
        let [old, new] = std::array::from_fn(|_| vcf(&mut state, &SAMPLES));
        let third = vcf(&mut state, &["ann", "cas"]);
        let store = store_with(&["--plaintext"], &first, &old);
        let export = |id: &str| {
            let path = store.path("one.vcf");
            store.run(
                "export",
                &["--format", "vcf", "--callset-id", id, "--output", &path],
            );
            fs::read_to_string(path).unwrap()
        };
        let before = ["1", "2", "3"].map(export);
        let second = store.write("second.vcf", &new);
        store.run("ingest", &["--input", &second, "--make-current"]);
        assert_eq!(["1", "2", "3"].map(export), before, "{first:?}");
        store.run("delete", &["--callset-id", "4"]);
        store.run("compact", &["--force"]);
        assert_eq!(["1", "2", "3"].map(export), before, "{first:?} deleted");
        // The alleles that only the second person had are erased, also from the lines of the others
        // in a bulk load. What the others carry stays, although no current callset has it.
        store.run("delete", &["--shred-subject", "2"]);
        for (id, was) in [("1", &before[0]), ("3", &before[2])] {
            assert_eq!(carried(&export(id)), carried(was), "{first:?} erased");
        }
        let one = store.write("third.vcf", &third);
        store.run(
            "ingest",
            &["--input", &one, "--modality", "ont-wgs", "--make-current"],
        );
        assert_eq!(carried(&export("3")), carried(&before[2]), "{first:?}");
        assert!(carried(&before[2]).len() > 10);
    }
}

#[test]
fn a_set_aside_callset_leaves_the_decision_to_another_technology() {
    let mut state = 21;
    let [hifi, wes] = std::array::from_fn(|_| vcf(&mut state, &["ann"]));
    let store = store_with(&["--plaintext"], &["--subject-id", "7"], &hifi);
    let other = store.write("wes.vcf", &wes);
    store.run(
        "ingest",
        &[
            "--input",
            &other,
            "--subject-id",
            "7",
            "--modality",
            "srs-wes",
        ],
    );
    let both = answers(&store);
    store.run("callsets", &["--set-aside", "1"]);
    let only = store_with(
        &["--plaintext"],
        &["--subject-id", "7", "--modality", "srs-wes"],
        &wes,
    );
    assert_eq!(answers(&store), answers(&only));
    let again = store.run("callsets", &["--set-aside", "1"]);
    assert_eq!(again["status"], "unchanged");
    store.run("callsets", &["--use", "1"]);
    assert_eq!(answers(&store)[0], both[0]);
}

#[test]
fn erasing_a_person_erases_every_version() {
    let marker = |n: u32| common::one_site_vcf("annika", n);
    let store = store_with(&["--plaintext"], &["--label", "first"], &marker(1_111));
    for (pos, label) in [(2_222, "second"), (3_333, "third")] {
        let input = store.write(&format!("{label}.vcf"), &marker(pos));
        store.run(
            "ingest",
            &["--input", &input, "--keep-current", "--label", label],
        );
    }
    let other = store.write("bob.vcf", &common::one_site_vcf("bob", 9));
    store.run("ingest", &["--input", &other, "--subject-id", "2"]);
    store.run("delete", &["--shred-subject", "1"]);
    for id in ["1", "2", "3"] {
        store.fail(
            "export",
            &["--format", "vcf", "--callset-id", id, "--output", "-"],
        );
        store.fail("callsets", &["--use", id]);
    }
    let files = files_below(std::path::Path::new(&store.path("store")));
    assert!(!files.keys().any(|name| name.contains("pending")));
    for (name, bytes) in files {
        for word in ["annika", "second", "third"] {
            let found = bytes.windows(word.len()).any(|w| w == word.as_bytes());
            assert!(!found, "{word} in {name}");
        }
    }
}

#[test]
fn a_comparison_counts_and_lists_the_differences() {
    let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tann\n";
    let file = |rows: &[&str]| {
        let rows = rows.iter().map(|r| {
            let f: Vec<&str> = r.split(' ').collect();
            format!(
                "chr1\t{}\t.\t{}\t{}\t.\tPASS\t.\tGT\t{}\n",
                f[0], f[1], f[2], f[3]
            )
        });
        format!("{HEADER}{columns}{}", rows.collect::<String>())
    };
    let first = file(&[
        "100 A G 0/1",
        "200 A G 0|1",
        "300 C T 1/1",
        "400 CAA C 0/1",
        "500 A G,T 1/2",
        "600 A G ./.",
    ]);
    // The deletion is written with a needless base, and 500 is split over two lines.
    let second = file(&[
        "100 A G 0/0",
        "200 A G 0/1",
        "300 C T 0/1",
        "400 CAAG CG 0/1",
        "500 A G 0/1",
        "600 A G 0/1",
        "700 A AT 1/1",
    ]);
    let store = store_with(&["--plaintext"], &[], &first);
    let input = store.write("second.vcf", &second);
    store.run(
        "ingest",
        &["--input", &input, "--keep-current", "--label", "dv"],
    );
    let table = store.path("diff.tsv");
    let report = store.run("callsets", &["--compare", "1", "2", "--out", &table]);
    let count = |key: &str| {
        let c = &report[key];
        [&c["snv"], &c["indel"], &c["other"]].map(|n: &Value| n.as_u64().unwrap())
    };
    assert_eq!(count("only_in_1"), [2, 0, 0], "100 G and 500 T");
    assert_eq!(count("only_in_2"), [1, 1, 0], "600 G and 700 AT");
    assert_eq!(count("different_genotype"), [1, 0, 0], "300");
    assert_eq!(count("equal"), [2, 1, 0], "200, 500 G and 400");
    assert_eq!(report["callset_2"]["label"], "dv");
    let text = fs::read_to_string(&table).unwrap();
    let rows: Vec<&str> = text.lines().skip(1).collect();
    assert_eq!(
        rows,
        [
            "chr1\t100\tA\tG\tsnv\tonly_1\t0/1\tref",
            "chr1\t300\tC\tT\tsnv\tgenotype\t1/1\t0/1",
            "chr1\t500\tA\tT\tsnv\tonly_1\t2/1\tref",
            "chr1\t600\tA\tG\tsnv\tonly_2\tmissing\t0/1",
            "chr1\t700\tA\tAT\tindel\tonly_2\tNA\t1/1",
        ]
    );
}

#[test]
fn persons_are_matched_by_name_and_new_ones_get_a_current_callset() {
    let store = store_with(&["--plaintext"], &[], &common::one_site_vcf("ann", 5));
    let bob = store.write("bob.vcf", &common::one_site_vcf("bob", 6));
    let error = store.fail("ingest", &["--input", &bob, "--keep-current"]);
    assert!(
        error.contains("no person") && error.contains("bob"),
        "{error}"
    );
    let wrong = ["--input", &bob, "--keep-current", "--subject-id", "1"];
    assert!(store.fail("ingest", &wrong).contains("\"ann\""));
    let map = store.write("map.tsv", "sample\tsubject_id\tsex\nbob\t1\tF\n");
    let as_ann = ["--input", &bob, "--samples", &map];
    store.run("ingest", &[&as_ann[..], &["--keep-current"]].concat());
    let listed = store.run("callsets", &["--json"]);
    assert_eq!(listed["callsets"][1]["sample"], "ann", "{listed}");
    let map = store.write("map2.tsv", "sample\tsubject_id\tsex\nbob\t2\tunknown\n");
    store.run(
        "ingest",
        &["--input", &bob, "--keep-current", "--samples", &map],
    );
    assert_eq!(statuses(&store), ["1:active", "2:kept", "3:active"]);
    // The same file again: current for one person, only stored for the other.
    let again = store.run(
        "ingest",
        &["--input", &bob, "--make-current", "--samples", &map],
    );
    assert_eq!(again["already_stored"][0]["callset_id"], 3, "{again}");
    let error = store.fail("ingest", &[&as_ann[..], &["--make-current"]].concat());
    assert!(error.contains("callsets --use 2"), "{error}");
}

#[test]
fn stores_without_capsules_say_why_they_have_no_versions() {
    let args = ["--profile", "locus-gt", "--bulk-load"];
    let store = store_with(&["--plaintext"], &args, &common::one_site_vcf("ann", 5));
    let input = store.write("b.vcf", &common::one_site_vcf("ann", 6));
    for option in ["--keep-current", "--make-current"] {
        let error = store.fail("ingest", &["--input", &input, option]);
        assert!(error.contains("locus-gt"), "{error}");
    }
    for option in ["--use", "--set-aside"] {
        let error = store.fail("callsets", &[option, "1"]);
        assert!(error.contains("locus-gt"), "{error}");
    }
    assert!(
        store
            .fail("callsets", &["--compare", "1", "1"])
            .contains("locus-gt")
    );
}

/// [`answers`] without the phase of missing genotypes, which `delete` and `--set-aside` can lose until
/// the next compaction where nobody else has a genotype.
fn unphased_missing(store: &Store) -> [String; 3] {
    answers(store).map(|text| text.replace(".|.", "./."))
}

/// The answers after a change that was interrupted at every point: those before or after it for each
/// person, and those after it once the command was repeated.
fn interrupted(full: &Store, command: &str, args: &[&str], persons: usize) {
    let before = unphased_missing(full);
    let done = full.duplicate();
    done.run(command, args);
    let after = unphased_missing(&done);
    assert_ne!(before, after);
    let mut between = std::collections::BTreeSet::new();
    for point in 1.. {
        let store = full.duplicate();
        if !store.crash(command, args, point) {
            assert!(point > 5);
            break;
        }
        // Any other writing command finishes what was started.
        store.run("compact", &[]);
        assert!(
            !std::path::Path::new(&store.path("store/warptile_meta/pending_erasure.bin")).exists()
        );
        between.insert(unphased_missing(&store));
        store.run(command, args);
        let repeated = unphased_missing(&store);
        for (got, want) in repeated.iter().zip(&after) {
            let first = got.lines().zip(want.lines()).find(|(a, b)| a != b);
            assert_eq!(first, None, "{command} {args:?} point {point}");
        }
        assert_eq!(repeated, after, "{command} {args:?} point {point}");
    }
    assert!(between.contains(&before) && between.contains(&after));
    assert_eq!(
        between.len(),
        persons + 1,
        "{command} {args:?}: one person after the other"
    );
}

#[test]
fn an_interrupted_change_can_be_repeated() {
    let mut state = 9;
    let samples = &SAMPLES[..2];
    for first in [vec![], vec!["--bulk-load"]] {
        let [old, new, third] = std::array::from_fn(|_| vcf(&mut state, samples));
        let store = store_with(&["--plaintext"], &first, &old);
        let second = store.write("second.vcf", &new);
        store.run(
            "ingest",
            &["--input", &second, "--keep-current", "--label", "dv"],
        );
        interrupted(&store, "callsets", &["--use-label", "dv"], 2);
        if !first.is_empty() {
            // The other commands do not treat bulk-loaded callsets differently.
            continue;
        }
        interrupted(&store, "callsets", &["--set-aside", "1"], 1);
        let third = store.write("third.vcf", &third);
        interrupted(&store, "ingest", &["--input", &third, "--make-current"], 2);
    }
}

#[test]
fn an_interrupted_erasure_of_a_version_is_finished() {
    let mut state = 31;
    let [old, new] = std::array::from_fn(|_| vcf(&mut state, &SAMPLES[..1]));
    let full = store_with(&["--plaintext"], &[], &old);
    let second = full.write("second.vcf", &new);
    full.run("ingest", &["--input", &second, "--keep-current"]);
    let want = answers(&full);
    for point in 1.. {
        let store = full.duplicate();
        let crashed = store.crash("delete", &["--callset-id", "2"], point);
        if crashed {
            store.run("compact", &[]);
        }
        assert_eq!(answers(&store), want, "point {point}");
        if statuses(&store) == ["1:active", "2:deleted"] {
            store.fail(
                "export",
                &["--format", "vcf", "--callset-id", "2", "--output", "-"],
            );
            let log = store.run("callsets", &["--all", "--json"]).to_string();
            assert!(!log.contains("second.vcf"), "point {point}: {log}");
        } else {
            assert!(crashed);
            store.run("callsets", &["--compare", "1", "2"]);
        }
        if !crashed {
            break;
        }
    }
}

/// A `gVCF` of a man: reference blocks, a deletion with `*` below it, hemizygous and mitochondrial
/// calls.
fn gvcf(shift: u32) -> String {
    let at = |pos: u32| pos + shift;
    let mut out = format!(
        "{HEADER}##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n##contig=<ID=chrM,length=16569>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tann\n"
    );
    for (contig, pos, alleles, info, call) in [
        ("chr1", 100, "A\t<NON_REF>", "END=190", "0/0:60:30"),
        ("chr1", 200, "ACGT\tA,<NON_REF>", ".", "0/1:50:30"),
        ("chr1", 202, "G\t*,T,<NON_REF>", ".", "1/2:50:30"),
        ("chr1", 300 + shift, "C\tT,<NON_REF>", ".", "1|1:9:4"),
        ("chrX", at(50_000_000), "C\tT,<NON_REF>", ".", "1:50:15"),
        (
            "chrX",
            60_000_000,
            "C\t<NON_REF>",
            "END=60000090",
            "0:50:15",
        ),
        ("chrM", at(3_000), "C\tT,<NON_REF>", ".", "0/1:50:900"),
    ] {
        let _ = writeln!(
            out,
            "{contig}\t{pos}\t.\t{alleles}\t.\tPASS\t{info}\tGT:GQ:DP\t{call}"
        );
    }
    out
}

#[test]
fn name_sex_and_coverage_stay_with_the_person_and_blocks_with_the_version() {
    let dir = tempfile::tempdir().unwrap();
    let path = |name: &str| dir.path().join(name).to_str().unwrap().to_owned();
    fs::write(path("map.tsv"), "sample\tsubject_id\tsex\nann\t5\tM\n").unwrap();
    fs::write(path("a.g.vcf"), gvcf(0)).unwrap();
    fs::write(path("b.g.vcf"), gvcf(7)).unwrap();
    fs::write(
        path("depth.bed"),
        "chr1\t0\t1000\t30\nchrX\t0\t70000000\t15\n",
    )
    .unwrap();
    let run = |store: &str, command: &str, args: &[&str]| {
        let uri = format!("file://{}", path(store));
        let state = path(&format!("{store}-state"));
        let access = ["--plaintext", "--store", &uri, "--local-state-dir", &state];
        let out = common::warptile(&[&[command], &access[..], args].concat());
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{command} {args:?}: {error}");
    };
    let answers = |store: &str| {
        let out = path("out");
        let mut text = String::new();
        run(store, "export", &["--format", "vcf", "--output", &out]);
        text += &fs::read_to_string(&out).unwrap();
        for contig in ["chr1", "chrX", "chrM"] {
            run(
                store,
                "query",
                &["--mode", "summary", "--contig", contig, "--out", &out],
            );
            text += &fs::read_to_string(&out).unwrap();
        }
        run(store, "coverage", &["--out", &out]);
        text + &fs::read_to_string(&out).unwrap()
    };
    let map = path("map.tsv");
    let ingest = |store: &str, file: &str, more: &[&str]| {
        let file = path(file);
        run(
            store,
            "ingest",
            &[&["--input", &file, "--samples", &map], more].concat(),
        );
    };
    let depth = path("depth.bed");
    let mut want = Vec::new();
    for (store, file) in [("a", "a.g.vcf"), ("b", "b.g.vcf")] {
        run(store, "init", &[]);
        ingest(store, file, &[]);
        run(store, "coverage", &["--input", &depth, "--sample", "ann"]);
        want.push(answers(store));
    }
    assert_ne!(want[0], want[1]);
    run("both", "init", &[]);
    ingest("both", "a.g.vcf", &[]);
    run("both", "coverage", &["--input", &depth, "--sample", "ann"]);
    ingest("both", "b.g.vcf", &["--keep-current"]);
    assert_eq!(answers("both"), want[0]);
    run("both", "callsets", &["--use", "2"]);
    assert_eq!(answers("both"), want[1]);
    // Without any current callset, the person is still known.
    run("both", "callsets", &["--set-aside", "2"]);
    run("both", "compact", &["--force"]);
    run("both", "callsets", &["--use", "1"]);
    assert_eq!(answers("both"), want[0]);
}
