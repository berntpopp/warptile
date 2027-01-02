//! Several stored callsets per person and technology, one of them current: the store answers like
//! one into which only the current ones were ingested.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::fmt::Write as _;
use std::fs;

use common::callers::{answers, carried, vcf};
use common::{HEADER, Store, contents_below};
use serde_json::Value;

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
        (vec!["--plaintext"], vec![], "locus-bcf"),
        (vec!["--plaintext"], vec!["--bulk-load"], "locus-bcf"),
        (vec![], vec![], "locus-bcf"),
        (vec!["--plaintext"], vec![], "locus-gt"),
        (vec!["--plaintext"], vec!["--bulk-load"], "locus-gt"),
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

#[test]
fn every_version_stays_exactly_exportable() {
    let mut state = 77;
    for first in [
        vec![],
        vec!["--bulk-load"],
        vec!["--profile", "locus-bcf"],
        vec!["--profile", "locus-gt", "--bulk-load"],
    ] {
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
        for (got, want) in ["1", "2", "3"].map(export).iter().zip(&before) {
            let first_other = got.lines().zip(want.lines()).find(|(a, b)| a != b);
            assert_eq!(first_other, None, "{first:?}");
            assert_eq!(got, want);
        }
        store.run("delete", &["--callset-id", "4"]);
        store.run("compact", &["--force"]);
        let after = ["1", "2", "3"].map(export);
        if first.contains(&"--profile") {
            // An allele that only the deleted callset had is erased from the site list of the first
            // file, too, unless a person carries it there.
            assert_eq!(
                after.map(|t| carried(&t)),
                before.each_ref().map(|t| carried(t))
            );
        } else {
            assert_eq!(after, before, "{first:?} deleted");
        }
        // The alleles that only the second person had are erased, also from the lines of the others
        // in a bulk load. What the others carry stays, although no current callset has it.
        store.run("delete", &["--shred-subject", "2"]);
        for (id, was) in [("1", &before[0]), ("3", &before[2])] {
            // Tiles store that a chromosome is deleted there, but not on which line the file said
            // it. Without an allele at the position no line is left that can show the `*`.
            let alleles = |text: &str| {
                let mut found = carried(text);
                found.retain(|c| !(first.contains(&"--profile") && c.contains(" * ")));
                found
            };
            assert_eq!(alleles(&export(id)), alleles(was), "{first:?} erased");
        }
        let one = store.write("third.vcf", &third);
        store.run(
            "ingest",
            &["--input", &one, "--modality", "ont-wgs", "--make-current"],
        );
        assert_eq!(carried(&export("3")), carried(&before[2]), "{first:?}");
        assert!(carried(&before[2]).len() > 5);
    }
}

#[test]
fn a_set_aside_callset_leaves_the_decision_to_another_technology() {
    let mut state = 21;
    for profile in ["clinical-dual", "locus-bcf", "locus-gt"] {
        let [hifi, wes] = std::array::from_fn(|_| vcf(&mut state, &["ann"]));
        let first = ["--subject-id", "7", "--profile", profile];
        let store = store_with(&["--plaintext"], &first, &hifi);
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
            &[&first[..], &["--modality", "srs-wes"]].concat(),
            &wes,
        );
        if profile == "clinical-dual" {
            assert_eq!(answers(&store), answers(&only));
        } else {
            // The other file could have named the uncarried alleles at positions that it has.
            let calls = |store: &Store| carried(&answers(store)[0]);
            assert_eq!(calls(&store), calls(&only), "{profile}");
        }
        let again = store.run("callsets", &["--set-aside", "1"]);
        assert_eq!(again["status"], "unchanged");
        store.run("callsets", &["--use", "1"]);
        assert_eq!(answers(&store)[0], both[0], "{profile}");
    }
}

#[test]
fn erasing_a_person_erases_every_version() {
    for profile in ["clinical-dual", "locus-bcf", "locus-gt"] {
        let marker = |n: u32| common::one_site_vcf("annika", n);
        let first = ["--label", "first", "--profile", profile];
        let store = store_with(&["--plaintext"], &first, &marker(1_111));
        for (pos, label) in [(2_222, "second"), (3_333, "third")] {
            let input = store.write(&format!("{label}.vcf"), &marker(pos));
            store.run(
                "ingest",
                &["--input", &input, "--keep-current", "--label", label],
            );
        }
        let other = store.write("bob.vcf", &common::one_site_vcf("bob", 9));
        store.run("ingest", &["--input", &other, "--subject-id", "2"]);
        store.run("callsets", &["--use", "3"]);
        store.run("delete", &["--shred-subject", "1"]);
        for id in ["1", "2", "3"] {
            store.fail(
                "export",
                &["--format", "vcf", "--callset-id", id, "--output", "-"],
            );
            store.fail("callsets", &["--use", id]);
        }
        let files = contents_below(std::path::Path::new(&store.path("store")));
        assert!(!files.keys().any(|name| name.contains("pending")));
        for (name, bytes) in files {
            for word in ["annika", "second", "third"] {
                let found = bytes.windows(word.len()).any(|w| w == word.as_bytes());
                assert!(!found, "{word} in {name}");
            }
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
    for profile in ["clinical-dual", "locus-bcf", "locus-gt"] {
        let store = store_with(&["--plaintext"], &["--profile", profile], &first);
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
        let missing = if profile == "locus-gt" {
            // `locus-gt` omits the aux column, so it cannot tell explicit `./.` from absent sites.
            "NA"
        } else {
            // Both `clinical-dual` and `locus-bcf` store 1-bp Band0Uncallable for explicit `./.` (#83.4).
            "missing"
        };
        let no_call = format!("chr1\t600\tA\tG\tsnv\tonly_2\t{missing}\t0/1");
        assert_eq!(
            rows,
            [
                "chr1\t100\tA\tG\tsnv\tonly_1\t0/1\tref",
                "chr1\t300\tC\tT\tsnv\tgenotype\t1/1\t0/1",
                "chr1\t500\tA\tT\tsnv\tonly_1\t2/1\tref",
                no_call.as_str(),
                "chr1\t700\tA\tAT\tindel\tonly_2\tNA\t1/1",
            ]
        );
    }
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

/// The answers after a change that was interrupted at every point: those before or after it for each
/// person, and those after it once the command was repeated.
fn interrupted(full: &Store, command: &str, args: &[&str], persons: usize) {
    let before = answers(full);
    let done = full.duplicate();
    done.run(command, args);
    let after = answers(&done);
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
        between.insert(answers(&store));
        store.run(command, args);
        let repeated = answers(&store);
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

fn interrupted_changes_can_be_repeated(mut state: u64, first: &[&str]) {
    let samples = &SAMPLES[..2];
    let [old, new, third] = std::array::from_fn(|_| vcf(&mut state, samples));
    let store = store_with(&["--plaintext"], first, &old);
    let second = store.write("second.vcf", &new);
    store.run(
        "ingest",
        &["--input", &second, "--keep-current", "--label", "dv"],
    );
    interrupted(&store, "callsets", &["--use-label", "dv"], 2);
    if first == ["--bulk-load"] {
        // The other commands do not treat bulk-loaded callsets differently.
        return;
    }
    interrupted(&store, "callsets", &["--set-aside", "1"], 1);
    let third = store.write("third.vcf", &third);
    interrupted(&store, "ingest", &["--input", &third, "--make-current"], 2);
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn an_interrupted_change_of_logged_ingests_can_be_repeated() {
    interrupted_changes_can_be_repeated(9, &[]);
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn an_interrupted_change_of_a_bulk_load_can_be_repeated() {
    interrupted_changes_can_be_repeated(10, &["--bulk-load"]);
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn an_interrupted_change_of_locus_bcf_can_be_repeated() {
    interrupted_changes_can_be_repeated(11, &["--profile", "locus-bcf"]);
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn an_interrupted_change_of_locus_gt_can_be_repeated() {
    interrupted_changes_can_be_repeated(12, &["--profile", "locus-gt", "--bulk-load"]);
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn an_interrupted_erasure_of_a_version_is_finished() {
    let mut state = 31;
    let [old, new] = std::array::from_fn(|_| vcf(&mut state, &SAMPLES[..1]));
    for profile in ["clinical-dual", "locus-bcf"] {
        let full = store_with(&["--plaintext"], &["--profile", profile], &old);
        let second = full.write("second.vcf", &new);
        full.run("ingest", &["--input", &second, "--keep-current"]);
        // Alleles that nobody carries leave a store without capsules with the erased callset, because
        // it does not know which other file names them. A `*` is only shown beside a listed allele.
        let expected = |store: &Store| {
            let all = answers(store);
            if profile == "clinical-dual" {
                all.to_vec()
            } else {
                let calls = carried(&all[0]).into_iter();
                calls.filter(|call| !call.contains(" * ")).collect()
            }
        };
        let want = expected(&full);
        for point in 1.. {
            let store = full.duplicate();
            let crashed = store.crash("delete", &["--callset-id", "2"], point);
            if crashed {
                store.run("compact", &[]);
            }
            let got = expected(&store);
            for (got, want) in got.iter().zip(&want) {
                let first = got.lines().zip(want.lines()).find(|(a, b)| a != b);
                assert_eq!(first, None, "{profile} point {point}");
            }
            assert_eq!(got, want, "{profile} point {point}");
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
    for profile in ["clinical-dual", "locus-bcf", "locus-gt"] {
        gvcf_versions(&["--profile", profile]);
    }
}

fn gvcf_versions(profile: &[&str]) {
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
        run(store, "init", profile);
        ingest(store, file, &[]);
        run(store, "coverage", &["--input", &depth, "--sample", "ann"]);
        want.push(answers(store));
    }
    assert_ne!(want[0], want[1]);
    run("both", "init", profile);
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

/// A capsule does not say that it is from a CNV caller; the catalog does.
#[test]
fn a_cnv_callset_that_was_set_aside_can_become_current_again() {
    let snv = common::one_site_vcf("ann", 99);
    let wgs = ["--modality", "hifi-wgs"];
    for profile in ["locus-bcf", "clinical-dual", "biobank-dual"] {
        let store = store_with(
            &["--plaintext"],
            &[&["--profile", profile], &wgs[..]].concat(),
            &snv,
        );
        let cnv = store.write("cnv.vcf", &common::one_site_vcf("ann", 700));
        let args = ["--input", &cnv, "--subject-id", "1", "--modality", "sv-rd"];
        store.run("ingest", &args);
        let before = answers(&store);
        store.run("callsets", &["--set-aside", "2"]);
        store.run("callsets", &["--use", "2"]);
        assert_eq!(answers(&store), before, "{profile}");
    }
}
