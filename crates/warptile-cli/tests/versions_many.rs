//! Changing the current callsets of many persons at once, and the outdated files that changes leave.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::fmt::Write as _;
use std::fs::{self, File};
use std::path::Path;

use common::{HEADER, Store, files_below};

/// Enough persons for a change in one commit.
const PERSONS: usize = 9;

/// Genotypes of all persons that depend on `seed`, on two contigs and in several windows.
fn vcf(seed: usize, sites: usize) -> String {
    let mut out = format!("{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for person in 0..PERSONS {
        let _ = write!(out, "\tp{person}");
    }
    out.push('\n');
    for site in (0..sites).filter(|site| !(site + seed).is_multiple_of(5)) {
        let contig = if site * 3 < sites * 2 { "chr1" } else { "chrX" };
        let (pos, alt) = (1_000 + site * 9_000, ["C", "G", "T"][(site * seed) % 3]);
        let filter = ["PASS", "PASS", "LowQual"][(site + seed) % 3];
        let _ = write!(
            out,
            "{contig}\t{pos}\t.\tA\t{alt}\t.\t{filter}\t.\tGT:GQ:DP"
        );
        for person in 0..PERSONS {
            let n = site * 7 + person * 5 + seed * (person + site + 1);
            let gt = ["0/0", "0/1", "1/1", "0|1", "./.", "0/0", "./1"][n % 7];
            let _ = write!(out, "\t{gt}:{}:{}", n % 90, 5 + n % 40);
        }
        out.push('\n');
    }
    out
}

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

/// Selections by the depth of reads, which come from the capsules of the current callsets, and the
/// persons with two variants in one gene.
fn answers_of_persons(store: &Store) -> Vec<String> {
    let mut genes = "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\n".to_owned();
    for site in 0..40 {
        let contig = if site * 3 < 80 { "chr1" } else { "chrX" };
        for alt in ["C", "G", "T"] {
            let pos = 1_000 + site * 9_000;
            let _ = writeln!(genes, "{contig}\t{pos}\tA\t{alt}\tG{}\tHIGH", site / 5);
        }
    }
    let genes = store.write("genes.tsv", &genes);
    store.run("annotate", &["--input", &genes]);
    let out = store.path("persons.tsv");
    let mut found = Vec::new();
    // Tiles do not have the depth of carriers.
    let has_depth = store.run("inspect", &[])["storage_profile"] != "locus-bcf";
    let by_depth = [
        "any(\"p3\", carrier and dp >= 20)",
        "count(everyone, carrier and dp < 15) >= 2",
    ];
    for filter in by_depth.into_iter().filter(|_| has_depth) {
        store.run("query", &["--where", filter, "--out", &out]);
        found.push(fs::read_to_string(&out).unwrap());
    }
    let pairs = ["--where", "impact >= MODERATE", "--out", &out];
    store.run("compound-het", &pairs);
    found.push(fs::read_to_string(&out).unwrap());
    assert!(found.iter().all(|text| text.lines().count() > 1));
    found
}

fn store_with(flags: &[&str], ingest: &[&str], text: &str) -> Store {
    let store = Store::init(flags);
    let input = store.write("first.vcf", text);
    store.run("ingest", &[&["--input", input.as_str()], ingest].concat());
    store
}

/// Number of files that a cleanup would delete, and that it would leave to other commands.
fn outdated(store: &Store) -> [u64; 2] {
    let report = store.run("cleanup", &["--dry-run"]);
    ["outdated_files", "still_needed_by_readers_files"].map(|key| report[key].as_u64().unwrap())
}

#[test]
fn a_change_of_many_persons_answers_like_a_store_that_only_has_the_new_file() {
    let all = |store: &Store| (answers(store), answers_of_persons(store));
    let [first, second, third] = [1, 2, 3].map(|seed| vcf(seed, 40));
    for (flags, load, profile) in [
        (vec!["--plaintext"], vec![], "clinical-dual"),
        (vec!["--plaintext"], vec!["--bulk-load"], "clinical-dual"),
        (vec![], vec![], "clinical-dual"),
        (
            vec!["--plaintext"],
            vec!["--mode", "lossless"],
            "biobank-dual",
        ),
        (vec!["--plaintext"], vec![], "locus-bcf"),
        (vec![], vec!["--bulk-load"], "locus-bcf"),
    ] {
        let context = format!("{flags:?} {load:?} {profile}");
        let plain = ["--profile", profile, "--mode", "lossless"];
        let [want_second, want_third] =
            [&second, &third].map(|text| all(&store_with(&flags, &plain, text)));
        let args = [&load[..], &["--profile", profile, "--label", "a"]].concat();
        let store = store_with(&flags, &args, &first);
        let want_first = all(&store);

        let input = store.write("second.vcf", &second);
        store.run(
            "ingest",
            &["--input", &input, "--keep-current", "--label", "b"],
        );
        let used = store.run("callsets", &["--use-label", "b"]);
        let rows = used["current"].as_array().unwrap();
        assert_eq!(rows.len(), PERSONS, "{context}");
        assert!(rows.iter().all(|r| r["added_events"].as_u64().unwrap() > 0));
        assert_eq!(all(&store), want_second, "{context}: used");
        let input = store.write("third.vcf", &third);
        store.run("ingest", &["--input", &input, "--make-current"]);
        assert_eq!(all(&store), want_third, "{context}: made current");
        store.run("callsets", &["--use-label", "a"]);
        assert_eq!(all(&store), want_first, "{context}: back");
        store.run("callsets", &["--use-label", "b"]);
        // Every command removed what it made outdated.
        assert_eq!(outdated(&store), [0, 0], "{context}");
        store.run("compact", &["--force"]);
        assert_eq!(all(&store), want_second, "{context}: compacted");
        assert_eq!(outdated(&store), [0, 0], "{context}: compacted");
        store.run("callsets", &["--compare", "1", "10"]);
    }
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn many_persons_change_together_or_not_at_all() {
    change_together_or_not_at_all("clinical-dual");
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn many_persons_without_capsules_change_together_or_not_at_all() {
    change_together_or_not_at_all("locus-bcf");
}

fn change_together_or_not_at_all(profile: &str) {
    let store = store_with(&["--plaintext"], &["--profile", profile], &vcf(1, 6));
    let second = store.write("second.vcf", &vcf(2, 6));
    store.run(
        "ingest",
        &["--input", &second, "--keep-current", "--label", "b"],
    );
    let third = store.write("third.vcf", &vcf(3, 6));
    let ingest = ["--input", third.as_str(), "--make-current"];
    for (command, args) in [("callsets", &["--use-label", "b"][..]), ("ingest", &ingest)] {
        let before = answers(&store);
        let done = store.duplicate();
        done.run(command, args);
        let after = answers(&done);
        assert_ne!(before, after);
        let mut seen = [false; 2];
        for point in 1.. {
            let copy = store.duplicate();
            if !copy.crash(command, args, point) {
                assert!(point > 20, "{profile} {command}: {point}");
                break;
            }
            let finishing = if point % 2 == 0 { "compact" } else { "cleanup" };
            copy.run(finishing, &[]);
            assert_eq!(outdated(&copy), [0, 0], "{profile} {command} point {point}");
            let got = answers(&copy);
            assert!(
                got == before || got == after,
                "{profile} {command} point {point}"
            );
            seen[usize::from(got == after)] = true;
            copy.run(command, args);
            assert_eq!(
                answers(&copy),
                after,
                "{profile} {command} point {point}: repeated"
            );
        }
        assert_eq!(seen, [true; 2], "{profile} {command}");
    }
}

/// While another command reads the store, nothing is deleted; `cleanup` does it afterwards, also in
/// several attempts.
#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn outdated_files_wait_for_readers_and_survive_interrupted_cleanups() {
    let store = store_with(&["--plaintext"], &["--label", "a"], &vcf(1, 12));
    // Many files, so that there is something to interrupt.
    let store = store.with_object_per_tile();
    let second = store.write("second.vcf", &vcf(2, 12));
    store.run(
        "ingest",
        &["--input", &second, "--keep-current", "--label", "b"],
    );
    let root = store.path("store");
    let of_old: Vec<String> = files_below(Path::new(&root)).into_keys().collect();
    let reader = File::open(store.path("store/warptile_meta/.readers.lock")).unwrap();
    reader.lock_shared().unwrap();
    for label in ["b", "a", "b"] {
        store.run("callsets", &["--use-label", label]);
    }
    let compacted = store.run("compact", &["--force"]);
    assert_eq!(compacted["cleanup"]["outdated_files"], 0, "{compacted}");
    let files = files_below(Path::new(&root));
    // The log and the pointer to the latest snapshot are only read by a command that starts.
    let head = "catalog/kvv/k6d616e6966657374/k68656164/";
    let expendable = ["warptile_meta/", "data/wal/", head];
    for name in of_old {
        let is_kept = files.contains_key(&name);
        assert!(
            is_kept || expendable.iter().any(|e| name.starts_with(e)),
            "{name}"
        );
    }
    let [now, waiting] = outdated(&store);
    assert!(now == 0 && waiting > 50, "{now} {waiting}");
    drop(reader);

    let want = answers(&store);
    assert_eq!(outdated(&store), [waiting, 0]);
    let mut left = waiting;
    for point in [1, 2, 5, 9, 20, 40] {
        // Files are deleted in parallel, so a crash can leave fewer than its point says.
        let point = point.min(left / 2);
        assert!(point > 0, "nothing is left to interrupt");
        assert!(store.crash("cleanup", &[], point));
        assert_eq!(answers(&store), want, "point {point}");
        // An interrupted write leaves an unfinished file, which counts as well.
        left = outdated(&store)[0];
    }
    assert!(left < waiting);
    let report = store.run("cleanup", &[]);
    assert_eq!(report["outdated_files"].as_u64(), Some(left), "{report}");
    assert_eq!(outdated(&store), [0, 0]);
    assert_eq!(answers(&store), want);
    store.run("callsets", &["--use-label", "a"]);
}
