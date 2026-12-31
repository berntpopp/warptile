//! What `delete` and `replace` take out of the lists of known sites, and that a crash at any point
//! of an erasure is finished by the next command that writes. Expected rows follow from the
//! genotypes by hand.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::path::Path;

use common::{HEADER, Store, contents_below, files_below};

/// `bob` alone carries `100 G`, `600 C` and `5000000 C` and alone calls `*` at 600; he shares
/// `200 T`. Nobody carries `300 A` and `9000000 C`.
const RECORDS: &str = "\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\talice\tbob\tcarol
chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1\t0/0
chr1\t200\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\t1/1\t0/0
chr1\t300\t.\tG\tA\t.\tPASS\t.\tGT\t0/0\t0/0\t0/0
chr1\t600\t.\tG\tC,*\t.\tPASS\t.\tGT\t0/0\t1/2\t0/0
chr1\t5000000\t.\tA\tC\t.\tPASS\t.\tGT\t0/0\t0/1\t./.
chr1\t9000000\t.\tT\tC\t.\tPASS\t.\tGT\t0/0\t0/0\t0/0
";

/// Subject and callset of `bob`; identifiers are given in column order from 1 and 1.
const BOB: &str = "2";

const BEFORE: [&str; 6] = [
    "100 A G 1 6",
    "200 C T 3 6",
    "300 G A 0 6",
    "600 G C 1 6",
    "5000000 A C 1 4",
    "9000000 T C 0 6",
];
const AFTER: [&str; 3] = ["200 C T 1 4", "300 G A 0 4", "9000000 T C 0 4"];

/// Profile and load mode.
const MODES: [(&str, bool); 6] = [
    ("clinical-dual", false),
    ("clinical-dual", true),
    ("locus-bcf", false),
    ("locus-bcf", true),
    ("locus-gt", false),
    ("locus-gt", true),
];

fn store(profile: &str, bulk: bool) -> Store {
    store_with(profile, bulk, &["--plaintext"])
}

fn store_with(profile: &str, bulk: bool, flags: &[&str]) -> Store {
    let store = Store::init(flags);
    let vcf = store.write("in.vcf", &format!("{HEADER}{RECORDS}"));
    let mut args = vec![
        "--input",
        vcf.as_str(),
        "--profile",
        profile,
        "--subject-id",
        "1",
        "--callset-id",
        "1",
    ];
    if bulk {
        args.push("--bulk-load");
    }
    store.run("ingest", &args);
    store
}

const SUMMARY: [&str; 8] = [
    "--mode", "summary", "--contig", "chr1", "--start", "0", "--end", "10000000",
];

/// `POS REF ALT AC AN` of every listed allele, or the error message.
fn rows(store: &Store) -> Result<Vec<String>, String> {
    let path = store.path("rows.tsv");
    let mut args = SUMMARY.to_vec();
    args.extend(["--out", &path]);
    let out = store.output("query", &args);
    if !out.status.success() {
        return Err(String::from_utf8(out.stderr).unwrap());
    }
    let mut rows: Vec<Vec<String>> = fs::read_to_string(&path)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| l.split('\t').skip(1).take(5).map(str::to_owned).collect())
        .collect();
    rows.sort_by_key(|r| r[0].parse::<u32>().unwrap());
    Ok(rows.iter().map(|r| r.join(" ")).collect())
}

#[test]
fn removing_a_carrier_keeps_the_sites_nobody_carried_before() {
    for (profile, bulk) in MODES {
        let full = store(profile, bulk);
        assert_eq!(rows(&full).unwrap(), BEFORE, "{profile} {bulk}");
        for option in ["--callset-id", "--shred-subject"] {
            let store = full.duplicate();
            let status = store.run("delete", &[option, BOB]);
            assert_eq!(rows(&store).unwrap(), AFTER, "{profile} {bulk} {option}");
            assert_eq!(status["pruned_alleles"], 3, "{status}");
        }

        // The same genotypes again, then none of the private ones.
        let own = |private: &str| {
            let one = RECORDS.lines().map(|line| {
                let mut f: Vec<&str> = line.split('\t').collect();
                f.remove(11);
                f.remove(9);
                if f[1] == "100" {
                    f[9] = private;
                }
                f.join("\t") + "\n"
            });
            format!("{HEADER}{}", one.collect::<String>())
        };
        let same = full.write("same.vcf", &own("0/1"));
        let fewer = full.write("fewer.vcf", &own("0/0"));
        let args = [
            "--old-callset-id",
            BOB,
            "--new-callset-id",
            "10",
            "--input",
            &same,
        ];
        full.run("replace", &args);
        assert_eq!(rows(&full).unwrap(), BEFORE, "{profile} {bulk}");
        let args = [
            "--old-callset-id",
            "10",
            "--new-callset-id",
            "11",
            "--input",
            &fewer,
        ];
        full.run("replace", &args);
        let mut expected_fewer = BEFORE;
        expected_fewer[0] = "100 A G 0 6";
        assert_eq!(rows(&full).unwrap(), expected_fewer, "{profile} {bulk}");
    }
}

/// The metadata files, without those that are random or empty.
fn metadata(store: &Store) -> BTreeMap<String, Vec<u8>> {
    contents_below(Path::new(&store.path("store/warptile_meta")))
}

fn annotated(store: &Store) -> u64 {
    let args = [
        "--mode",
        "consequence",
        "--consequence",
        "missense",
        "--contig",
        "chr1",
        "--start",
        "0",
        "--end",
        "1000",
    ];
    store.run("query", &args)["count"].as_u64().unwrap()
}

/// Kills the shred of `bob` at every point, checks what a reader sees, and lets one of several
/// commands finish it.
fn shred_survives_every_crash(profile: &str, bulk: bool, flags: &[&str]) {
    let full = store_with(profile, bulk, flags);
    let annotation = [
        "--contig",
        "chr1",
        "--pos",
        "99",
        "--consequence",
        "missense",
    ];
    full.run("annotate", &annotation);
    assert_eq!(annotated(&full), 1);
    let shred = ["--shred-subject", BOB];

    let holds_bob = |bytes: &Vec<u8>| bytes.windows(3).any(|w| w == b"bob");
    assert!(metadata(&full).values().any(holds_bob));
    let clean = full.duplicate();
    clean.run("delete", &shred);
    let expected = metadata(&clean);
    for (name, bytes) in &expected {
        let holds = |text: &str| bytes.windows(text.len()).any(|w| w == text.as_bytes());
        assert!(!holds("bob"), "{name}");
    }
    assert!(!expected.contains_key("pending_erasure.bin"));

    let mut crashes = 0;
    let mut refused = 0;
    let mut refused_while_running = 0;
    for point in 1.. {
        let store = full.duplicate();
        if !store.crash("delete", &shred, point) {
            break;
        }
        crashes = point;
        let case = format!("{profile} bulk={bulk} point {point}");
        let pending = metadata(&store).contains_key("pending_erasure.bin");
        match rows(&store) {
            Ok(rows) => {
                assert!(!pending, "{case}: a reader ignored the unfinished erasure");
                assert!(rows == BEFORE || rows == AFTER, "{case}: {rows:?}");
            }
            Err(e) => {
                assert!(pending && e.contains("warptile compact"), "{case}: {e}");
                store.fail(
                    "export",
                    &["--format", "vcf", "--output", &store.path("o.vcf")],
                );
                refused += 1;
            }
        }
        if pending {
            // The same state while the erasing command still runs: until its commit, readers see
            // the complete old data.
            let lock = File::open(store.path("store/warptile_meta/.write.lock")).unwrap();
            lock.lock().unwrap();
            match rows(&store) {
                Ok(rows) => assert_eq!(rows, BEFORE, "{case}"),
                Err(e) => {
                    assert!(e.contains("right now"), "{case}: {e}");
                    refused_while_running += 1;
                }
            }
        }
        // Without the record nothing was changed yet, or everything is done.
        match (pending, point % 3) {
            (true, 0) => drop(store.run("compact", &[])),
            (true, 1) => drop(store.run("init", &[])),
            _ => drop(store.run("delete", &shred)),
        }
        assert_eq!(rows(&store).unwrap(), AFTER, "{case}");
        assert_eq!(annotated(&store), 0, "{case}");
        let found = metadata(&store);
        let names = |m: &BTreeMap<String, Vec<u8>>| m.keys().cloned().collect::<Vec<_>>();
        assert_eq!(names(&found), names(&expected), "{case}");
        for (name, bytes) in &expected {
            // Encryption uses new nonces each time.
            let random = flags.is_empty() && (name.contains(".wslt") || name.contains(".wkey"));
            assert!(random || found[name] == *bytes, "{case}: {name} differs");
        }
        for (name, _) in files_below(Path::new(&store.path("store"))) {
            assert!(
                !name.contains('#') && !name.contains(".tmp"),
                "{case}: {name}"
            );
        }
    }
    assert!(crashes > 20, "only {crashes} crash points");
    assert!(refused > 10, "only {refused} readers were refused");
    assert!(
        (5..refused).contains(&refused_while_running),
        "{refused_while_running} of {refused}"
    );
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn interrupted_shred_of_a_bulk_load_is_finished() {
    shred_survives_every_crash("clinical-dual", true, &["--plaintext"]);
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn interrupted_shred_of_a_logged_ingest_is_finished() {
    shred_survives_every_crash("clinical-dual", false, &["--plaintext"]);
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn interrupted_shred_of_locus_gt_is_finished() {
    shred_survives_every_crash("locus-gt", true, &["--plaintext"]);
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn interrupted_shred_of_locus_bcf_is_finished() {
    shred_survives_every_crash("locus-bcf", false, &["--plaintext"]);
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn interrupted_shred_of_encrypted_data_is_finished() {
    shred_survives_every_crash("clinical-dual", true, &[]);
}

/// The list of alleles follows a replacement even if the process dies between the two.
#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn interrupted_replace_is_finished() {
    let full = store("clinical-dual", true);
    let vcf = full.write(
        "new.vcf",
        &format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tbob\n\
             chr1\t200\t.\tC\tT\t.\tPASS\t.\tGT\t1/1\n"
        ),
    );
    let args = [
        "--old-callset-id",
        BOB,
        "--new-callset-id",
        "10",
        "--input",
        &vcf,
    ];
    // `alice` and `carol` remain active from `RECORDS` (which names all six sites); bob's new
    // callset only covers 200, so 100/600/5000000 drop to AC=0 while staying named by alice/carol.
    let replaced = [
        "100 A G 0 4",
        "200 C T 3 6",
        "300 G A 0 4",
        "600 G C 0 4",
        "5000000 A C 0 2",
        "9000000 T C 0 4",
    ];
    let mut outcomes = [0, 0];
    for point in 1.. {
        let store = full.duplicate();
        if !store.crash("replace", &args, point) {
            assert_eq!(rows(&store).unwrap(), replaced);
            break;
        }
        store.run("compact", &[]);
        let rows = rows(&store).unwrap();
        assert!(rows == BEFORE || rows == replaced, "{point}: {rows:?}");
        outcomes[usize::from(rows == replaced)] += 1;
        assert!(!metadata(&store).contains_key("pending_erasure.bin"));
    }
    assert!(outcomes.iter().all(|n| *n > 2), "{outcomes:?}");
}

/// A shred that the engine refuses leaves nothing for later commands to finish.
#[test]
fn refused_removal_leaves_no_record() {
    let store = store("clinical-dual", false);
    store.fail("delete", &["--callset-id", "99", "--shred-subject", BOB]);
    assert!(!metadata(&store).contains_key("pending_erasure.bin"));
    assert_eq!(rows(&store).unwrap(), BEFORE);
    // Repeating a finished shred is no error and changes nothing.
    for pruned in [3, 0] {
        let status = store.run("delete", &["--shred-subject", BOB]);
        assert_eq!(status["pruned_alleles"], pruned);
        assert_eq!(rows(&store).unwrap(), AFTER);
    }
}

/// Deleting or replacing a callset that named a private `0/0` site drops that `0/0` site, and
/// `replace` indexes new `0/0` sites just like `ingest --make-current`.
#[test]
fn delete_and_replace_keep_zero_count_sites_consistent() {
    let store = Store::init(&["--plaintext"]);
    let alice = store.write(
        "alice.vcf",
        &format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\talice\n\
             chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"
        ),
    );
    let bob = store.write(
        "bob.vcf",
        &format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tbob\n\
             chr1\t400\t.\tC\tT\t.\tPASS\t.\tGT\t0/0\n"
        ),
    );
    let bob_v2 = store.write(
        "bob_v2.vcf",
        &format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tbob\n\
             chr1\t500\t.\tG\tA\t.\tPASS\t.\tGT\t0/0\n"
        ),
    );
    store.run(
        "ingest",
        &["--input", &alice, "--subject-id", "1", "--callset-id", "1"],
    );
    store.run(
        "ingest",
        &["--input", &bob, "--subject-id", "2", "--callset-id", "2"],
    );
    assert_eq!(rows(&store).unwrap(), ["100 A G 1 2", "400 C T 0 2"]);

    // Deleting bob drops bob's private `0/0` site (400).
    let deleted = store.duplicate();
    deleted.run("delete", &["--callset-id", "2"]);
    assert_eq!(rows(&deleted).unwrap(), ["100 A G 1 2"]);

    // Replacing bob drops old private `0/0` site (400) and indexes new `0/0` site (500).
    store.run(
        "replace",
        &[
            "--old-callset-id",
            "2",
            "--new-callset-id",
            "3",
            "--input",
            &bob_v2,
        ],
    );
    assert_eq!(rows(&store).unwrap(), ["100 A G 1 2", "500 G A 0 2"]);
}
