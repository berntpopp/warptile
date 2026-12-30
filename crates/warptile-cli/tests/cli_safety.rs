//! Failed commands change nothing, and options are never silently ignored.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

mod common;

use std::fs;

use common::{HEADER, Store, one_site_vcf, warptile};

fn three_sample_vcf(chrom: &str) -> String {
    format!(
        "{}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n{chrom}\t100\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t0/1:50:30\t0/0:50:30\n",
        HEADER.replace("ID=chrX", &format!("ID={chrom}")).replacen(
            "##contig=<ID=chr1,length=156040895>\n",
            "",
            1
        )
    )
}

#[test]
fn conflicting_ingest_stores_nothing() {
    for extra in [&[][..], &["--bulk-load"][..]] {
        let store = Store::init(&["--plaintext"]);
        let one = store.write("one.vcf", &one_site_vcf("X", 500));
        store.run(
            "ingest",
            &["--input", &one, "--callset-id", "3", "--subject-id", "3"],
        );
        // Callset 3 collides with the third sample; the first two must not be stored either.
        let many = store.write("many.vcf", &three_sample_vcf("scaffold_new"));
        let mut args = vec!["--input", &many, "--callset-id", "1", "--subject-id", "11"];
        args.extend_from_slice(extra);
        let err = store.fail("ingest", &args);
        assert!(err.contains("callset 3"), "{err}");
        assert_eq!(store.run("inspect", &[])["total_callsets"], 1);

        // The next contig must get its own id and its own data.
        let other = store.write("other.vcf", &three_sample_vcf("scaffold_other"));
        store.run(
            "ingest",
            &[
                "--input",
                &other,
                "--callset-id",
                "20",
                "--subject-id",
                "20",
            ],
        );
        let out = store.path("c.vcf");
        store.run("export", &["--format", "vcf", "--output", &out]);
        let vcf = fs::read_to_string(&out).unwrap();
        let sites: Vec<(&str, &str)> = vcf
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let mut f = l.split('\t');
                (f.next().unwrap(), f.next().unwrap())
            })
            .collect();
        assert_eq!(sites, [("chr1", "500"), ("scaffold_other", "100")]);
    }
}

#[test]
fn a_failed_commit_leaves_a_readable_store() {
    // A file in place of a directory makes the engine fail on its first log write (nothing is
    // stored) or while sealing the capsule pack (the log already holds the complete callsets).
    for (blocked, stored) in [("wal", 0), ("packs", 3)] {
        let store = Store::init(&["--plaintext"]);
        let vcf = store.write("many.vcf", &three_sample_vcf("scaffold_new"));
        fs::create_dir_all(store.path("store/data")).unwrap();
        let blocker = store.write(&format!("store/data/{blocked}"), "");
        store.fail("ingest", &["--input", &vcf]);
        fs::remove_file(blocker).unwrap();

        assert_eq!(store.run("inspect", &[])["total_callsets"], stored);
        if stored == 0 {
            store.run("ingest", &["--input", &vcf]);
        }
        // Readable only if the contig id was saved before the callsets.
        let out = store.path("c.vcf");
        store.run("export", &["--format", "vcf", "--output", &out]);
        assert!(
            fs::read_to_string(&out)
                .unwrap()
                .contains("scaffold_new\t100\t")
        );
    }
}

#[test]
fn sample_map_must_match_the_input() {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("in.vcf", &three_sample_vcf("chr1"));
    let head = "sample\tsubject_id\tsex\nA\t1\tF\nB\t2\tM\n";
    let short = store.write("short.tsv", head);
    let long = store.write("long.tsv", &format!("{head}C\t3\tM\nZ\t4\tM\n"));
    let err = store.fail("ingest", &["--input", &vcf, "--samples", &short]);
    assert!(err.contains("without a --samples row: C"), "{err}");
    let err = store.fail(
        "ingest",
        &["--input", &vcf, "--samples", &long, "--bulk-load"],
    );
    assert!(err.contains("not in the input: Z"), "{err}");
    assert_eq!(store.run("inspect", &[])["total_callsets"], 0);
}

#[test]
fn unknown_karyotype_keeps_the_registered_one() {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("a.vcf", &one_site_vcf("A", 100));
    store.run("ingest", &["--input", &vcf, "--karyotype", "xy"]);
    store.run(
        "ingest",
        &[
            "--input",
            &vcf,
            "--modality",
            "ont-wgs",
            "--subject-id",
            "1",
        ],
    );
    let prefix = store.path("p");
    store.run("export", &["--format", "pgen", "--output", &prefix]);
    let psam = fs::read_to_string(format!("{prefix}.psam")).unwrap();
    assert!(psam.trim_end().ends_with("\t1"), "{psam}");
}

#[cfg(target_os = "linux")]
#[test]
fn write_errors_fail_the_export_and_keep_the_old_file() {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("a.vcf", &one_site_vcf("A", 100));
    store.run("ingest", &["--input", &vcf]);
    for format in ["vcf", "bcf", "arrow-json"] {
        let err = store.fail("export", &["--format", format, "--output", "/dev/full"]);
        assert!(err.contains("/dev/full"), "{format}: {err}");
    }
    let err = store.fail(
        "query",
        &[
            "--mode",
            "summary",
            "--contig",
            "chr1",
            "--out",
            "/dev/full",
        ],
    );
    assert!(err.contains("/dev/full"), "{err}");

    let old = store.write("old.vcf", "precious");
    store.fail(
        "export",
        &["--format", "vcf", "--output", &old, "--callset-id", "99"],
    );
    assert_eq!(fs::read_to_string(&old).unwrap(), "precious");
}

#[test]
fn stdout_export_keeps_the_status_apart() {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("a.vcf", &one_site_vcf("A", 100));
    store.run("ingest", &["--input", &vcf]);
    for extra in [&[][..], &["--callset-id", "1"][..]] {
        let mut args = vec!["--format", "vcf", "--output", "-"];
        args.extend_from_slice(extra);
        let out = store.output("export", &args);
        assert!(out.status.success());
        let text = String::from_utf8(out.stdout).unwrap();
        assert!(text.starts_with("##fileformat=VCF"));
        assert!(
            text.trim_end()
                .lines()
                .last()
                .unwrap()
                .starts_with("chr1\t100\t")
        );
        assert!(
            String::from_utf8(out.stderr)
                .unwrap()
                .contains("\"exported\"")
        );
    }
}

#[test]
fn a_modality_keeps_its_assay_scope() {
    let store = Store::init(&["--plaintext"]);
    let a = store.write("a.vcf", &one_site_vcf("A", 100));
    let b = store.write("b.vcf", &one_site_vcf("B", 5000));
    let bed_a = store.write("a.bed", "chr1\t0\t1000\n");
    let bed_a_split = store.write("a2.bed", "chr1\t500\t1000\nchr1\t0\t500\n");
    let bed_b = store.write("b.bed", "chr1\t4000\t6000\n");
    let ingest = |vcf: &str, id: &str, modality: &str, bed: Option<&str>| {
        let mut args = vec![
            "--input",
            vcf,
            "--modality",
            modality,
            "--callset-id",
            id,
            "--subject-id",
            id,
        ];
        if let Some(bed) = bed {
            args.extend(["--assay-scope", bed]);
        }
        store.output("ingest", &args)
    };
    // Non-WES modalities (e.g. targeted-amplicon) reject silently changing AssayScope.
    assert!(
        ingest(&a, "1", "targeted-amplicon", Some(&bed_a))
            .status
            .success()
    );
    let refused = ingest(&b, "2", "targeted-amplicon", Some(&bed_b));
    assert!(!refused.status.success());
    assert!(
        String::from_utf8(refused.stderr)
            .unwrap()
            .contains("different assay scope")
    );
    // The same intervals written differently are the same scope.
    assert!(
        ingest(&a, "3", "targeted-amplicon", Some(&bed_a_split))
            .status
            .success()
    );
    // Multiple distinct capture kits under `srs-wes` widen the AssayScope to their union (#83.5).
    assert!(ingest(&a, "4", "srs-wes", Some(&bed_a)).status.success());
    assert!(ingest(&b, "5", "srs-wes", Some(&bed_b)).status.success());
    let an_a = store.run("an", &["--contig", "chr1", "--pos", "99"]);
    assert_eq!(an_a["ac"], 1, "sample A (kit 1) must stay visible");
    let an_b = store.run("an", &["--contig", "chr1", "--pos", "4999"]);
    assert_eq!(an_b["ac"], 1, "sample B (kit 2) must stay visible");
}

#[test]
fn options_a_format_cannot_honour_are_errors() {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("a.vcf", &one_site_vcf("A", 100));
    store.run("ingest", &["--input", &vcf]);
    let out = store.path("out");
    let cases: [(&str, &[&str]); 7] = [
        ("pgen", &["--callset-id", "1"]),
        ("vcz", &["--callset-id", "1"]),
        ("vcf", &["--consequence", "missense"]),
        ("vcf", &["--bitround", "8"]),
        ("vcf", &["--samples", "A", "--callset-id", "1"]),
        ("pgen", &["--sites-only"]),
        ("arrow-json", &["--samples", "A"]),
    ];
    for (format, extra) in cases {
        let mut args = vec!["--format", format, "--output", &out];
        args.extend_from_slice(extra);
        let err = store.fail("export", &args);
        assert!(err.contains(extra[0]), "{format} {extra:?}: {err}");
    }
}

#[test]
fn replace_needs_exactly_one_sample() {
    let store = Store::init(&["--plaintext"]);
    let a = store.write("a.vcf", &one_site_vcf("A", 100));
    let many = store.write("many.vcf", &three_sample_vcf("chr1"));
    store.run("ingest", &["--input", &a]);
    let err = store.fail(
        "replace",
        &[
            "--old-callset-id",
            "1",
            "--new-callset-id",
            "2",
            "--input",
            &many,
        ],
    );
    assert!(err.contains("exactly one sample"), "{err}");
    assert_eq!(store.run("inspect", &[])["active_callsets"], 1);
}

#[test]
fn init_never_changes_an_existing_profile() {
    let store = Store::init(&["--plaintext"]);
    let err = store.fail("init", &["--profile", "locus-gt"]);
    assert!(err.contains("clinical-dual"), "{err}");
    let again = store.run("init", &[]);
    assert_eq!(again["status"], "already_initialized");
    assert_eq!(again["storage_profile"], "clinical-dual");

    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("bio");
    let path = path.to_str().unwrap();
    assert!(
        warptile(&[
            "init",
            "--plaintext",
            "--store",
            path,
            "--profile",
            "biobank-dual"
        ])
        .status
        .success()
    );
    let kept = warptile(&["init", "--plaintext", "--store", path]);
    assert!(
        String::from_utf8(kept.stdout)
            .unwrap()
            .contains("biobank-dual")
    );
}

#[test]
fn a_mistyped_store_is_an_error_and_is_not_created() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("typo");
    let store = path.to_str().unwrap();
    let commands: [&[&str]; 6] = [
        &["inspect"],
        &["an", "--contig", "chr1", "--pos", "1"],
        &["delete", "--callset-id", "1"],
        &["compact"],
        &["export", "--format", "vcf", "--output", "-"],
        &[
            "annotate",
            "--contig",
            "chr1",
            "--pos",
            "1",
            "--consequence",
            "missense",
        ],
    ];
    for command in commands {
        let mut args = command.to_vec();
        args.extend(["--store", store]);
        let out = warptile(&args);
        assert!(!out.status.success(), "{command:?}");
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(err.contains("no Warptile store at"), "{command:?}: {err}");
        assert!(!path.exists(), "{command:?} created the store");
    }
}

#[test]
fn biobank_profile_defaults_to_quantized_capsules() {
    let size = |mode: Option<&str>| {
        let dir = tempfile::tempdir().unwrap();
        let store = dir.path().join("s");
        let store = store.to_str().unwrap();
        let vcf = dir.path().join("a.vcf");
        fs::write(&vcf, one_site_vcf("A", 100)).unwrap();
        let init = [
            "init",
            "--plaintext",
            "--store",
            store,
            "--profile",
            "biobank-dual",
        ];
        assert!(warptile(&init).status.success());
        let mut args = vec![
            "ingest",
            "--plaintext",
            "--store",
            store,
            "--input",
            vcf.to_str().unwrap(),
        ];
        if let Some(mode) = mode {
            args.extend(["--mode", mode]);
        }
        assert!(warptile(&args).status.success());
        blob_bytes(dir.path())
    };
    assert_eq!(size(None), size(Some("quantized")));
    assert_ne!(size(None), size(Some("lossless")));
}

/// Total size of all sealed `.blob` packs below `dir`.
fn blob_bytes(dir: &std::path::Path) -> u64 {
    fs::read_dir(dir)
        .unwrap()
        .map(|entry| {
            let path = entry.unwrap().path();
            if path.is_dir() {
                blob_bytes(&path)
            } else if path.extension().is_some_and(|e| e == "blob") {
                path.metadata().unwrap().len()
            } else {
                0
            }
        })
        .sum()
}

#[test]
fn a_reader_that_stops_early_is_no_error() {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("many.vcf", &three_sample_vcf("chr2"));
    store.run("ingest", &["--input", &vcf]);
    let mut listing = std::process::Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args(["callsets", "--plaintext", "--json", "--store"])
        .arg(store.path("store"))
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    // As `head` does, but before the first line.
    drop(listing.stdout.take());
    let done = listing.wait_with_output().unwrap();
    let messages = String::from_utf8(done.stderr).unwrap();
    assert!(done.status.success(), "{messages}");
    assert!(!messages.contains("panicked"), "{messages}");
}
