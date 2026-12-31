//! `--assume-hom-ref` keeps the `./.` of joint-called files missing (`#83`).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::fmt::Write as _;
use std::path::Path;
use std::process::Command;

use serde_json::Value;

fn run(store: &Path, command: &str, args: &[&str]) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args([command, "--store"])
        .arg(store)
        .args(args)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{command} {args:?}: {stderr}");
    String::from_utf8(out.stdout).unwrap()
}

fn write_vcf(path: &Path, samples: &str, lines: &[(u32, &str)]) {
    let mut text = format!(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n"
    );
    for (pos, calls) in lines {
        writeln!(text, "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT\t{calls}").unwrap();
    }
    std::fs::write(path, text).unwrap();
}

/// `AC` and `AN` by position, as a scan and as single queries give them.
fn counts(store: &Path, positions: &[u32]) -> Vec<(u64, u64)> {
    let table = store.with_extension("tsv");
    let args = ["--mode", "summary", "--contig", "chr1", "--assume-hom-ref"];
    run(
        store,
        "query",
        &[&args[..], &["--out", table.to_str().unwrap()]].concat(),
    );
    let text = std::fs::read_to_string(table).unwrap();
    let mut rows = text.lines().filter(|l| !l.starts_with("##"));
    let columns: Vec<&str> = rows.next().unwrap().split('\t').collect();
    let column = |name: &str| {
        columns
            .iter()
            .position(|c| c.trim_matches('#') == name)
            .unwrap()
    };
    let (pos, ac, an) = (column("POS"), column("AC"), column("AN"));
    let rows: Vec<Vec<&str>> = rows.map(|r| r.split('\t').collect()).collect();
    let scanned = positions.iter().map(|p| {
        let row = rows.iter().find(|r| r[pos] == p.to_string()).unwrap();
        (row[ac].parse().unwrap(), row[an].parse().unwrap())
    });
    let scanned: Vec<(u64, u64)> = scanned.collect();
    for (p, expected) in positions.iter().zip(&scanned) {
        let at = (p - 1).to_string();
        let args = ["--contig", "chr1", "--pos", &at, "--assume-hom-ref"];
        let one: Value = serde_json::from_str(&run(store, "an", &args)).unwrap();
        assert_eq!(one["an_non_star"], expected.1, "{one}");
    }
    scanned
}

#[test]
fn missing_calls_of_a_joint_file_stay_missing() {
    for (profile, bulk) in [
        ("clinical-dual", None),
        ("clinical-dual", Some("--bulk-load")),
        ("locus-bcf", None),
        ("locus-bcf", Some("--bulk-load")),
        ("locus-gt", None),
    ] {
        let dir = tempfile::tempdir().unwrap();
        let (store, input) = (dir.path().join("store"), dir.path().join("in.vcf"));
        let ingest = || {
            let mut args = vec!["--input", input.to_str().unwrap(), "--profile", profile];
            args.extend(bulk);
            run(&store, "ingest", &args);
        };
        let joint = [
            (100, "0/1\t./.\t0/0\t0/0"),
            (200, "0/0\t0/0\t./.\t0/1"),
            (300, "0/0\t./.\t./.\t1/1"),
        ];
        write_vcf(&input, "A\tB\tC\tD", &joint);
        ingest();
        // Two people with a file of their own that has only their variants.
        write_vcf(&input, "E", &[(200, "0/1"), (400, "0/1")]);
        ingest();
        write_vcf(&input, "F", &[(100, "0/1")]);
        ingest();
        // Everybody else has 0/0, but nobody with `./.`. The joint file has no line at 400.
        let expected = [(2, 10), (2, 10), (2, 8), (1, 12)];
        let positions = [100, 200, 300, 400];
        assert_eq!(counts(&store, &positions), expected, "{profile} {bulk:?}");
        run(&store, "compact", &[]);
        assert_eq!(
            counts(&store, &positions),
            expected,
            "compacted {profile} {bulk:?}"
        );
    }
}
