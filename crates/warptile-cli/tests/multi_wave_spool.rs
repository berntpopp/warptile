//! End-to-end CLI integration tests for multi-wave `--input-list` tile-part spooling (#62).
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use common::Store;

/// Strictly above Linux's 256-file wave cap so `total_waves >= 2` on every host.
const MULTI_WAVE_SAMPLES: usize = 260;

const GVCF_HEADER: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chr2,length=242193529>
##ALT=<ID=NON_REF,Description=\"Non-ref\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">
";

fn sample_gt(idx: usize, site: usize) -> (&'static str, u8) {
    match (idx + site * 7) % 5 {
        0 => ("0/1", 40),
        1 => ("1/1", 50),
        2 => ("0/0", 35),
        3 => ("0/0", 15),
        _ => ("./.", 0),
    }
}

fn write_multi_wave_inputs(dir: &Path) -> (String, String) {
    let mut list_body = String::new();
    let mut merged = String::from(
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chr2,length=242193529>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    let sites = [
        ("chr1", 100_u32, "A", "G"),
        ("chr1", 70_000_u32, "C", "T"),
        ("chr2", 500_u32, "G", "A"),
    ];
    for idx in 0..MULTI_WAVE_SAMPLES {
        let name = format!("S{idx:03}");
        write!(merged, "\t{name}").unwrap();
        let mut single =
            format!("{GVCF_HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name}\n");
        for (site_idx, (contig, pos, r, a)) in sites.iter().enumerate() {
            let (gt, gq) = sample_gt(idx, site_idx);
            if gt == "0/0" {
                writeln!(
                    single,
                    "{contig}\t{pos}\t.\t{r}\t<NON_REF>\t.\t.\tEND={pos}\tGT:DP:GQ\t0/0:25:{gq}"
                )
                .unwrap();
            } else if gt == "./." {
                writeln!(
                    single,
                    "{contig}\t{pos}\t.\t{r}\t<NON_REF>\t.\t.\tEND={pos}\tGT:DP:GQ\t./.:0:0"
                )
                .unwrap();
            } else {
                writeln!(
                    single,
                    "{contig}\t{pos}\t.\t{r}\t{a},<NON_REF>\t99\tPASS\t.\tGT:DP:GQ\t{gt}:30:{gq}"
                )
                .unwrap();
            }
        }
        let path = dir.join(format!("{name}.g.vcf"));
        fs::write(&path, single).unwrap();
        writeln!(list_body, "{}", path.display()).unwrap();
    }
    merged.push('\n');
    for (site_idx, (contig, pos, r, a)) in sites.iter().enumerate() {
        write!(
            merged,
            "{contig}\t{pos}\t.\t{r}\t{a}\t99\tPASS\t.\tGT:DP:GQ"
        )
        .unwrap();
        for idx in 0..MULTI_WAVE_SAMPLES {
            let (gt, gq) = sample_gt(idx, site_idx);
            let dp = if gt == "./." { 0 } else { 30 };
            write!(merged, "\t{gt}:{dp}:{gq}").unwrap();
        }
        merged.push('\n');
    }
    let list_path = dir.join("cohort.list");
    let merged_path = dir.join("merged.vcf");
    fs::write(&list_path, list_body).unwrap();
    fs::write(&merged_path, merged).unwrap();
    (
        list_path.to_str().unwrap().to_owned(),
        merged_path.to_str().unwrap().to_owned(),
    )
}

fn count_files_with_ext(root: &Path, ext: &str) -> usize {
    let mut count = 0;
    let mut stack = vec![root.to_path_buf()];
    while let Some(dir) = stack.pop() {
        for entry in fs::read_dir(dir).into_iter().flatten() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                stack.push(path);
            } else if path.extension().and_then(|e| e.to_str()) == Some(ext) {
                count += 1;
            }
        }
    }
    count
}

fn assert_multi_wave_parity(flags: &[&str], profile: &str) {
    let inputs = tempfile::tempdir().unwrap();
    let spool = tempfile::tempdir().unwrap();
    let (list_path, merged_path) = write_multi_wave_inputs(inputs.path());

    let multi_store = Store::init(flags);
    let single_store = Store::init(flags);

    let spool_arg = spool.path().to_str().unwrap();
    let multi_out = multi_store
        .command(
            "ingest",
            &["--input-list", &list_path, "--profile", profile],
        )
        .env("TMPDIR", spool_arg)
        .output()
        .unwrap();
    assert!(
        multi_out.status.success(),
        "multi-wave ingest failed ({profile}): {}",
        String::from_utf8_lossy(&multi_out.stderr)
    );
    let multi_report: serde_json::Value = serde_json::from_slice(&multi_out.stdout).unwrap();
    let single_report = single_store.run(
        "ingest",
        &["--input", &merged_path, "--bulk-load", "--profile", profile],
    );

    let waves = multi_report["waves"].as_u64().unwrap();
    assert!(
        waves >= 2,
        "expected >= 2 waves for {MULTI_WAVE_SAMPLES} files, got {waves}: {multi_report}"
    );
    assert_eq!(
        multi_report["callset_count"], single_report["callset_count"],
        "callset count mismatch"
    );

    // Zero leftover temporary files in the dedicated spool directory.
    let leftover: Vec<_> = fs::read_dir(spool.path())
        .unwrap()
        .map(|e| e.unwrap().file_name())
        .collect();
    assert!(
        leftover.is_empty(),
        "expected empty spool dir after multi-wave ingest, found: {leftover:?}"
    );

    // Zero orphaned .wtls packs from intermediate waves (#62).
    let multi_wtls = count_files_with_ext(Path::new(&multi_store.path("store")), "wtls");
    let single_wtls = count_files_with_ext(Path::new(&single_store.path("store")), "wtls");
    assert!(multi_wtls > 0, "expected committed .wtls pack(s)");
    assert_eq!(
        multi_wtls, single_wtls,
        "multi-wave spool must write the same minimal .wtls count as single-wave ingest"
    );

    // Exact AN parity across all sites and GQ cutoffs.
    for &(contig, pos) in &[("chr1", "100"), ("chr1", "70000"), ("chr2", "500")] {
        for gq in ["0", "20", "30"] {
            let args = ["--contig", contig, "--pos", pos, "--min-gq", gq];
            assert_eq!(
                multi_store.run("an", &args),
                single_store.run("an", &args),
                "an mismatch ({profile}) at {contig}:{pos} min-gq={gq}"
            );
        }
    }

    // Exact cohort VCF export parity.
    let multi_vcf = multi_store.path("multi.vcf");
    let single_vcf = single_store.path("single.vcf");
    multi_store.run("export", &["--format", "vcf", "--output", &multi_vcf]);
    single_store.run("export", &["--format", "vcf", "--output", &single_vcf]);
    assert_eq!(
        fs::read_to_string(&multi_vcf).unwrap(),
        fs::read_to_string(&single_vcf).unwrap(),
        "cohort VCF export mismatch ({profile})"
    );
}

#[test]
fn multi_wave_spool_plaintext_locus_bcf_parity_and_no_orphans() {
    assert_multi_wave_parity(&["--plaintext"], "locus-bcf");
}

#[test]
fn multi_wave_spool_encrypted_clinical_dual_parity_and_no_orphans() {
    assert_multi_wave_parity(&[], "clinical-dual");
}
