//! End-to-end Wave 5 CLI integration tests:
//! - `--profile locus-bcf`: `init`, `ingest --bulk-load`, `inspect`, `an`, `query --mode summary`,
//!   `prs`, `gwas`, `export --format vcz`, `export --callset-id` from tiles, and
//!   `delete --shred-subject` (`gc_deleted_objects > 0`, 0 `.blob` files under `data/packs/`).
//! - `--profile locus-gt`: 0 `.blob` files AND 0 `.wtl.col` files, with exact `AN`/`AC` parity
//!   against `clinical-dual`.
//! - `alleles.wmeta` v3 (`WMTA\x03\x00\x00\x00`) lossless round-trip for canonical linear and
//!   non-canonical SV alleles, plus non-bulk locus-only `ingest` and `replace`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use std::fs;
use std::path::Path;
use std::process::Command;

use serde_json::Value;
use warptile_io::read_vcz_store;

fn run_warptile(args: &[&str]) -> Value {
    let bin = env!("CARGO_BIN_EXE_warptile");
    let output = Command::new(bin)
        .args(args)
        .output()
        .expect("spawn warptile binary");
    assert!(
        output.status.success(),
        "warptile {:?} failed:\nstdout: {}\nstderr: {}",
        args,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).expect("parse warptile JSON stdout")
}

fn run_warptile_err(args: &[&str]) -> String {
    let bin = env!("CARGO_BIN_EXE_warptile");
    let output = Command::new(bin)
        .args(args)
        .output()
        .expect("spawn warptile binary");
    assert!(
        !output.status.success(),
        "expected warptile {:?} to fail, but succeeded:\n{}",
        args,
        String::from_utf8_lossy(&output.stdout)
    );
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn count_files_with_suffix(root: &Path, suffix: &str) -> usize {
    if !root.exists() {
        return 0;
    }
    let mut total = 0;
    let mut stack = vec![root.to_path_buf()];
    while let Some(dir) = stack.pop() {
        let Ok(entries) = fs::read_dir(&dir) else {
            continue;
        };
        for entry in entries.flatten() {
            let path = entry.path();
            if path.is_dir() {
                stack.push(path);
            } else if path
                .file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.ends_with(suffix))
            {
                total += 1;
            }
        }
    }
    total
}

fn write_three_sample_vcf(path: &Path) {
    // 3 diploid samples (S1=subject 1, S2=subject 2, S3=subject 3) across 2 windows on chr1:
    // - pos 100 (0-based 99):      A->G  dosages: S1=1 (0/1), S2=2 (1/1), S3=0 (0/0) -> AC=3, AN=6
    // - pos 200 (0-based 199):     C->T  dosages: S1=0 (0/0), S2=1 (0|1), S3=2 (1/1) -> AC=3, AN=6
    // - pos 70000 (0-based 69999): G->A  (S1 singleton): S1=1, S2=0, S3=0            -> AC=1, AN=6
    fs::write(
        path,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tALICE\tBOB\tCAROL
chr1\t100\trs100\tA\tG\t95\tPASS\t.\tGT:GQ:DP\t0/1:43:35\t1/1:57:40\t0/0:70:30
chr1\t200\trs200\tC\tT\t95\tPASS\t.\tGT:GQ:DP\t0/0:80:35\t0|1:47:40\t1/1:53:40
chr1\t70000\trs70000\tG\tA\t95\tPASS\t.\tGT:GQ:DP\t0/1:37:35\t0/0:75:35\t0/0:75:35
",
    )
    .unwrap();
}

#[test]
fn cli_locus_bcf_full_workflow_and_shred_gc() {
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("locus_bcf_store");
    let store_str = store.to_str().unwrap();
    let vcf = tmp.path().join("cohort.vcf");
    write_three_sample_vcf(&vcf);

    // 1. init --profile locus-bcf (without --plaintext: locus-only skips keyring creation cleanly).
    let init_out = run_warptile(&["init", "--store", store_str, "--profile", "locus-bcf"]);
    assert_eq!(init_out["status"], "initialized");
    assert_eq!(init_out["storage_profile"], "locus-bcf");
    assert_eq!(init_out["encrypted"], false);

    // 2. ingest --bulk-load (inherits locus-bcf from store manifest).
    let ingest_out = run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--input",
        vcf.to_str().unwrap(),
        "--bulk-load",
        "--karyotype",
        "xx",
    ]);
    assert_eq!(ingest_out["status"], "ingested");
    assert_eq!(ingest_out["bulk_load"], true);
    assert_eq!(ingest_out["storage_profile"], "locus-bcf");
    assert_eq!(ingest_out["callset_count"], 3);

    // Verify 0 .blob files under data/packs/, .wtl tiles & .wtl.col sidecars exist, and v3 alleles.wmeta.
    assert_eq!(
        count_files_with_suffix(&store.join("data/packs"), ".blob"),
        0
    );
    assert_eq!(count_files_with_suffix(&store, ".blob"), 0);
    assert!(count_files_with_suffix(&store, ".wtl") >= 2);
    assert!(count_files_with_suffix(&store, ".wtl.col") >= 2);
    let wmeta_raw = fs::read(store.join("warptile_meta/alleles.wmeta")).unwrap();
    assert!(wmeta_raw.starts_with(b"WMTA\x03\x00\x00\x00"));

    // 3. inspect reports storage_profile = "locus-bcf".
    let inspect_out = run_warptile(&["inspect", "--store", store_str]);
    assert_eq!(inspect_out["storage_profile"], "locus-bcf");
    assert_eq!(inspect_out["sealed_packs"], 0);
    assert_eq!(inspect_out["active_callsets"], 3);

    // 4. an & query --mode summary.
    let an_100 = run_warptile(&[
        "an", "--store", store_str, "--contig", "chr1", "--pos", "99",
    ]);
    assert_eq!(an_100["ac"], 3);
    assert_eq!(an_100["an_non_star"], 6);
    assert_eq!(an_100["hom_alt_subjects"], 1);
    assert_eq!(an_100["carrier_subjects"], 2);

    let summary = run_warptile(&[
        "query", "--store", store_str, "--mode", "summary", "--contig", "chr1", "--start", "0",
        "--end", "100000",
    ]);
    assert_eq!(summary["site_count"], 3);
    assert_eq!(summary["total_ac"], 7);
    assert_eq!(summary["total_an_non_star"], 18);

    // 5. prs.
    let weights_path = tmp.path().join("weights.tsv");
    fs::write(
        &weights_path,
        "TRAIT\tCHROM\tPOS\tREF\tALT\tWEIGHT\nT1\tchr1\t100\tA\tG\t1.5\nT1\tchr1\t70000\tG\tA\t2.0\n",
    )
    .unwrap();
    let prs_out = run_warptile(&[
        "prs",
        "--store",
        store_str,
        "--weights",
        weights_path.to_str().unwrap(),
    ]);
    assert_eq!(prs_out["subjects"], 3);
    assert_eq!(prs_out["matched_alleles_per_trait"][0], 2);
    assert_eq!(prs_out["scores"].as_array().unwrap().len(), 3);

    // 6. gwas.
    let pheno_path = tmp.path().join("pheno.tsv");
    fs::write(
        &pheno_path,
        "SUBJECT_ID\tY1\nid:1\t1.0\nid:2\t2.0\nid:3\t3.0\n",
    )
    .unwrap();
    let gwas_out = run_warptile(&[
        "gwas",
        "--store",
        store_str,
        "--phenotypes",
        pheno_path.to_str().unwrap(),
    ]);
    assert_eq!(gwas_out["sites"], 3);
    assert_eq!(gwas_out["matched_subjects"], 3);

    // 7. export --format vcz succeeds from Axis 2+3 tiles.
    let vcz_dir = tmp.path().join("locus_bcf.vcz");
    let vcz_out = run_warptile(&[
        "export",
        "--store",
        store_str,
        "--format",
        "vcz",
        "--output",
        vcz_dir.to_str().unwrap(),
    ]);
    assert_eq!(vcz_out["status"], "exported");
    assert_eq!(vcz_out["variants"], 3);
    assert_eq!(vcz_out["samples"], 3);
    let ds = read_vcz_store(&vcz_dir).expect("read exported VCZ");
    assert_eq!(ds.variants.len(), 3);

    // 8. export --callset-id reads the genotypes of that sample from the tiles.
    let single = tmp.path().join("single.vcf");
    let single_args = [
        "export",
        "--store",
        store_str,
        "--format",
        "vcf",
        "--callset-id",
        "1",
        "--output",
        single.to_str().unwrap(),
    ];
    let single_out = run_warptile(&single_args);
    assert!(single_out["source"].as_str().unwrap().starts_with("tiles"));
    let text = fs::read_to_string(&single).unwrap();
    let alice: Vec<(&str, &str)> = text
        .lines()
        .filter(|l| !l.starts_with("##"))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[1], f[9].split(':').next().unwrap())
        })
        .collect();
    assert_eq!(
        alice,
        [
            ("POS", "ALICE"),
            ("100", "0/1"),
            ("200", "0/0"),
            ("70000", "0/1")
        ]
    );

    // 9. delete --shred-subject 1 reports gc_deleted_objects > 0 and prunes S1 singleton.
    let del_out = run_warptile(&["delete", "--store", store_str, "--shred-subject", "1"]);
    assert_eq!(del_out["status"], "deleted");
    assert_eq!(del_out["newly_shredded"], true);
    assert_eq!(del_out["pruned_alleles"], 1);
    let err_msg = run_warptile_err(&single_args);
    assert!(err_msg.contains("active callset 1"), "{err_msg}");
    assert!(
        del_out["gc_deleted_objects"].as_u64().unwrap() > 0,
        "expected gc_deleted_objects > 0 from shred_and_scrub_subject_detailed, got: {del_out}"
    );
    assert_eq!(count_files_with_suffix(&store, ".blob"), 0);

    // Post-shred summary verifies S1's allele at pos 70000 is gone and AN dropped from 6 to 4.
    let post_summary = run_warptile(&[
        "query", "--store", store_str, "--mode", "summary", "--contig", "chr1", "--start", "0",
        "--end", "100000",
    ]);
    assert_eq!(post_summary["site_count"], 2);
    assert_eq!(post_summary["total_an_non_star"], 8);
}

#[test]
fn cli_locus_gt_zero_blobs_zero_aux_and_exact_an_ac_parity_with_clinical_dual() {
    let tmp = tempfile::tempdir().unwrap();
    let vcf = tmp.path().join("cohort.vcf");
    write_three_sample_vcf(&vcf);

    // ClinicalDual reference store.
    let dual_store = tmp.path().join("dual_store");
    let dual_str = dual_store.to_str().unwrap();
    let dual_init = run_warptile(&[
        "init",
        "--store",
        dual_str,
        "--plaintext",
        "--profile",
        "clinical-dual",
    ]);
    assert_eq!(dual_init["storage_profile"], "clinical-dual");
    let dual_ing = run_warptile(&[
        "ingest",
        "--store",
        dual_str,
        "--plaintext",
        "--input",
        vcf.to_str().unwrap(),
        "--bulk-load",
        "--karyotype",
        "xx",
    ]);
    assert_eq!(dual_ing["storage_profile"], "clinical-dual");
    assert!(count_files_with_suffix(&dual_store, ".blob") >= 1);
    assert!(count_files_with_suffix(&dual_store, ".wtl.col") >= 2);

    // LocusGt store.
    let gt_store = tmp.path().join("locus_gt_store");
    let gt_str = gt_store.to_str().unwrap();
    let gt_init = run_warptile(&["init", "--store", gt_str, "--profile", "locus-gt"]);
    assert_eq!(gt_init["storage_profile"], "locus-gt");
    let gt_ing = run_warptile(&[
        "ingest",
        "--store",
        gt_str,
        "--input",
        vcf.to_str().unwrap(),
        "--bulk-load",
        "--karyotype",
        "xx",
    ]);
    assert_eq!(gt_ing["storage_profile"], "locus-gt");

    // Assert 0 .blob files AND 0 .wtl.col files.
    assert_eq!(count_files_with_suffix(&gt_store, ".blob"), 0);
    assert_eq!(count_files_with_suffix(&gt_store, ".wtl.col"), 0);
    assert!(count_files_with_suffix(&gt_store, ".wtl") >= 2);

    // Inspect confirms locus-gt profile persisted in manifest.
    let gt_inspect = run_warptile(&["inspect", "--store", gt_str]);
    assert_eq!(gt_inspect["storage_profile"], "locus-gt");

    // Exact AN/AC parity at every site.
    for pos in ["99", "199", "69999"] {
        let dual_an = run_warptile(&[
            "an",
            "--store",
            dual_str,
            "--plaintext",
            "--contig",
            "chr1",
            "--pos",
            pos,
        ]);
        let gt_an = run_warptile(&["an", "--store", gt_str, "--contig", "chr1", "--pos", pos]);
        assert_eq!(gt_an["allele_uid"], dual_an["allele_uid"]);
        assert_eq!(gt_an["ac"], dual_an["ac"]);
        assert_eq!(gt_an["an_non_star"], dual_an["an_non_star"]);
        assert_eq!(gt_an["an_total_with_star"], dual_an["an_total_with_star"]);
        assert_eq!(gt_an["callable_subjects"], dual_an["callable_subjects"]);
        assert_eq!(gt_an["hom_alt_subjects"], dual_an["hom_alt_subjects"]);
        assert_eq!(gt_an["carrier_subjects"], dual_an["carrier_subjects"]);
    }

    // Exact region summary parity.
    let dual_sum = run_warptile(&[
        "query",
        "--store",
        dual_str,
        "--plaintext",
        "--mode",
        "summary",
        "--contig",
        "chr1",
        "--start",
        "0",
        "--end",
        "100000",
    ]);
    let gt_sum = run_warptile(&[
        "query", "--store", gt_str, "--mode", "summary", "--contig", "chr1", "--start", "0",
        "--end", "100000",
    ]);
    assert_eq!(gt_sum["site_count"], dual_sum["site_count"]);
    assert_eq!(gt_sum["total_ac"], dual_sum["total_ac"]);
    assert_eq!(gt_sum["total_an_non_star"], dual_sum["total_an_non_star"]);
    assert_eq!(gt_sum["total_carriers"], dual_sum["total_carriers"]);
    assert_eq!(gt_sum["total_hom_alt"], dual_sum["total_hom_alt"]);
}

#[test]
fn cli_locus_only_non_bulk_ingest_replace_and_wmeta_mixed_uids() {
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("non_bulk_locus_store");
    let store_str = store.to_str().unwrap();

    // Init as default, then override to locus-bcf on ingest --profile.
    run_warptile(&["init", "--store", store_str, "--plaintext"]);

    let vcf_v1 = tmp.path().join("v1.vcf");
    fs::write(
        &vcf_v1,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">
##ALT=<ID=DEL,Description=\"Deletion\">
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t100\trs_snv\tA\tG\t95\tPASS\t.\tGT:DP\t0/1:30
chr1\t500\tsv_del\tC\t<DEL>\t95\tPASS\tSVTYPE=DEL;END=1500\tGT:DP\t0/1:30
",
    )
    .unwrap();

    // Non-bulk ingest with --profile locus-bcf: skips capsule creation cleanly.
    let ing = run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--plaintext",
        "--profile",
        "locus-bcf",
        "--input",
        vcf_v1.to_str().unwrap(),
        "--callset-id",
        "1",
        "--subject-id",
        "1",
        "--karyotype",
        "xx",
    ]);
    assert_eq!(ing["storage_profile"], "locus-bcf");
    assert_eq!(count_files_with_suffix(&store, ".blob"), 0);

    // Verify alleles.wmeta v3 persisted both canonical linear SNV and non-canonical SV losslessly.
    let wmeta_raw = fs::read(store.join("warptile_meta/alleles.wmeta")).unwrap();
    assert!(wmeta_raw.starts_with(b"WMTA\x03\x00\x00\x00"));
    let an_snv = run_warptile(&[
        "an",
        "--store",
        store_str,
        "--plaintext",
        "--contig",
        "chr1",
        "--pos",
        "99",
    ]);
    assert_eq!(an_snv["ac"], 1);
    let sv_an_out = run_warptile(&[
        "an",
        "--store",
        store_str,
        "--plaintext",
        "--contig",
        "chr1",
        "--pos",
        "499",
        "--class",
        "sv",
    ]);
    assert_eq!(sv_an_out["ac"], 1);

    // Replace callset 1 -> 2 in locus-only store (skips CapsuleDiffer cleanly).
    let vcf_v2 = tmp.path().join("v2.vcf");
    fs::write(
        &vcf_v2,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t100\trs_snv\tA\tG\t95\tPASS\t.\tGT:DP\t1/1:35
",
    )
    .unwrap();
    let rep = run_warptile(&[
        "replace",
        "--store",
        store_str,
        "--plaintext",
        "--old-callset-id",
        "1",
        "--new-callset-id",
        "2",
        "--input",
        vcf_v2.to_str().unwrap(),
    ]);
    assert_eq!(rep["status"], "replaced");
    assert_eq!(rep["new_callset_id"], 2);
    assert_eq!(count_files_with_suffix(&store, ".blob"), 0);

    let an_after = run_warptile(&[
        "an",
        "--store",
        store_str,
        "--plaintext",
        "--contig",
        "chr1",
        "--pos",
        "99",
    ]);
    assert_eq!(an_after["ac"], 2);
}
