//! End-to-end Wave 4 CLI integration tests:
//! - VCF Zarr v2 (`warptile export --format vcz`, with and without `--bitround`) + `read_vcz_store`
//! - Compressive batch PRS (`warptile prs`, 6-column locus TSV & 3-column `AlleleUid` hex TSV)
//! - Compressive multi-trait GWAS (`warptile gwas`, numeric IDs & sample names, region filter, TSV)
//! - In-place `.wtl` GDPR shred (`warptile delete --shred-subject`) with direct orphan pruning
//! - Range-fetch telemetry (`range_requests`, `range_bytes_fetched`) in `warptile an` & `query`
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use std::fs;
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

fn write_three_sample_vcf(path: &std::path::Path) {
    // 3 diploid samples (S1=subject 1, S2=subject 2, S3=subject 3) across 2 windows on chr1:
    // - pos 100 (0-based 99):   A->G  dosages: S1=1 (0/1), S2=2 (1/1), S3=0 (0/0)
    // - pos 200 (0-based 199):  C->T  dosages: S1=0 (0/0), S2=1 (0|1 phased), S3=2 (1/1)
    // - pos 70000 (0-based 69999): G->A (S1 private singleton): S1=1 (0/1), S2=0, S3=0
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
chr1\t100\trs100\tA\tG\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:35\t1/1:85:40\t0/0:70:30
chr1\t200\trs200\tC\tT\t95\tPASS\t.\tGT:GQ:DP\t0/0:80:35\t0|1:85:40\t1/1:90:40
chr1\t70000\trs70000\tG\tA\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:35\t0/0:75:35\t0/0:75:35
",
    )
    .unwrap();
}

#[test]
fn cli_export_vcz_and_read_vcz_store_roundtrip() {
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("vcz_store");
    let store_str = store.to_str().unwrap();
    let vcf = tmp.path().join("cohort.vcf");
    write_three_sample_vcf(&vcf);

    run_warptile(&["init", "--store", store_str, "--plaintext"]);
    run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--plaintext",
        "--input",
        vcf.to_str().unwrap(),
        "--bulk-load",
        "--karyotype",
        "xx",
    ]);

    let vcz_dir = tmp.path().join("cohort.vcz");
    let report = run_warptile(&[
        "export",
        "--store",
        store_str,
        "--plaintext",
        "--format",
        "vcz",
        "--output",
        vcz_dir.to_str().unwrap(),
    ]);
    assert_eq!(report["status"], "exported");
    assert_eq!(report["format"], "vcz");
    assert_eq!(report["variants"], 3);
    assert_eq!(report["samples"], 3);
    assert!(report["chunks_written"].as_u64().unwrap() >= 7);
    assert!(report["total_bytes"].as_u64().unwrap() > 0);

    let ds = read_vcz_store(&vcz_dir).expect("read_vcz_store must decode exported VCZ");
    assert_eq!(ds.contig_ids, vec!["chr1"]);
    assert_eq!(ds.sample_ids, vec!["ALICE", "BOB", "CAROL"]);
    assert_eq!(ds.variants.len(), 3);
    assert!(ds.has_dosages);

    // Site 0: chr1:100 A->G, ALICE=0/1 (DS=1), BOB=1/1 (DS=2), CAROL=0/0 (DS=0)
    assert_eq!(ds.variants[0].position_1based, 100);
    assert_eq!(ds.variants[0].alleles, vec!["A", "G"]);
    assert_eq!(
        ds.variants[0].genotypes,
        vec![vec![0, 1], vec![1, 1], vec![0, 0]]
    );
    assert_eq!(
        ds.variants[0].dosages.as_deref(),
        Some(&[1.0_f32, 2.0, 0.0][..])
    );

    // Site 1: chr1:200 C->T, ALICE=0/0, BOB=0|1 (phased), CAROL=1/1
    assert_eq!(ds.variants[1].position_1based, 200);
    assert_eq!(
        ds.variants[1].genotypes,
        vec![vec![0, 0], vec![0, 1], vec![1, 1]]
    );
    assert_eq!(ds.variants[1].phased, vec![false, true, false]);
    assert_eq!(
        ds.variants[1].dosages.as_deref(),
        Some(&[0.0_f32, 1.0, 2.0][..])
    );

    // Site 2: chr1:70000 G->A, ALICE=0/1, BOB=0/0, CAROL=0/0
    assert_eq!(ds.variants[2].position_1based, 70_000);
    assert_eq!(
        ds.variants[2].dosages.as_deref(),
        Some(&[1.0_f32, 0.0, 0.0][..])
    );

    // Also test --bitround option on call_DS.
    let vcz_br = tmp.path().join("cohort_br.vcz");
    let br_report = run_warptile(&[
        "export",
        "--store",
        store_str,
        "--plaintext",
        "--format",
        "vcz",
        "--bitround",
        "8",
        "--output",
        vcz_br.to_str().unwrap(),
    ]);
    assert_eq!(br_report["dosage_bitround_bits"], 8);
    let ds_br = read_vcz_store(&vcz_br).expect("read bitrounded VCZ");
    assert_eq!(ds_br.variants.len(), 3);
    assert_eq!(
        ds_br.variants[0].dosages.as_deref(),
        Some(&[1.0_f32, 2.0, 0.0][..])
    );
}

#[test]
fn cli_prs_and_gwas_end_to_end() {
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("analytics_store");
    let store_str = store.to_str().unwrap();
    let vcf = tmp.path().join("cohort.vcf");
    write_three_sample_vcf(&vcf);

    run_warptile(&["init", "--store", store_str, "--plaintext"]);
    run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--plaintext",
        "--input",
        vcf.to_str().unwrap(),
        "--bulk-load",
        "--karyotype",
        "xx",
    ]);

    // Fetch exact AlleleUid hex for chr1:200 (0-based 199) so we can exercise both 6-col and 3-col formats.
    let an_200 = run_warptile(&[
        "an",
        "--store",
        store_str,
        "--plaintext",
        "--contig",
        "chr1",
        "--pos",
        "199",
    ]);
    let uid_200 = an_200["allele_uid"].as_str().unwrap();

    // Mixed weights TSV:
    // - Trait T1: chr1:100 A->G (+1.5), chr1:200 C->T (-0.5 via hex UID), chr1:999999 unmatched (+10.0)
    // - Trait T2: chr1:100 A->G (+2.0), chr1:70000 G->A (+3.0)
    // Expected scores:
    //   Subject 1 (ALICE): dosages [1, 0, 1] -> T1 = 1.5,          T2 = 2.0 + 3.0 = 5.0
    //   Subject 2 (BOB):   dosages [2, 1, 0] -> T1 = 3.0 - 0.5=2.5, T2 = 4.0
    //   Subject 3 (CAROL): dosages [0, 2, 0] -> T1 = -1.0,         T2 = 0.0
    let weights_path = tmp.path().join("weights.tsv");
    fs::write(
        &weights_path,
        format!(
            "TRAIT\tCHROM\tPOS_1BASED\tREF\tALT\tWEIGHT\n\
             T1\tchr1\t100\tA\tG\t1.5\n\
             T1\t{uid_200}\t-0.5\n\
             T1\tchr1\t999999\tA\tT\t10.0\n\
             T2\tchr1\t100\tA\tG\t2.0\n\
             T2\tchr1\t70000\tG\tA\t3.0\n"
        ),
    )
    .unwrap();

    let prs_json = run_warptile(&[
        "prs",
        "--store",
        store_str,
        "--plaintext",
        "--weights",
        weights_path.to_str().unwrap(),
    ]);
    assert_eq!(prs_json["traits"], serde_json::json!(["T1", "T2"]));
    assert_eq!(prs_json["subjects"], 3);
    assert_eq!(
        prs_json["matched_alleles_per_trait"],
        serde_json::json!([2, 2])
    );
    let scores = prs_json["scores"].as_array().unwrap();
    assert_eq!(scores.len(), 3);
    assert_eq!(scores[0]["subject_id"], 1);
    assert!((scores[0]["scores"][0].as_f64().unwrap() - 1.5).abs() < 1e-12);
    assert!((scores[0]["scores"][1].as_f64().unwrap() - 5.0).abs() < 1e-12);
    assert_eq!(scores[1]["subject_id"], 2);
    assert!((scores[1]["scores"][0].as_f64().unwrap() - 2.5).abs() < 1e-12);
    assert!((scores[1]["scores"][1].as_f64().unwrap() - 4.0).abs() < 1e-12);
    assert_eq!(scores[2]["subject_id"], 3);
    assert!((scores[2]["scores"][0].as_f64().unwrap() - (-1.0)).abs() < 1e-12);
    assert!((scores[2]["scores"][1].as_f64().unwrap() - 0.0).abs() < 1e-12);

    // Also verify `--out <TSV>` on `warptile prs`.
    let prs_tsv = tmp.path().join("prs_out.tsv");
    let prs_out_json = run_warptile(&[
        "prs",
        "--store",
        store_str,
        "--plaintext",
        "--weights",
        weights_path.to_str().unwrap(),
        "--out",
        prs_tsv.to_str().unwrap(),
    ]);
    assert_eq!(prs_out_json["out"], prs_tsv.display().to_string());
    let prs_lines: Vec<String> = fs::read_to_string(&prs_tsv)
        .unwrap()
        .lines()
        .map(ToOwned::to_owned)
        .collect();
    assert_eq!(prs_lines.len(), 4);
    assert_eq!(
        prs_lines[0],
        "SUBJECT_ID\tSAMPLE\tMISSING_GENOTYPES\tT1\tT2"
    );
    assert_eq!(prs_lines[1], "1\tALICE\t0\t1.5\t5");
    assert_eq!(prs_lines[2], "2\tBOB\t0\t2.5\t4");
    assert_eq!(prs_lines[3], "3\tCAROL\t0\t-1\t0");

    // Phenotype TSV mixing the explicit numeric form and sample names:
    //   Subject 1 (ALICE): y0 = 1.0, y1 = -2.0
    //   Subject 2 (BOB):   y0 = 3.0, y1 =  4.0
    //   Subject 3 (CAROL): y0 = 5.0, y1 =  0.5
    // Expected X^T * Y:
    //   chr1:100   [1, 2, 0] -> xty = [1*1 + 2*3, 1*(-2) + 2*4]     = [7.0, 6.0]
    //   chr1:200   [0, 1, 2] -> xty = [1*3 + 2*5, 1*4 + 2*0.5]      = [13.0, 5.0]
    //   chr1:70000 [1, 0, 0] -> xty = [1*1, 1*(-2)]                 = [1.0, -2.0]
    let pheno_path = tmp.path().join("phenos.tsv");
    fs::write(
        &pheno_path,
        "\
SUBJECT_ID\tHEIGHT\tBMI
id:1\t1.0\t-2.0
BOB\t3.0\t4.0
CAROL\t5.0\t0.5
",
    )
    .unwrap();

    let gwas_tsv = tmp.path().join("gwas_out.tsv");
    let gwas_json = run_warptile(&[
        "gwas",
        "--store",
        store_str,
        "--plaintext",
        "--phenotypes",
        pheno_path.to_str().unwrap(),
        "--contig",
        "chr1",
        "--out",
        gwas_tsv.to_str().unwrap(),
    ]);
    assert_eq!(gwas_json["sites"], 3);
    assert_eq!(gwas_json["traits"], serde_json::json!(["HEIGHT", "BMI"]));
    assert_eq!(gwas_json["matched_subjects"], 3);
    assert_eq!(gwas_json["out"], gwas_tsv.display().to_string());

    let gwas_lines: Vec<String> = fs::read_to_string(&gwas_tsv)
        .unwrap()
        .lines()
        .map(ToOwned::to_owned)
        .collect();
    assert_eq!(gwas_lines.len(), 7);
    assert_eq!(
        gwas_lines[0],
        "CHROM\tPOS\tREF\tALT\tALLELE_UID\tTRAIT\tN\tAC\tAN\tBETA\tSE\tT_STAT\tP\tXTY"
    );
    // Slopes by hand: Sxy / Sxx with Sxx = 2, 2 and 2/3.
    let expected = [
        ("100", "A", "G", "HEIGHT", "3", -1.0, "7"),
        ("100", "A", "G", "BMI", "3", 1.75, "6"),
        ("200", "C", "T", "HEIGHT", "3", 2.0, "13"),
        ("200", "C", "T", "BMI", "3", 1.25, "5"),
        ("70000", "G", "A", "HEIGHT", "1", -3.0, "1"),
        ("70000", "G", "A", "BMI", "1", -4.25, "-2"),
    ];
    for (line, (pos, reference, alt, name, ac, beta, xty)) in gwas_lines[1..].iter().zip(expected) {
        let c: Vec<&str> = line.split('\t').collect();
        assert_eq!(
            [c[0], c[1], c[2], c[3], c[5], c[6], c[7], c[8], c[13]],
            ["chr1", pos, reference, alt, name, "3", ac, "6", xty]
        );
        assert!(
            (c[9].parse::<f64>().unwrap() - beta).abs() < 1e-12,
            "{line}"
        );
    }

    // A sample the store does not know is an error that names it; so is a bare numeric ID.
    fs::write(&pheno_path, "ID\tY\nALICE\t1\nMALLORY\t2\n1\t3\n").unwrap();
    let unknown = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args(["gwas", "--store", store_str, "--plaintext", "--phenotypes"])
        .arg(&pheno_path)
        .output()
        .unwrap();
    assert!(!unknown.status.success());
    let message = String::from_utf8_lossy(&unknown.stderr);
    assert!(
        message.contains("MALLORY") && message.contains("line 4"),
        "{message}"
    );
    // BOB has no phenotype value and CAROL no row: one subject is left.
    fs::write(&pheno_path, "ID\tHEIGHT\tBMI\nALICE\t1\t2\nBOB\tNA\t3\n").unwrap();
    let partial = run_warptile(&[
        "gwas",
        "--store",
        store_str,
        "--plaintext",
        "--phenotypes",
        pheno_path.to_str().unwrap(),
    ]);
    let results = &partial["preview"][0]["results"];
    assert_eq!(
        (&results[0]["n"], &results[1]["n"]),
        (&serde_json::json!(1), &serde_json::json!(2))
    );
    assert!(results[0]["beta"].is_null());

    fs::write(
        &pheno_path,
        "ID\tHEIGHT\tBMI\nALICE\t1\t-2\nBOB\t3\t4\nCAROL\t5\t0.5\n",
    )
    .unwrap();

    // Verify region filtering (--start / --end) + inline preview mode (no --out).
    let gwas_win0 = run_warptile(&[
        "gwas",
        "--store",
        store_str,
        "--plaintext",
        "--phenotypes",
        pheno_path.to_str().unwrap(),
        "--contig",
        "chr1",
        "--start",
        "0",
        "--end",
        "500",
    ]);
    assert_eq!(gwas_win0["sites"], 2);
    let preview = gwas_win0["preview"].as_array().unwrap();
    assert_eq!(preview.len(), 2);
    assert_eq!(preview[0]["pos_1based"], 100);
    assert!((preview[0]["results"][0]["xty"].as_f64().unwrap() - 7.0).abs() < 1e-12);
    assert_eq!(preview[1]["pos_1based"], 200);
    assert!((preview[1]["results"][1]["xty"].as_f64().unwrap() - 5.0).abs() < 1e-12);
}

#[test]
fn cli_inplace_shred_prunes_orphans_and_an_query_emit_range_telemetry() {
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("shred_telemetry_store");
    let store_str = store.to_str().unwrap();
    let vcf = tmp.path().join("cohort.vcf");
    write_three_sample_vcf(&vcf);

    run_warptile(&["init", "--store", store_str]);
    run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--input",
        vcf.to_str().unwrap(),
        "--bulk-load",
        "--karyotype",
        "xx",
    ]);

    // Annotate ALICE's private singleton at chr1:70000 (0-based 69999) so we verify .wtl.ann scrub too.
    let ann = run_warptile(&[
        "annotate",
        "--store",
        store_str,
        "--contig",
        "chr1",
        "--pos",
        "69999",
        "--consequence",
        "missense",
    ]);
    assert_eq!(ann["annotated_count"], 1);

    // Verify `warptile an` emits range_requests and range_bytes_fetched telemetry keys.
    let an_out = run_warptile(&[
        "an", "--store", store_str, "--contig", "chr1", "--pos", "99",
    ]);
    assert_eq!(an_out["ac"], 3);
    assert_eq!(an_out["an_non_star"], 6);
    assert!(an_out["range_requests"].is_u64());
    assert!(an_out["range_bytes_fetched"].is_u64());

    // Verify `warptile query` modes emit range_requests and range_bytes_fetched telemetry keys.
    let q_carriers = run_warptile(&[
        "query", "--store", store_str, "--mode", "carriers", "--contig", "chr1", "--pos", "99",
    ]);
    assert_eq!(q_carriers["results"][0]["carrier_count"], 2);
    assert!(q_carriers["range_requests"].is_u64());
    assert!(q_carriers["range_bytes_fetched"].is_u64());

    let q_summary = run_warptile(&[
        "query", "--store", store_str, "--mode", "summary", "--contig", "chr1", "--start", "0",
        "--end", "100000",
    ]);
    assert_eq!(q_summary["site_count"], 3);
    assert!(q_summary["range_requests"].is_u64());
    assert!(q_summary["range_bytes_fetched"].is_u64());

    // In-place `.wtl` scrub of Subject 1 (ALICE): must directly prune private singleton chr1:70000
    // (pruned_alleles == 1) and scrub ALICE from samples.json & .wtl.ann while preserving shared sites.
    let del_out = run_warptile(&["delete", "--store", store_str, "--shred-subject", "1"]);
    assert_eq!(del_out["status"], "deleted");
    assert_eq!(del_out["shredded_subject_id"], 1);
    assert_eq!(del_out["newly_shredded"], true);
    assert_eq!(del_out["pruned_alleles"], 1);
    assert!(del_out["committed_seq"].is_u64());
    assert!(del_out["gc_deleted_objects"].is_u64());

    let insp = run_warptile(&["inspect", "--store", store_str]);
    assert_eq!(insp["known_alleles"], 2);
    assert_eq!(insp["shredded_subjects"], 1);

    // Shared site chr1:100 now has BOB=1/1, CAROL=0/0 -> AC=2, AN=4.
    let an_after = run_warptile(&[
        "an", "--store", store_str, "--contig", "chr1", "--pos", "99",
    ]);
    assert_eq!(an_after["ac"], 2);
    assert_eq!(an_after["an_non_star"], 4);

    // Sidecar `.wtl.ann` for ALICE's private singleton was scrubbed (file removed when empty).
    let ann_dir = store.join("warptile_meta/annotations");
    let remaining_ann: Vec<_> = fs::read_dir(&ann_dir)
        .unwrap()
        .filter_map(Result::ok)
        .filter(|e| e.path().extension().and_then(|x| x.to_str()) == Some("ann"))
        .collect();
    assert!(remaining_ann.is_empty());

    // Verify `query --mode consequence` and `--mode witnesses` also emit range telemetry keys.
    let cons_after = run_warptile(&[
        "query",
        "--store",
        store_str,
        "--mode",
        "consequence",
        "--contig",
        "chr1",
        "--start",
        "0",
        "--end",
        "100000",
        "--consequence",
        "missense",
    ]);
    assert!(cons_after["range_requests"].is_u64());
    assert!(cons_after["range_bytes_fetched"].is_u64());

    let wit_after = run_warptile(&[
        "query",
        "--store",
        store_str,
        "--mode",
        "witnesses",
        "--contig",
        "chr1",
        "--pos",
        "99",
    ]);
    assert!(wit_after["range_requests"].is_u64());
    assert!(wit_after["range_bytes_fetched"].is_u64());

    let samples_text = fs::read_to_string(store.join("warptile_meta/samples.json")).unwrap();
    assert!(!samples_text.contains("ALICE"));
    assert!(samples_text.contains("BOB"));
    assert!(samples_text.contains("CAROL"));
}

#[test]
fn cli_export_vcz_streaming_matches_query_carriers_exact() {
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("vcz_parity_store");
    let store_str = store.to_str().unwrap();

    // Cohort with 4 samples across 2 autosome windows (chr1:100, chr1:200, chr1:70000 -> fast
    // direct `.wtl` scanner) plus non-PAR chrX (chrX:3000000 -> query_carriers fallback with
    // haploid XY vs diploid XX).
    let female_vcf = tmp.path().join("xx.vcf");
    fs::write(
        &female_vcf,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##contig=<ID=chrX,length=156040895>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS_XX1\tS_XX2
chr1\t100\trs1\tA\tG\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:35\t1/1:90:40
chr1\t200\trs2\tC\tT\t95\tPASS\t.\tGT:GQ:DP\t0|1:85:35\t0/0:75:30
chr1\t70000\trs3\tG\tA\t95\tPASS\t.\tGT:GQ:DP\t1|1:90:40\t0/1:80:35
chrX\t3000000\trsX\tT\tC\t95\tPASS\t.\tGT:GQ:DP\t0/1:85:35\t1/1:90:40
",
    )
    .unwrap();

    let male_vcf = tmp.path().join("xy.vcf");
    fs::write(
        &male_vcf,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##contig=<ID=chrX,length=156040895>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS_XY1\tS_XY2
chr1\t100\trs1\tA\tG\t95\tPASS\t.\tGT:GQ:DP\t0/0:70:30\t0|1:85:35
chr1\t200\trs2\tC\tT\t95\tPASS\t.\tGT:GQ:DP\t1/1:90:40\t0/0:75:30
chr1\t70000\trs3\tG\tA\t95\tPASS\t.\tGT:GQ:DP\t0/0:75:30\t0/1:80:35
chrX\t3000000\trsX\tT\tC\t95\tPASS\t.\tGT:GQ:DP\t1:90:40\t0:80:35
",
    )
    .unwrap();

    run_warptile(&["init", "--store", store_str, "--plaintext"]);
    run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--plaintext",
        "--input",
        female_vcf.to_str().unwrap(),
        "--bulk-load",
        "--karyotype",
        "xx",
    ]);
    run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--plaintext",
        "--input",
        male_vcf.to_str().unwrap(),
        "--bulk-load",
        "--subject-id",
        "3",
        "--karyotype",
        "xy",
    ]);

    let vcz_dir = tmp.path().join("parity.vcz");
    let report = run_warptile(&[
        "export",
        "--store",
        store_str,
        "--plaintext",
        "--format",
        "vcz",
        "--output",
        vcz_dir.to_str().unwrap(),
    ]);
    assert_eq!(report["variants"], 4);
    assert_eq!(report["samples"], 4);

    let ds = read_vcz_store(&vcz_dir).expect("read parity VCZ");
    assert_eq!(ds.sample_ids, vec!["S_XX1", "S_XX2", "S_XY1", "S_XY2"]);

    // Independently query carriers via CLI `query --mode carriers` for every exported site and
    // verify 100% parity on genotypes, phasing, and dosages.
    let sample_to_idx: std::collections::BTreeMap<u64, usize> =
        [(1, 0), (2, 1), (3, 2), (4, 3)].into_iter().collect();
    for var in &ds.variants {
        let contig_name = &ds.contig_ids[usize::try_from(var.contig_index).unwrap()];
        let pos_0based = (var.position_1based - 1).to_string();
        let q = run_warptile(&[
            "query",
            "--store",
            store_str,
            "--plaintext",
            "--mode",
            "carriers",
            "--contig",
            contig_name,
            "--pos",
            &pos_0based,
        ]);
        let mut exp_gt = vec![vec![0_i8, 0_i8]; 4];
        let mut exp_ph = vec![false; 4];
        let mut exp_ds = vec![0.0_f32; 4];
        for c in q["results"][0]["carriers"].as_array().unwrap() {
            let sid = c["subject"].as_u64().unwrap();
            let idx = sample_to_idx[&sid];
            let ploidy = u8::try_from(c["ploidy"].as_u64().unwrap()).unwrap();
            let star = u8::try_from(c["star_dosage"].as_u64().unwrap()).unwrap();
            let dosage = u8::try_from(c["dosage"].as_u64().unwrap()).unwrap();
            let hom = c["hom"].as_bool().unwrap();
            exp_ph[idx] = c["phased"].as_bool().unwrap();
            let (pair, ds_val) = if ploidy == 0 || star >= ploidy {
                (vec![-1_i8, -1_i8], f32::NAN)
            } else if ploidy == 1 {
                if dosage >= 1 {
                    (vec![1_i8, -2_i8], 1.0_f32)
                } else {
                    (vec![0_i8, -2_i8], 0.0_f32)
                }
            } else if hom || dosage >= 2 {
                (vec![1_i8, 1_i8], f32::from(dosage.max(2)))
            } else if dosage == 1 {
                (vec![0_i8, 1_i8], 1.0_f32)
            } else {
                (vec![0_i8, 0_i8], 0.0_f32)
            };
            exp_gt[idx] = pair;
            exp_ds[idx] = ds_val;
        }
        assert_eq!(
            var.genotypes, exp_gt,
            "GT mismatch at {contig_name}:{pos_0based}"
        );
        assert_eq!(
            var.phased, exp_ph,
            "phased mismatch at {contig_name}:{pos_0based}"
        );
        assert_eq!(
            var.dosages.as_deref(),
            Some(exp_ds.as_slice()),
            "DS mismatch at {contig_name}:{pos_0based}"
        );
    }
}
