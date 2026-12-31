//! End-to-end CLI integration tests for GDPR scrub, range reads, and bulk ingest:
//! - VCF Zarr v2 (`warptile export --format vcz`, with and without `--bitround`) + `read_vcz_store`
//! - In-place `.wtl` GDPR shred (`warptile delete --shred-subject`) with direct orphan pruning
//! - Range-fetch telemetry (`range_requests`, `range_bytes_fetched`) in `warptile an` & `query`
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

#[path = "common/samples.rs"]
mod samples;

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

    let samples_text = samples::samples_text(&store);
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
        if contig_name == "chrX" {
            // The last two samples are male and have one copy outside the PAR.
            exp_gt[2] = vec![0, -2];
            exp_gt[3] = vec![0, -2];
        }
        // The three calls written with `|` above.
        let phased_sample = match (contig_name.as_str(), var.position_1based) {
            ("chr1", 100) => Some(3),
            ("chr1", 200 | 70_000) => Some(0),
            _ => None,
        };
        let exp_ph: Vec<bool> = (0..4).map(|i| Some(i) == phased_sample).collect();
        let mut exp_ds = vec![0.0_f32; 4];
        for c in q["results"][0]["carriers"].as_array().unwrap() {
            let sid = c["subject"].as_u64().unwrap();
            let idx = sample_to_idx[&sid];
            let ploidy = u8::try_from(c["ploidy"].as_u64().unwrap()).unwrap();
            let star = u8::try_from(c["star_dosage"].as_u64().unwrap()).unwrap();
            let dosage = u8::try_from(c["dosage"].as_u64().unwrap()).unwrap();
            let hom = c["hom"].as_bool().unwrap();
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
