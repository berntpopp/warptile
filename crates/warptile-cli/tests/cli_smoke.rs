//! End-to-end CLI smoke test exercising all 11 `warptile` subcommands against a `tempdir`.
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
use std::path::Path;
use std::process::Command;

use serde_json::Value;

pub(crate) fn run_warptile(args: &[&str]) -> Value {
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

/// The decompressed blocks of the files below `warptile_meta/alleles/`, which follow the directory of
/// each. `alleles.wmeta` lists these files and nothing else.
pub(crate) fn wmeta_text(store: &Path) -> String {
    let list = fs::read(store.join("warptile_meta/alleles.wmeta")).unwrap();
    assert!(list.starts_with(b"WMTA\x04\x00\x00\x00"));
    let mut files: Vec<_> = fs::read_dir(store.join("warptile_meta/alleles"))
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .collect();
    files.sort();
    assert_eq!(list.len(), 16 + 38 * files.len());
    let mut text = String::new();
    for file in files {
        let raw = fs::read(file).unwrap();
        assert!(raw.starts_with(b"WMTA\x03\x00\x00\x00"));
        let directory_len = u32::from_le_bytes(raw[8..12].try_into().unwrap()) as usize;
        let blocks = zstd::stream::decode_all(&raw[16 + directory_len..]).unwrap();
        text.push_str(&String::from_utf8_lossy(&blocks));
    }
    text
}

#[test]
fn cli_smoke_all_11_subcommands() {
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("store");
    let store_str = store.to_str().unwrap();

    // 1. init
    let init_out = run_warptile(&["init", "--store", store_str, "--epoch", "1"]);
    assert_eq!(init_out["status"], "initialized");
    assert_eq!(init_out["epoch"], 1);

    // Prepare VCF v1 (2 samples with variant, spanning deletion, and subthreshold witness).
    let vcf_v1 = tmp.path().join("cohort_v1.vcf");
    fs::write(
        &vcf_v1,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t100\tdel1\tATGC\tA\t90\tPASS\t.\tGT:GQ:DP:AD\t0/0:50:30:30,0\t0/1:60:30:15,15
chr1\t102\trs102\tT\tG\t95\tPASS\t.\tGT:GQ:DP:AD\t0/1:80:40:20,20\t0/0:55:40:37,3
",
    )
    .unwrap();

    // 2. ingest (VCF)
    let ingest_out = run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--input",
        vcf_v1.to_str().unwrap(),
        "--callset-id",
        "1",
        "--subject-id",
        "1",
        "--modality",
        "hifi-wgs",
        "--karyotype",
        "xy",
    ]);
    assert_eq!(ingest_out["status"], "ingested");
    assert_eq!(ingest_out["callsets"].as_array().unwrap().len(), 2);

    // Also test ingest --format rgfa and --format gaf.
    let rgfa_path = tmp.path().join("graph.rgfa");
    fs::write(
        &rgfa_path,
        "\
S\ts1\tACGTA\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\ts2\tGGGGG\tSN:Z:chr1\tSO:i:5\tSR:i:0
S\ts3\tTTTTT\tSN:Z:alt1\tSO:i:0\tSR:i:1
S\ts4\tCCCCC\tSN:Z:chr1\tSO:i:10\tSR:i:0
L\ts1\t+\ts2\t+\t0M
L\ts2\t+\ts4\t+\t0M
L\ts1\t+\ts3\t+\t0M
L\ts3\t+\ts4\t+\t0M
W\tHG002\t1\tchr1\t0\t15\t>s1>s3>s4
",
    )
    .unwrap();
    let rgfa_out = run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--input",
        rgfa_path.to_str().unwrap(),
        "--format",
        "rgfa",
        "--callset-id",
        "100",
        "--subject-id",
        "10",
        "--modality",
        "graph-giraffe",
    ]);
    assert_eq!(rgfa_out["format"], "rgfa");
    assert_eq!(rgfa_out["snarls"], 1);

    let gaf_path = tmp.path().join("walks.gaf");
    fs::write(
        &gaf_path,
        "ctg1\t15\t0\t15\t+\t>s1>s3>s4\t15\t0\t15\t15\t15\t60\tNV:Z:ACGTACGTACGT\n",
    )
    .unwrap();
    let gaf_out = run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--input",
        gaf_path.to_str().unwrap(),
        "--format",
        "gaf",
        "--rgfa",
        rgfa_path.to_str().unwrap(),
        "--callset-id",
        "101",
        "--subject-id",
        "11",
        "--modality",
        "de-novo-assembly",
    ]);
    assert_eq!(gaf_out["format"], "gaf");
    assert_eq!(gaf_out["nodes_unchanged"], 4);

    // 3. inspect
    let inspect_out = run_warptile(&["inspect", "--store", store_str]);
    assert_eq!(inspect_out["active_callsets"], 4);
    assert!(inspect_out["known_alleles"].as_u64().unwrap() >= 2);

    // 4. annotate
    let annotate_out = run_warptile(&[
        "annotate",
        "--store",
        store_str,
        "--contig",
        "chr1",
        "--pos",
        "101",
        "--consequence",
        "missense,loss-of-function",
    ]);
    assert_eq!(annotate_out["annotated_count"], 1);

    // 5. query (carriers, witnesses, consequence)
    let carriers_out = run_warptile(&[
        "query", "--store", store_str, "--mode", "carriers", "--contig", "chr1", "--pos", "101",
    ]);
    assert_eq!(carriers_out["results"][0]["carrier_count"], 1);

    let witnesses_out = run_warptile(&[
        "query",
        "--store",
        store_str,
        "--mode",
        "witnesses",
        "--contig",
        "chr1",
        "--pos",
        "101",
    ]);
    assert_eq!(witnesses_out["witness_count"], 1);

    let cons_out = run_warptile(&[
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
        "500",
        "--consequence",
        "missense",
    ]);
    assert_eq!(cons_out["count"], 1);

    // 6. an (before replace: S1=0/1 (+1), S2=0/0 called, which wins over the upstream het del)
    let an_out = run_warptile(&[
        "an", "--store", store_str, "--contig", "chr1", "--pos", "101",
    ]);
    assert_eq!(an_out["ac"], 1);
    assert_eq!(an_out["star_ac"], 0);
    assert_eq!(an_out["an_non_star"], 4);
    assert_eq!(an_out["an_total_with_star"], 4);

    // 7. replace (S1 callset 1 -> 3: upgrade 0/1 -> 1/1)
    let s1_v2 = tmp.path().join("s1_v2.vcf");
    fs::write(
        &s1_v2,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t100\tdel1\tATGC\tA\t90\tPASS\t.\tGT:GQ:DP:AD\t0/0:50:30:30,0
chr1\t102\trs102\tT\tG\t95\tPASS\t.\tGT:GQ:DP:AD\t1/1:85:40:0,40
",
    )
    .unwrap();
    let rep_out = run_warptile(&[
        "replace",
        "--store",
        store_str,
        "--old-callset-id",
        "1",
        "--new-callset-id",
        "3",
        "--input",
        s1_v2.to_str().unwrap(),
    ]);
    assert_eq!(rep_out["status"], "replaced");
    assert!(rep_out["differ_events"].as_u64().unwrap() > 0);

    let an_after_rep = run_warptile(&[
        "an", "--store", store_str, "--contig", "chr1", "--pos", "101",
    ]);
    assert_eq!(an_after_rep["ac"], 2);
    assert_eq!(an_after_rep["hom_alt_subjects"], 1);

    // 8. export (vcf single-callset, vcf cohort, bcf, arrow-json with consequence filter, pgen)
    let vcf_single_out = tmp.path().join("single.vcf");
    run_warptile(&[
        "export",
        "--store",
        store_str,
        "--format",
        "vcf",
        "--callset-id",
        "3",
        "--output",
        vcf_single_out.to_str().unwrap(),
    ]);
    let single_text = fs::read_to_string(&vcf_single_out).unwrap();
    assert!(single_text.contains("rs102"));
    assert!(single_text.contains("1/1"));

    let vcf_cohort_out = tmp.path().join("cohort.vcf");
    run_warptile(&[
        "export",
        "--store",
        store_str,
        "--format",
        "vcf",
        "--output",
        vcf_cohort_out.to_str().unwrap(),
    ]);
    let cohort_text = fs::read_to_string(&vcf_cohort_out).unwrap();
    assert!(cohort_text.contains("AN_NON_STAR=4"));
    assert!(cohort_text.contains("STAR_AC=0"));

    let bcf_out = tmp.path().join("cohort.bcf");
    run_warptile(&[
        "export",
        "--store",
        store_str,
        "--format",
        "bcf",
        "--output",
        bcf_out.to_str().unwrap(),
    ]);
    assert!(fs::metadata(&bcf_out).unwrap().len() > 0);

    let arrow_out = tmp.path().join("cohort.arrow.json");
    let arrow_resp = run_warptile(&[
        "export",
        "--store",
        store_str,
        "--format",
        "arrow-json",
        "--consequence",
        "missense",
        "--fields",
        "contig,pos_0based,ac,an_non_star,star_ac,consequence",
        "--output",
        arrow_out.to_str().unwrap(),
    ]);
    assert_eq!(arrow_resp["rows"], 1);
    let arrow_json: Value = serde_json::from_str(&fs::read_to_string(&arrow_out).unwrap()).unwrap();
    assert_eq!(arrow_json.as_array().unwrap().len(), 1);
    assert_eq!(arrow_json[0]["ac"], 2);

    let pgen_prefix = tmp.path().join("plink_out");
    let pgen_resp = run_warptile(&[
        "export",
        "--store",
        store_str,
        "--format",
        "pgen",
        "--output-prefix",
        pgen_prefix.to_str().unwrap(),
    ]);
    assert_eq!(pgen_resp["format"], "pgen");
    let pgen_bytes = fs::read(tmp.path().join("plink_out.pgen")).unwrap();
    let pgen_hdr = warptile_io::parse_pgen_header(&pgen_bytes).unwrap();
    assert_eq!(pgen_hdr.variant_ct, 2);

    // 9. delete (callset + GDPR shred-subject)
    let del_out = run_warptile(&[
        "delete",
        "--store",
        store_str,
        "--callset-id",
        "2",
        "--shred-subject",
        "2",
    ]);
    assert_eq!(del_out["status"], "deleted");
    assert_eq!(del_out["newly_shredded"], true);

    // 10. compact
    let cmp_out = run_warptile(&["compact", "--store", store_str, "--force"]);
    assert_eq!(cmp_out["status"], "compacted");
    assert_ne!(cmp_out["compacted_stripes"].as_array().unwrap().len(), 0);

    // 11. bench
    let bench_out = run_warptile(&["bench", "--stripes", "10", "--modalities", "4"]);
    assert_eq!(bench_out["stripe_evaluations"], 10);
    assert_eq!(bench_out["subject_slots_processed"], 655_360);
    assert!(bench_out["an_non_star"].as_u64().unwrap() > 0);

    // Verify exporting a GDPR-shredded callset fails visibly (non-zero exit).
    let shredded_out = tmp.path().join("shredded.vcf");
    let fail_export = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args([
            "export",
            "--store",
            store_str,
            "--format",
            "vcf",
            "--callset-id",
            "2",
            "--output",
            shredded_out.to_str().unwrap(),
        ])
        .output()
        .expect("spawn warptile");
    assert!(!fail_export.status.success());
    let stderr = String::from_utf8_lossy(&fail_export.stderr);
    assert!(stderr.contains("crypto-shredded"));
}

#[test]
fn cli_delete_without_target_fails_visibly() {
    let tmp = tempfile::tempdir().unwrap();
    let store_str = tmp.path().to_str().unwrap();
    let _ = run_warptile(&["init", "--store", store_str]);
    let fail = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args(["delete", "--store", store_str])
        .output()
        .expect("spawn warptile");
    assert!(!fail.status.success());
}

#[path = "cli_smoke/hardening.rs"]
mod hardening;

#[path = "cli_smoke/sidecar_and_summary.rs"]
mod sidecar_and_summary;
