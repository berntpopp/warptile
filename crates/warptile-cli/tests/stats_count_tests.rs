//! End-to-end integration tests for filtered `warptile stats`:
//! - `.wsum` fast path vs `.wtl` single-pass vs lazy capsule filtering (`--pass-only`, `--min-dp`, `--min-gq`)
//! - Exact `bcftools stats` / `bcftools +counts` parity (`SNV`, `INDEL`, `MNV`, `SV`, `Ts/Tv`, multiallelic, singletons/doubletons)
//! - Composable `--regions`, `--bed`, `--set-list`, `--consequence`, `--class`, `--min-af`/`--max-af`,
//!   `--min-ac`/`--max-ac`, `--min-an`, `--zygosity`, `--singleton`, `--doubleton`, `--private-to`,
//!   `--group-by`, `--by-contig`, `--by-sample`, `--by-consequence`, `--format tsv|json`
//! - GDPR erasure compliance (`warptile delete --shred-subject`)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use std::fs;
use std::process::Command;

use serde_json::Value;

fn warptile_bin() -> &'static str {
    env!("CARGO_BIN_EXE_warptile")
}

fn run_ok(args: &[&str]) -> String {
    let out = Command::new(warptile_bin()).args(args).output().unwrap();
    assert!(
        out.status.success(),
        "warptile {:?} failed:\nstdout: {}\nstderr: {}",
        args,
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn run_json(args: &[&str]) -> Value {
    let stdout = run_ok(args);
    serde_json::from_str(&stdout).expect("valid JSON output")
}

#[test]
fn filtered_stats_parity_fastpaths_breakdowns_and_gdpr_erasure() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("stats_store");
    let vcf_path = dir.path().join("cohort.vcf");
    let samples_tsv = dir.path().join("samples.tsv");
    let attrs_tsv = dir.path().join("attrs.tsv");
    let bed_path = dir.path().join("target.bed");
    let set_list_path = dir.path().join("genes.setlist");

    // 4 samples: S1(EUR,XX), S2(EUR,XY), S3(AFR,XX), S4(AFR,XY)
    // Variants:
    // 1) chr1:100 A->G (SNV, Ts, PASS): S1=0/1, S2=0/0, S3=0/0, S4=0/0 -> AC=1 (singleton, private to EUR)
    // 2) chr1:200 C->A (SNV, Tv, PASS): S1=0/1, S2=0/1, S3=0/0, S4=0/0 -> AC=2 (doubleton, private to EUR)
    // 3) chr1:200 C->T (SNV, Ts, PASS, multiallelic @ chr1:200): S1=0/0, S2=0/0, S3=1/1, S4=0/0 -> AC=2 (private to AFR)
    // 4) chr1:300 A->AT (INDEL ins, PASS): S1=0/1, S2=1/1, S3=0/1, S4=0/0 -> AC=4
    // 5) chr1:400 ATG->A (INDEL del, LowQual, low DP on S3): S1=0/1(DP=30,GQ=40), S2=0/0, S3=0/1(DP=4,GQ=15), S4=0/0 -> AC=2
    // 6) chr2:100 AC->GT (MNV, PASS): S1=0/0, S2=0/0, S3=0/1, S4=1/1 -> AC=3 (private to AFR)
    // 7) chr2:500 A-><DEL> (SV, PASS): S1=0/0, S2=0/0, S3=0/0, S4=0/1 -> AC=1 (singleton on S4, private to AFR)
    let vcf = "\
##fileformat=VCFv4.3
##contig=<ID=chr1,length=100000>
##contig=<ID=chr2,length=100000>
##FILTER=<ID=LowQual,Description=\"Low quality\">
##ALT=<ID=DEL,Description=\"Deletion\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4
chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:40\t0/0:30:40\t0/0:30:40\t0/0:30:40
chr1\t200\t.\tC\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:40\t0/1:30:40\t0/0:30:40\t0/0:30:40
chr1\t200\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:40\t0/0:30:40\t1/1:30:40\t0/0:30:40
chr1\t300\t.\tA\tAT\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:40\t1/1:30:40\t0/1:30:40\t0/0:30:40
chr1\t400\t.\tATG\tA\t20\tLowQual\t.\tGT:DP:GQ\t0/1:30:40\t0/0:30:40\t0/1:4:15\t0/0:30:40
chr2\t100\t.\tAC\tGT\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:40\t0/0:30:40\t0/1:30:40\t1/1:30:40
chr2\t500\t.\tA\t<DEL>\t50\tPASS\tEND=600\tGT:DP:GQ\t0/0:30:40\t0/0:30:40\t0/0:30:40\t0/1:30:40
";
    fs::write(&vcf_path, vcf).unwrap();
    fs::write(
        &samples_tsv,
        "sample\tsubject_id\tsex\nS1\t1\tF\nS2\t2\tM\nS3\t3\tF\nS4\t4\tM\n",
    )
    .unwrap();
    fs::write(
        &attrs_tsv,
        "sample\tancestry\nS1\tEUR\nS2\tEUR\nS3\tAFR\nS4\tAFR\n",
    )
    .unwrap();
    fs::write(&bed_path, "chr1\t90\t350\n").unwrap();
    fs::write(
        &set_list_path,
        "GENE1\tchr1\t100\tchr1:100:A:G,chr1:300:A:AT\nGENE2\tchr2\t100\tchr2:100:AC:GT\n",
    )
    .unwrap();

    let s_str = store.to_str().unwrap();
    run_ok(&[
        "init",
        "--store",
        s_str,
        "--coord-system",
        "GRCh38",
        "--plaintext",
    ]);
    run_ok(&[
        "ingest",
        "--store",
        s_str,
        "--input",
        vcf_path.to_str().unwrap(),
        "--samples",
        samples_tsv.to_str().unwrap(),
        "--plaintext",
    ]);
    run_ok(&[
        "samples",
        "--store",
        s_str,
        "--input",
        attrs_tsv.to_str().unwrap(),
        "--plaintext",
    ]);
    run_ok(&["compact", "--store", s_str, "--force", "--plaintext"]);

    // 1. Default cohort summary uses `.wsum` fast path with ZERO capsule reads!
    let full = run_json(&[
        "stats",
        "--store",
        s_str,
        "--by-contig",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(full["capsule_reads_used"], false);
    assert!(full["wsum_windows_used"].as_u64().unwrap() >= 1);
    assert_eq!(full["n_samples"], 4);
    assert_eq!(full["cohort"]["records"], 7);
    assert_eq!(full["cohort"]["snvs"], 3);
    assert_eq!(full["cohort"]["indels"], 2);
    assert_eq!(full["cohort"]["insertions"], 1);
    assert_eq!(full["cohort"]["deletions"], 1);
    assert_eq!(full["cohort"]["mnvs"], 1);
    assert_eq!(full["cohort"]["svs"], 1);
    assert_eq!(full["cohort"]["multiallelic_sites"], 1);
    assert_eq!(full["cohort"]["ts"], 2);
    assert_eq!(full["cohort"]["tv"], 1);
    assert!((full["cohort"]["ts_tv"].as_f64().unwrap() - 2.0).abs() < 1e-6);
    assert_eq!(full["cohort"]["singletons"], 2);
    assert_eq!(full["cohort"]["doubletons"], 3);
    assert_eq!(full["by_contig"].as_array().unwrap().len(), 2);

    // 2. Class, singleton, doubleton, region, BED, and --set-list/--genes filters.
    let snv_only = run_json(&[
        "stats",
        "--store",
        s_str,
        "--class",
        "snv",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(snv_only["cohort"]["records"], 3);
    assert_eq!(snv_only["cohort"]["snvs"], 3);

    let sing = run_json(&[
        "stats",
        "--store",
        s_str,
        "--singleton",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(sing["cohort"]["records"], 2);

    let doub = run_json(&[
        "stats",
        "--store",
        s_str,
        "--doubleton",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(doub["cohort"]["records"], 3);

    let bed_filtered = run_json(&[
        "stats",
        "--store",
        s_str,
        "--bed",
        bed_path.to_str().unwrap(),
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(bed_filtered["cohort"]["records"], 4);

    let reg_filtered = run_json(&[
        "stats",
        "--store",
        s_str,
        "--regions",
        "chr2:1-1000",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(reg_filtered["cohort"]["records"], 2);

    let gene_filtered = run_json(&[
        "stats",
        "--store",
        s_str,
        "--set-list",
        set_list_path.to_str().unwrap(),
        "--genes",
        "GENE1",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(gene_filtered["cohort"]["records"], 2);

    // 3. --group-by ancestry, --private-to EUR, --zygosity hom-alt, --by-sample (TSV & JSON).
    let grouped = run_json(&[
        "stats",
        "--store",
        s_str,
        "--group-by",
        "ancestry",
        "--private-to",
        "EUR",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(grouped["capsule_reads_used"], false);
    // EUR-private alleles: chr1:100 A->G (AC=1) and chr1:200 C->A (AC=2).
    assert_eq!(grouped["cohort"]["records"], 2);

    let hom_alt = run_json(&[
        "stats",
        "--store",
        s_str,
        "--zygosity",
        "hom-alt",
        "--format",
        "json",
        "--plaintext",
    ]);
    // Sites with >=1 hom-alt: chr1:200 C->T (S3), chr1:300 A->AT (S2), chr2:100 AC->GT (S4).
    assert_eq!(hom_alt["cohort"]["records"], 3);

    let by_sample = run_json(&[
        "stats",
        "--store",
        s_str,
        "--by-sample",
        "--format",
        "json",
        "--plaintext",
    ]);
    let samples = by_sample["by_sample"].as_array().unwrap();
    assert_eq!(samples.len(), 4);
    // S1 carries: chr1:100(het,Ts,sing), chr1:200 C->A(het,Tv,doub), chr1:300(het,indel), chr1:400(het,indel,doub) -> 4 het, 0 hom_alt, 3 hom_ref.
    let s1 = samples.iter().find(|s| s["sample"] == "S1").unwrap();
    assert_eq!(s1["n_het"], 4);
    assert_eq!(s1["n_hom_alt"], 0);
    assert_eq!(s1["n_hom_ref"], 3);
    assert_eq!(s1["n_ts"], 1);
    assert_eq!(s1["n_tv"], 1);
    assert_eq!(s1["n_singletons"], 1);

    // TSV output format smoke check.
    let tsv = run_ok(&[
        "stats",
        "--store",
        s_str,
        "--by-sample",
        "--by-contig",
        "--format",
        "tsv",
        "--plaintext",
    ]);
    assert!(tsv.contains("SECTION\tKEY\tSAMPLES"));
    assert!(tsv.contains("COHORT\tALL\t4\t7"));
    assert!(tsv.contains("SAMPLE\tN_SITES\tN_CALLED"));

    // 4. --pass-only & --min-dp lazily read capsules and drop LowQual / DP<10 calls!
    let pass_only = run_json(&[
        "stats",
        "--store",
        s_str,
        "--pass-only",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(pass_only["capsule_reads_used"], true);
    assert_eq!(pass_only["cohort"]["records"], 6);

    let min_dp = run_json(&[
        "stats",
        "--store",
        s_str,
        "--min-dp",
        "10",
        "--by-sample",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(min_dp["capsule_reads_used"], true);
    // S3 had DP=4 at chr1:400 -> rejected -> chr1:400 becomes AC=1 (singleton on S1)!
    let s3 = min_dp["by_sample"]
        .as_array()
        .unwrap()
        .iter()
        .find(|s| s["sample"] == "S3")
        .unwrap();
    assert_eq!(s3["n_missing"], 1);

    // 5. GDPR erasure removes subject S4 and its private chr2:500 <DEL> SV!
    run_ok(&[
        "delete",
        "--store",
        s_str,
        "--shred-subject",
        "4",
        "--plaintext",
    ]);
    let after_shred = run_json(&["stats", "--store", s_str, "--format", "json", "--plaintext"]);
    assert_eq!(after_shred["n_samples"], 3);
    assert_eq!(after_shred["cohort"]["svs"], 0);
    assert_eq!(after_shred["cohort"]["records"], 6);
}

#[test]
fn stats_ploidy_star_wsum_wtl_parity_gq_dp_homref_and_modality_precedence() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("stats_hardening_store");
    let genome_vcf = dir.path().join("wgs.vcf");
    let exome_vcf = dir.path().join("wes.vcf");
    let samples_tsv = dir.path().join("samples.tsv");

    // 2 samples: F1 (XX female, subject 1) and M1 (XY male, subject 2).
    // - chr1:100 deletion ATG -> A in F1 (0/1), chr1:101 C->T in F1 (`1/*` ALT/* carrier!) and M1 (0/0)
    // - chr1:200 A->G: F1 is 0/1 (DP=30, GQ=20), M1 is 0/0 (DP=5, GQ=15) -> tests --min-gq 20 vs 21 AND --min-dp 10 on hom-ref!
    // - chrX:5000000 (non-PAR) C->T: F1 is 0/1 (diploid), M1 is 1 (haploid hemizygous ALT -> AN=3, AC=2, M1 n_het==0!)
    // - chrY:5000000 (non-PAR) G->A: F1 is absent (XX), M1 is 1 (haploid -> AN=1, AC=1, F1 call_rate == 1.0!)
    let wgs = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000000>
##contig=<ID=chrX,length=156040895>
##contig=<ID=chrY,length=57227415>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF1\tM1
chr1\t100\t.\tATG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:40\t0/0:30:40
chr1\t101\t.\tT\tC,*\t50\tPASS\t.\tGT:DP:GQ\t1/2:30:40\t0/0:30:40
chr1\t200\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:20\t0/0:5:15
chrX\t5000000\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:40\t1:30:40
chrY\t5000000\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t.:0:0\t1:30:40
";
    // Lower-precedence WES callset marks chr1:200 LowQual for F1 (higher-precedence WGS PASS must win!).
    let wes = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000000>
##FILTER=<ID=LowQual,Description=\"Low quality\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF1
chr1\t200\t.\tA\tG\t10\tLowQual\t.\tGT:DP:GQ\t0/1:4:10
";
    fs::write(&genome_vcf, wgs).unwrap();
    fs::write(&exome_vcf, wes).unwrap();
    fs::write(
        &samples_tsv,
        "sample\tsubject_id\tsex\nF1\t1\tF\nM1\t2\tM\n",
    )
    .unwrap();

    let s_str = store.to_str().unwrap();
    run_ok(&[
        "init",
        "--store",
        s_str,
        "--coord-system",
        "GRCh38",
        "--plaintext",
    ]);
    run_ok(&[
        "ingest",
        "--store",
        s_str,
        "--input",
        genome_vcf.to_str().unwrap(),
        "--samples",
        samples_tsv.to_str().unwrap(),
        "--modality",
        "srs-wgs",
        "--plaintext",
    ]);
    run_ok(&["compact", "--store", s_str, "--force", "--plaintext"]);

    // 1. Exact .wsum vs .wtl (--by-sample forces .wtl) parity on chrX, chrY, and 1/* (H1, H2, H4)!
    let via_wsum = run_json(&[
        "stats",
        "--store",
        s_str,
        "--by-contig",
        "--format",
        "json",
        "--plaintext",
    ]);
    let via_wtl = run_json(&[
        "stats",
        "--store",
        s_str,
        "--by-contig",
        "--by-sample",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert!(via_wsum["wsum_windows_used"].as_u64().unwrap() >= 1);
    assert!(via_wtl["wtl_windows_scanned"].as_u64().unwrap() >= 1);
    assert_eq!(
        via_wsum["cohort"]["total_ac"],
        via_wtl["cohort"]["total_ac"]
    );
    assert_eq!(
        via_wsum["cohort"]["total_an"],
        via_wtl["cohort"]["total_an"]
    );
    // Per-contig check: chr1:101 (`1/*`) preserves AC=1 & AN=3 (not erased!), chrX AN=3 AC=2, chrY AN=1 AC=1!
    for contig in ["chr1", "chrX", "chrY"] {
        let a = via_wsum["by_contig"]
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["contig"] == contig)
            .unwrap();
        let b = via_wtl["by_contig"]
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["contig"] == contig)
            .unwrap();
        assert_eq!(
            a["summary"]["total_ac"], b["summary"]["total_ac"],
            "AC mismatch on {contig}"
        );
        assert_eq!(
            a["summary"]["total_an"], b["summary"]["total_an"],
            "AN mismatch on {contig}"
        );
    }
    // H1 + H4: Female F1 has call_rate == 1.0 (chrY absent excluded!); Male M1 has n_het == 0 (haploid ALT != het!).
    let f1 = via_wtl["by_sample"]
        .as_array()
        .unwrap()
        .iter()
        .find(|s| s["sample"] == "F1")
        .unwrap();
    let m1 = via_wtl["by_sample"]
        .as_array()
        .unwrap()
        .iter()
        .find(|s| s["sample"] == "M1")
        .unwrap();
    assert!(
        (f1["call_rate"].as_f64().unwrap() - 1.0).abs() < 1e-9,
        "F1={f1}"
    );
    assert_eq!(f1["n_missing"], 0);
    assert_eq!(
        m1["n_het"], 0,
        "haploid male ALT must not increment n_het: {m1}"
    );

    // 2. H5: --min-gq 20 vs 21 consistent on BOTH ALT records and hom-ref calls, and --min-dp masks low-DP hom-ref!
    let gq20 = run_json(&[
        "stats",
        "--store",
        s_str,
        "--regions",
        "chr1:200",
        "--min-gq",
        "20",
        "--format",
        "json",
        "--plaintext",
    ]);
    let gq21 = run_json(&[
        "stats",
        "--store",
        s_str,
        "--regions",
        "chr1:200",
        "--min-gq",
        "21",
        "--format",
        "json",
        "--plaintext",
    ]);
    // At chr1:200, F1 is 0/1 GQ=20 and M1 is 0/0 GQ=15:
    // - --min-gq 20: F1 passes (AC=1, AN=2), M1 hom-ref GQ=15 masked!
    // - --min-gq 21: BOTH F1 (GQ=20<21) and M1 (GQ=15<21) masked -> 0 records!
    assert_eq!(gq20["cohort"]["records"], 1);
    assert_eq!(gq20["cohort"]["total_ac"], 1);
    assert_eq!(gq20["cohort"]["total_an"], 2);
    assert_eq!(gq21["cohort"]["records"], 0);

    let dp10 = run_json(&[
        "stats",
        "--store",
        s_str,
        "--regions",
        "chr1:200",
        "--min-dp",
        "10",
        "--format",
        "json",
        "--plaintext",
    ]);
    // At chr1:200, M1 is hom-ref DP=5 (<10) -> masked out of AN (AN drops from 4 to 2)!
    assert_eq!(dp10["cohort"]["total_ac"], 1);
    assert_eq!(dp10["cohort"]["total_an"], 2);

    // 3. H6: Add lower-precedence failing WES callset for F1 -> passing WGS call at chr1:200 MUST survive --pass-only!
    let wes_samples = dir.path().join("wes_samples.tsv");
    fs::write(&wes_samples, "sample\tsubject_id\tsex\nF1\t1\tF\n").unwrap();
    run_ok(&[
        "ingest",
        "--store",
        s_str,
        "--input",
        exome_vcf.to_str().unwrap(),
        "--samples",
        wes_samples.to_str().unwrap(),
        "--modality",
        "srs-wes",
        "--plaintext",
    ]);
    let pass_only = run_json(&[
        "stats",
        "--store",
        s_str,
        "--regions",
        "chr1:200",
        "--pass-only",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(pass_only["cohort"]["records"], 1);
    assert_eq!(pass_only["cohort"]["total_ac"], 1);
}

#[path = "stats_count_tests/r2_audit.rs"]
mod r2_audit;
