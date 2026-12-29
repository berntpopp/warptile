use super::*;

fn build_standard_clinical_vcfs() -> Vec<(&'static str, String)> {
    let mk = |sample: &str, body: &str| {
        format!(
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=40>
##FILTER=<ID=LowQual,Description=\"Low quality\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##INFO=<ID=MQ,Number=1,Type=Float,Description=\"MQ\">
##INFO=<ID=CALLER,Number=1,Type=String,Description=\"Caller\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}
{body}"
        )
    };
    vec![
        (
            "c1.vcf",
            mk(
                "C1",
                "chr1\t2\t.\tGCA\tG\t90\tPASS\tDP=35;MQ=60.0;CALLER=dv\tGT:DP:GQ\t0/1:35:90
chr1\t16\t.\tG\tT\t42\tLowQual\tDP=14;MQ=41.5;CALLER=dv\tGT:DP:GQ\t0/1:14:42
chr1\t38\t.\tG\tC\t80\tPASS\tDP=30;MQ=59.0;CALLER=dv\tGT:DP:GQ\t0/0:30:80\n",
            ),
        ),
        (
            "c2.vcf",
            mk(
                "C2",
                "chr1\t6\t.\tACA\tA\t95\tPASS\tDP=40;MQ=60.0;CALLER=gatk\tGT:DP:GQ\t1/1:40:95
chr1\t16\t.\tG\tT\t88\tPASS\tDP=33;MQ=58.5;CALLER=gatk\tGT:DP:GQ\t0/0:33:88
chr1\t34\t.\tA\tAA\t75\tLowQual\tDP=18;MQ=45.0;CALLER=gatk\tGT:DP:GQ\t0/1:18:75\n",
            ),
        ),
        (
            "c3.vcf",
            mk(
                "C3",
                "chr1\t16\t.\tG\tT\t99\tPASS\tDP=42;MQ=60.0;CALLER=strelka\tGT:DP:GQ\t1/1:42:99
chr1\t25\t.\tT\tTA\t85\tPASS\tDP=31;MQ=59.5;CALLER=strelka\tGT:DP:GQ\t0/1:31:85
chr1\t38\t.\tG\tC\t35\tLowQual\tDP=12;MQ=38.0;CALLER=strelka\tGT:DP:GQ\t0/1:12:35\n",
            ),
        ),
        (
            "c4.vcf",
            mk(
                "C4",
                "chr1\t2\t.\tGCA\tG\t70\tPASS\tDP=28;MQ=57.0;CALLER=dv\tGT:DP:GQ\t0/0:28:70
chr1\t16\t.\tG\tT\t91\tPASS\tDP=36;MQ=60.0;CALLER=dv\tGT:DP:GQ\t0/1:36:91
chr1\t34\t.\tA\tAA\t82\tPASS\tDP=29;MQ=58.0;CALLER=dv\tGT:DP:GQ\t0/0:29:82
chr1\t38\t.\tG\tC\t92\tPASS\tDP=37;MQ=60.0;CALLER=dv\tGT:DP:GQ\t0/1:37:92\n",
            ),
        ),
    ]
}

/// Issue #59: Standard (non-gVCF) single-sample VCFs with per-sample `FILTER` (`PASS` vs
/// `LowQual`), custom `INFO` tags, explicit `0/0` calls, and unnormalized indels ingested via
/// `--input-list` (without `--bulk-load`) + `--reference` match 1-by-1 `clinical-dual` ingest
/// identically on `an`, cohort VCF, single-callset VCF (preserving `FILTER`/`INFO`/`0/0`), and
/// `callsets --json`.
#[test]
fn input_list_standard_vcf_lossless_clinical_parity() {
    let ref_dir = tempfile::tempdir().unwrap();
    let ref_fa = ref_dir.path().join("ref.fa");
    fs::write(&ref_fa, ">chr1\nGGCACACATTTTTTTGCACGTACGTAAAAAAAAAACCGTT\n").unwrap();
    fs::write(ref_dir.path().join("ref.fa.fai"), "chr1\t40\t6\t40\t41\n").unwrap();
    let ref_path = ref_fa.to_str().unwrap();

    let files = build_standard_clinical_vcfs();
    let extra = ["--profile", "clinical-dual", "--reference", ref_path];
    let (seq_store, list_store, seq_reports, list_report) = ingest_seq_and_list(&files, &extra);
    assert_eq!(list_report["bulk_load"], Value::Bool(false));
    let seq_aligned: u64 = seq_reports
        .iter()
        .map(|r| r["left_aligned_records"].as_u64().unwrap())
        .sum();
    assert!(seq_aligned >= 3, "expected >=3 aligned indels");
    assert_eq!(list_report["left_aligned_records"], seq_aligned);

    let loci = [("chr1", 1), ("chr1", 15), ("chr1", 24), ("chr1", 37)];
    assert_an_and_cohort_vcf_parity(&seq_store, &list_store, &loci, "std_vcf_clinical");
    assert_eq!(
        normalized_callsets(&list_store),
        normalized_callsets(&seq_store),
        "std_vcf_clinical: callsets catalog mismatch"
    );

    let checks = [
        ("1", "LowQual", "CALLER=dv", "0/0:80:30"),
        ("2", "LowQual", "CALLER=gatk", "0/0:88:33"),
        ("3", "LowQual", "CALLER=strelka", "PASS"),
        ("4", "PASS", "CALLER=dv", "0/0:70:28"),
    ];
    for (cid, flt, info, gt) in checks {
        let seq_out = seq_store.path(&format!("cs_{cid}_seq.vcf"));
        let list_out = list_store.path(&format!("cs_{cid}_list.vcf"));
        seq_store.run(
            "export",
            &["--format", "vcf", "--callset-id", cid, "--output", &seq_out],
        );
        list_store.run(
            "export",
            &[
                "--format",
                "vcf",
                "--callset-id",
                cid,
                "--output",
                &list_out,
            ],
        );
        let list_text = fs::read_to_string(&list_out).unwrap();
        assert_eq!(
            list_text,
            fs::read_to_string(&seq_out).unwrap(),
            "callset {cid}"
        );
        assert!(
            list_text.contains(flt) && list_text.contains(info) && list_text.contains(gt),
            "{list_text}"
        );
    }
}

/// Issue #58: All-`./.` Strelka2-style VCF carrying `INFO/SOMATIC` must succeed under the default
/// `--partition germline` WITHOUT `--partition somatic` and WITHOUT `--allow-empty-genotypes`.
#[test]
fn info_somatic_uncalled_vcf_succeeds_under_default_germline_partition() {
    for extra in [&[][..], &["--bulk-load"][..]] {
        let store = Store::init(&["--plaintext"]);
        let path = store.write("strelka_info_somatic.vcf", SOMATIC_VCF);
        let mut args = vec!["--input", path.as_str()];
        args.extend_from_slice(extra);
        let report = store.run("ingest", &args);
        assert_eq!(report["status"], "ingested", "{extra:?}: {report}");
        assert_ne!(
            report.get("all_genotypes_missing"),
            Some(&Value::Bool(true))
        );
    }

    let list_store = Store::init(&["--plaintext"]);
    let path = list_store.write("strelka_info_somatic.vcf", SOMATIC_VCF);
    let list_file = list_store.write("somatic.list", &format!("{path}\n"));
    let report = list_store.run("ingest", &["--input-list", &list_file]);
    assert_eq!(report["status"], "ingested", "{report}");
    assert_ne!(
        report.get("all_genotypes_missing"),
        Some(&Value::Bool(true))
    );
}
