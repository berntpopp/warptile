//! End-to-end regression tests for Wave 4 (`v0.6.2`) Issue #87.3:
//! - GATK `PostprocessGermlineCNVCalls` single-digit autosomal `GT` (`0`, `1`, `2`) normalization
//!   to diploid (no false `PloidyException::Haploid`), while preserving true non-PAR `chrX` haploid calls.
//! - Missing `GT=./.` rescue from explicit non-missing `FORMAT/CN` (`<DUP>`/`<CNV>` `CN==3 -> 0/1`,
//!   `CN>=4 -> 1/1`; `<DEL>` `CN==1 -> 0/1`, `CN==0 -> 1/1`; `CN=.` stays missing).
//! - Per-sample SV `FORMAT` metrics (`CN`, `QS`, `NP`, `PE`/`PR`, `SR`) persisted with 0 bytes
//!   overhead on SNV-only stores and exposed in `--where` across `query`, `export`, and `gene-test`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::Path;
use std::process::Command;

use serde_json::Value;

type Row = BTreeMap<String, String>;

struct Store(tempfile::TempDir);

impl Store {
    fn new(profile: &str) -> Self {
        let s = Self(tempfile::tempdir().unwrap());
        s.run("init", &["--plaintext", "--profile", profile]);
        s
    }

    fn path(&self, name: &str) -> String {
        self.0.path().join(name).display().to_string()
    }

    fn store_dir(&self) -> std::path::PathBuf {
        self.0.path().join("store")
    }

    fn write(&self, name: &str, text: &str) -> String {
        let p = self.0.path().join(name);
        std::fs::write(&p, text).unwrap();
        p.display().to_string()
    }

    fn run(&self, command: &str, args: &[&str]) -> (Value, String) {
        let out = Command::new(env!("CARGO_BIN_EXE_warptile"))
            .arg(command)
            .arg("--store")
            .arg(self.path("store"))
            .args(args)
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        let val = serde_json::from_slice(&out.stdout).unwrap_or(Value::Null);
        assert!(
            out.status.success(),
            "{command} {args:?} failed:\nstdout: {}\nstderr: {stderr}",
            String::from_utf8_lossy(&out.stdout)
        );
        (val, stderr)
    }
}

fn read_tsv(path: &str) -> Vec<Row> {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let header: Vec<&str> = lines
        .next()
        .unwrap()
        .trim_start_matches('#')
        .split('\t')
        .collect();
    lines
        .filter(|l| !l.trim().is_empty())
        .map(|line| {
            header
                .iter()
                .map(|&h| h.to_owned())
                .zip(line.split('\t').map(str::to_owned))
                .collect()
        })
        .collect()
}

fn gcnv_vcf() -> &'static str {
    concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr2,length=242193529>\n",
        "##contig=<ID=chr4,length=190214555>\n",
        "##contig=<ID=chrX,length=156040895>\n",
        "##ALT=<ID=DEL,Description=\"Deletion\">\n",
        "##ALT=<ID=DUP,Description=\"Duplication\">\n",
        "##ALT=<ID=CNV,Description=\"Copy number variable region\">\n",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n",
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
        "##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"Copy number\">\n",
        "##FORMAT=<ID=NP,Number=1,Type=Integer,Description=\"Number of points\">\n",
        "##FORMAT=<ID=QS,Number=1,Type=Integer,Description=\"Quality score\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\n",
        // 1. GENEA exon duplication: S1 has ./. + CN=4 (rescued -> 1/1), S2 has ./. + CN=3 (rescued -> 0/1),
        //    S3 has single-digit autosomal 0 (-> 0/0), S4 has ./. + CN=. (stays missing).
        //    Expected: AC=3 (2+1), AN=6 (3 diploid samples, S4 missing), carriers=2, homs=1.
        "chr2\t50000000\tGENEA_DUP\tN\t<DUP>\t.\tPASS\tEND=50017000;SVTYPE=DUP\tGT:CN:NP:QS\t./.:4:5:500\t./.:3:5:320\t0:2:5:600\t./.:.:.:.\n",
        // 2. GENEH multi-exon DEL: single-digit autosomal GT 0, 1 (->0/1), 2 (->1/1), and ./.+CN=1 (->0/1).
        //    Expected: AC=4 (0+1+2+1), AN=8 (all 4 diploid, no false haploid AN=4!).
        "chr4\t60007000\tGENEH_DEL\tN\t<DEL>\t.\tPASS\tEND=60022000;SVTYPE=DEL\tGT:CN:NP:QS\t0:2:5:500\t1:1:5:450\t2:0:5:480\t./.:1:5:410\n",
        // 3. Single-exon GC-dropout false positive: NP=1, QS=40; S1 has ./.+CN=0 (->1/1), rest 0 (->0/0).
        //    Expected: AC=2, AN=8, filtered out by `np >= 3 and qs >= 200`.
        "chr4\t60050000\tFP_EXON1\tN\t<DEL>\t.\tPASS\tEND=60050250;SVTYPE=DEL\tGT:CN:NP:QS\t./.:0:1:40\t0:2:1:40\t0:2:1:40\t0:2:1:40\n",
        // 4. Non-PAR chrX true haploid calls (0 and 1): must stay haploid (AN=4, NOT 8!).
        "chrX\t50000000\tCHRX_DEL\tN\t<DEL>\t.\tPASS\tEND=50010000;SVTYPE=DEL\tGT:CN:NP:QS\t1:0:4:350\t0:1:4:400\t0:1:4:400\t0:1:4:400\n",
    )
}

fn run_gcnv_suite(profile: &str, bulk_load: bool) {
    let store = Store::new(profile);
    let vcf_path = store.write("gcnv.vcf", gcnv_vcf());
    let mut ingest_args = vec!["--input", vcf_path.as_str(), "--modality", "srs-wes"];
    if bulk_load {
        ingest_args.push("--bulk-load");
    }
    store.run("ingest", &ingest_args);
    assert!(
        store
            .store_dir()
            .join("warptile_meta")
            .join("sv_format.wsv")
            .exists(),
        "sv_format.wsv should be persisted for SV VCF"
    );

    // 1. Unfiltered query: verify GT normalization, diploid AN, rescued CN=4 hom, missing CN=., chrX haploid.
    let all_tsv = store.path("all.tsv");
    store.run("query", &["--mode", "summary", "--out", &all_tsv]);
    let rows = read_tsv(&all_tsv);
    let by_pos: BTreeMap<(&str, &str), &Row> = rows
        .iter()
        .map(|r| ((r["CHROM"].as_str(), r["POS"].as_str()), r))
        .collect();
    assert_eq!(rows.len(), 4, "all 4 CNV sites should be present: {rows:?}");

    let genea = by_pos[&("chr2", "50000000")];
    assert_eq!(genea["AC"], "3", "GENEA rescued CN=4 (2) + CN=3 (1)");
    assert_eq!(
        genea["AN"], "6",
        "GENEA: 3 diploid samples (S4 ./. with CN=. stays missing)"
    );

    let geneh = by_pos[&("chr4", "60007000")];
    assert_eq!(geneh["AC"], "4", "GENEH: 0 + 1 + 2 + 1 = 4");
    assert_eq!(
        geneh["AN"], "8",
        "GENEH: single-digit autosomal GTs normalized to diploid (AN=8, not 4)"
    );

    let fp = by_pos[&("chr4", "60050000")];
    assert_eq!(fp["AC"], "2", "FP_EXON1: ./. + CN=0 rescued to 1/1");
    assert_eq!(fp["AN"], "8", "FP_EXON1: all 4 autosomal samples diploid");

    let chrx = by_pos[&("chrX", "50000000")];
    assert_eq!(chrx["AC"], "1");
    assert_eq!(
        chrx["AN"], "4",
        "non-PAR chrX single-digit GTs must stay haploid (AN=4)"
    );

    // 2. `--where 'np >= 3 and qs >= 200'` separates multi-exon CNVs from NP=1, QS=40 FP.
    let hq_tsv = store.path("hq.tsv");
    store.run(
        "query",
        &[
            "--mode",
            "summary",
            "--out",
            &hq_tsv,
            "--where",
            "np >= 3 and qs >= 200",
        ],
    );
    let hq_rows = read_tsv(&hq_tsv);
    let hq_pos: Vec<&str> = hq_rows.iter().map(|r| r["POS"].as_str()).collect();
    assert!(hq_pos.contains(&"50000000"), "GENEA NP=5 QS=500 kept");
    assert!(hq_pos.contains(&"60007000"), "GENEH NP=5 QS=450 kept");
    assert!(hq_pos.contains(&"50000000"), "chrX NP=4 QS=350 kept");
    assert!(
        !hq_pos.contains(&"60050000"),
        "single-exon FP (NP=1, QS=40) must be filtered out: {hq_pos:?}"
    );

    // 3. `--where 'cn >= 4'` selects ONLY the rescued GENEA homozygous duplication.
    let cn4_tsv = store.path("cn4.tsv");
    store.run(
        "query",
        &["--mode", "summary", "--out", &cn4_tsv, "--where", "cn >= 4"],
    );
    let cn4_rows = read_tsv(&cn4_tsv);
    assert_eq!(cn4_rows.len(), 1, "only GENEA has CN>=4: {cn4_rows:?}");
    assert_eq!(cn4_rows[0]["POS"], "50000000");

    // 4. `warptile export --where 'np >= 3 and qs >= 200'` respects SV FORMAT filter.
    let exp_vcf = store.path("filtered.vcf");
    store.run(
        "export",
        &[
            "--format",
            "vcf",
            "--output",
            &exp_vcf,
            "--where",
            "np >= 3 and qs >= 200",
        ],
    );
    let exp_text = std::fs::read_to_string(&exp_vcf).unwrap();
    assert!(exp_text.contains("50000000"), "export keeps GENEA");
    assert!(exp_text.contains("60007000"), "export keeps GENEH");
    assert!(!exp_text.contains("60050000"), "export drops NP=1 FP");
}

#[test]
fn gcnv_gt_normalization_and_sv_format_filters_locus_bcf() {
    run_gcnv_suite("locus-bcf", true);
}

#[test]
fn gcnv_gt_normalization_and_sv_format_filters_clinical_dual() {
    run_gcnv_suite("clinical-dual", false);
}

#[test]
fn manta_pr_sr_and_pe_sr_filters_and_gene_test_integration() {
    let store = Store::new("locus-bcf");
    let vcf = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr4,length=190214555>\n",
        "##ALT=<ID=DEL,Description=\"Deletion\">\n",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n",
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
        "##FORMAT=<ID=PR,Number=R,Type=Integer,Description=\"Spanning paired-read support\">\n",
        "##FORMAT=<ID=SR,Number=R,Type=Integer,Description=\"Split-read support\">\n",
        "##FORMAT=<ID=PE,Number=1,Type=Integer,Description=\"Paired-end support\">\n",
        "##FORMAT=<ID=NP,Number=1,Type=Integer,Description=\"Number of points\">\n",
        "##FORMAT=<ID=QS,Number=1,Type=Integer,Description=\"Quality score\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\tS5\tS6\n",
        // High-support Manta PR:SR call (alt PR=8, alt SR=5) in GENEH
        "chr4\t60007000\tMANTA_HQ\tN\t<DEL>\t.\tPASS\tEND=60015000;SVTYPE=DEL\tGT:PR:SR:NP:QS\t0/1:10,8:12,5:5:450\t0/1:12,7:10,4:5:420\t0/0:20,0:18,0:5:500\t0/0:20,0:18,0:5:500\t0/0:20,0:18,0:5:500\t0/0:20,0:18,0:5:500\n",
        // Low-support artifact (alt PR=1, alt SR=0, NP=1, QS=40) in ARTGENE
        "chr4\t60050000\tMANTA_FP\tN\t<DEL>\t.\tPASS\tEND=60050300;SVTYPE=DEL\tGT:PE:SR:NP:QS\t0/0:0:0:1:40\t0/0:0:0:1:40\t0/1:1:0:1:40\t0/1:1:0:1:40\t0/0:0:0:1:40\t0/0:0:0:1:40\n",
    );
    let vcf_path = store.write("manta.vcf", vcf);
    store.run(
        "ingest",
        &["--input", &vcf_path, "--modality", "srs-wes", "--bulk-load"],
    );

    // Verify `pe >= 5 and sr >= 3` selects only MANTA_HQ (PR alt=8 -> pe=8, SR alt=5 -> sr=5).
    let pe_sr_tsv = store.path("pe_sr.tsv");
    store.run(
        "query",
        &[
            "--mode",
            "summary",
            "--out",
            &pe_sr_tsv,
            "--where",
            "pe >= 5 and sr >= 3",
        ],
    );
    let pe_rows = read_tsv(&pe_sr_tsv);
    assert_eq!(
        pe_rows.len(),
        1,
        "only MANTA_HQ passes pe>=5 and sr>=3: {pe_rows:?}"
    );
    assert_eq!(pe_rows[0]["POS"], "60007000");

    // Annotate GENEH and ARTGENE via VEP CSQ VCF, then run `gene-test --where 'np >= 3 and qs >= 200'`.
    let ann_vcf = store.write(
        "ann.vcf",
        concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr4,length=190214555>\n",
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n",
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n",
            "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            "chr4\t60007000\t.\tN\t<DEL>\t.\tPASS\tEND=60015000;SVTYPE=DEL;CSQ=<DEL>|transcript_ablation|HIGH|GENEH|ENSG00000000008\n",
            "chr4\t60050000\t.\tN\t<DEL>\t.\tPASS\tEND=60050300;SVTYPE=DEL;CSQ=<DEL>|transcript_ablation|HIGH|ARTGENE|ENSG00000999999\n",
        ),
    );
    store.run("annotate", &["--input", &ann_vcf]);
    let pheno = store.write(
        "pheno.tsv",
        "sample\tstatus\nS1\t1\nS2\t1\nS3\t0\nS4\t0\nS5\t0\nS6\t0\n",
    );
    let gt_out = store.path("gene_test.tsv");
    store.run(
        "gene-test",
        &[
            "--phenotypes",
            &pheno,
            "--case-control",
            "--annotation",
            "default",
            "--max-af",
            "0.5",
            "--where",
            "np >= 3 and qs >= 200",
            "--out",
            &gt_out,
        ],
    );
    let gt_text = std::fs::read_to_string(&gt_out).unwrap();
    assert!(
        gt_text.contains("GENEH"),
        "GENEH multi-exon CNV kept in gene-test:\n{gt_text}"
    );
    assert!(
        !gt_text.contains("ARTGENE"),
        "ARTGENE NP=1 QS=40 FP must be excluded from gene-test:\n{gt_text}"
    );
}

#[test]
fn snv_only_ingest_writes_zero_sv_format_sidecar_bytes() {
    let store = Store::new("locus-bcf");
    let vcf = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1,length=248956422>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n",
        "chr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:99:30\t0/0:99:30\n",
    );
    let vcf_path = store.write("snv.vcf", vcf);
    store.run(
        "ingest",
        &["--input", &vcf_path, "--modality", "srs-wes", "--bulk-load"],
    );

    let sidecar = store
        .store_dir()
        .join("warptile_meta")
        .join("sv_format.wsv");
    assert!(
        !Path::new(&sidecar).exists(),
        "SNV-only store must write 0 bytes of sv_format.wsv"
    );

    // Querying `--where 'np >= 3'` on an SNV-only store succeeds and selects 0 SNVs (missing -> UNKNOWN).
    let out_tsv = store.path("snv_np.tsv");
    store.run(
        "query",
        &["--mode", "summary", "--out", &out_tsv, "--where", "np >= 3"],
    );
    assert_eq!(read_tsv(&out_tsv).len(), 0);
}
