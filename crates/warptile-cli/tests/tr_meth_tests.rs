//! Integration tests for #33 long-read clinical tier:
//! * `warptile tr` (`TRGT` & `ExpansionHunter` tandem-repeat ingest, stats, cohort outlier queries)
//! * `warptile meth` (haplotype-resolved `bedMethyl` `5mC`/`5hmC` ingest, ASM & epi-outlier queries)
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::similar_names
)]

mod common;

use std::fs;
use std::io::Write as _;

use common::{Store, warptile};
use flate2::Compression;
use flate2::write::GzEncoder;
use serde_json::Value;

fn run_json(args: &[&str]) -> Value {
    let out = warptile(args);
    assert!(
        out.status.success(),
        "{args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

const TRGT_VCF: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chrX,length=156040895>
##contig=<ID=chr4,length=190214555>
##contig=<ID=chr9,length=138394717>
##INFO=<ID=TRID,Number=1,Type=String,Description=\"Tandem repeat locus ID\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">
##INFO=<ID=MOTIFS,Number=.,Type=String,Description=\"Repeat motifs\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=AL,Number=.,Type=Integer,Description=\"Allele length in bp\">
##FORMAT=<ID=MC,Number=.,Type=String,Description=\"Motif counts\">
##FORMAT=<ID=SD,Number=.,Type=Integer,Description=\"Spanning read depth\">
##FORMAT=<ID=AM,Number=.,Type=Float,Description=\"Average methylation\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCTRL1\tCTRL2\tCTRL3\tCTRL4\tCTRL5\tPROBAND
chrX\t147912051\t.\tCGG\t<STR30>,<STR280>\t.\tPASS\tTRID=FMR1_CGG;END=147912110;MOTIFS=CGG\tGT:AL:MC:SD:AM\t1|1:90,93:30,31:18,16:0.08,0.09\t1|1:87,90:29,30:14,15:0.09,0.07\t1|1:90,96:30,32:20,19:0.11,0.12\t1|1:93,93:31,31:17,15:0.10,0.09\t1|1:87,93:29,31:16,14:0.08,0.11\t1|2:90,840:30,280:15,12:0.10,0.94
chr4\t3074877\t.\tCAG\t<STR18>,<STR48>\t.\tPASS\tTRID=HTT_CAG;END=3074933;MOTIFS=CAG\tGT:AL:MC:SD:AM\t1|1:54,57:18,19:22,20:0.15,0.14\t1|1:51,54:17,18:19,18:0.13,0.15\t1|1:54,60:18,20:21,20:0.14,0.16\t1|1:57,57:19,19:18,17:0.12,0.13\t1|1:54,54:18,18:20,19:0.14,0.14\t1|2:54,144:18,48:18,16:0.15,0.18
";

const EH_VCF: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=VARID,Number=1,Type=String,Description=\"Variant ID\">
##INFO=<ID=RU,Number=1,Type=String,Description=\"Repeat unit\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=REPCN,Number=1,Type=String,Description=\"Repeat copy number\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCTRL1\tCTRL2\tCTRL3\tPROBAND
chr9\t27573529\t.\tGGGGCC\t<STR8>,<STR120>\t.\tPASS\tVARID=C9orf72_GGGGCC;END=27573546;RU=GGGGCC\tGT:REPCN\t1/1:8/8\t1/1:7/9\t1/1:8/10\t1/2:8/120
";

#[test]
fn trgt_and_expansion_hunter_ingest_stats_and_outlier_queries() {
    let store = Store::init(&["--plaintext"]);
    let store_path = store.path("store");
    let trgt_path = store.write("cohort.trgt.vcf", TRGT_VCF);

    // Also test gzip-compressed ExpansionHunter VCF ingest.
    let eh_gz_path = store.path("cohort.eh.vcf.gz");
    let mut enc = GzEncoder::new(Vec::new(), Compression::default());
    enc.write_all(EH_VCF.as_bytes()).unwrap();
    fs::write(&eh_gz_path, enc.finish().unwrap()).unwrap();

    let s1 = run_json(&[
        "tr",
        "ingest",
        "--store",
        &store_path,
        "--plaintext",
        "--input",
        &trgt_path,
    ]);
    assert_eq!(s1["ingested_loci"], 2);
    assert_eq!(s1["ingested_calls"], 12);

    let s2 = run_json(&[
        "tr",
        "ingest",
        "--store",
        &store_path,
        "--plaintext",
        "--input",
        &eh_gz_path,
    ]);
    assert_eq!(s2["total_loci"], 3);

    // Query pathogenic outliers across all 3 clinical loci.
    let out_tsv = store.path("tr_outliers.tsv");
    let q = run_json(&[
        "tr",
        "query",
        "--store",
        &store_path,
        "--plaintext",
        "--pathogenic-only",
        "--min-z",
        "5.0",
        "--out",
        &out_tsv,
    ]);
    assert_eq!(q["hits"], 3);
    assert_eq!(q["pathogenic_hits"], 3);

    let text = fs::read_to_string(&out_tsv).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 4);
    assert!(lines[0].starts_with("TRID\tCHROM\tSTART\tEND\tMOTIF\tSAMPLE"));
    for row in &lines[1..] {
        let cols: Vec<&str> = row.split('\t').collect();
        assert_eq!(cols[5], "PROBAND");
        assert_eq!(cols[18], "yes");
    }

    // Region + min-units query for FMR1 alone.
    let fmr1_tsv = store.path("fmr1.tsv");
    let q2 = run_json(&[
        "tr",
        "query",
        "--store",
        &store_path,
        "--plaintext",
        "--region",
        "chrX:147912000-147912200",
        "--min-units",
        "200",
        "--min-sd",
        "10",
        "--out",
        &fmr1_tsv,
    ]);
    assert_eq!(q2["hits"], 1);
    let fmr1_text = fs::read_to_string(&fmr1_tsv).unwrap();
    assert!(fmr1_text.contains("FMR1_CGG") && fmr1_text.contains("0.940"));

    // Stats subcommand reports cohort median & P99.
    let stats_tsv = store.path("tr_stats.tsv");
    let st = run_json(&[
        "tr",
        "stats",
        "--store",
        &store_path,
        "--plaintext",
        "--trid",
        "FMR1_CGG",
        "--out",
        &stats_tsv,
    ]);
    assert_eq!(st["loci"], 1);
    let stats_text = fs::read_to_string(&stats_tsv).unwrap();
    assert!(stats_text.contains("FMR1_CGG\tchrX\t147912050\t147912110\tCGG\t6\t12\t91.5"));
}

#[test]
fn bedmethyl_5mc_5hmc_haplotype_asm_and_epi_outlier() {
    let store = Store::init(&["--plaintext"]);
    let store_path = store.path("store");

    // Imprinting control region on chr15 (SNRPN): PROBAND has strong haplotype ASM (94% vs 6%),
    // plus promoter hypermethylation outlier on chrX FMR1 compared to 3 unmethylated controls.
    let proband_hp1 = "\
chr15\t25200100\t25200101\tm\t24\t+\t25200100\t25200101\t255,0,0\t24\t95.83\t23\t1\t0\t0\t0\t0\t0
chr15\t25200120\t25200121\tm\t20\t+\t25200120\t25200121\t255,0,0\t20\t90.00\t18\t2\t0\t0\t0\t0\t0
chr15\t25200120\t25200121\th\t20\t+\t25200120\t25200121\t255,0,0\t20\t25.00\t5\t15\t0\t0\t0\t0\t0
chrX\t147912010\t147912011\tm\t22\t+\t147912010\t147912011\t255,0,0\t22\t90.91\t20\t2\t0\t0\t0\t0\t0
";
    let proband_hp2 = "\
chr15\t25200100\t25200101\tm\t22\t+\t25200100\t25200101\t255,0,0\t22\t4.55\t1\t21\t0\t0\t0\t0\t0
chr15\t25200120\t25200121\tm\t18\t+\t25200120\t25200121\t255,0,0\t18\t5.56\t1\t17\t0\t0\t0\t0\t0
chrX\t147912010\t147912011\tm\t20\t+\t147912010\t147912011\t255,0,0\t20\t85.00\t17\t3\t0\t0\t0\t0\t0
";
    let ctrl_bed = |pct: &str| {
        format!(
            "chrX\t147912010\t147912011\tm\t25\t+\t147912010\t147912011\t0,0,255\t25\t{pct}\t2\t23\t0\t0\t0\t0\t0\n"
        )
    };

    let p1 = store.write("proband.hp1.bed", proband_hp1);
    let p2 = store.write("proband.hp2.bed", proband_hp2);
    let c1 = store.write("c1.bed", &ctrl_bed("8.00"));
    let c2 = store.write("c2.bed", &ctrl_bed("10.00"));
    let c3 = store.write("c3.bed", &ctrl_bed("9.00"));

    run_json(&[
        "meth",
        "ingest",
        "--store",
        &store_path,
        "--plaintext",
        "--input",
        &p1,
        "--sample",
        "PROBAND",
        "--haplotype",
        "hap1",
    ]);
    run_json(&[
        "meth",
        "ingest",
        "--store",
        &store_path,
        "--plaintext",
        "--input",
        &p2,
        "--sample",
        "PROBAND",
        "--haplotype",
        "hap2",
    ]);
    for (name, path) in [("CTRL1", &c1), ("CTRL2", &c2), ("CTRL3", &c3)] {
        run_json(&[
            "meth",
            "ingest",
            "--store",
            &store_path,
            "--plaintext",
            "--input",
            path,
            "--sample",
            name,
            "--haplotype",
            "unphased",
        ]);
    }

    // Query BED with both SNRPN (ASM check) and FMR1 promoter (cohort epi-outlier Z-score).
    let bed = store.write(
        "regions.bed",
        "chr15\t25200000\t25200200\tSNRPN_IC\nchrX\t147911950\t147912100\tFMR1_PROMOTER\n",
    );
    let out_5mc = store.path("meth_5mc.tsv");
    let q_5mc = run_json(&[
        "meth",
        "query",
        "--store",
        &store_path,
        "--plaintext",
        "--bed",
        &bed,
        "--mod-kind",
        "m5mc",
        "--asm-threshold",
        "0.35",
        "--out",
        &out_5mc,
    ]);
    assert_eq!(q_5mc["regions"], 2);
    assert_eq!(q_5mc["asm_hits"], 1);

    let tsv = fs::read_to_string(&out_5mc).unwrap();
    let snrpn = tsv
        .lines()
        .find(|l| l.starts_with("SNRPN_IC\t"))
        .unwrap()
        .split('\t')
        .collect::<Vec<_>>();
    assert_eq!(snrpn[12], "yes");
    assert!(snrpn[11].parse::<f64>().unwrap() > 0.85);

    let fmr1_proband = tsv
        .lines()
        .find(|l| l.starts_with("FMR1_PROMOTER\t") && l.contains("\tPROBAND\t"))
        .unwrap()
        .split('\t')
        .collect::<Vec<_>>();
    assert!(
        fmr1_proband[13].parse::<f64>().unwrap() > 10.0,
        "expected strong hypermethylation epi-outlier Z-score: {fmr1_proband:?}"
    );

    // Query 5hmC specifically at SNRPN_IC.
    let out_5hmc = store.path("meth_5hmc.tsv");
    let q_5hmc = run_json(&[
        "meth",
        "query",
        "--store",
        &store_path,
        "--plaintext",
        "--region",
        "chr15:25200000-25200200",
        "--mod-kind",
        "m5hmc",
        "--out",
        &out_5hmc,
    ]);
    assert_eq!(q_5hmc["rows"], 1);
    let tsv_h = fs::read_to_string(&out_5hmc).unwrap();
    assert!(tsv_h.contains("\t5hmC\tPROBAND\t1\t20.0\t0.2500"));
}
