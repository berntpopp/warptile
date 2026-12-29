//! End-to-end tests covering:
//! - #48: mixed/related `gene-test` calibration & `--loco` power, `--loco-memory` invariance,
//!   unbalanced 1–5% case-control SKAT-O calibration, `--genotypes` + `--loco`, and 4-column domains.
//! - #26: fast logistic CGF `SPA` (`warptile gwas --case-control --spa`), Firth hit parity, and
//!   rank-m Woodbury missing-genotype covariate updates.
//! - #27: `--model genotypic`, `--interaction`, `--survival-time`/`--survival-event` (`SPACox`),
//!   and `gene-test --recessive-compound-het`.
//! - Multi-annotation `STAAR-O` (`--staar-weights`) + noncoding enhancer BED masks (`--mask-bed`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;

use common::Store;

type Row = BTreeMap<String, String>;

fn noise(seed: usize) -> f64 {
    let s = seed as f64;
    ((s * 12.9898).sin() * 43_758.545).fract().abs()
}

fn gaussian(seed: usize) -> f64 {
    let u1 = noise(seed * 13 + 7).clamp(1e-5, 0.99999);
    let u2 = noise(seed * 29 + 31);
    (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}

fn read_tsv(path: &str) -> Vec<Row> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines().map(|l| l.split('\t').map(str::to_owned));
    let header: Vec<String> = lines.next().unwrap().collect();
    lines
        .map(|cells| header.iter().cloned().zip(cells).collect())
        .collect()
}

fn col_tsv(store: &Store, name: &str, text: &str, col_idx: usize) -> String {
    let body = text
        .lines()
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            format!("{}\t{}", c[0], c[col_idx])
        })
        .collect::<Vec<_>>()
        .join("\n");
    store.write(name, &body)
}

fn append_chr1_gene_sites(
    vcf: &mut String,
    effects: &mut String,
    causal_signal: &mut [f64],
    n: usize,
) {
    for g in 0..25_usize {
        for v in 0..3_usize {
            let pos =
                5_000_000 + u32::try_from(g).unwrap() * 10_000 + u32::try_from(v).unwrap() * 100;
            let _ = writeln!(effects, "chr1\t{pos}\tA\tG\tNULL_{g}\tHIGH\t15.0");
            let _ = write!(vcf, "\nchr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT:GQ");
            for p in 0..n {
                let af = if p >= n / 2 { 0.015 } else { 0.002 };
                let carries = noise(g * 10_000 + v * 1_000 + p / 2 + 77_777) < af;
                let gt = if carries { "0/1" } else { "0/0" };
                let gq = if carries && g == 0 && p % 2 == 0 {
                    10
                } else {
                    40
                };
                let _ = write!(vcf, "\t{gt}:{gq}");
            }
        }
    }
    let _ = write!(vcf, "\nchr1\t5980000\t.\tC\tT\t.\tPASS\t.\tGT:GQ");
    for (p, sig) in causal_signal.iter_mut().enumerate().take(n) {
        let carries = p % 41 == 0;
        let _ = write!(vcf, "\t{}:40", if carries { "0/1" } else { "0/0" });
        if carries {
            *sig += 1.2;
        }
    }
    for v in 0..3_usize {
        let pos = 6_000_000 + u32::try_from(v).unwrap() * 100;
        let cadd = if v == 0 { 35.0 } else { 4.0 };
        let _ = writeln!(effects, "chr1\t{pos}\tA\tG\tCAUSAL_1\tHIGH\t{cadd}");
        let _ = write!(vcf, "\nchr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT:GQ");
        for (p, sig) in causal_signal.iter_mut().enumerate().take(n) {
            let carries = (p + v * 7) % 37 == 0;
            let _ = write!(vcf, "\t{}:40", if carries { "0/1" } else { "0/0" });
            if carries && v == 0 {
                *sig += 1.8;
            }
        }
    }
}

/// Builds a mixed-ancestry + related-families cohort (600 people across 2 ancestries and 300
/// sibling pairs) with common SNPs across 3 chromosomes plus 25 null genes and 1 causal gene.
fn build_mixed_related_store() -> Store {
    let store = Store::init(&["--plaintext"]);
    let n = 600_usize;
    let mut vcf = String::from("##fileformat=VCFv4.2\n");
    for c in ["chr1", "chr2", "chr3"] {
        let _ = writeln!(vcf, "##contig=<ID={c},length=248956422>");
    }
    vcf.push_str(
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for p in 0..n {
        let _ = write!(vcf, "\tP{p}");
    }
    let mut effects = String::from("CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\tCADD\n");
    let mut polygenic = vec![0.0_f64; n];
    let mut causal_signal = vec![0.0_f64; n];
    for (c_idx, chrom) in ["chr1", "chr2", "chr3"].iter().enumerate() {
        for s in 0..30_usize {
            let pos = (u32::try_from(s).unwrap() + 1) * 50_000;
            let base_af = 0.10 + 0.35 * noise(c_idx * 100 + s + 1);
            let pop_diff = (noise(c_idx * 100 + s + 500) - 0.5) * 0.25;
            let eff = if *chrom == "chr1" {
                0.0
            } else {
                0.35 * (noise(c_idx * 100 + s + 900) - 0.5)
            };
            let _ = write!(vcf, "\n{chrom}\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT:GQ");
            for (p, poly) in polygenic.iter_mut().enumerate().take(n) {
                let af = (base_af + if p >= n / 2 { pop_diff } else { -pop_diff }).clamp(0.05, 0.5);
                let a1 = u8::from(noise(c_idx * 100_000 + s * 1_000 + p / 2) < af);
                let a2 = u8::from(noise(c_idx * 100_000 + s * 1_000 + 500 + p) < af);
                let gt = ["0/0", "0/1", "1/1"][usize::from(a1 + a2)];
                let gq = if (p + s) % 41 == 0 { 10 } else { 40 };
                let _ = write!(vcf, "\t{gt}:{gq}");
                *poly += eff * f64::from(a1 + a2);
            }
        }
        if *chrom == "chr1" {
            append_chr1_gene_sites(&mut vcf, &mut effects, &mut causal_signal, n);
        }
    }
    vcf.push('\n');
    let vcf_path = store.write("mixed.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--bulk-load"]);
    let eff_path = store.write("effects.tsv", &effects);
    store.run("annotate", &["--input", &eff_path, "--fields", "CADD"]);

    let (mut pheno, mut covar, mut pairs) = (
        String::from("SAMPLE\tqt\tunbal_cc\n"),
        String::from("SAMPLE\tpc1\n"),
        String::from("IID1\tIID2\tKINSHIP\n"),
    );
    for p in 0..n {
        let pop = if p >= n / 2 { 1.0 } else { 0.0 };
        let y = 2.0 * pop
            + polygenic[p]
            + 1.5 * gaussian(p / 2 + 12_000)
            + causal_signal[p]
            + 0.8 * gaussian(p);
        let _ = writeln!(pheno, "P{p}\t{y:.6}\t{}", u8::from(p % 33 == 0));
        let _ = writeln!(covar, "P{p}\t{pop}");
        if p % 2 == 1 {
            let _ = writeln!(pairs, "P{}\tP{p}\t0.25", p - 1);
        }
    }
    store.write("pheno.tsv", &pheno);
    store.write("covar.tsv", &covar);
    store.write("pairs.tsv", &pairs);
    store
}

fn count_null_fp(rows: &[Row]) -> usize {
    rows.iter()
        .filter(|r| r["GENE"].starts_with("NULL_"))
        .filter(|r| r["P_SKATO"].parse::<f64>().unwrap_or(1.0) < 0.01)
        .count()
}

fn check_issue48_domains_and_staar(store: &Store, qt: &str, covar: &str, pairs: &str) {
    let set_list = store.write(
        "sets.txt",
        "CAUSAL_1 1 6000000 1:6000000:A:G,1:6000100:A:G,1:6000200:A:G\n",
    );
    let anno_dom = store.write(
        "anno_dom.txt",
        "1:6000000:A:G CAUSAL_1 kinase LoF\n\
         1:6000100:A:G CAUSAL_1 tail LoF\n\
         1:6000200:A:G CAUSAL_1 tail LoF\n",
    );
    let mask_def = store.write("masks.txt", "lof LoF\n");
    let out_dom = store.path("domains.tsv");
    store.run(
        "gene-test",
        &[
            "--phenotypes",
            qt,
            "--set-list",
            &set_list,
            "--anno-file",
            &anno_dom,
            "--mask-def",
            &mask_def,
            "--max-af",
            "0.05",
            "--out",
            &out_dom,
        ],
    );
    let dom_rows = read_tsv(&out_dom);
    let dom_genes: Vec<&str> = dom_rows.iter().map(|r| r["GENE"].as_str()).collect();
    assert!(dom_genes.contains(&"CAUSAL_1.kinase"), "{dom_genes:?}");
    assert!(dom_genes.contains(&"CAUSAL_1.tail"), "{dom_genes:?}");

    let enh_bed = store.write("enhancers.bed", "chr1\t5979900\t5980100\tCAUSAL_1\t25.0\n");
    let out_staar = store.path("staar.tsv");
    store.run(
        "gene-test",
        &[
            "--phenotypes",
            qt,
            "--covariates",
            covar,
            "--related",
            pairs,
            "--mask",
            "coding=HIGH",
            "--mask-bed",
            &format!("enhancer={enh_bed}"),
            "--staar-weights",
            "CADD",
            "--max-af",
            "0.05",
            "--genes",
            "CAUSAL_1",
            "--out",
            &out_staar,
        ],
    );
    let staar_rows = read_tsv(&out_staar);
    let coding = staar_rows
        .iter()
        .find(|r| r["GENE"] == "CAUSAL_1" && r["MASK"] == "coding")
        .unwrap();
    let enhancer = staar_rows
        .iter()
        .find(|r| r["GENE"] == "CAUSAL_1" && r["MASK"] == "enhancer")
        .unwrap();
    assert_eq!(enhancer["ALLELES"], "1");
    assert!(
        coding["P_STAAR_O"].parse::<f64>().unwrap() < 1e-3,
        "{coding:?}"
    );
    assert!(
        enhancer["P_BURDEN"].parse::<f64>().unwrap() < 0.05,
        "{enhancer:?}"
    );
}

fn check_issue48_loco_and_cc(
    store: &Store,
    qt: &str,
    covar: &str,
    pairs: &str,
    pheno_text: &str,
    out_cal: &str,
) {
    let out_low_mem = store.path("cal_low_mem.tsv");
    let low_args = [
        "--phenotypes",
        qt,
        "--covariates",
        covar,
        "--related",
        pairs,
        "--loco",
        "--loco-memory",
        "0.12",
        "--mask",
        "lof=HIGH",
        "--max-af",
        "0.05",
        "--skat-o",
        "--out",
        &out_low_mem,
    ];
    store.run("gene-test", &low_args);
    assert_eq!(
        fs::read_to_string(out_cal).unwrap(),
        fs::read_to_string(&out_low_mem).unwrap()
    );

    let out_gt = store.path("loco_gt.tsv");
    let gt_args = [
        "--phenotypes",
        qt,
        "--loco",
        "--genotypes",
        "gq >= 20",
        "--mask",
        "lof=HIGH",
        "--max-af",
        "0.05",
        "--out",
        &out_gt,
    ];
    let st_gt = store.run("gene-test", &gt_args);
    assert!(st_gt["calls_set_missing"].as_u64().unwrap() > 0);

    let cc = col_tsv(store, "cc.tsv", pheno_text, 2);
    let out_cc = store.path("unbal_cc.tsv");
    let cc_args = [
        "--phenotypes",
        &cc,
        "--case-control",
        "--spa",
        "--mask",
        "lof=HIGH",
        "--max-af",
        "0.05",
        "--skat-o",
        "--out",
        &out_cc,
    ];
    store.run("gene-test", &cc_args);
    assert!(count_null_fp(&read_tsv(&out_cc)) <= 2);
}

#[test]
fn issue48_mixed_related_calibration_loco_memory_genotypes_and_domains() {
    let store = build_mixed_related_store();
    let (covar, pairs) = (store.path("covar.tsv"), store.path("pairs.tsv"));
    let pheno_text = fs::read_to_string(store.path("pheno.tsv")).unwrap();
    let qt = col_tsv(&store, "qt.tsv", &pheno_text, 1);

    let (out_unadj, out_cal) = (store.path("unadj.tsv"), store.path("cal.tsv"));
    let unadj_args = [
        "--phenotypes",
        &qt,
        "--mask",
        "lof=HIGH",
        "--max-af",
        "0.05",
        "--skat-o",
        "--out",
        &out_unadj,
    ];
    store.run("gene-test", &unadj_args);
    let cal_args = [
        "--phenotypes",
        &qt,
        "--covariates",
        &covar,
        "--related",
        &pairs,
        "--loco",
        "--loco-memory",
        "1",
        "--mask",
        "lof=HIGH",
        "--max-af",
        "0.05",
        "--skat-o",
        "--out",
        &out_cal,
    ];
    let st_cal = store.run("gene-test", &cal_args);
    assert!(st_cal["peak_rss_mib"].as_f64().unwrap() > 0.0);

    let (unadj, cal) = (read_tsv(&out_unadj), read_tsv(&out_cal));
    assert!(count_null_fp(&cal) <= count_null_fp(&unadj));
    assert!(count_null_fp(&cal) <= 3);
    let c_unadj = unadj.iter().find(|r| r["GENE"] == "CAUSAL_1").unwrap();
    let c_cal = cal.iter().find(|r| r["GENE"] == "CAUSAL_1").unwrap();
    assert!(c_cal["P_SKATO"].parse::<f64>().unwrap() < 1e-4);
    let unadj_se: f64 = c_unadj["SE"].parse().unwrap();
    let calibrated_se: f64 = c_cal["SE"].parse().unwrap();
    assert!(calibrated_se < unadj_se, "{calibrated_se} vs {unadj_se}");

    check_issue48_loco_and_cc(&store, &qt, &covar, &pairs, &pheno_text, &out_cal);
    check_issue48_domains_and_staar(&store, &qt, &covar, &pairs);
}

#[path = "spa_grm_tests/issue26_27.rs"]
mod issue26_27;
