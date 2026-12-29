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

fn build_issue26_27_store() -> (Store, String, String, String) {
    let store = Store::init(&["--plaintext"]);
    let n = 500_usize;
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for p in 0..n {
        let _ = write!(vcf, "\tS{p}");
    }
    let effects = "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\nchr1\t6000\tA\tG\tREC_GENE\tHIGH\nchr1\t6100\tA\tG\tREC_GENE\tHIGH\n";
    let mut pheno = String::from("SAMPLE\tcc\tqt_dom\tqt_gxe\ttime\tevent\tqt_rec\n");
    let mut covar = String::from("SAMPLE\tenv\tc1\tc2\tc3\n");
    let mut rows_gt: Vec<Vec<&str>> = vec![vec!["0/0"; n]; 7];
    for p in 0..n {
        if p < 8 || (20..26).contains(&p) {
            rows_gt[0][p] = "0/1";
        }
        if p < 2 || (20..38).contains(&p) {
            rows_gt[1][p] = "0/1";
        }
        let gt3 = p % 3;
        rows_gt[2][p] = if p == 17 || p == 83 {
            "./."
        } else {
            ["0/0", "0/1", "1/1"][gt3]
        };
        let env = if p % 2 == 0 { 1.0 } else { -1.0 };
        let g4 = usize::from(p % 5 == 0);
        rows_gt[3][p] = if g4 == 1 { "0/1" } else { "0/0" };
        let g5 = p % 25 == 0;
        rows_gt[4][p] = if g5 { "0/1" } else { "0/0" };
        if p < 30 {
            rows_gt[5][p] = "0/1";
        }
        if p < 12 || (30..45).contains(&p) {
            rows_gt[6][p] = "0/1";
        }
        let eps = 0.25 * gaussian(p + 100);
        let qt_dom = f64::from(u8::from(gt3 == 1)) * 1.5 + eps;
        let qt_gxe = 1.6 * (g4 as f64) * env + 0.3 * env + eps;
        let time = if g5 {
            0.15 + 0.05 * noise(p)
        } else {
            2.5 + 3.0 * noise(p + 500)
        };
        let event = u8::from(g5 || p % 12 == 0);
        let qt_rec = if p < 12 { 2.5 } else { 0.0 } + eps;
        let _ = writeln!(
            pheno,
            "S{p}\t{}\t{qt_dom:.6}\t{qt_gxe:.6}\t{time:.6}\t{event}\t{qt_rec:.6}",
            u8::from(p < 20)
        );
        let _ = writeln!(
            covar,
            "S{p}\t{env}\t{:.4}\t{:.4}\t{:.4}",
            noise(p + 1),
            noise(p + 2),
            noise(p + 3)
        );
    }
    for (pos, gts) in [1000, 2000, 3000, 4000, 5000, 6000, 6100]
        .iter()
        .zip(&rows_gt)
    {
        let _ = write!(vcf, "\nchr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
        for gt in gts {
            let _ = write!(vcf, "\t{gt}");
        }
    }
    vcf.push('\n');
    let vcf_path = store.write("m.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--bulk-load"]);
    let eff_path = store.write("eff.tsv", effects);
    store.run("annotate", &["--input", &eff_path]);
    let pheno_path = store.write("pheno.tsv", &pheno);
    let covar_path = store.write("covar.tsv", &covar);
    (store, pheno, pheno_path, covar_path)
}

fn check_issue26_spa_and_models(store: &Store, pheno: &str, covar_path: &str) {
    let cc_path = col_tsv(store, "cc.tsv", pheno, 1);
    let (spa_out, exact_out) = (store.path("spa.tsv"), store.path("exact.tsv"));
    let spa_args = [
        "--phenotypes",
        &cc_path,
        "--covariates",
        covar_path,
        "--case-control",
        "--spa",
        "--firth-p-threshold",
        "0.01",
        "--out",
        &spa_out,
    ];
    let exact_args = [
        "--phenotypes",
        &cc_path,
        "--covariates",
        covar_path,
        "--case-control",
        "--exact-firth",
        "--out",
        &exact_out,
    ];
    store.run("gwas", &spa_args);
    store.run("gwas", &exact_args);
    let (spa_rows, exact_rows) = (read_tsv(&spa_out), read_tsv(&exact_out));
    let s1 = spa_rows.iter().find(|r| r["POS"] == "1000").unwrap();
    let e1 = exact_rows.iter().find(|r| r["POS"] == "1000").unwrap();
    assert_eq!(s1["TEST"], "FIRTH");
    for col in ["BETA", "SE", "P"] {
        let (a, b): (f64, f64) = (s1[col].parse().unwrap(), e1[col].parse().unwrap());
        assert!(
            (a - b).abs() <= 1e-5 * b.abs().max(1.0),
            "{col}: {a} vs {b}"
        );
    }

    let dom_path = col_tsv(store, "dom.tsv", pheno, 2);
    let geno_out = store.path("genotypic.tsv");
    let geno_args = [
        "--phenotypes",
        &dom_path,
        "--covariates",
        covar_path,
        "--model",
        "genotypic",
        "--out",
        &geno_out,
    ];
    store.run("gwas", &geno_args);
    let g3 = read_tsv(&geno_out)
        .into_iter()
        .find(|r| r["POS"] == "3000")
        .unwrap();
    assert_eq!(
        (&g3["BETA"], &g3["SE"]),
        (&"NA".to_owned(), &"NA".to_owned())
    );
    assert!(g3["P"].parse::<f64>().unwrap() < 1e-20, "genotypic={g3:?}");
}

#[test]
#[allow(clippy::too_many_lines)]
fn issue26_and_27_spa_gwas_genotypic_interaction_spacox_and_recessive_gene() {
    let (store, pheno, pheno_path, covar_path) = build_issue26_27_store();
    check_issue26_spa_and_models(&store, &pheno, &covar_path);

    let gxe_path = col_tsv(&store, "gxe.tsv", &pheno, 3);
    let gxe_out = store.path("gxe.tsv");
    let gxe_args = [
        "--phenotypes",
        &gxe_path,
        "--covariates",
        &covar_path,
        "--interaction",
        "env",
        "--out",
        &gxe_out,
    ];
    store.run("gwas", &gxe_args);
    let g4 = read_tsv(&gxe_out)
        .into_iter()
        .find(|r| r["POS"] == "4000")
        .unwrap();
    assert!(g4["P_GXE"].parse::<f64>().unwrap() < 1e-10, "gxe={g4:?}");

    let surv_out = store.path("surv.tsv");
    let surv_args = [
        "--phenotypes",
        &pheno_path,
        "--covariates",
        &covar_path,
        "--survival-time",
        "time",
        "--survival-event",
        "event",
        "--out",
        &surv_out,
    ];
    let st_surv = store.run("gwas", &surv_args);
    assert_eq!(st_surv["model"], "spacox");
    let s5 = read_tsv(&surv_out)
        .into_iter()
        .find(|r| r["POS"] == "5000")
        .unwrap();
    assert_eq!(s5["TEST"], "SPACOX");
    assert!(s5["P"].parse::<f64>().unwrap() < 1e-6, "spacox={s5:?}");

    let rec_path = col_tsv(&store, "rec.tsv", &pheno, 6);
    let (rec_out, dom_gene_out) = (store.path("rec_gene.tsv"), store.path("dom_gene.tsv"));
    let rec_args = [
        "--phenotypes",
        &rec_path,
        "--mask",
        "lof=HIGH",
        "--max-af",
        "0.1",
        "--recessive-compound-het",
        "--out",
        &rec_out,
    ];
    let dom_args = [
        "--phenotypes",
        &rec_path,
        "--mask",
        "lof=HIGH",
        "--max-af",
        "0.1",
        "--out",
        &dom_gene_out,
    ];
    store.run("gene-test", &rec_args);
    store.run("gene-test", &dom_args);
    let p_rec: f64 = read_tsv(&rec_out)[0]["P_BURDEN"].parse().unwrap();
    let p_dom: f64 = read_tsv(&dom_gene_out)[0]["P_BURDEN"].parse().unwrap();
    assert!(
        p_rec < 1e-20 && p_rec < p_dom,
        "p_rec={p_rec:e} p_dom={p_dom:e}"
    );
    // Reject unsupported flag combinations rather than silently ignoring them (#35 BLOCKER 3, A-H5, B M9).
    let bad_export = store.path("bad");
    for (sub, base, extra) in [
        ("gwas", gxe_args.as_slice(), &["--loco"][..]),
        ("gwas", surv_args.as_slice(), &["--rank-normalize"][..]),
        (
            "gwas",
            &[
                "--phenotypes",
                gxe_path.as_str(),
                "--model",
                "genotypic",
                "--spa",
            ][..],
            &["--out", gxe_out.as_str()][..],
        ),
        (
            "gene-test",
            rec_args.as_slice(),
            &["--export-summary", bad_export.as_str()][..],
        ),
    ] {
        let mut combined = base.to_vec();
        combined.extend_from_slice(extra);
        assert!(
            !store.output(sub, &combined).status.success(),
            "{sub} {extra:?} must fail"
        );
    }
}
