//! Integration tests for Issues #25, #41, parallel `meta-gene`, and Issue #67 items 1 & 3.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::process::Command;

use serde_json::Value;

fn warptile_bin() -> &'static str {
    env!("CARGO_BIN_EXE_warptile")
}

fn run_json(args: &[&str]) -> Value {
    let out = Command::new(warptile_bin()).args(args).output().unwrap();
    assert!(
        out.status.success(),
        "warptile {:?} failed:\nstdout: {}\nstderr: {}",
        args,
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr),
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

fn build_cohort_store(dir: &Path, n_samples: usize) -> (String, Vec<String>) {
    let store = dir.join("store");
    let store_s = store.to_str().unwrap().to_owned();
    let names: Vec<String> = (0..n_samples).map(|i| format!("S{i:03}")).collect();

    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chr2,length=242193529>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for name in &names {
        let _ = write!(vcf, "\t{name}");
    }
    vcf.push('\n');

    // Generate 16 common biallelic variants on chr1 (clustered in 1 WES-like exon window!) and
    // 16 on chr2 so both LOCO (>= 2 autosomes) and strong association signals are present.
    for (chrom, base_seed) in [("chr1", 1_usize), ("chr2", 97_usize)] {
        for v in 0..16_usize {
            let pos = 1000 + v * 50;
            let _ = write!(vcf, "{chrom}\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT:GQ");
            for s in 0..n_samples {
                let gt = if v == 0 && chrom == "chr1" {
                    // Strong causal signal correlated with s < n_samples / 2.
                    if (s < n_samples / 2 && s % 5 != 0) || (s >= n_samples / 2 && s % 11 == 0) {
                        "0/1:50"
                    } else {
                        "0/0:50"
                    }
                } else {
                    let h = (s.wrapping_mul(37 + v * 13) ^ (base_seed * 101 + v * 29)) % 10;
                    if h == 0 {
                        "1/1:50"
                    } else if h < 4 {
                        "0/1:50"
                    } else {
                        "0/0:50"
                    }
                };
                let _ = write!(vcf, "\t{gt}");
            }
            vcf.push('\n');
        }
    }

    let vcf_path = dir.join("cohort.vcf");
    fs::write(&vcf_path, vcf).unwrap();
    run_json(&["init", "--store", &store_s, "--plaintext"]);
    run_json(&[
        "ingest",
        "--store",
        &store_s,
        "--plaintext",
        "--input",
        vcf_path.to_str().unwrap(),
    ]);
    run_json(&["compact", "--store", &store_s, "--plaintext", "--force"]);
    (store_s, names)
}

#[test]
fn issue41_multi_trait_separation_scientific_p_and_optional_allele_uid() {
    let dir = tempfile::tempdir().unwrap();
    let n = 80;
    let (store_s, names) = build_cohort_store(dir.path(), n);

    // 2 case-control traits:
    // - `healthy`: strongly associated with chr1:1000, NOT separated by `sep_cov`.
    // - `separated`: completely separated by `sep_cov` (`y == 1` iff `sep_cov > 0`).
    let pheno_path = dir.path().join("phenos.tsv");
    let covar_path = dir.path().join("covars.tsv");
    let mut phenos = String::from("SAMPLE\thealthy\tseparated\n");
    let mut covars = String::from("SAMPLE\tsep_cov\tage\n");
    for (i, name) in names.iter().enumerate() {
        let healthy = usize::from(i < n / 2);
        let separated = usize::from(i % 2 == 0);
        let sep_cov = if separated == 1 { 10.0 } else { -10.0 };
        let age = 30.0 + f64::from(u8::try_from(i % 17).unwrap());
        let _ = writeln!(phenos, "{name}\t{healthy}\t{separated}");
        let _ = writeln!(covars, "{name}\t{sep_cov}\t{age}");
    }
    fs::write(&pheno_path, phenos).unwrap();
    fs::write(&covar_path, covars).unwrap();

    let out_tsv = dir.path().join("gwas.tsv");
    let status = run_json(&[
        "gwas",
        "--store",
        &store_s,
        "--plaintext",
        "--case-control",
        "--phenotypes",
        pheno_path.to_str().unwrap(),
        "--covariates",
        covar_path.to_str().unwrap(),
        "--no-allele-uid",
        "--out",
        out_tsv.to_str().unwrap(),
    ]);

    // 1. Separated trait did NOT abort the run and is explicitly reported in `skipped_traits`!
    assert!(
        status["skipped_traits"]["separated"]
            .as_str()
            .unwrap()
            .contains("separate"),
        "expected explicit separation reason, got: {status}"
    );
    assert!(status["skipped_traits"].get("healthy").is_none());

    // 2. Verify `--no-allele-uid`, `NA` + `NA_SEPARATED` for separated trait, and scientific `P`!
    let tsv = fs::read_to_string(&out_tsv).unwrap();
    let mut lines = tsv.lines();
    let header = lines.next().unwrap();
    assert!(!header.contains("ALLELE_UID"), "header={header}");
    assert!(header.starts_with("CHROM\tPOS\tREF\tALT\tTRAIT\t"));

    let mut saw_healthy_sci_p = false;
    let mut saw_separated_na = false;
    for line in lines {
        let cols: Vec<&str> = line.split('\t').collect();
        let trait_name = cols[4];
        let beta = cols[8];
        let p_str = cols[11];
        let test_col = cols[12];
        if trait_name == "separated" {
            assert_eq!(beta, "NA");
            assert_eq!(p_str, "NA");
            assert_eq!(test_col, "NA_SEPARATED");
            saw_separated_na = true;
        } else if trait_name == "healthy" && cols[0] == "chr1" && cols[1] == "1000" {
            assert_ne!(beta, "NA");
            let p_val: f64 = p_str.parse().unwrap();
            assert!(p_val < 1e-4, "expected strong signal, got p={p_str}");
            assert!(
                p_str.contains('e') || p_str.contains('E'),
                "expected scientific P notation for p < 1e-4, got {p_str:?}"
            );
            saw_healthy_sci_p = true;
        }
    }
    assert!(saw_healthy_sci_p, "missing chr1:1000 healthy row");
    assert!(saw_separated_na, "missing separated NA_SEPARATED rows");
}

#[test]
fn issue25_issue41_condition_with_related_and_loco_save_load() {
    let dir = tempfile::tempdir().unwrap();
    let n = 120;
    let (store_s, names) = build_cohort_store(dir.path(), n);

    let pheno_path = dir.path().join("qt.tsv");
    let kin_path = dir.path().join("kinship.tsv");
    let mut phenos = String::from("SAMPLE\tqt\n");
    for (i, name) in names.iter().enumerate() {
        let y = if i < n / 2 { 2.0 } else { 0.0 } + f64::from(u8::try_from(i % 7).unwrap()) * 0.1;
        let _ = writeln!(phenos, "{name}\t{y}");
    }
    fs::write(&pheno_path, phenos).unwrap();
    // Simple family pairs table (KING format).
    let mut kin = String::from("ID1\tID2\tKINSHIP\n");
    for pair in 0..10 {
        let _ = writeln!(kin, "{}\t{}\t0.25", names[pair * 2], names[pair * 2 + 1]);
    }
    fs::write(&kin_path, kin).unwrap();

    // 1. Run `gwas --loco --related --condition chr1:1000:A:G --save-loco ...`
    let loco_file = dir.path().join("step1.wloc");
    let out1 = dir.path().join("gwas_save.tsv");
    let s1 = run_json(&[
        "gwas",
        "--store",
        &store_s,
        "--plaintext",
        "--phenotypes",
        pheno_path.to_str().unwrap(),
        "--related",
        kin_path.to_str().unwrap(),
        "--condition",
        "chr1:1000:A:G",
        "--loco",
        "--loco-sites",
        "1000",
        "--save-loco",
        loco_file.to_str().unwrap(),
        "--out",
        out1.to_str().unwrap(),
    ]);
    // WES usable-site thinning (#67.1): all 32 common sites in 2 sparse windows must be retained!
    assert_eq!(s1["loco"]["sites"], 32);
    assert_eq!(s1["loco"]["usable_sites"], 32);
    assert_eq!(s1["condition"][0], "chr1:1000:A:G");
    assert_eq!(s1["related_pairs"], 10);
    assert!(loco_file.exists());

    // 2. Re-run reusing `--load-loco`: output MUST be byte-for-byte identical!
    let out2 = dir.path().join("gwas_load.tsv");
    let s2 = run_json(&[
        "gwas",
        "--store",
        &store_s,
        "--plaintext",
        "--phenotypes",
        pheno_path.to_str().unwrap(),
        "--related",
        kin_path.to_str().unwrap(),
        "--condition",
        "chr1:1000:A:G",
        "--loco",
        "--load-loco",
        loco_file.to_str().unwrap(),
        "--out",
        out2.to_str().unwrap(),
    ]);
    assert_eq!(s2["loco"]["sites"], 32);
    assert_eq!(
        fs::read_to_string(&out1).unwrap(),
        fs::read_to_string(&out2).unwrap()
    );
}

#[test]
fn parallel_meta_gene_parses_multi_gene_cov_deterministically() {
    let dir = tempfile::tempdir().unwrap();
    let sum1 = dir.path().join("c1.sumstats.tsv");
    let cov1 = dir.path().join("c1.cov.tsv");
    let sum2 = dir.path().join("c2.sumstats.tsv");
    let cov2 = dir.path().join("c2.cov.tsv");

    let header_sum = "GENE\tGENE_ID\tMASK\tTRAIT\tTRAIT_TYPE\tCOHORT_N\tCOHORT_AN\tCHROM\tPOS\t\
        REF\tALT\tVARIANT_ID\tN\tN_CASES\tN_CONTROLS\tAC\tAN\tAF\tSCORE\tVAR\tEXCESS_4\tSE\tP\t\
        DISPERSION\n";
    let header_cov = "GENE\tGENE_ID\tMASK\tTRAIT\tVAR1\tVAR2\tCOV\n";

    let mut s1 = String::from(header_sum);
    let mut k1 = String::from(header_cov);
    let mut s2 = String::from(header_sum);
    let mut k2 = String::from(header_cov);

    for g in 0..20_u32 {
        let gene = format!("GENE{g:02}");
        for v in 0..8_u32 {
            let pos = 10_000 + g * 1_000 + v * 10;
            let vid = format!("chr1:{pos}:A:G");
            let _ = writeln!(
                s1,
                "{gene}\tENSG{g:04}\thigh\tqt\tquantitative\t1000\t2000\tchr1\t{pos}\tA\tG\t\
                 {vid}\t1000\t1000\t0\t5\t2000\t0.0025\t2.5\t4.0\t0.0\t0.5\t0.2\t1.0"
            );
            let _ = writeln!(
                s2,
                "{gene}\tENSG{g:04}\thigh\tqt\tquantitative\t1000\t2000\tchr1\t{pos}\tA\tG\t\
                 {vid}\t1000\t1000\t0\t6\t2000\t0.0030\t3.0\t4.5\t0.0\t0.47\t0.15\t1.0"
            );
        }
        for v1 in 0..8_u32 {
            let p1 = 10_000 + g * 1_000 + v1 * 10;
            for v2 in (v1 + 1)..8_u32 {
                let p2 = 10_000 + g * 1_000 + v2 * 10;
                let _ = writeln!(
                    k1,
                    "{gene}\tENSG{g:04}\thigh\tqt\tchr1:{p1}:A:G\tchr1:{p2}:A:G\t0.05"
                );
                let _ = writeln!(
                    k2,
                    "{gene}\tENSG{g:04}\thigh\tqt\tchr1:{p1}:A:G\tchr1:{p2}:A:G\t0.04"
                );
            }
        }
    }
    fs::write(&sum1, s1).unwrap();
    fs::write(&cov1, k1).unwrap();
    fs::write(&sum2, s2).unwrap();
    fs::write(&cov2, k2).unwrap();

    let out_a = dir.path().join("meta_a.tsv");
    let out_b = dir.path().join("meta_b.tsv");
    let p1 = dir.path().join("c1");
    let p2 = dir.path().join("c2");
    for out in [&out_a, &out_b] {
        let res = run_json(&[
            "meta-gene",
            "--input",
            p1.to_str().unwrap(),
            "--input",
            p2.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
        ]);
        assert_eq!(res["cohorts"], 2);
        assert_eq!(res["gene_masks_tested"], 20);
    }
    assert_eq!(
        fs::read_to_string(&out_a).unwrap(),
        fs::read_to_string(&out_b).unwrap()
    );
}
