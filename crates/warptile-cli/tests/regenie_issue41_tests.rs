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
        "--loco-sites",
        "1000",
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

    // 3. H2: `--load-loco` MUST reject mismatched phenotypes, covariates, `--loco-sites`, or
    //    store snapshot mutations!
    let alt_pheno = dir.path().join("pheno_alt.tsv");
    let mut alt_text = String::from("sample\tqt1\n");
    for s in 0..80_u32 {
        let _ = writeln!(alt_text, "S{s}\t{:.3}", f64::from(s) * 0.5 + 1.0);
    }
    fs::write(&alt_pheno, alt_text).unwrap();
    let bad_pheno = Command::new(warptile_bin())
        .args([
            "gwas",
            "--store",
            &store_s,
            "--plaintext",
            "--phenotypes",
            alt_pheno.to_str().unwrap(),
            "--loco",
            "--load-loco",
            loco_file.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !bad_pheno.status.success(),
        "--load-loco must reject changed phenotype values"
    );

    let bad_sites = Command::new(warptile_bin())
        .args([
            "gwas",
            "--store",
            &store_s,
            "--plaintext",
            "--phenotypes",
            pheno_path.to_str().unwrap(),
            "--loco",
            "--loco-sites",
            "500",
            "--load-loco",
            loco_file.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !bad_sites.status.success(),
        "--load-loco must reject changed --loco-sites"
    );

    let cov_path = dir.path().join("cov_mismatch.tsv");
    let mut cov_txt = String::from("sample\tcov1\n");
    for s in 0..80_u32 {
        let _ = writeln!(cov_txt, "S{s}\t{}", f64::from(s % 5));
    }
    fs::write(&cov_path, cov_txt).unwrap();
    let bad_cov = Command::new(warptile_bin())
        .args([
            "gwas",
            "--store",
            &store_s,
            "--plaintext",
            "--phenotypes",
            pheno_path.to_str().unwrap(),
            "--covariates",
            cov_path.to_str().unwrap(),
            "--loco",
            "--load-loco",
            loco_file.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !bad_cov.status.success(),
        "--load-loco must reject changed covariates"
    );

    // H-2: `--load-loco` must also reject changed `--genotypes` expression!
    let bad_gt = Command::new(warptile_bin())
        .args([
            "gwas",
            "--store",
            &store_s,
            "--plaintext",
            "--phenotypes",
            pheno_path.to_str().unwrap(),
            "--genotypes",
            "gq >= 30",
            "--loco",
            "--loco-sites",
            "1000",
            "--load-loco",
            loco_file.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !bad_gt.status.success(),
        "--load-loco must reject changed --genotypes expression"
    );

    // M-1: Replacing a sample's coverage track via `warptile coverage` does not commit a new
    // manifest, so `--min-depth` LOCO digest must hash the coverage sidecar and reject stale `.wloc`.
    let (cov_bed1, cov_bed2) = (dir.path().join("cov_v1.bed"), dir.path().join("cov_v2.bed"));
    fs::write(&cov_bed1, "chr1\t0\t200000\t30\nchr2\t0\t200000\t30\n").unwrap();
    fs::write(&cov_bed2, "chr1\t0\t200000\t5\nchr2\t0\t200000\t30\n").unwrap();
    let (all_samples, cov_loco) = (names.join(","), dir.path().join("step1_cov.wloc"));
    let cov_loco_s = cov_loco.to_str().unwrap();
    let pheno_file = pheno_path.to_str().unwrap();
    run_json(&[
        "coverage",
        "--store",
        &store_s,
        "--plaintext",
        "--input",
        cov_bed1.to_str().unwrap(),
        "--sample",
        &all_samples,
        "--levels",
        "10",
    ]);
    let cov_args = |flag: &'static str| {
        [
            "gwas",
            "--store",
            &store_s,
            "--plaintext",
            "--phenotypes",
            pheno_file,
            "--min-depth",
            "10",
            "--loco",
            "--loco-sites",
            "1000",
            flag,
            cov_loco_s,
        ]
    };
    run_json(&cov_args("--save-loco"));
    run_json(&cov_args("--load-loco"));
    run_json(&[
        "coverage",
        "--store",
        &store_s,
        "--plaintext",
        "--input",
        cov_bed2.to_str().unwrap(),
        "--sample",
        &names[0],
        "--levels",
        "10",
    ]);
    let stale_cov = Command::new(warptile_bin())
        .args(cov_args("--load-loco"))
        .output()
        .unwrap();
    assert!(
        !stale_cov.status.success(),
        "--load-loco must reject stale Step-1 predictions after `warptile coverage` replaces a track"
    );
}

#[test]
fn issue41_chry_related_budget_multitrait_related_skip_and_strict_gene_test() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("store");
    let store_s = store.to_str().unwrap();
    let vcf = dir.path().join("chry_cohort.vcf");
    let n_samples = 60_usize;
    let mut vcf_txt = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chrY,length=57227415>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for s in 0..n_samples {
        let _ = write!(vcf_txt, "\tS{s}");
    }
    vcf_txt.push('\n');
    for i in 0..4_u32 {
        let pos = 1000 + i * 100;
        let _ = write!(vcf_txt, "chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP");
        for s in 0..n_samples {
            let gt = if (s + i as usize).is_multiple_of(3) {
                "0/1"
            } else {
                "0/0"
            };
            let _ = write!(vcf_txt, "\t{gt}:50:30");
        }
        vcf_txt.push('\n');
    }
    let _ = write!(vcf_txt, "chrY\t5000\t.\tC\tT\t.\tPASS\t.\tGT:GQ:DP");
    for s in 0..n_samples {
        let gt = if s % 2 == 0 {
            if s % 4 == 0 { "1" } else { "0" }
        } else {
            "."
        };
        let _ = write!(vcf_txt, "\t{gt}:50:30");
    }
    vcf_txt.push('\n');
    fs::write(&vcf, vcf_txt).unwrap();

    let samples_tsv = dir.path().join("samples.tsv");
    let mut stxt = String::from("sample\tsubject_id\tsex\n");
    for s in 0..n_samples {
        let sex = if s % 2 == 0 { "M" } else { "F" };
        let _ = writeln!(stxt, "S{s}\t{}\t{sex}", s + 1);
    }
    fs::write(&samples_tsv, stxt).unwrap();

    run_json(&["init", "--store", store_s, "--plaintext"]);
    run_json(&[
        "ingest",
        "--store",
        store_s,
        "--plaintext",
        "--samples",
        samples_tsv.to_str().unwrap(),
        "--input",
        vcf.to_str().unwrap(),
    ]);
    run_json(&["compact", "--store", store_s, "--plaintext", "--force"]);

    let pheno = dir.path().join("pheno.tsv");
    let cov = dir.path().join("cov.tsv");
    let kin = dir.path().join("kin.tsv");
    let mut ptxt = String::from("sample\tgood_cc\tsep_cc\n");
    let mut ctxt = String::from("sample\tsep_cov\n");
    let mut ktxt = String::from("ID1\tID2\tKINSHIP\n");
    for s in 0..n_samples {
        let good = u8::from(s % 3 == 0);
        let sep = u8::from(s < n_samples / 2);
        let _ = writeln!(ptxt, "S{s}\t{good}\t{sep}");
        let _ = writeln!(ctxt, "S{s}\t{sep}");
    }
    for pair in 0..6_usize {
        let _ = writeln!(ktxt, "S{}\tS{}\t0.25", pair * 2, pair * 2 + 1);
    }
    fs::write(&pheno, ptxt).unwrap();
    fs::write(&cov, ctxt).unwrap();
    fs::write(&kin, ktxt).unwrap();

    // H5 + M8: Multi-trait `--related` on a store containing `chrY` applies chrY budget AND
    // skips the separated trait cleanly instead of aborting the batch!
    let out_tsv = dir.path().join("related_chry.tsv");
    let res = run_json(&[
        "gwas",
        "--store",
        store_s,
        "--plaintext",
        "--phenotypes",
        pheno.to_str().unwrap(),
        "--covariates",
        cov.to_str().unwrap(),
        "--case-control",
        "--related",
        kin.to_str().unwrap(),
        "--out",
        out_tsv.to_str().unwrap(),
    ]);
    assert!(
        res["relatives_chry_budget_bytes"].as_u64().unwrap_or(0) > 0,
        "expected chrY relatives budget to be wired and reported: {res}"
    );
    assert!(
        res["skipped_traits"]["sep_cc"]
            .as_str()
            .unwrap()
            .contains("separate"),
        "expected separation skip reason in JSON: {res}"
    );
    assert!(
        fs::read_to_string(&out_tsv)
            .unwrap()
            .contains("NA_SEPARATED")
    );

    // H1: `gene-test` MUST stay strict on separated traits (never emit unfitted P-values)!
    let set_list = dir.path().join("sets.tsv");
    fs::write(&set_list, "G1\tchr1:1000:A:G,chr1:1100:A:G\n").unwrap();
    let bad_gene = Command::new(warptile_bin())
        .args([
            "gene-test",
            "--store",
            store_s,
            "--plaintext",
            "--set-list",
            set_list.to_str().unwrap(),
            "--phenotypes",
            pheno.to_str().unwrap(),
            "--covariates",
            cov.to_str().unwrap(),
            "--case-control",
        ])
        .output()
        .unwrap();
    assert!(
        !bad_gene.status.success(),
        "gene-test must fail strictly on separated traits rather than emitting unfitted P-values"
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
    // LOW: Exercise > 4 MiB multi-chunk parallel parser with CRLF (`\r\n`) line endings & UTF-8!
    let header_cov = "GENE\tGENE_ID\tMASK\tTRAIT\tVAR1\tVAR2\tCOV\r\n";

    let mut s1 = String::from(header_sum);
    let mut k1 = String::from(header_cov);
    let mut s2 = String::from(header_sum);
    let mut k2 = String::from(header_cov);

    // 700 genes x 15 variants x (15*14/2 = 105 pairs) = 73,500 cov lines (~5.5 MiB > 4 MiB chunk!).
    for g in 0..700_u32 {
        let gene = format!("GÈNE{g:03}");
        for v in 0..15_u32 {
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
        for v1 in 0..15_u32 {
            let p1 = 10_000 + g * 1_000 + v1 * 10;
            for v2 in (v1 + 1)..15_u32 {
                let p2 = 10_000 + g * 1_000 + v2 * 10;
                let _ = write!(
                    k1,
                    "{gene}\tENSG{g:04}\thigh\tqt\tchr1:{p1}:A:G\tchr1:{p2}:A:G\t0.05\r\n"
                );
                let _ = write!(
                    k2,
                    "{gene}\tENSG{g:04}\thigh\tqt\tchr1:{p1}:A:G\tchr1:{p2}:A:G\t0.04\r\n"
                );
            }
        }
    }
    assert!(
        k1.len() > 4 * 1024 * 1024,
        "cov file must exceed 4 MiB chunk size"
    );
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
        assert_eq!(res["gene_masks_tested"], 700);
    }
    assert_eq!(
        fs::read_to_string(&out_a).unwrap(),
        fs::read_to_string(&out_b).unwrap()
    );
}
