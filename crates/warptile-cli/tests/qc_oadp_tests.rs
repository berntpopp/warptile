//! End-to-end integration tests for Issue #28 and Issue #72 item 2:
//! 1. Single-pass `warptile qc` (call rate, missingness, `Ti/Tv`, `Het/Hom`, inbreeding `F`,
//!    sex-check summary, inline `F_ROH`, KING kinship summary, site `GENO` & HWE, trio Mendelian QC)
//! 2. Sparse LD matrix export (`warptile ld --export-matrix`: `tsv`, `coo`, `mtx`, `npz`)
//! 3. OADP ancestry reference projection (`warptile pca --project --oadp`, `warptile ancestry --oadp`,
//!    and `warptile qc --ancestry-reference`)
//! 4. `warptile pca --where` / `--bed` and default exclusion of `GL*` decoy contigs (#72.2)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use std::fmt::Write as _;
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

fn init_and_ingest(
    store: &std::path::Path,
    vcf: &std::path::Path,
    samples: Option<&std::path::Path>,
) {
    let s = store.to_str().unwrap();
    run_ok(&[
        "init",
        "--store",
        s,
        "--coord-system",
        "GRCh38",
        "--plaintext",
    ]);
    let mut args = vec![
        "ingest",
        "--store",
        s,
        "--input",
        vcf.to_str().unwrap(),
        "--plaintext",
    ];
    if let Some(sp) = samples {
        args.extend(["--samples", sp.to_str().unwrap()]);
    }
    run_ok(&args);
}

#[test]
fn single_pass_qc_sample_site_sex_roh_kinship_and_trio_mendel() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("qc_store");
    let vcf_path = dir.path().join("qc.vcf");
    let samples_tsv = dir.path().join("samples.tsv");
    let ped_path = dir.path().join("trio.fam");
    let qc_tsv = dir.path().join("qc_samples.tsv");
    let site_tsv = dir.path().join("qc_sites.tsv");
    let trio_tsv = dir.path().join("qc_trios.tsv");

    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=5000000>\n\
         ##contig=<ID=chrX,length=156000000>\n\
         ##contig=<ID=chrY,length=57000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDAD\tMOM\tKID\tDUP\tROH_S\n",
    );
    for i in 0..40_u32 {
        let pos = 100_000 + i * 30_000;
        let (r, a) = if i % 3 == 0 { ("A", "C") } else { ("A", "G") };
        let (dad, mom, kid, dup, roh) = if i == 0 {
            ("0/0:40", "0/0:40", "0/1:40", "0/0:40", "0/0:40")
        } else if i % 4 == 0 {
            ("0/1:40", "0/0:40", "0/1:40", "0/1:40", "0/0:40")
        } else if i % 4 == 1 {
            ("0/0:40", "0/1:40", "0/1:40", "./.:0", "1/1:40")
        } else if i % 4 == 2 {
            ("1/1:40", "0/1:40", "0/1:40", "1/1:40", "0/0:40")
        } else {
            // 50% missingness in DUP at odd sites (tests H8 exact jointly-called KING kinship!).
            ("0/1:40", "1/1:40", "1/1:40", "./.:0", "1/1:40")
        };
        let _ = writeln!(
            vcf,
            "chr1\t{pos}\t.\t{r}\t{a}\t50\tPASS\t.\tGT:GQ\t{dad}\t{mom}\t{kid}\t{dup}\t{roh}"
        );
    }
    // Multiallelic position on chr1 where MOM is 1/2 (tests M4: counted as ONE het, not two!).
    vcf.push_str(
        "chr1\t2000000\t.\tC\tA\t50\tPASS\t.\tGT:GQ\t0/0:40\t0/1:40\t0/0:40\t0/0:40\t0/0:40\n",
    );
    vcf.push_str(
        "chr1\t2000000\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/0:40\t0/1:40\t0/0:40\t0/0:40\t0/0:40\n",
    );
    for i in 0..15_u32 {
        let pos = 10_000_000 + i * 10_000;
        // i == 0 uses haploid male GT (`0`/`1`) to verify non-PAR chrX AN=8 (not 10);
        // i >= 1 uses diploid-encoded male GT (`0/0`/`1/1`) to verify female-only chrX HWE!
        let (dad_x, dup_x) = if i == 0 {
            ("0:40", "1:40")
        } else {
            ("0/0:40", "1/1:40")
        };
        let _ = writeln!(
            vcf,
            "chrX\t{pos}\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t{dad_x}\t0/1:40\t0/1:40\t{dup_x}\t0/1:40"
        );
    }
    for i in 0..8_u32 {
        let pos = 5_000_000 + i * 10_000;
        // DUP (XY male) is missing on 1 of 8 chrY sites to test H-2 (male chrY missing counted,
        // while XX females MOM/KID/ROH_S remain GT_ABSENT with n_missing == 0!).
        let dup_y = if i == 0 { "./.:0" } else { "1/1:40" };
        let _ = writeln!(
            vcf,
            "chrY\t{pos}\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t1/1:40\t./.:0\t./.:0\t{dup_y}\t./.:0"
        );
    }
    fs::write(&vcf_path, &vcf).unwrap();
    fs::write(
        &samples_tsv,
        "sample\tsubject_id\tsex\nDAD\t1\tM\nMOM\t2\tF\nKID\t3\tF\nDUP\t4\tM\nROH_S\t5\tF\n",
    )
    .unwrap();
    fs::write(
        &ped_path,
        "FAM1\tDAD\t0\t0\t1\t1\nFAM1\tMOM\t0\t0\t2\t1\nFAM1\tKID\tDAD\tMOM\t2\t2\n",
    )
    .unwrap();

    init_and_ingest(&store, &vcf_path, Some(&samples_tsv));
    let s_str = store.to_str().unwrap();

    let qc_json = run_json(&[
        "qc",
        "--store",
        s_str,
        "--pedigree",
        ped_path.to_str().unwrap(),
        "--site-out",
        site_tsv.to_str().unwrap(),
        "--trio-out",
        trio_tsv.to_str().unwrap(),
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(qc_json["summary"]["samples"], 5);
    assert_eq!(qc_json["summary"]["autosomal_sites"], 41);
    assert_eq!(qc_json["summary"]["trios"], 1);
    assert_eq!(qc_json["summary"]["skipped_trios"], 0);
    assert!(
        qc_json["summary"]["kinship_pairs_above_threshold"]
            .as_u64()
            .unwrap()
            >= 1
    );

    let samples = qc_json["samples"].as_array().unwrap();
    let find = |n: &str| samples.iter().find(|s| s["sample"] == n).unwrap();
    assert_eq!(find("DAD")["sex_inferred"], "XY");
    assert_eq!(find("DAD")["sex_concordant"], "yes");
    assert_eq!(find("MOM")["sex_inferred"], "XX");
    assert_eq!(find("MOM")["sex_concordant"], "yes");
    // H4: XX female has call_rate == 1.0 & f_miss == 0.0 despite chrY sites!
    assert!((find("MOM")["call_rate"].as_f64().unwrap() - 1.0).abs() < 1e-9);
    assert!(find("MOM")["f_miss"].as_f64().unwrap().abs() < 1e-9);
    // M4: MOM has 20 autosomal biallelic hets + 1 multiallelic 1/2 het + 15 chrX hets = 36 (NOT 37)!
    assert_eq!(find("MOM")["n_het"], 36);
    // H8: DUP has 50% missingness vs DAD, yet jointly-called KING phi remains ~0.5 (> 0.45)!
    assert!(find("DAD")["max_kinship"].as_f64().unwrap() > 0.45);
    assert!(find("DUP")["max_kinship"].as_f64().unwrap() > 0.45);
    assert!(find("ROH_S")["f_roh"].as_f64().unwrap() > 0.9);
    assert!(find("ROH_S")["roh_segments"].as_u64().unwrap() >= 1);
    assert!(find("DAD")["ti_tv"].as_f64().unwrap() > 1.0);
    // H-1: non-PAR chrX counts haploid XY males as AN=1 (2*1 + 3*2 = 8) and excludes XY males
    // (both haploid and diploid-encoded `0/0`/`1/1`) from chrX HWE (`n_hom_ref+n_het+n_hom_alt==3`)!
    let sites = qc_json["sites"].as_array().unwrap();
    let find_site = |c: &str, p: u64| {
        sites
            .iter()
            .find(|s| s["chrom"] == c && s["pos"] == p)
            .unwrap()
    };
    let x_hap = find_site("chrX", 10_000_000);
    let x_dip = find_site("chrX", 10_010_000);
    assert_eq!(x_hap["an"], 8, "x_hap={x_hap}");
    assert_eq!(x_hap["ac"], 4, "x_hap={x_hap}");
    for x_site in [x_hap, x_dip] {
        let dip_n = x_site["n_hom_ref"].as_u64().unwrap()
            + x_site["n_het"].as_u64().unwrap()
            + x_site["n_hom_alt"].as_u64().unwrap();
        assert_eq!(dip_n, 3, "chrX HWE must be female-only: {x_site}");
    }
    // H-2 + H-3: chrY reports hwe_mid_p == null, females absent (not missing), DUP missing counted!
    let y_site = find_site("chrY", 5_000_000);
    assert!(y_site["hwe_mid_p"].is_null());
    assert_eq!(
        y_site["n_missing"], 1,
        "only XY DUP missing on chrY: {y_site}"
    );
    assert_eq!(
        y_site["n_called"], 1,
        "only XY DAD called on chrY: {y_site}"
    );
    // DUP had 20 missing autosomal sites + 1 missing chrY site = 21 total missing!
    assert_eq!(find("DUP")["n_missing"], 21);

    let trio = &qc_json["trios"][0];
    assert_eq!(trio["family"], "FAM1");
    assert_eq!(trio["child"], "KID");
    assert_eq!(trio["tested_sites"], 40);
    assert_eq!(trio["mendel_errors"], 1);

    let site_text = fs::read_to_string(&site_tsv).unwrap();
    assert!(site_text.starts_with("CHROM\tPOS\tREF\tALT\tAC\tAN\tAF"));
    assert!(site_text.lines().count() >= 41);
    assert!(
        fs::read_to_string(&trio_tsv)
            .unwrap()
            .contains("KID\tDAD\tMOM\t40\t1\t")
    );

    run_ok(&[
        "qc",
        "--store",
        s_str,
        "--out",
        qc_tsv.to_str().unwrap(),
        "--format",
        "tsv",
        "--plaintext",
    ]);
    let tsv_text = fs::read_to_string(&qc_tsv).unwrap();
    assert!(tsv_text.starts_with("SAMPLE\tN_SITES\tN_CALLED"));
    assert!(tsv_text.contains("ROH_S\t"));
}

#[test]
fn sparse_ld_matrix_export_tsv_coo_mtx_and_npz() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("ld_store");
    let vcf_path = dir.path().join("ld.vcf");

    let vcf = "\
##fileformat=VCFv4.3
##contig=<ID=chr1,length=1000000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\tS5\tS6\tS7\tS8\tS9\tS10\tS11\tS12
chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/0:40\t0/0:40\t0/0:40\t0/0:40\t0/1:40\t0/1:40\t0/1:40\t0/1:40\t1/1:40\t1/1:40\t1/1:40\t1/1:40
chr1\t2000\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/0:40\t0/0:40\t0/0:40\t0/0:40\t0/1:40\t0/1:40\t0/1:40\t0/1:40\t1/1:40\t1/1:40\t1/1:40\t1/1:40
chr1\t3000\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t1/1:40\t1/1:40\t1/1:40\t1/1:40\t0/1:40\t0/1:40\t0/1:40\t0/1:40\t0/0:40\t0/0:40\t0/0:40\t0/0:40
";
    fs::write(&vcf_path, vcf).unwrap();
    init_and_ingest(&store, &vcf_path, None);
    let s_str = store.to_str().unwrap();

    let tsv_out = dir.path().join("ld.tsv");
    let coo_out = dir.path().join("ld.coo");
    let mtx_out = dir.path().join("ld.mtx");
    let npz_out = dir.path().join("ld.npz");

    let ld_export = |out: &std::path::Path, extra: &[&str]| {
        let mut args = vec![
            "ld",
            "--store",
            s_str,
            "--export-matrix",
            out.to_str().unwrap(),
            "--plaintext",
        ];
        args.extend_from_slice(extra);
        run_json(&args)
    };
    let r_tsv = ld_export(&tsv_out, &["--matrix-min-r2", "0.5"]);
    assert_eq!(r_tsv["matrix_sites"], 3);
    assert_eq!(r_tsv["matrix_entries"], 3);
    let tsv_text = fs::read_to_string(&tsv_out).unwrap();
    assert!(tsv_text.contains("1.000000\t1.000000\t12"));
    assert!(tsv_text.contains("-1.000000\t1.000000\t12"));

    ld_export(&coo_out, &["--matrix-min-r2", "0.5"]);
    let coo_text = fs::read_to_string(&coo_out).unwrap();
    assert!(coo_text.contains("0\t1\t1.000000\t1.000000\t12"));
    assert!(coo_text.contains("0\t2\t-1.000000\t1.000000\t12"));

    ld_export(&mtx_out, &["--include-diagonal"]);
    let mtx_text = fs::read_to_string(&mtx_out).unwrap();
    assert!(mtx_text.starts_with("%%MatrixMarket matrix coordinate real symmetric"));
    assert!(mtx_text.contains("3 3 6\n"));
    assert!(mtx_text.contains("2 1 1.000000"));
    assert!(mtx_text.contains("3 1 -1.000000"));

    let r_npz = ld_export(&npz_out, &["--include-diagonal"]);
    assert_eq!(r_npz["matrix_format"], "npz");
    let npz_bytes = fs::read(&npz_out).unwrap();
    assert!(npz_bytes.starts_with(b"PK\x03\x04"));
    assert!(npz_bytes.windows(10).any(|w| w == b"format.npy"));
    assert!(npz_bytes.windows(8).any(|w| w == b"data.npy"));
    assert!(npz_bytes.windows(6).any(|w| w == b"\x93NUMPY"));
}

#[test]
fn oadp_pca_and_ancestry_projection_mitigates_shrinkage_bias() {
    let dir = tempfile::tempdir().unwrap();
    let ref_store = dir.path().join("ref_store");
    let tgt_store = dir.path().join("tgt_store");
    let ref_vcf = dir.path().join("ref.vcf");
    let tgt_vcf = dir.path().join("tgt.vcf");
    let labels_path = dir.path().join("labels.tsv");
    let ref_pcs = dir.path().join("ref_pcs.tsv");
    let loadings_path = dir.path().join("loadings.tsv");
    let proj_uncorr = dir.path().join("proj_uncorr.tsv");
    let proj_oadp = dir.path().join("proj_oadp.tsv");
    let anc_out = dir.path().join("ancestry_oadp.tsv");

    let mut ref_text = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=10000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    let mut tgt_text = ref_text.clone();
    let mut labels = String::from("sample\tancestry\tpopulation\n");
    for i in 0..20_usize {
        let (pop, sub) = if i < 10 {
            ("EUR", "CEU")
        } else {
            ("AFR", "YRI")
        };
        let _ = write!(ref_text, "\tREF{i}");
        let _ = writeln!(labels, "REF{i}\t{pop}\t{sub}");
    }
    ref_text.push('\n');
    for i in 0..4_usize {
        let _ = write!(tgt_text, "\tTGT{i}");
    }
    tgt_text.push('\n');

    let mut state = 0x5EED_CAFE_BABE_1234_u64;
    let mut next_u64 = || -> u64 {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        state
    };
    let mut draw_gt = |p_alt: f64| -> &'static str {
        let a1 = (f64::from(u32::try_from(next_u64() >> 32).unwrap()) / 4_294_967_296.0) < p_alt;
        let a2 = (f64::from(u32::try_from(next_u64() >> 32).unwrap()) / 4_294_967_296.0) < p_alt;
        match (a1, a2) {
            (false, false) => "0/0:40",
            (true, false) | (false, true) => "0/1:40",
            (true, true) => "1/1:40",
        }
    };
    for m in 0..180_u32 {
        let pos = 10_000 + m * 50_000;
        let (p_eur, p_afr) = if m % 2 == 0 {
            (0.75, 0.25)
        } else {
            (0.25, 0.75)
        };
        let _ = write!(ref_text, "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:GQ");
        let _ = write!(tgt_text, "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:GQ");
        for i in 0..20_usize {
            let _ = write!(
                ref_text,
                "\t{}",
                draw_gt(if i < 10 { p_eur } else { p_afr })
            );
        }
        for i in 0..4_usize {
            let _ = write!(tgt_text, "\t{}", draw_gt(if i < 2 { p_eur } else { p_afr }));
        }
        ref_text.push('\n');
        tgt_text.push('\n');
    }
    fs::write(&ref_vcf, &ref_text).unwrap();
    fs::write(&tgt_vcf, &tgt_text).unwrap();
    fs::write(&labels_path, &labels).unwrap();

    init_and_ingest(&ref_store, &ref_vcf, None);
    init_and_ingest(&tgt_store, &tgt_vcf, None);

    run_json(&[
        "pca",
        "--store",
        ref_store.to_str().unwrap(),
        "--components",
        "2",
        "--indep-pairwise",
        "10kb",
        "1",
        "0.99",
        "--min-maf",
        "0.05",
        "--out",
        ref_pcs.to_str().unwrap(),
        "--loadings",
        loadings_path.to_str().unwrap(),
        "--labels",
        labels_path.to_str().unwrap(),
        "--plaintext",
    ]);
    run_json(&[
        "pca",
        "--store",
        tgt_store.to_str().unwrap(),
        "--project",
        loadings_path.to_str().unwrap(),
        "--uncorrected",
        "--out",
        proj_uncorr.to_str().unwrap(),
        "--plaintext",
    ]);
    let oadp_status = run_json(&[
        "pca",
        "--store",
        tgt_store.to_str().unwrap(),
        "--project",
        loadings_path.to_str().unwrap(),
        "--oadp",
        "--out",
        proj_oadp.to_str().unwrap(),
        "--plaintext",
    ]);
    assert_eq!(oadp_status["projected"]["method"], "oadp");

    let parse_pc1 = |path: &std::path::Path| -> Vec<f64> {
        fs::read_to_string(path)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| l.split('\t').nth(1).unwrap().parse::<f64>().unwrap())
            .collect()
    };
    let mean_abs = |vals: &[f64]| -> f64 {
        vals.iter().map(|x| x.abs()).sum::<f64>() / f64::from(u32::try_from(vals.len()).unwrap())
    };
    let mean_ref_abs = mean_abs(&parse_pc1(&ref_pcs));
    let mean_uncorr_abs = mean_abs(&parse_pc1(&proj_uncorr));
    let mean_oadp_abs = mean_abs(&parse_pc1(&proj_oadp));
    assert!(mean_oadp_abs > mean_uncorr_abs);
    assert!((mean_oadp_abs - mean_ref_abs).abs() < (mean_uncorr_abs - mean_ref_abs).abs());

    let anc_json = run_json(&[
        "ancestry",
        "--store",
        tgt_store.to_str().unwrap(),
        "--reference",
        loadings_path.to_str().unwrap(),
        "--components",
        "1",
        "--oadp",
        "--out",
        anc_out.to_str().unwrap(),
        "--plaintext",
    ]);
    assert_eq!(anc_json["projected"]["method"], "oadp");
    let anc_text = fs::read_to_string(&anc_out).unwrap();
    for (s, g) in [
        ("TGT0", "EUR"),
        ("TGT1", "EUR"),
        ("TGT2", "AFR"),
        ("TGT3", "AFR"),
    ] {
        assert!(
            anc_text.contains(&format!("{s}\t{g}\t")),
            "ancestry:\n{anc_text}"
        );
    }

    let qc_anc = run_json(&[
        "qc",
        "--store",
        tgt_store.to_str().unwrap(),
        "--ancestry-reference",
        loadings_path.to_str().unwrap(),
        "--format",
        "json",
        "--plaintext",
    ]);
    let t0 = qc_anc["samples"]
        .as_array()
        .unwrap()
        .iter()
        .find(|s| s["sample"] == "TGT0")
        .unwrap();
    assert_eq!(t0["ancestry"], "EUR");
}

#[test]
fn pca_and_qc_support_where_bed_and_exclude_gl_decoy_contigs_by_default() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("wes_decoy_store");
    let vcf_path = dir.path().join("wes_decoy.vcf");
    let bed_path = dir.path().join("targets.bed");
    let pca_default = dir.path().join("pca_default.tsv");
    let pca_where = dir.path().join("pca_where.tsv");
    let pca_all = dir.path().join("pca_all.tsv");

    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=2000000>\n\
         ##contig=<ID=GL000220.1,length=200000>\n\
         ##FILTER=<ID=LowQual,Description=\"Off-target low qual\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..10_usize {
        let _ = write!(vcf, "\tS{i}");
    }
    vcf.push('\n');
    let patterns = [
        "0/0:40", "0/0:40", "0/1:40", "0/1:40", "0/1:40", "0/1:40", "1/1:40", "1/1:40", "0/0:40",
        "1/1:40",
    ];
    for (chrom, base, step, filt, off, r, a) in [
        ("chr1", 1_000_u32, 20_000_u32, "PASS", 0_usize, "A", "G"),
        ("chr1", 500_000, 20_000, "LowQual", 3, "C", "T"),
        ("GL000220.1", 1_000, 10_000, "PASS", 5, "G", "A"),
    ] {
        for i in 0..10_u32 {
            let pos = base + i * step;
            let _ = write!(vcf, "{chrom}\t{pos}\t.\t{r}\t{a}\t50\t{filt}\t.\tGT:GQ");
            for s in 0..10_usize {
                let g = patterns[(s + off + usize::try_from(i).unwrap()) % patterns.len()];
                let _ = write!(vcf, "\t{g}");
            }
            vcf.push('\n');
        }
    }
    fs::write(&vcf_path, &vcf).unwrap();
    fs::write(&bed_path, "chr1\t0\t250000\n").unwrap();
    init_and_ingest(&store, &vcf_path, None);
    let s_str = store.to_str().unwrap();

    let run_pca = |out: &std::path::Path, extra: &[&str]| {
        let mut args = vec![
            "pca",
            "--store",
            s_str,
            "--components",
            "2",
            "--indep-pairwise",
            "1kb",
            "1",
            "0.99",
            "--min-maf",
            "0.05",
            "--out",
            out.to_str().unwrap(),
            "--plaintext",
        ];
        args.extend_from_slice(extra);
        run_json(&args)
    };
    assert_eq!(run_pca(&pca_default, &[])["usable_sites"], 20);
    assert_eq!(run_pca(&pca_all, &["--all-contigs"])["usable_sites"], 30);
    assert_eq!(
        run_pca(
            &pca_where,
            &["--where", "af >= 0.05", "--bed", bed_path.to_str().unwrap()]
        )["usable_sites"],
        10
    );

    let qc_def = run_json(&["qc", "--store", s_str, "--format", "json", "--plaintext"]);
    assert_eq!(qc_def["summary"]["autosomal_sites"], 20);
    let qc_bed = run_json(&[
        "qc",
        "--store",
        s_str,
        "--where",
        "af >= 0.05",
        "--bed",
        bed_path.to_str().unwrap(),
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(qc_bed["summary"]["autosomal_sites"], 10);

    // M5: --oadp without --project and --project with --regions must be rejected cleanly.
    let p_def = pca_default.to_str().unwrap();
    let p_all = pca_all.to_str().unwrap();
    for bad_args in [
        vec![
            "pca",
            "--store",
            s_str,
            "--oadp",
            "--out",
            p_def,
            "--plaintext",
        ],
        vec![
            "pca",
            "--store",
            s_str,
            "--project",
            p_def,
            "--regions",
            "chr1",
            "--out",
            p_all,
            "--plaintext",
        ],
    ] {
        let res = Command::new(warptile_bin())
            .args(bad_args)
            .output()
            .unwrap();
        assert!(!res.status.success());
    }
}
