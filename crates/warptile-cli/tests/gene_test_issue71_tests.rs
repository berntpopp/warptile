//! End-to-end integration tests for Issue #71 (`gene-test`: `--recessive-compound-het`
//! production `phased_hap` population, missingness imputation, biallelic carrier tallies, and
//! `--staar-weights` pre-collapse weighting on `MAC <= 10` genes + noncoding `--mask-bed`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::process::Command;

use serde_json::Value;

type Row = BTreeMap<String, String>;

struct Store(tempfile::TempDir);

impl Store {
    fn new() -> Self {
        let s = Self(tempfile::tempdir().unwrap());
        s.run("init", &["--plaintext"]);
        s
    }

    fn path(&self, name: &str) -> String {
        self.0.path().join(name).display().to_string()
    }

    fn write(&self, name: &str, text: &str) -> String {
        let p = self.0.path().join(name);
        std::fs::write(&p, text).unwrap();
        p.display().to_string()
    }

    fn run(&self, command: &str, args: &[&str]) -> Value {
        let out = Command::new(env!("CARGO_BIN_EXE_warptile"))
            .arg(command)
            .arg("--store")
            .arg(self.path("store"))
            .args(args)
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{command} {args:?}: {stderr}");
        serde_json::from_slice(&out.stdout).unwrap()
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

fn vcf_header(n: usize) -> String {
    let mut out = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=240000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..n {
        let _ = write!(out, "\tS{i:03}");
    }
    out.push('\n');
    out
}

#[test]
fn recessive_compound_het_populates_phased_hap_excludes_cis_and_tallies_biallelic_carriers() {
    // 100 subjects: S000..S050 cases, S050..S100 controls.
    // Two rare phased variants in GENE_REC (MAC <= 25 each):
    // - S000..S010 (10 cases): confirmed trans (`1|0` at v1, `0|1` at v2) -> biallelic!
    // - S050..S060 (10 controls): confirmed cis (`1|0` at v1, `1|0` at v2) -> MUST be excluded!
    // - S060..S075 (15 controls): monoallelic het (`0|1` at v1 only) -> MUST NOT count as carriers!
    // - S010..S012 (2 cases): missing (`./.`) at v2 and `0|1` at v1 -> imputed fractional dosage,
    //   NOT counted as observed biallelic carriers.
    let n = 100_usize;
    let store = Store::new();
    let mut vcf = vcf_header(n);

    // Variant 1 at pos 1000
    let _ = write!(vcf, "chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:GQ");
    for s in 0..n {
        let gt = match s {
            0..10 | 50..60 => "1|0:50",
            10..12 | 60..75 => "0|1:50",
            _ => "0|0:50",
        };
        let _ = write!(vcf, "\t{gt}");
    }
    vcf.push('\n');

    // Variant 2 at pos 1200
    let _ = write!(vcf, "chr1\t1200\t.\tC\tT\t50\tPASS\t.\tGT:GQ");
    for s in 0..n {
        let gt = match s {
            0..10 => "0|1:50",
            10..12 => "./.:0",
            50..60 => "1|0:50",
            _ => "0|0:50",
        };
        let _ = write!(vcf, "\t{gt}");
    }
    vcf.push('\n');

    let vcf_path = store.write("phased.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--plaintext"]);

    let ann = "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\n\
               chr1\t1000\tA\tG\tGENE_REC\tHIGH\n\
               chr1\t1200\tC\tT\tGENE_REC\tHIGH\n";
    let ann_path = store.write("ann.tsv", ann);
    store.run("annotate", &["--input", &ann_path, "--plaintext"]);

    let mut pheno = String::from("SAMPLE\tCASE\n");
    for s in 0..n {
        let _ = writeln!(pheno, "S{s:03}\t{}", usize::from(s < 50));
    }
    let pheno_path = store.write("pheno.tsv", &pheno);
    let out_path = store.path("rec.tsv");

    store.run(
        "gene-test",
        &[
            "--plaintext",
            "--phenotypes",
            &pheno_path,
            "--case-control",
            "--recessive-compound-het",
            "--mask",
            "lof=HIGH",
            "--max-af",
            "0.5",
            "--out",
            &out_path,
        ],
    );

    let rows = read_tsv(&out_path);
    assert_eq!(rows.len(), 1, "{rows:?}");
    let row = &rows[0];
    assert_eq!(row["GENE"], "GENE_REC");
    // Only the 10 confirmed trans cases count as biallelic carriers; cis controls (10) and
    // monoallelic controls (15) are both excluded from biallelic carriers (`#71`).
    assert_eq!(row["CARRIERS_CASES"], "10", "{row:?}");
    assert_eq!(row["CARRIERS_CONTROLS"], "0", "{row:?}");
    let p_burden: f64 = row["P_BURDEN"].parse().unwrap();
    assert!(
        p_burden < 1e-3,
        "confirmed trans cases vs excluded cis controls must yield strong signal: {row:?}"
    );
}

#[test]
#[allow(clippy::too_many_lines)]
fn staar_weights_boosts_mac_le_10_gene_and_loads_noncoding_bed_scores() {
    // 200 subjects with quantitative trait.
    // GENE_UR has 5 ultra-rare variants (MAC = 6 each, ALL <= collapse_copies = 10):
    // - v0 (pos 10000): strongly causal (+4.0), high CADD = 35.0
    // - v1..v4 (pos 10100..10400): neutral, low CADD = 1.0
    // Also a noncoding enhancer variant at pos 20000 with empty GENE row in annotation table,
    // linked to GENE_NC via `--mask-bed`, plus two neutral noncoding variants at 20100..20200.
    let n = 200_usize;
    let store = Store::new();
    let mut vcf = vcf_header(n);

    // 5 coding ultra-rare variants in GENE_UR (MAC=6 each)
    for v in 0..5_usize {
        let pos = 10_000 + v * 100;
        let _ = write!(vcf, "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:GQ");
        for s in 0..n {
            let carries = s >= v * 6 && s < (v + 1) * 6;
            let _ = write!(vcf, "\t{}", if carries { "0/1:50" } else { "0/0:50" });
        }
        vcf.push('\n');
    }

    // 3 noncoding ultra-rare variants (MAC=6 each) for GENE_NC via --mask-bed (no coding gene row!)
    for v in 0..3_usize {
        let pos = 20_000 + v * 100;
        let _ = write!(vcf, "chr1\t{pos}\t.\tC\tT\t50\tPASS\t.\tGT:GQ");
        for s in 0..n {
            let carries = s >= 40 + v * 6 && s < 40 + (v + 1) * 6;
            let _ = write!(vcf, "\t{}", if carries { "0/1:50" } else { "0/0:50" });
        }
        vcf.push('\n');
    }

    let vcf_path = store.write("ur.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--plaintext"]);

    // Annotation TSV: GENE_UR variants have coding gene rows; noncoding variants at 20000..20200
    // have empty GENE (`.`) and allele-level CADD / CADD_FLAT scores!
    let ann = "\
CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\tCADD\tCADD_FLAT\n\
chr1\t10000\tA\tG\tGENE_UR\tMODERATE\t35.0\t10.0\n\
chr1\t10100\tA\tG\tGENE_UR\tMODERATE\t1.0\t10.0\n\
chr1\t10200\tA\tG\tGENE_UR\tMODERATE\t1.0\t10.0\n\
chr1\t10300\tA\tG\tGENE_UR\tMODERATE\t1.0\t10.0\n\
chr1\t10400\tA\tG\tGENE_UR\tMODERATE\t1.0\t10.0\n\
chr1\t20000\tC\tT\t.\tMODIFIER\t35.0\t10.0\n\
chr1\t20100\tC\tT\t.\tMODIFIER\t1.0\t10.0\n\
chr1\t20200\tC\tT\t.\tMODIFIER\t1.0\t10.0\n";
    let ann_path = store.write("ann.tsv", ann);
    store.run(
        "annotate",
        &[
            "--input",
            &ann_path,
            "--fields",
            "CADD,CADD_FLAT",
            "--plaintext",
        ],
    );

    let enh_bed = store.write("enh.bed", "chr1\t19900\t20500\tGENE_NC\n");

    let mut pheno_qt = String::from("SAMPLE\tQT\n");
    let mut pheno_bin = String::from("SAMPLE\tBIN\n");
    for s in 0..n {
        let noise = (((s as f64 + 1.0) * 12.9898).sin() * 43_758.545).fract() * 0.4;
        let boost = if s < 6 || (40..46).contains(&s) {
            4.0
        } else {
            0.0
        };
        let is_case = usize::from(s < 6 || (40..46).contains(&s) || s.is_multiple_of(15));
        let _ = writeln!(pheno_qt, "S{s:03}\t{:.6}", boost + noise);
        let _ = writeln!(pheno_bin, "S{s:03}\t{is_case}");
    }
    let pheno_path = store.write("pheno_qt.tsv", &pheno_qt);
    let bin_pheno_path = store.write("pheno_bin.tsv", &pheno_bin);

    let out_info = store.path("staar_info.tsv");
    let out_flat = store.path("staar_flat.tsv");
    for (field, out) in [("CADD", &out_info), ("CADD_FLAT", &out_flat)] {
        store.run(
            "gene-test",
            &[
                "--plaintext",
                "--phenotypes",
                &pheno_path,
                "--mask",
                "missense=MODERATE",
                "--mask-bed",
                &format!("enh={enh_bed}"),
                "--collapse-copies",
                "10",
                "--staar-weights",
                field,
                "--max-af",
                "0.1",
                "--out",
                out,
            ],
        );
    }

    let rows_info = read_tsv(&out_info);
    let rows_flat = read_tsv(&out_flat);

    // 1. Ultra-rare-only coding gene (all 5 alleles have MAC = 6 <= 10): informative CADD MUST
    // strictly outperform flat weights (previously a 100% no-op!).
    let ur_info = rows_info
        .iter()
        .find(|r| r["GENE"] == "GENE_UR" && r["TRAIT"] == "QT")
        .unwrap();
    let ur_flat = rows_flat
        .iter()
        .find(|r| r["GENE"] == "GENE_UR" && r["TRAIT"] == "QT")
        .unwrap();
    assert_eq!(ur_info["ALLELES"], "5");
    assert_eq!(ur_info["COLLAPSED"], "5");
    let p_ur_info: f64 = ur_info["P_STAAR_O"].parse().unwrap();
    let p_ur_flat: f64 = ur_flat["P_STAAR_O"].parse().unwrap();
    assert!(
        p_ur_info < p_ur_flat * 0.05,
        "informative STAAR weights on MAC<=10 gene must not be a no-op: info={p_ur_info:.3e} flat={p_ur_flat:.3e}"
    );

    // 2. Noncoding `--mask-bed` gene with empty coding gene rows: allele-level CADD must be loaded
    // via `window.number(field_idx, site_idx, None)` and strictly outperform flat weights!
    let nc_info = rows_info
        .iter()
        .find(|r| r["GENE"] == "GENE_NC" && r["TRAIT"] == "QT")
        .unwrap();
    let nc_flat = rows_flat
        .iter()
        .find(|r| r["GENE"] == "GENE_NC" && r["TRAIT"] == "QT")
        .unwrap();
    assert_eq!(nc_info["ALLELES"], "3");
    let p_nc_info: f64 = nc_info["P_STAAR_O"].parse().unwrap();
    let p_nc_flat: f64 = nc_flat["P_STAAR_O"].parse().unwrap();
    assert!(
        p_nc_info < p_nc_flat * 0.1,
        "noncoding --mask-bed STAAR weights must be loaded: info={p_nc_info:.3e} flat={p_nc_flat:.3e}"
    );

    // 3. Binary `--spa --staar-weights` strong hit (`p_spa < 0.01`): skips wasted Firth solves
    // while returning finite calibrated `P_STAAR_O`.
    let out_bin = store.path("staar_bin.tsv");
    store.run(
        "gene-test",
        &[
            "--plaintext",
            "--phenotypes",
            &bin_pheno_path,
            "--case-control",
            "--spa",
            "--mask",
            "missense=MODERATE",
            "--staar-weights",
            "CADD",
            "--max-af",
            "0.1",
            "--out",
            &out_bin,
        ],
    );
    let bin_rows = read_tsv(&out_bin);
    let bin_ur = bin_rows
        .iter()
        .find(|r| r["GENE"] == "GENE_UR" && r["TRAIT"] == "BIN")
        .unwrap();
    let p_bin: f64 = bin_ur["P_STAAR_O"].parse().unwrap();
    assert!(p_bin.is_finite() && p_bin < 1e-2, "{bin_ur:?}");
}

#[test]
#[allow(clippy::too_many_lines)]
fn issue71_b2_h3_m2_cross_ps_stays_biallelic_zero_obs_skips_and_two_gene_no_score_leak() {
    // B2: Read-backed phased VCF declaring `##FORMAT=<ID=PS,...>`:
    //   - S000..S010 (10 cases) carry `0|1` at v1 (PS=100) and `0|1` at v2 (PS=200) -> DIFFERENT PS
    //     blocks with same hap bit! Must NOT be falsely excluded as cis; stays biallelic!
    // H3: GENE_MISS has case-only `./.` at v4 and monoallelic het at v3 -> 0 observed biallelic
    //     carriers! Must emit `CARRIERS_CASES=0`, `CARRIERS_CONTROLS=0`, `BETA=NA`, `P=NA`.
    // M2: 2-gene site (pos 5000) annotated for both GENE_SCORE (CADD=40.0) and GENE_NOSCORE
    //     (CADD=NA). `GENE_NOSCORE` must NOT inherit `GENE_SCORE`'s CADD=40.0 score!
    let n = 80_usize;
    let store = Store::new();
    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=240000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..n {
        let _ = write!(vcf, "\tS{i:03}");
    }
    vcf.push('\n');

    for &(pos, ps) in &[(1000_u32, 100_u32), (1200, 200)] {
        let _ = write!(vcf, "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:GQ:PS");
        for s in 0..n {
            let cell = if s < 10 {
                format!("0|1:50:{ps}")
            } else {
                "0|0:50:.".to_owned()
            };
            let _ = write!(vcf, "\t{cell}");
        }
        vcf.push('\n');
    }

    let _ = write!(vcf, "chr1\t3000\t.\tC\tT\t50\tPASS\t.\tGT:GQ:PS");
    for s in 0..n {
        let cell = if s < 2 { "0/1:50:." } else { "0/0:50:." };
        let _ = write!(vcf, "\t{cell}");
    }
    vcf.push('\n');
    let _ = write!(vcf, "chr1\t3200\t.\tC\tT\t50\tPASS\t.\tGT:GQ:PS");
    for s in 0..n {
        let cell = if s < 4 {
            "./.:0:."
        } else if s == 40 {
            "0/1:50:."
        } else {
            "0/0:50:."
        };
        let _ = write!(vcf, "\t{cell}");
    }
    vcf.push('\n');

    for &(pos, lo, hi) in &[(5000_u32, 0_usize, 10_usize), (5200, 40, 48)] {
        let _ = write!(vcf, "chr1\t{pos}\t.\tG\tA\t50\tPASS\t.\tGT:GQ:PS");
        for s in 0..n {
            let cell = if (lo..hi).contains(&s) {
                "0/1:50:."
            } else {
                "0/0:50:."
            };
            let _ = write!(vcf, "\t{cell}");
        }
        vcf.push('\n');
    }

    let vcf_path = store.write("b2_h3_m2.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--plaintext"]);

    let ann = "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\tCADD\n\
               chr1\t1000\tA\tG\tGENE_PS\tHIGH\t25.0\n\
               chr1\t1200\tA\tG\tGENE_PS\tHIGH\t25.0\n\
               chr1\t3000\tC\tT\tGENE_MISS\tHIGH\t25.0\n\
               chr1\t3200\tC\tT\tGENE_MISS\tHIGH\t25.0\n\
               chr1\t5000\tG\tA\tGENE_SCORE\tHIGH\t40.0\n\
               chr1\t5000\tG\tA\tGENE_NOSCORE\tHIGH\tNA\n\
               chr1\t5200\tG\tA\tGENE_SCORE\tHIGH\t0.01\n\
               chr1\t5200\tG\tA\tGENE_NOSCORE\tHIGH\t0.01\n";
    let ann_path = store.write("ann_b2.tsv", ann);
    store.run(
        "annotate",
        &["--input", &ann_path, "--fields", "CADD", "--plaintext"],
    );

    let mut pheno = String::from("SAMPLE\tCASE\n");
    for s in 0..n {
        let _ = writeln!(pheno, "S{s:03}\t{}", usize::from(s < 40));
    }
    let pheno_path = store.write("pheno_b2.tsv", &pheno);

    let rec_out = store.path("rec_b2.tsv");
    store.run(
        "gene-test",
        &[
            "--plaintext",
            "--phenotypes",
            &pheno_path,
            "--case-control",
            "--recessive-compound-het",
            "--genes",
            "GENE_PS,GENE_MISS",
            "--mask",
            "lof=HIGH",
            "--max-af",
            "0.5",
            "--out",
            &rec_out,
        ],
    );
    let rec_rows = read_tsv(&rec_out);
    let ps_row = rec_rows.iter().find(|r| r["GENE"] == "GENE_PS").unwrap();
    assert_eq!(
        ps_row["CARRIERS_CASES"], "10",
        "B2: cross-PS 0|1 pairs must stay biallelic, not excluded as cis: {ps_row:?}"
    );
    let miss_row = rec_rows.iter().find(|r| r["GENE"] == "GENE_MISS").unwrap();
    assert_eq!(miss_row["CARRIERS_CASES"], "0");
    assert_eq!(miss_row["CARRIERS_CONTROLS"], "0");
    assert_eq!(
        miss_row["BETA"], "NA",
        "H3: zero observed biallelic carriers must not emit BETA from missingness: {miss_row:?}"
    );
    assert_eq!(miss_row["P_BURDEN"], "NA");
    assert_eq!(miss_row["P"], "NA");

    let staar_out = store.path("staar_m2.tsv");
    store.run(
        "gene-test",
        &[
            "--plaintext",
            "--phenotypes",
            &pheno_path,
            "--case-control",
            "--genes",
            "GENE_SCORE,GENE_NOSCORE",
            "--mask",
            "lof=HIGH",
            "--max-af",
            "0.5",
            "--collapse-copies",
            "10",
            "--staar-weights",
            "CADD:phred",
            "--out",
            &staar_out,
        ],
    );
    let staar_rows = read_tsv(&staar_out);
    let p_score: f64 = staar_rows
        .iter()
        .find(|r| r["GENE"] == "GENE_SCORE")
        .unwrap()["P_STAAR_O"]
        .parse()
        .unwrap();
    let p_noscore: f64 = staar_rows
        .iter()
        .find(|r| r["GENE"] == "GENE_NOSCORE")
        .unwrap()["P_STAAR_O"]
        .parse()
        .unwrap();
    assert!(
        p_score < p_noscore * 0.5,
        "M2: GENE_NOSCORE leaked GENE_SCORE's CADD score ({p_score:.4e} vs {p_noscore:.4e})"
    );
}

#[test]
fn alleles_without_a_result_of_firths_test_are_counted() {
    let store = Store::new();
    let mut vcf = vcf_header(60);
    for site in 1..=4 {
        let _ = write!(vcf, "chr1\t{site}000\t.\tA\tG\t50\tPASS\t.\tGT:GQ");
        for i in 0..60 {
            let call = if i % (site + 4) == 1 { "0/1" } else { "0/0" };
            let _ = write!(vcf, "\t{call}:99");
        }
        vcf.push('\n');
    }
    let vcf = store.write("in.vcf", &vcf);
    store.run("ingest", &["--plaintext", "--input", &vcf]);
    // Firth's test finds no maximum for the extreme value of one of the three cases.
    let (mut traits, mut covariates) = ("S\tT\n".to_owned(), "S\tc\n".to_owned());
    for i in 0..60 {
        let _ = writeln!(traits, "S{i:03}\t{}", u8::from(i < 3));
        let value = if i == 0 { 1_000_000 } else { i * 37 % 61 };
        let _ = writeln!(covariates, "S{i:03}\t{value}");
    }
    let traits = store.write("traits.tsv", &traits);
    let covariates = store.write("covariates.tsv", &covariates);
    let regions = store.write("regions.bed", "chr1\t0\t5000\tR\n");
    let out = store.path("out.tsv");
    let args = [
        ["--phenotypes", &traits],
        ["--regions", &regions],
        ["--max-af", "0.5"],
        ["--collapse-copies", "0"],
        ["--out", &out],
    ]
    .concat();
    for (more, failed) in [(&["--covariates", &covariates][..], 5), (&[], 0)] {
        let args = [&["--plaintext", "--case-control"], &args[..], more].concat();
        let status = store.run("gene-test", &args);
        assert_eq!(status["failed_firth_fits"], failed, "{status}");
        let row = &read_tsv(&out)[0];
        assert_eq!(row["ALLELES"], "4");
        assert_eq!(row["P_SKAT"] == "NA", failed > 0, "{row:?}");
    }
    let args = ["--phenotypes", &traits, "--covariates", &covariates];
    let args = [&args[..], &["--plaintext", "--case-control", "--out", &out]].concat();
    let status = store.run("gwas", &args);
    assert_eq!(status["failed_firth_fits"], 4, "{status}");
    let rows = read_tsv(&out);
    assert!(
        rows.iter()
            .all(|row| row["TEST"] == "NA_FIRTH" && row["P"] == "NA")
    );
}
