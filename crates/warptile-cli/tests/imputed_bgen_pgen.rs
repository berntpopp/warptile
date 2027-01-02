//! Integration tests for #24: UKB BGEN v1.2 (zlib + uncompressed + Zstd) and PLINK 2 PGEN
//! (`0x02`/`0x03`/`0x10`) dosage ingestion into sparse-residual WDSG/WDOS with `MaCH` INFO (`R2`)
//! propagation into `gwas` and `prs`.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::format_push_string
)]

mod common;

use std::collections::BTreeMap;
use std::fs;

use common::Store;
use warptile_core::{ContigId, FieldId, LocalSubjectId, SubjectStripeId, WindowId};
use warptile_io::{
    BgenCompression, BgenGenotypeProb, BgenVariantRecord, DEFAULT_RESIDUAL_THRESHOLD, PgenGenotype,
    bgen_to_dosage_column, mach_info_r2, pgen_to_dosage_column, read_bgen_v12,
    write_bgen_v12_with_compression, write_pgen_dosage_0x03, write_pgen_dosage_0x10,
    write_pgen_fixed_0x02,
};

type Rows = Vec<BTreeMap<String, String>>;

fn parse_tsv(text: &str) -> Rows {
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|line| {
            header
                .iter()
                .zip(line.split('\t'))
                .map(|(h, v)| ((*h).to_owned(), v.to_owned()))
                .collect()
        })
        .collect()
}

fn assert_close(found: &str, expected: &str, tol: f64, ctx: &str) {
    if expected == "NA" {
        assert_eq!(found, "NA", "{ctx}");
        return;
    }
    let a: f64 = found.parse().unwrap();
    let b: f64 = expected.parse().unwrap();
    assert!(
        (a - b).abs() <= tol.max(tol * b.abs()),
        "{ctx}: got {a}, expected {b} (tol {tol})"
    );
}

type SyntheticVariant = (
    String,
    u32,
    String,
    String,
    String,
    Vec<Option<f64>>,
    Vec<Option<[f64; 3]>>,
);

struct SyntheticCohort {
    samples: Vec<String>,
    /// `(contig, pos_1based, rsid, ref, alt, dosages, probs_3)`
    variants: Vec<SyntheticVariant>,
    phenotypes_tsv: String,
    weights_tsv: String,
    samples_tsv: String,
    oxford_sample: String,
    vcf_text: String,
    pvar_text: String,
    psam_text: String,
}

#[allow(clippy::too_many_lines)]
fn make_cohort() -> SyntheticCohort {
    let n = 36_usize;
    let samples: Vec<String> = (0..n).map(|i| format!("UKB_{i:03}")).collect();
    let mut samples_tsv = String::from("sample\tsubject_id\tsex\n");
    let mut oxford_sample = String::from("ID_1 ID_2 missing sex\n0 0 0 D\n");
    let mut psam_text = String::from("#IID\tSEX\n");
    for (i, s) in samples.iter().enumerate() {
        let sex_ch = if i % 2 == 0 { "F" } else { "M" };
        let sex_num = if i % 2 == 0 { 2 } else { 1 };
        samples_tsv.push_str(&format!("{s}\t{}\t{sex_ch}\n", i + 1));
        oxford_sample.push_str(&format!("{s} {s} 0 {sex_num}\n"));
        psam_text.push_str(&format!("{s}\t{sex_num}\n"));
    }

    let specs = [
        ("chr1", 10_000_u32, "rs10", "A", "G", 0_usize),
        ("chr1", 25_000_u32, "rs25", "C", "T", 1_usize),
        ("chr1", 42_000_u32, "rs42", "G", "A", 2_usize),
        ("chr1", 80_000_u32, "rs80", "T", "C", 3_usize),
    ];

    let mut variants = Vec::new();
    for (contig, pos, rsid, ref_a, alt_a, seed) in specs {
        let mut ds_vec = Vec::with_capacity(n);
        let mut pr_vec = Vec::with_capacity(n);
        for i in 0..n {
            if (i + seed) % 17 == 16 {
                ds_vec.push(None);
                pr_vec.push(None);
                continue;
            }
            // Mix of near-exact hardcalls (omitted by sparse-residual WDSG) and uncertain dosages.
            let probs = match (i * 5 + seed * 3) % 6 {
                0 => [0.998_f64, 0.002, 0.000],
                1 => [0.750, 0.230, 0.020],
                2 => [0.001, 0.998, 0.001],
                3 => [0.150, 0.620, 0.230],
                4 => [0.050, 0.250, 0.700],
                _ => [0.000, 0.002, 0.998],
            };
            let ds = probs[1] + 2.0 * probs[2];
            ds_vec.push(Some(ds));
            pr_vec.push(Some(probs));
        }
        variants.push((
            contig.to_owned(),
            pos,
            rsid.to_owned(),
            ref_a.to_owned(),
            alt_a.to_owned(),
            ds_vec,
            pr_vec,
        ));
    }

    let mut phenotypes_tsv = String::from("sample\tY\n");
    for (i, s) in samples.iter().enumerate() {
        let d0 = variants[0].5[i].unwrap_or(0.5);
        let d2 = variants[2].5[i].unwrap_or(0.5);
        let noise = f64::from(u32::try_from((i * 7 + 3) % 11).unwrap()) * 0.08 - 0.4;
        let y = 1.2 + 0.9 * d0 - 0.5 * d2 + noise;
        phenotypes_tsv.push_str(&format!("{s}\t{y:.6}\n"));
    }

    let weights_tsv = "\
PGS1\tchr1\t10000\tA\tG\t0.8
PGS1\tchr1\t25000\tC\tT\t-0.4
PGS1\tchr1\t42000\tG\tA\t1.1
PGS1\tchr1\t80000\tT\tC\t0.25
"
    .to_owned();

    let mut vcf_text = format!(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=DS,Number=A,Type=Float,Description=\"DS\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
        samples.join("\t")
    );
    let mut pvar_text = String::from("#CHROM\tPOS\tID\tREF\tALT\n");
    for (contig, pos, rsid, ref_a, alt_a, ds_vec, _) in &variants {
        pvar_text.push_str(&format!("{contig}\t{pos}\t{rsid}\t{ref_a}\t{alt_a}\n"));
        vcf_text.push_str(&format!(
            "{contig}\t{pos}\t{rsid}\t{ref_a}\t{alt_a}\t.\tPASS\t.\tGT:DS"
        ));
        for ds_opt in ds_vec {
            match ds_opt {
                None => vcf_text.push_str("\t./.:."),
                Some(ds) => {
                    let gt = if *ds < 0.5 {
                        "0/0"
                    } else if *ds < 1.5 {
                        "0/1"
                    } else {
                        "1/1"
                    };
                    vcf_text.push_str(&format!("\t{gt}:{ds:.4}"));
                }
            }
        }
        vcf_text.push('\n');
    }

    SyntheticCohort {
        samples,
        variants,
        phenotypes_tsv,
        weights_tsv,
        samples_tsv,
        oxford_sample,
        vcf_text,
        pvar_text,
        psam_text,
    }
}

#[test]
#[allow(clippy::too_many_lines)]
fn bgen_v12_zlib_and_pgen_modes_match_vcf_dosages_in_gwas_prs_and_wdsg() {
    let cohort = make_cohort();

    // 1. Reference VCF --dosages ingest + GWAS + PRS.
    let ref_store = Store::init(&["--plaintext"]);
    let ref_vcf = ref_store.write("ref.vcf", &cohort.vcf_text);
    let ref_map = ref_store.write("samples.tsv", &cohort.samples_tsv);
    let ref_pheno = ref_store.write("pheno.tsv", &cohort.phenotypes_tsv);
    let ref_weights = ref_store.write("weights.tsv", &cohort.weights_tsv);
    ref_store.run(
        "ingest",
        &["--input", &ref_vcf, "--samples", &ref_map, "--dosages"],
    );
    let ref_gwas_path = ref_store.path("ref_gwas.tsv");
    ref_store.run(
        "gwas",
        &["--phenotypes", &ref_pheno, "--out", &ref_gwas_path],
    );
    let ref_prs_path = ref_store.path("ref_prs.tsv");
    ref_store.run("prs", &["--weights", &ref_weights, "--out", &ref_prs_path]);
    let ref_gwas = parse_tsv(&fs::read_to_string(&ref_gwas_path).unwrap());
    let ref_prs = parse_tsv(&fs::read_to_string(&ref_prs_path).unwrap());
    assert_eq!(ref_gwas.len(), 4);
    assert_eq!(ref_prs.len(), cohort.samples.len());

    // 2. UKB BGEN v1.2 (zlib, external Oxford .sample) -> ingest -> GWAS & PRS + WDSG check.
    let bgen_records: Vec<BgenVariantRecord> = cohort
        .variants
        .iter()
        .map(
            |(contig, pos, rsid, ref_a, alt_a, _, probs)| BgenVariantRecord {
                variant_id: rsid.clone(),
                rsid: rsid.clone(),
                chrom: contig.clone(),
                pos_1based: *pos,
                alleles: vec![ref_a.clone(), alt_a.clone()],
                calls: probs
                    .iter()
                    .map(|p| match p {
                        Some(gp) => BgenGenotypeProb::from_gp(*gp),
                        None => BgenGenotypeProb::Missing { ploidy: 2 },
                    })
                    .collect(),
            },
        )
        .collect();
    let mut bgen_zlib_bytes = Vec::new();
    write_bgen_v12_with_compression(
        &mut bgen_zlib_bytes,
        &cohort.samples,
        &bgen_records,
        BgenCompression::Zlib,
        false,
    )
    .unwrap();
    let parsed_bgen = read_bgen_v12(&bgen_zlib_bytes).unwrap();
    assert_eq!(parsed_bgen.header.compression_mode(), 1);
    assert!(!parsed_bgen.header.has_sample_ids());

    // Verify sparse-residual WDSG DosageColumn and MaCH INFO (R2) helper directly.
    let win = WindowId {
        contig: ContigId(0),
        window_idx: 0,
    };
    let wdsg_bgen = bgen_to_dosage_column(
        win,
        SubjectStripeId(0),
        FieldId(1),
        1,
        &parsed_bgen.variants,
        DEFAULT_RESIDUAL_THRESHOLD,
    )
    .unwrap();
    assert_eq!(wdsg_bgen.allele_count(), 4);
    // Subject 0 at variant 0 has GP=[0.998, 0.002, 0] => |ds - 0| < 0.01 => omitted from WDSG.
    assert!(
        wdsg_bgen.dosage_of(0, LocalSubjectId(0)).is_none(),
        "near-hardcall subject must be omitted from sparse-residual WDSG"
    );
    // Subject 1 at variant 0 has GP=[0.050, 0.250, 0.700] or [0.15, 0.62, 0.23] => stored in WDSG.
    assert!(
        wdsg_bgen.dosage_of(0, LocalSubjectId(1)).is_some()
            || wdsg_bgen.dosage_of(0, LocalSubjectId(2)).is_some(),
        "uncertain dosage subject must be stored in WDSG"
    );
    let ploidies = vec![2_u8; cohort.samples.len()];
    let (af_opt, r2_opt) = mach_info_r2(&cohort.variants[0].5, &ploidies);
    assert!(af_opt.unwrap() > 0.1 && af_opt.unwrap() < 0.9);
    // MaCH R2 = Var(d) / [2*p*(1-p)] matches reference GWAS R2 column closely.
    let ref_r2_v0: f64 = ref_gwas[0]["R2"].parse().unwrap();
    assert!(
        (r2_opt.unwrap() - ref_r2_v0).abs() < 1e-3,
        "mach_info_r2 ({}) != ref_gwas R2 ({ref_r2_v0})",
        r2_opt.unwrap()
    );

    let bgen_store = Store::init(&["--plaintext"]);
    let bgen_path = bgen_store.path("ukb_chr1.bgen");
    fs::write(&bgen_path, &bgen_zlib_bytes).unwrap();
    let ox_sample_path = bgen_store.write("ukb.sample", &cohort.oxford_sample);
    let bgen_map = bgen_store.write("samples.tsv", &cohort.samples_tsv);
    let bgen_pheno = bgen_store.write("pheno.tsv", &cohort.phenotypes_tsv);
    let bgen_weights = bgen_store.write("weights.tsv", &cohort.weights_tsv);

    let bgen_report = bgen_store.run(
        "ingest",
        &[
            "--input",
            &bgen_path,
            "--format",
            "bgen",
            "--sample-file",
            &ox_sample_path,
            "--samples",
            &bgen_map,
        ],
    );
    assert_eq!(bgen_report["format"], "bgen");
    assert_eq!(bgen_report["variants"], 4);
    assert_eq!(bgen_report["samples"], cohort.samples.len());

    let bgen_gwas_path = bgen_store.path("bgen_gwas.tsv");
    bgen_store.run(
        "gwas",
        &["--phenotypes", &bgen_pheno, "--out", &bgen_gwas_path],
    );
    let bgen_prs_path = bgen_store.path("bgen_prs.tsv");
    bgen_store.run(
        "prs",
        &["--weights", &bgen_weights, "--out", &bgen_prs_path],
    );
    let bgen_gwas = parse_tsv(&fs::read_to_string(&bgen_gwas_path).unwrap());
    let bgen_prs = parse_tsv(&fs::read_to_string(&bgen_prs_path).unwrap());
    assert_eq!(bgen_gwas.len(), ref_gwas.len());
    for (want, got) in ref_gwas.iter().zip(&bgen_gwas) {
        assert_eq!(want["POS"], got["POS"]);
        // 8-bit BGEN quantization introduces at most ~0.004 per-call GP rounding.
        for col in ["N", "ALT_FREQ", "R2", "BETA", "SE", "P"] {
            assert_close(
                &got[col],
                &want[col],
                1.5e-2,
                &format!("BGEN {col} at {}", want["POS"]),
            );
        }
    }
    for (want, got) in ref_prs.iter().zip(&bgen_prs) {
        assert_eq!(want["SAMPLE"], got["SAMPLE"]);
        assert_close(
            &got["PGS1"],
            &want["PGS1"],
            2e-2,
            &format!("BGEN PRS {}", want["SAMPLE"]),
        );
    }

    // 3. PLINK 2 PGEN mode 0x03 (hardcalls + 16-bit dosages) and mode 0x10 (sparse/dense dosages).
    let sample_ct = u32::try_from(cohort.samples.len()).unwrap();
    let ds_rows: Vec<Vec<Option<f64>>> = cohort
        .variants
        .iter()
        .map(|(_, _, _, _, _, ds, _)| ds.clone())
        .collect();
    let mut pgen_03_bytes = Vec::new();
    write_pgen_dosage_0x03(&mut pgen_03_bytes, sample_ct, &ds_rows).unwrap();
    let mut pgen_10_bytes = Vec::new();
    write_pgen_dosage_0x10(&mut pgen_10_bytes, sample_ct, &ds_rows).unwrap();

    let pgen_dosage_col = pgen_to_dosage_column(
        win,
        SubjectStripeId(0),
        FieldId(1),
        1,
        &ds_rows,
        DEFAULT_RESIDUAL_THRESHOLD,
    )
    .unwrap();
    assert_eq!(pgen_dosage_col.allele_count(), 4);
    assert!(pgen_dosage_col.dosage_of(0, LocalSubjectId(0)).is_none());

    for (label, bytes) in [("pgen03", &pgen_03_bytes), ("pgen10", &pgen_10_bytes)] {
        let p_store = Store::init(&["--plaintext"]);
        let pgen_file = p_store.path(&format!("{label}.pgen"));
        fs::write(&pgen_file, bytes).unwrap();
        p_store.write(&format!("{label}.pvar"), &cohort.pvar_text);
        p_store.write(&format!("{label}.psam"), &cohort.psam_text);
        let p_map = p_store.write("samples.tsv", &cohort.samples_tsv);
        let p_pheno = p_store.write("pheno.tsv", &cohort.phenotypes_tsv);
        let p_weights = p_store.write("weights.tsv", &cohort.weights_tsv);

        let rep = p_store.run(
            "ingest",
            &[
                "--input",
                &pgen_file,
                "--format",
                "pgen",
                "--samples",
                &p_map,
            ],
        );
        assert_eq!(rep["format"], "pgen", "{label}");
        assert_eq!(rep["variants"], 4, "{label}");

        let gwas_out = p_store.path("gwas.tsv");
        p_store.run("gwas", &["--phenotypes", &p_pheno, "--out", &gwas_out]);
        let prs_out = p_store.path("prs.tsv");
        p_store.run("prs", &["--weights", &p_weights, "--out", &prs_out]);
        let got_gwas = parse_tsv(&fs::read_to_string(&gwas_out).unwrap());
        let got_prs = parse_tsv(&fs::read_to_string(&prs_out).unwrap());
        for (want, got) in ref_gwas.iter().zip(&got_gwas) {
            for col in ["N", "ALT_FREQ", "R2", "BETA", "SE", "P"] {
                assert_close(
                    &got[col],
                    &want[col],
                    2e-3,
                    &format!("{label} {col} at {}", want["POS"]),
                );
            }
        }
        for (want, got) in ref_prs.iter().zip(&got_prs) {
            assert_close(
                &got["PGS1"],
                &want["PGS1"],
                2e-3,
                &format!("{label} PRS {}", want["SAMPLE"]),
            );
        }
    }

    // 4. PLINK 2 PGEN mode 0x02 (hardcall-only fixed-width).
    let hc_rows: Vec<Vec<PgenGenotype>> = ds_rows
        .iter()
        .map(|row| {
            row.iter()
                .map(|d| match d {
                    None => PgenGenotype::Missing,
                    Some(v) if *v < 0.5 => PgenGenotype::HomRef,
                    Some(v) if *v < 1.5 => PgenGenotype::Het,
                    Some(_) => PgenGenotype::HomAlt,
                })
                .collect()
        })
        .collect();
    let mut pgen_02_bytes = Vec::new();
    write_pgen_fixed_0x02(&mut pgen_02_bytes, sample_ct, &hc_rows).unwrap();
    let p02_store = Store::init(&["--plaintext"]);
    let p02_file = p02_store.path("hard.pgen");
    fs::write(&p02_file, &pgen_02_bytes).unwrap();
    p02_store.write("hard.pvar", &cohort.pvar_text);
    p02_store.write("hard.psam", &cohort.psam_text);
    let p02_rep = p02_store.run("ingest", &["--input", &p02_file, "--format", "pgen"]);
    assert_eq!(p02_rep["variants"], 4);
    assert_eq!(p02_rep["samples"], cohort.samples.len());
    let an = p02_store.run("an", &["--contig", "chr1", "--pos", "9999"]);
    // 34 non-missing diploid samples at chr1:10000 => AN = 68.
    assert_eq!(an["an_non_star"], 68);
}

#[test]
fn pgen_chrx_male_haploid_ukb_chrom_normalization_and_validation() {
    let store = Store::init(&["--plaintext"]);
    // 4 samples: F1, M1, F2, M2. `.psam` marks sex unknown (0) while `--samples` specifies sex.
    let psam = "#IID\tSEX\nF1\t0\nM1\t0\nF2\t0\nM2\t0\n";
    let samples_tsv = "sample\tsubject_id\tsex\nF1\t1\tF\nM1\t2\tM\nF2\t3\tF\nM2\t4\tM\n";
    // UKB numeric contigs: "01" -> chr1, "23" -> chrX (non-PAR 50,000,000).
    let pvar = "#CHROM\tPOS\tID\tREF\tALT\n\
                01\t1000\trs_auto\tA\tG\n\
                23\t50000000\trs_chrx\tC\tT\n";
    // Diploid 0..2 scale dosages (PLINK 2 encodes male chrX alt as ~2.0, halved to 1.0 on ingest).
    let ds_rows = vec![
        vec![Some(0.0), Some(1.0), Some(2.0), Some(0.0)],
        vec![Some(1.0), Some(2.0), Some(0.0), Some(0.0)],
    ];
    let mut pgen_bytes = Vec::new();
    write_pgen_dosage_0x10(&mut pgen_bytes, 4, &ds_rows).unwrap();
    let pgen_path = store.path("ukb_sex.pgen");
    fs::write(&pgen_path, &pgen_bytes).unwrap();
    store.write("ukb_sex.pvar", pvar);
    store.write("ukb_sex.psam", psam);
    let map_path = store.write("samples.tsv", samples_tsv);

    // Unsupported flag `--region` on PGEN must fail cleanly instead of being silently ignored.
    let err_region = store.fail(
        "ingest",
        &[
            "--input",
            &pgen_path,
            "--format",
            "pgen",
            "--region",
            "chr1:1-2000",
        ],
    );
    assert!(err_region.contains("--region"), "got: {err_region}");

    store.run(
        "ingest",
        &[
            "--input",
            &pgen_path,
            "--format",
            "pgen",
            "--samples",
            &map_path,
        ],
    );
    // Autosome "01" normalized to chr1: 4 diploid samples => AN = 8.
    let auto_an = store.run("an", &["--contig", "chr1", "--pos", "999"]);
    assert_eq!(auto_an["an_non_star"], 8);
    // Non-PAR "23" normalized to chrX: 2 female diploid (4) + 2 male haploid (2) => AN = 6!
    let x_an = store.run("an", &["--contig", "chrX", "--pos", "49999999"]);
    assert_eq!(x_an["an_non_star"], 6);

    // A-H4: Imputed callset Arrow/Parquet export emits null `gq` and `dp`, never fabricated 0!
    let cs_json_path = store.path("cs1.arrow.json");
    store.run(
        "export",
        &[
            "--format",
            "arrow-json",
            "--callset-id",
            "1",
            "--fields",
            "contig,pos,gt,gq,dp",
            "--output",
            &cs_json_path,
        ],
    );
    let cs_rows: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&cs_json_path).unwrap()).unwrap();
    for row in cs_rows.as_array().unwrap() {
        assert!(row["gq"].is_null(), "imputed gq must be null, got {row}");
        assert!(row["dp"].is_null(), "imputed dp must be null, got {row}");
    }

    // Multiallelic `.pvar` must be rejected with a clear error rather than corrupting allele UIDs.
    let bad_store = Store::init(&["--plaintext"]);
    let bad_pgen = bad_store.path("multi.pgen");
    fs::write(&bad_pgen, &pgen_bytes).unwrap();
    bad_store.write(
        "multi.pvar",
        "#CHROM\tPOS\tID\tREF\tALT\n01\t1000\trs1\tA\tG,T\n23\t50000000\trs2\tC\tT\n",
    );
    bad_store.write("multi.psam", psam);
    let err_multi = bad_store.fail("ingest", &["--input", &bad_pgen, "--format", "pgen"]);
    assert!(
        err_multi.to_lowercase().contains("biallelic")
            || err_multi.to_lowercase().contains("multiallelic"),
        "expected multiallelic rejection, got: {err_multi}"
    );
}

#[test]
fn sequential_chrom_append_refuses_to_orphan_stored_dosages() {
    let store = Store::init(&["--plaintext"]);
    let map = store.write(
        "samples.tsv",
        "sample\tsubject_id\tsex\nALICE\t1\tF\nBOB\t2\tM\nCAROL\t3\tF\n",
    );
    let chr1_ds = store.write(
        "chr1_ds.vcf",
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=DS,Number=A,Type=Float,Description=\"DS\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tALICE\tBOB\tCAROL\n\
         chr1\t100\trs1\tA\tG\t50\tPASS\t.\tGT:DS\t0/1:0.85\t0/0:0.12\t1/1:1.91\n",
    );
    let chr2_gt = store.write(
        "chr2_gt.vcf",
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr2,length=242193529>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tALICE\tBOB\tCAROL\n\
         chr2\t200\trs2\tG\tA\t50\tPASS\t.\tGT\t1/1\t0/1\t0/0\n",
    );
    store.run(
        "ingest",
        &["--input", &chr1_ds, "--samples", &map, "--dosages"],
    );

    // Sequential chr2 ingest without --dosages must fail rather than orphaning chr1's WDOS layer.
    let err = store.fail("ingest", &["--input", &chr2_gt, "--samples", &map]);
    assert!(
        err.to_lowercase().contains("dosage") && err.contains("bcftools concat"),
        "expected dosage orphan guard error advising bcftools concat, got: {err}"
    );

    // Verify chr1's imputed dosages remain intact (PRS reflects fractional DS=0.85/0.12/1.91).
    let weights = store.write("weights.tsv", "PGS1\tchr1\t100\tA\tG\t1.0\n");
    let prs_out = store.path("prs.tsv");
    let rep = store.run("prs", &["--weights", &weights, "--out", &prs_out]);
    assert_eq!(rep["dosages"]["samples_with_dosages"], 3);
    let prs_rows = parse_tsv(&fs::read_to_string(&prs_out).unwrap());
    assert_eq!(prs_rows.len(), 3);
    assert_close(&prs_rows[0]["PGS1"], "0.85", 1e-3, "ALICE chr1 dosage");
    assert_close(&prs_rows[1]["PGS1"], "0.12", 1e-3, "BOB chr1 dosage");
    assert_close(&prs_rows[2]["PGS1"], "1.91", 1e-3, "CAROL chr1 dosage");
}

#[test]
fn a_missing_genotype_of_a_pgen_stays_missing() {
    let vcf = Store::init(&["--plaintext"]);
    let text = "##fileformat=VCFv4.2\n##contig=<ID=chr20>\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\n\
        chr20\t100\t.\tGTTTACC\tG\t.\t.\t.\tGT\t0/1\t1/1\t0/0\t0/1\n\
        chr20\t103\t.\tT\tC\t.\t.\t.\tGT\t./.\t./.\t./.\t0/1\n\
        chr20\t200\t.\tT\tC\t.\t.\t.\tGT\t./.\t0/0\t0/1\t0/0\n\
        chr20\t200\t.\tT\tTAA\t.\t.\t.\tGT\t0/1\t./.\t./.\t0/0\n";
    let input = vcf.write("in.vcf", text);
    vcf.run("ingest", &["--input", &input]);
    let prefix = vcf.path("out");
    vcf.run("export", &["--format", "pgen", "--output", &prefix]);
    let pgen = Store::init(&["--plaintext"]);
    let input = format!("{prefix}.pgen");
    pgen.run("ingest", &["--format", "pgen", "--input", &input]);
    let at = ["--contig", "chr20", "--pos", "102"];
    for more in [&[][..], &["--assume-hom-ref"]] {
        let args = [&at[..], more].concat();
        for store in [&vcf, &pgen] {
            let found = store.run("an", &args);
            assert_eq!(found["callable_subjects"], 1, "{args:?}");
            assert_eq!(found["star_ac"], 0, "{args:?}");
        }
    }
    // Two variants at one position, and each is missing in other samples.
    for store in [&vcf, &pgen] {
        let found = store.run("an", &["--contig", "chr20", "--pos", "199"]);
        let alleles = found["alleles"].as_array().unwrap();
        let mut counts: Vec<_> = alleles
            .iter()
            .map(|a| (a["ac"].as_u64(), a["an_total_with_star"].as_u64()))
            .collect();
        counts.sort_unstable();
        assert_eq!(counts, [(Some(1), Some(4)), (Some(1), Some(6))]);
    }
}
