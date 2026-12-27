//! End-to-end tests of `warptile prs` and `warptile gwas`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use std::fs;
use std::process::Command;

use serde_json::Value;

fn run_warptile(args: &[&str]) -> Value {
    let bin = env!("CARGO_BIN_EXE_warptile");
    let output = Command::new(bin)
        .args(args)
        .output()
        .expect("spawn warptile binary");
    assert!(
        output.status.success(),
        "warptile {:?} failed:\nstdout: {}\nstderr: {}",
        args,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).expect("parse warptile JSON stdout")
}

fn write_three_sample_vcf(path: &std::path::Path) {
    // 3 diploid samples (S1=subject 1, S2=subject 2, S3=subject 3) across 2 windows on chr1:
    // - pos 100 (0-based 99):   A->G  dosages: S1=1 (0/1), S2=2 (1/1), S3=0 (0/0)
    // - pos 200 (0-based 199):  C->T  dosages: S1=0 (0/0), S2=1 (0|1 phased), S3=2 (1/1)
    // - pos 70000 (0-based 69999): G->A (S1 private singleton): S1=1 (0/1), S2=0, S3=0
    fs::write(
        path,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tALICE\tBOB\tCAROL
chr1\t100\trs100\tA\tG\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:35\t1/1:85:40\t0/0:70:30
chr1\t200\trs200\tC\tT\t95\tPASS\t.\tGT:GQ:DP\t0/0:80:35\t0|1:85:40\t1/1:90:40
chr1\t70000\trs70000\tG\tA\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:35\t0/0:75:35\t0/0:75:35
",
    )
    .unwrap();
}

#[test]
fn cli_prs_and_gwas_end_to_end() {
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("analytics_store");
    let store_str = store.to_str().unwrap();
    let vcf = tmp.path().join("cohort.vcf");
    write_three_sample_vcf(&vcf);

    run_warptile(&["init", "--store", store_str, "--plaintext"]);
    run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--plaintext",
        "--input",
        vcf.to_str().unwrap(),
        "--bulk-load",
        "--karyotype",
        "xx",
    ]);

    // Fetch exact AlleleUid hex for chr1:200 (0-based 199) so we can exercise both 6-col and 3-col formats.
    let an_200 = run_warptile(&[
        "an",
        "--store",
        store_str,
        "--plaintext",
        "--contig",
        "chr1",
        "--pos",
        "199",
    ]);
    let uid_200 = an_200["allele_uid"].as_str().unwrap();

    // Mixed weights TSV:
    // - Trait T1: chr1:100 A->G (+1.5), chr1:200 C->T (-0.5 via hex UID), chr1:999999 unmatched (+10.0)
    // - Trait T2: chr1:100 A->G (+2.0), chr1:70000 G->A (+3.0)
    // Expected scores:
    //   Subject 1 (ALICE): dosages [1, 0, 1] -> T1 = 1.5,          T2 = 2.0 + 3.0 = 5.0
    //   Subject 2 (BOB):   dosages [2, 1, 0] -> T1 = 3.0 - 0.5=2.5, T2 = 4.0
    //   Subject 3 (CAROL): dosages [0, 2, 0] -> T1 = -1.0,         T2 = 0.0
    let weights_path = tmp.path().join("weights.tsv");
    fs::write(
        &weights_path,
        format!(
            "TRAIT\tCHROM\tPOS_1BASED\tREF\tALT\tWEIGHT\n\
             T1\tchr1\t100\tA\tG\t1.5\n\
             T1\t{uid_200}\t-0.5\n\
             T1\tchr1\t999999\tA\tT\t10.0\n\
             T2\tchr1\t100\tA\tG\t2.0\n\
             T2\tchr1\t70000\tG\tA\t3.0\n"
        ),
    )
    .unwrap();

    let prs_json = run_warptile(&[
        "prs",
        "--store",
        store_str,
        "--plaintext",
        "--weights",
        weights_path.to_str().unwrap(),
    ]);
    assert_eq!(prs_json["traits"], serde_json::json!(["T1", "T2"]));
    assert_eq!(prs_json["subjects"], 3);
    assert_eq!(
        prs_json["matched_alleles_per_trait"],
        serde_json::json!([2, 2])
    );
    let scores = prs_json["scores"].as_array().unwrap();
    assert_eq!(scores.len(), 3);
    assert_eq!(scores[0]["subject_id"], 1);
    assert!((scores[0]["scores"][0].as_f64().unwrap() - 1.5).abs() < 1e-12);
    assert!((scores[0]["scores"][1].as_f64().unwrap() - 5.0).abs() < 1e-12);
    assert_eq!(scores[1]["subject_id"], 2);
    assert!((scores[1]["scores"][0].as_f64().unwrap() - 2.5).abs() < 1e-12);
    assert!((scores[1]["scores"][1].as_f64().unwrap() - 4.0).abs() < 1e-12);
    assert_eq!(scores[2]["subject_id"], 3);
    assert!((scores[2]["scores"][0].as_f64().unwrap() - (-1.0)).abs() < 1e-12);
    assert!((scores[2]["scores"][1].as_f64().unwrap() - 0.0).abs() < 1e-12);

    // Also verify `--out <TSV>` on `warptile prs`.
    let prs_tsv = tmp.path().join("prs_out.tsv");
    let prs_out_json = run_warptile(&[
        "prs",
        "--store",
        store_str,
        "--plaintext",
        "--weights",
        weights_path.to_str().unwrap(),
        "--out",
        prs_tsv.to_str().unwrap(),
    ]);
    assert_eq!(prs_out_json["out"], prs_tsv.display().to_string());
    let prs_lines: Vec<String> = fs::read_to_string(&prs_tsv)
        .unwrap()
        .lines()
        .map(ToOwned::to_owned)
        .collect();
    assert_eq!(prs_lines.len(), 4);
    assert_eq!(
        prs_lines[0],
        "SUBJECT_ID\tSAMPLE\tMISSING_GENOTYPES\tT1\tT2"
    );
    assert_eq!(prs_lines[1], "1\tALICE\t0\t1.5\t5");
    assert_eq!(prs_lines[2], "2\tBOB\t0\t2.5\t4");
    assert_eq!(prs_lines[3], "3\tCAROL\t0\t-1\t0");

    // Phenotype TSV mixing the explicit numeric form and sample names:
    //   Subject 1 (ALICE): y0 = 1.0, y1 = -2.0
    //   Subject 2 (BOB):   y0 = 3.0, y1 =  4.0
    //   Subject 3 (CAROL): y0 = 5.0, y1 =  0.5
    // Expected X^T * Y:
    //   chr1:100   [1, 2, 0] -> xty = [1*1 + 2*3, 1*(-2) + 2*4]     = [7.0, 6.0]
    //   chr1:200   [0, 1, 2] -> xty = [1*3 + 2*5, 1*4 + 2*0.5]      = [13.0, 5.0]
    //   chr1:70000 [1, 0, 0] -> xty = [1*1, 1*(-2)]                 = [1.0, -2.0]
    let pheno_path = tmp.path().join("phenos.tsv");
    fs::write(
        &pheno_path,
        "\
SUBJECT_ID\tHEIGHT\tBMI
id:1\t1.0\t-2.0
BOB\t3.0\t4.0
CAROL\t5.0\t0.5
",
    )
    .unwrap();

    let gwas_tsv = tmp.path().join("gwas_out.tsv");
    let gwas_json = run_warptile(&[
        "gwas",
        "--store",
        store_str,
        "--plaintext",
        "--phenotypes",
        pheno_path.to_str().unwrap(),
        "--contig",
        "chr1",
        "--out",
        gwas_tsv.to_str().unwrap(),
    ]);
    assert_eq!(gwas_json["sites"], 3);
    assert_eq!(gwas_json["traits"], serde_json::json!(["HEIGHT", "BMI"]));
    assert_eq!(gwas_json["matched_subjects"], 3);
    assert_eq!(gwas_json["out"], gwas_tsv.display().to_string());

    let gwas_lines: Vec<String> = fs::read_to_string(&gwas_tsv)
        .unwrap()
        .lines()
        .map(ToOwned::to_owned)
        .collect();
    assert_eq!(gwas_lines.len(), 7);
    assert_eq!(
        gwas_lines[0],
        "CHROM\tPOS\tREF\tALT\tALLELE_UID\tTRAIT\tN\tAC\tAN\tBETA\tSE\tT_STAT\tP\tXTY"
    );
    // Slopes by hand: Sxy / Sxx with Sxx = 2, 2 and 2/3.
    let expected = [
        ("100", "A", "G", "HEIGHT", "3", -1.0, "7"),
        ("100", "A", "G", "BMI", "3", 1.75, "6"),
        ("200", "C", "T", "HEIGHT", "3", 2.0, "13"),
        ("200", "C", "T", "BMI", "3", 1.25, "5"),
        ("70000", "G", "A", "HEIGHT", "1", -3.0, "1"),
        ("70000", "G", "A", "BMI", "1", -4.25, "-2"),
    ];
    for (line, (pos, reference, alt, name, ac, beta, xty)) in gwas_lines[1..].iter().zip(expected) {
        let c: Vec<&str> = line.split('\t').collect();
        assert_eq!(
            [c[0], c[1], c[2], c[3], c[5], c[6], c[7], c[8], c[13]],
            ["chr1", pos, reference, alt, name, "3", ac, "6", xty]
        );
        assert!(
            (c[9].parse::<f64>().unwrap() - beta).abs() < 1e-12,
            "{line}"
        );
    }

    // A sample the store does not know is an error that names it; so is a bare numeric ID.
    fs::write(&pheno_path, "ID\tY\nALICE\t1\nMALLORY\t2\n1\t3\n").unwrap();
    let unknown = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args(["gwas", "--store", store_str, "--plaintext", "--phenotypes"])
        .arg(&pheno_path)
        .output()
        .unwrap();
    assert!(!unknown.status.success());
    let message = String::from_utf8_lossy(&unknown.stderr);
    assert!(
        message.contains("MALLORY") && message.contains("line 4"),
        "{message}"
    );
    // BOB has no phenotype value and CAROL no row: one subject is left.
    fs::write(&pheno_path, "ID\tHEIGHT\tBMI\nALICE\t1\t2\nBOB\tNA\t3\n").unwrap();
    let partial = run_warptile(&[
        "gwas",
        "--store",
        store_str,
        "--plaintext",
        "--phenotypes",
        pheno_path.to_str().unwrap(),
    ]);
    let results = &partial["preview"][0]["results"];
    assert_eq!(
        (&results[0]["n"], &results[1]["n"]),
        (&serde_json::json!(1), &serde_json::json!(2))
    );
    assert!(results[0]["beta"].is_null());

    fs::write(
        &pheno_path,
        "ID\tHEIGHT\tBMI\nALICE\t1\t-2\nBOB\t3\t4\nCAROL\t5\t0.5\n",
    )
    .unwrap();

    // Verify region filtering (--start / --end) + inline preview mode (no --out).
    let gwas_win0 = run_warptile(&[
        "gwas",
        "--store",
        store_str,
        "--plaintext",
        "--phenotypes",
        pheno_path.to_str().unwrap(),
        "--contig",
        "chr1",
        "--start",
        "0",
        "--end",
        "500",
    ]);
    assert_eq!(gwas_win0["sites"], 2);
    let preview = gwas_win0["preview"].as_array().unwrap();
    assert_eq!(preview.len(), 2);
    assert_eq!(preview[0]["pos_1based"], 100);
    assert!((preview[0]["results"][0]["xty"].as_f64().unwrap() - 7.0).abs() < 1e-12);
    assert_eq!(preview[1]["pos_1based"], 200);
    assert!((preview[1]["results"][1]["xty"].as_f64().unwrap() - 5.0).abs() < 1e-12);
}

/// `tests/fixtures/gwas_covariates/plink2.tsv` holds both results of `plink2 --glm hide-covar
/// omit-ref cols=chrom,pos,ref,alt,a1count,totallele,nobs,beta,se,tz,p,err` (v2.0.0-b.1.4) with
/// `--covar-name AGE,BATCH,PC1,CHIP --no-input-missing-phenotype`, after a column for the trait.
/// The nine sites include missing genotypes, a covariate that is constant among the genotyped
/// subjects, and a genotype equal to a covariate.
#[test]
fn gwas_with_covariates_equals_plink2() {
    let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("fixtures")
        .join("gwas_covariates");
    let file = |name: &str| fixtures.join(name).to_str().unwrap().to_owned();
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("store").to_str().unwrap().to_owned();
    let out = tmp.path().join("out.tsv").to_str().unwrap().to_owned();
    run_warptile(&["init", "--store", &store, "--plaintext"]);
    let vcf = file("cohort.vcf");
    let ingest = ["--input", &vcf, "--bulk-load"];
    run_warptile(&[&["ingest", "--store", &store, "--plaintext"][..], &ingest].concat());
    let (phenotypes, covariates) = (file("phenotypes.tsv"), file("covariates.tsv"));
    let base = [
        "gwas",
        "--store",
        &store,
        "--plaintext",
        "--phenotypes",
        &phenotypes,
        "--covariates",
        &covariates,
    ];
    let json = run_warptile(
        &[
            &base[..],
            &["--covar-names", "AGE,BATCH,PC1,CHIP", "--out", &out],
        ]
        .concat(),
    );
    assert_eq!(
        json["covariates"],
        serde_json::json!(["AGE", "BATCH", "PC1", "CHIP"])
    );
    assert_eq!(json["subjects_with_all_covariates"], 38);
    assert_eq!(
        json["constant_covariates_ignored"],
        serde_json::json!({"Y1": ["CHIP"], "Y2": ["CHIP"]})
    );

    let table = |path: &str| -> Vec<Vec<String>> {
        let text = fs::read_to_string(path).unwrap();
        let rows = text.lines().skip(1);
        rows.map(|l| l.split('\t').map(ToOwned::to_owned).collect())
            .collect()
    };
    let ours = table(&out);
    let plink = table(&file("plink2.tsv"));
    assert_eq!((ours.len(), plink.len()), (18, 18));
    let mut undefined = 0;
    for p in &plink {
        let o = ours.iter().find(|o| (&o[1], &o[5]) == (&p[2], &p[0]));
        let o = o.unwrap();
        // AC, AN, N.
        assert_eq!([&o[7], &o[8], &o[6]], [&p[7], &p[8], &p[9]], "{p:?}");
        for (ours, plink) in o[9..13].iter().zip(&p[10..14]) {
            if plink == "NA" || ours == "NA" {
                assert_eq!(ours, plink, "{p:?}");
                undefined += 1;
                continue;
            }
            let (ours, plink) = (ours.parse::<f64>().unwrap(), plink.parse::<f64>().unwrap());
            // plink2 prints six significant digits.
            assert!(
                (ours - plink).abs() <= 5.1e-6 * plink.abs(),
                "{p:?}: {ours}"
            );
        }
    }
    assert_eq!(undefined, 8 * 4);

    // A column of text is a category. The most frequent value is the reference.
    let all = run_warptile(&base);
    let names = all["covariates"].as_array().unwrap();
    let lab: Vec<&str> = names.iter().filter_map(|n| n.as_str()).collect();
    let lab = lab.iter().filter(|n| n.starts_with("LAB=")).count();
    assert_eq!((names.len(), lab), (5, 1), "{names:?}");
}

/// Effects and standard errors of Firth's regression against `plink2 --glm firth`, on a cohort with
/// missing genotypes, phenotypes and covariates. The fixture was made with `--covar-name AGE,PC1
/// --glm firth hide-covar omit-ref`.
#[test]
fn case_control_gwas_equals_plink2_firth() {
    let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("fixtures")
        .join("gwas_covariates");
    let file = |name: &str| fixtures.join(name).to_str().unwrap().to_owned();
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("store").to_str().unwrap().to_owned();
    let out = tmp.path().join("out.tsv").to_str().unwrap().to_owned();
    run_warptile(&["init", "--store", &store, "--plaintext"]);
    let common = ["--store", &store, "--plaintext"];
    let vcf = file("cohort.vcf");
    run_warptile(&[&["ingest"][..], &common, &["--input", &vcf, "--bulk-load"]].concat());
    let (phenotypes, covariates) = (file("case_control.tsv"), file("covariates.tsv"));
    let inputs = ["--phenotypes", &phenotypes, "--covariates", &covariates];
    let options = [
        "--covar-names",
        "AGE,PC1",
        "--case-control",
        "--exact-firth",
        "--min-gq",
        "20",
        "--out",
        &out,
    ];
    let json = run_warptile(&[&["gwas"][..], &common, &inputs, &options].concat());
    assert_eq!(json["model"], "logistic");
    assert_eq!(json["policy"]["min_gq"], 20);

    let table = |path: &str| -> Vec<Vec<String>> {
        let text = fs::read_to_string(path).unwrap();
        let rows = text.lines();
        rows.map(|l| l.split('\t').map(ToOwned::to_owned).collect())
            .collect()
    };
    let (ours, plink) = (table(&out), table(&file("plink2_firth.tsv")));
    assert_eq!((ours.len(), plink.len()), (10, 10));
    let column = |name: &str| ours[0].iter().position(|h| h == name).unwrap();
    let number = |text: &str| text.parse::<f64>().unwrap();
    for (o, p) in ours.iter().zip(&plink).skip(1) {
        let of = |name: &str| o[column(name)].as_str();
        assert_eq!(of("POS"), p[1]);
        let counts = ["AC", "AN", "AC_CASES", "AC_CONTROLS", "N"].map(of);
        assert_eq!(counts, [&p[8], &p[9], &p[10], &p[11], &p[14]], "{p:?}");
        if p[15] == "NA" {
            assert_eq!([of("BETA"), of("P"), of("TEST")], ["NA"; 3]);
            continue;
        }
        assert_eq!(of("TEST"), "FIRTH");
        let (beta, se) = (number(&p[15]).ln(), number(&p[16]));
        assert!((number(of("BETA")) - beta).abs() < 2e-3 * se, "{p:?} {o:?}");
        assert!((number(of("SE")) / se - 1.0).abs() < 2e-3, "{p:?} {o:?}");
        let missing = number(of("MISSING_CASES")) + number(of("MISSING_CONTROLS"));
        assert!((0.0..=1.0).contains(&number(of("P_MISSING"))));
        assert!(missing > 0.0 || of("P_MISSING") == "1");
    }

    // The format of the GWAS catalog holds the same numbers.
    run_warptile(
        &[
            &["gwas"][..],
            &common,
            &inputs,
            &options,
            &["--format", "gwas-ssf"],
        ]
        .concat(),
    );
    let ssf = table(&out);
    assert_eq!(
        ssf[0][..4],
        [
            "chromosome",
            "base_pair_location",
            "effect_allele",
            "other_allele"
        ]
    );
    let tested: Vec<_> = ours[1..]
        .iter()
        .filter(|o| o[column("P")] != "NA")
        .collect();
    assert_eq!(ssf.len(), tested.len() + 1);
    for (s, o) in ssf[1..].iter().zip(tested) {
        let of = |name: &str| o[column(name)].as_str();
        let same = ["POS", "ALT", "REF", "BETA", "SE"].map(of);
        assert_eq!([&s[1], &s[2], &s[3], &s[4], &s[5]], same);
        let frequency = number(of("AC")) / number(of("AN"));
        assert!((number(&s[6]) - frequency).abs() < 1e-12);
        assert_eq!([&s[0], &s[7], &s[8], &s[9]], ["1", of("P"), of("N"), "OA"]);
    }

    // The same without asking for it. So few people always get the exact test.
    let inexact = options.iter().copied().filter(|o| *o != "--exact-firth");
    let inexact: Vec<&str> = inexact.collect();
    let gwas = [&["gwas"][..], &common, &inputs, &inexact].concat();
    let fast = [&gwas[..], &["--fast-firth"]].concat();
    for args in [&gwas, &fast] {
        run_warptile(args);
        assert_eq!(table(&out), ours);
    }
    for more in [&["--exact-firth"][..], &["--format", "gwas-ssf"]] {
        let bin = Command::new(env!("CARGO_BIN_EXE_warptile"))
            .args([&fast[..], more].concat())
            .output();
        let error = String::from_utf8(bin.unwrap().stderr).unwrap();
        assert!(error.contains("--fast-firth"), "{more:?}: {error}");
    }
}

/// `0/0` with `GQ=0` counts by default, is left out on request, and a store without qualities
/// refuses the request.
#[test]
fn gwas_leaves_out_reference_calls_of_low_quality() {
    let tmp = tempfile::tempdir().unwrap();
    let vcf = tmp.path().join("in.vcf");
    let header = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
        ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\tE\tF\n";
    let site =
        "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT:GQ\t0/1:99\t0/0:99\t0/0:99\t0/1:99\t0/0:0\t0/0:0\n";
    fs::write(&vcf, format!("{header}{site}")).unwrap();
    let traits = tmp.path().join("traits.tsv");
    fs::write(&traits, "SAMPLE\tT\nA\t1\nB\t1\nC\t1\nD\t0\nE\t0\nF\t0\n").unwrap();
    for (profile, filtered) in [("clinical-dual", Some(1)), ("locus-gt", None)] {
        let store = tmp.path().join(profile).to_str().unwrap().to_owned();
        let common = ["--store", &store, "--plaintext"];
        run_warptile(&[&["init"][..], &common, &["--profile", profile]].concat());
        let input = ["--input", vcf.to_str().unwrap(), "--bulk-load"];
        run_warptile(&[&["ingest"][..], &common, &input].concat());
        let phenotypes = ["--phenotypes", traits.to_str().unwrap(), "--case-control"];
        let gwas = [&["gwas"][..], &common, &phenotypes].concat();
        let json = run_warptile(&gwas);
        let result = &json["preview"][0]["results"][0];
        assert_eq!(result["controls"]["n"], 3);
        assert_eq!(result["p_missing"], 1.0);
        let strict = [&gwas[..], &["--min-gq", "20"]].concat();
        if let Some(controls) = filtered {
            let json = run_warptile(&strict);
            let result = &json["preview"][0]["results"][0];
            assert_eq!(result["cases"]["n"], 3);
            assert_eq!(result["controls"]["n"], controls);
            assert_eq!(result["controls"]["missing"], 2);
            // 2 of 6 missing, both among the 3 controls: 3 of 15 arrangements, times two sides.
            assert!((result["p_missing"].as_f64().unwrap() - 0.4).abs() < 1e-12);
        } else {
            let output = Command::new(env!("CARGO_BIN_EXE_warptile"))
                .args(&strict)
                .output()
                .unwrap();
            assert!(!output.status.success());
            assert!(
                String::from_utf8_lossy(&output.stderr).contains("keeps no genotype qualities")
            );
        }
    }
}
