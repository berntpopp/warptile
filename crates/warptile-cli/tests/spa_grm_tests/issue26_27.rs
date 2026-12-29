use super::*;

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
