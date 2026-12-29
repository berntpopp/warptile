//! End-to-end tests for `--control-mask`, `--exclude-from-gene-p`, default-mask/`--where`
//! preservation (`M1`), and `--export-summary` -> `meta-gene` non-leak parity (`H1`) (`#76`).

use std::fmt::Write as _;
use std::process::Command;

use serde_json::Value;

use super::{Store, find, push_site, read_tsv, vcf_header};

fn run_meta_gene(args: &[&str]) -> Value {
    let out = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .arg("meta-gene")
        .args(args)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "meta-gene {args:?}: {stderr}");
    serde_json::from_slice(&out.stdout).unwrap()
}

#[test]
#[allow(clippy::too_many_lines)]
fn issue76_control_mask_exclude_from_gene_p_and_meta_export_parity() {
    let n = 300_usize;
    let store = Store::new();
    let mut vcf = vcf_header(n);
    push_site(&mut vcf, 900, &(100..108).collect::<Vec<_>>(), n);
    push_site(&mut vcf, 1_000, &(0..10).collect::<Vec<_>>(), n);
    push_site(&mut vcf, 1_100, &(10..18).collect::<Vec<_>>(), n);
    push_site(&mut vcf, 19_500, &(0..18).collect::<Vec<_>>(), n);
    push_site(&mut vcf, 20_000, &[5, 90, 150, 210], n);
    push_site(&mut vcf, 20_100, &[12, 110, 180, 240], n);
    push_site(&mut vcf, 40_000, &(0..12).collect::<Vec<_>>(), n);
    let vcf_path = store.write("ctrl.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--bulk-load"]);

    let ann = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t900\t.\tA\tG\t.\t.\tCSQ=G|synonymous_variant|LOW|GENE_FUNC|ENSG_F|Transcript|TF
chr1\t1000\t.\tA\tG\t.\t.\tCSQ=G|stop_gained|HIGH|GENE_FUNC|ENSG_F|Transcript|TF
chr1\t1100\t.\tA\tG\t.\t.\tCSQ=G|missense_variant|MODERATE|GENE_FUNC|ENSG_F|Transcript|TF
chr1\t19500\t.\tA\tG\t.\t.\tCSQ=G|synonymous_variant|LOW|GENE_SYN|ENSG_S|Transcript|TS
chr1\t20000\t.\tA\tG\t.\t.\tCSQ=G|stop_gained|HIGH|GENE_SYN|ENSG_S|Transcript|TS
chr1\t20100\t.\tA\tG\t.\t.\tCSQ=G|missense_variant|MODERATE|GENE_SYN|ENSG_S|Transcript|TS
chr1\t40000\t.\tA\tG\t.\t.\tCSQ=G|synonymous_variant|LOW|GENE_ONLY_SYN|ENSG_O|Transcript|TO
";
    let ann_path = store.write("ctrl_vep.vcf", ann);
    store.run("annotate", &["--input", &ann_path]);

    let mut pheno_cc = String::from("SAMPLE\tCASE\n");
    let mut pheno_qt = String::from("SAMPLE\tQT\n");
    for s in 0..n {
        let noise = (((s as f64 + 1.0) * 12.9898).sin() * 43_758.545).fract() * 0.5;
        let qt = if s < 25 { 3.5 } else { 0.0 } + noise;
        let _ = writeln!(pheno_cc, "P{s:03}\t{}", usize::from(s < 60));
        let _ = writeln!(pheno_qt, "P{s:03}\t{qt:.6}");
    }
    let cc_path = store.write("cc.tsv", &pheno_cc);
    let qt_path = store.write("qt.tsv", &pheno_qt);

    // 1. Quantitative (`P_SBAT`+`P_GENE`) and binary parity: `--control-mask` == `--exclude-from-gene-p`.
    for (tag, pheno, extra) in [
        ("qt", qt_path.as_str(), &[][..]),
        ("cc", cc_path.as_str(), &["--case-control"][..]),
    ] {
        let base_out = store.path_str(&format!("base_{tag}.tsv"));
        let ctrl_out = store.path_str(&format!("ctrl_{tag}.tsv"));
        let excl_out = store.path_str(&format!("excl_{tag}.tsv"));
        let naive_out = store.path_str(&format!("naive_{tag}.tsv"));
        let base_args = [
            &[
                "--phenotypes",
                pheno,
                "--mask",
                "M1=HIGH",
                "--mask",
                "M2=MODERATE",
                "--max-af",
                "0.1",
                "--gene-p",
            ][..],
            extra,
        ]
        .concat();
        store.run(
            "gene-test",
            &[&base_args[..], &["--out", &base_out]].concat(),
        );
        store.run(
            "gene-test",
            &[
                &base_args[..],
                &["--control-mask", "N=synonymous_variant", "--out", &ctrl_out],
            ]
            .concat(),
        );
        store.run(
            "gene-test",
            &[
                &base_args[..],
                &[
                    "--mask",
                    "N=synonymous_variant",
                    "--exclude-from-gene-p",
                    "N",
                    "--out",
                    &excl_out,
                ],
            ]
            .concat(),
        );
        store.run(
            "gene-test",
            &[
                &base_args[..],
                &["--mask", "N=synonymous_variant", "--out", &naive_out],
            ]
            .concat(),
        );

        let base_rows = read_tsv(&base_out);
        let ctrl_rows = read_tsv(&ctrl_out);
        let excl_rows = read_tsv(&excl_out);
        let naive_rows = read_tsv(&naive_out);
        assert_eq!(
            ctrl_rows, excl_rows,
            "{tag}: control-mask vs exclude-from-gene-p"
        );
        assert!(
            find(&ctrl_rows, "GENE_SYN", "N")["P"]
                .parse::<f64>()
                .unwrap()
                < 1e-4
        );
        let _ = find(&ctrl_rows, "GENE_FUNC", "N");
        let _ = find(&ctrl_rows, "GENE_ONLY_SYN", "N");
        assert!(
            ctrl_rows
                .iter()
                .all(|r| !(r["GENE"] == "GENE_ONLY_SYN" && r["MASK"] == "ALL"))
        );
        for gene in ["GENE_FUNC", "GENE_SYN"] {
            assert_eq!(
                find(&ctrl_rows, gene, "ALL"),
                find(&base_rows, gene, "ALL"),
                "{tag} {gene}"
            );
        }
        let p_clean: f64 = find(&ctrl_rows, "GENE_SYN", "ALL")["P_GENE"]
            .parse()
            .unwrap();
        let p_naive: f64 = find(&naive_rows, "GENE_SYN", "ALL")["P_GENE"]
            .parse()
            .unwrap();
        assert!(
            p_clean > 0.1 && p_naive < 1e-3,
            "{tag}: clean={p_clean:.3e} naive={p_naive:.3e}"
        );
    }

    // 2. M1: `--control-mask` alone preserves default functional masks (`high`, `high_moderate`),
    //    and `--where X --control-mask` preserves the `where` functional mask!
    let def_base = store.path_str("def_base.tsv");
    let def_ctrl = store.path_str("def_ctrl.tsv");
    let where_ctrl = store.path_str("where_ctrl.tsv");
    store.run(
        "gene-test",
        &[
            "--phenotypes",
            &qt_path,
            "--max-af",
            "0.1",
            "--gene-p",
            "--out",
            &def_base,
        ],
    );
    store.run(
        "gene-test",
        &[
            "--phenotypes",
            &qt_path,
            "--control-mask",
            "N=synonymous_variant",
            "--max-af",
            "0.1",
            "--gene-p",
            "--out",
            &def_ctrl,
        ],
    );
    let def_base_rows = read_tsv(&def_base);
    let def_ctrl_rows = read_tsv(&def_ctrl);
    for gene in ["GENE_FUNC", "GENE_SYN"] {
        assert_eq!(
            find(&def_ctrl_rows, gene, "high"),
            find(&def_base_rows, gene, "high")
        );
        assert_eq!(
            find(&def_ctrl_rows, gene, "high_moderate"),
            find(&def_base_rows, gene, "high_moderate")
        );
        assert_eq!(
            find(&def_ctrl_rows, gene, "ALL"),
            find(&def_base_rows, gene, "ALL")
        );
        let _ = find(&def_ctrl_rows, gene, "N");
    }
    store.run(
        "gene-test",
        &[
            "--phenotypes",
            &qt_path,
            "--where",
            "pos >= 900",
            "--control-mask",
            "N=synonymous_variant",
            "--max-af",
            "0.1",
            "--out",
            &where_ctrl,
        ],
    );
    let where_rows = read_tsv(&where_ctrl);
    assert_eq!(find(&where_rows, "GENE_FUNC", "where")["ALLELES"], "3");
    assert_eq!(find(&where_rows, "GENE_FUNC", "N")["ALLELES"], "1");

    // 3. Edge case: all masks excluded via `--exclude-from-gene-p` -> zero `MASK = ALL` rows.
    let all_excl_out = store.path_str("all_excl.tsv");
    store.run(
        "gene-test",
        &[
            "--phenotypes",
            &qt_path,
            "--mask",
            "N=synonymous_variant",
            "--mask",
            "L=LOW",
            "--exclude-from-gene-p",
            "N,L",
            "--max-af",
            "0.1",
            "--gene-p",
            "--out",
            &all_excl_out,
        ],
    );
    let all_excl_rows = read_tsv(&all_excl_out);
    assert_eq!(all_excl_rows.len(), 6);
    assert!(all_excl_rows.iter().all(|r| r["MASK"] != "ALL"));

    // 4. H1: `--export-summary` omits excluded/control masks so `meta-gene` `MASK = ALL` matches!
    let sum_base = store.path_str("sum_base");
    let sum_ctrl = store.path_str("sum_ctrl");
    let exp_base_out = store.path_str("exp_base.tsv");
    let exp_ctrl_out = store.path_str("exp_ctrl.tsv");
    let exp_common = [
        "--phenotypes",
        &qt_path,
        "--mask",
        "M1=HIGH",
        "--mask",
        "M2=MODERATE",
        "--max-af",
        "0.1",
    ];
    store.run(
        "gene-test",
        &[
            &exp_common[..],
            &["--export-summary", &sum_base, "--out", &exp_base_out],
        ]
        .concat(),
    );
    let (st_exp, err_exp) = store.run_with_stderr(
        "gene-test",
        &[
            &exp_common[..],
            &[
                "--control-mask",
                "N=synonymous_variant",
                "--export-summary",
                &sum_ctrl,
                "--out",
                &exp_ctrl_out,
            ],
        ]
        .concat(),
    );
    assert!(
        err_exp.contains("omitting excluded/control mask"),
        "{err_exp}"
    );
    assert_eq!(
        st_exp["export_summary"]["omitted_excluded_masks"],
        serde_json::json!(["N"])
    );
    let sum_ctrl_rows = read_tsv(&format!("{sum_ctrl}.sumstats.tsv"));
    assert!(
        sum_ctrl_rows.iter().all(|r| r["MASK"] != "N"),
        "control mask leaked to sumstats"
    );
    let meta_base = store.path_str("meta_base.tsv");
    let meta_ctrl = store.path_str("meta_ctrl.tsv");
    run_meta_gene(&["--input", &sum_base, "--max-af", "0.1", "--out", &meta_base]);
    run_meta_gene(&["--input", &sum_ctrl, "--max-af", "0.1", "--out", &meta_ctrl]);
    assert_eq!(
        read_tsv(&meta_base),
        read_tsv(&meta_ctrl),
        "meta-gene ALL must match without control mask"
    );

    // 5. Validation errors: duplicate mask, unknown `--exclude-from-gene-p`, malformed `--control-mask`.
    for (bad_args, expected_substr) in [
        (
            &[
                "--mask",
                "M1=HIGH",
                "--control-mask",
                "M1=synonymous_variant",
            ][..],
            "different names",
        ),
        (
            &["--mask", "M1=HIGH", "--exclude-from-gene-p", "NOPE"][..],
            "unknown mask",
        ),
        (&["--control-mask", "BADSPEC"][..], "NAME=TERM"),
    ] {
        let bad_out = store.path_str("bad_ctrl.tsv");
        let out = store.raw(
            "gene-test",
            &[&["--phenotypes", &qt_path, "--out", &bad_out][..], bad_args].concat(),
        );
        assert!(!out.status.success(), "{bad_args:?} should fail");
        assert!(String::from_utf8_lossy(&out.stderr).contains(expected_substr));
        assert!(!store.path("bad_ctrl.tsv").exists());
    }

    // 6. M4 combined glue: `--gene-priors` + `--control-mask` + `--genes @FILE` emit matching
    //    column counts (`PRIOR_W`, `Q_BH`, `Q_WBH`) on every row and preserve `MASK = ALL` parity.
    let priors_path = store.write(
        "priors.tsv",
        "GENE\tSCORE\nGENE_FUNC\t0.95\nGENE_SYN\t0.05\n",
    );
    let panel_path = store.write("panel.txt", "GENE_FUNC\nGENE_SYN\n");
    let panel_arg = format!("@{panel_path}");
    let priors_base = store.path_str("priors_base.tsv");
    let priors_ctrl = store.path_str("priors_ctrl.tsv");
    store.run(
        "gene-test",
        &[
            "--phenotypes",
            &qt_path,
            "--mask",
            "M1=HIGH",
            "--mask",
            "M2=MODERATE",
            "--max-af",
            "0.1",
            "--gene-p",
            "--gene-priors",
            &priors_path,
            "--genes",
            &panel_arg,
            "--out",
            &priors_base,
        ],
    );
    store.run(
        "gene-test",
        &[
            "--phenotypes",
            &qt_path,
            "--mask",
            "M1=HIGH",
            "--mask",
            "M2=MODERATE",
            "--control-mask",
            "N=synonymous_variant",
            "--max-af",
            "0.1",
            "--gene-p",
            "--gene-priors",
            &priors_path,
            "--genes",
            &panel_arg,
            "--out",
            &priors_ctrl,
        ],
    );
    let ctrl_raw = std::fs::read_to_string(&priors_ctrl).unwrap();
    let expected_cols = ctrl_raw.lines().next().unwrap().split('\t').count();
    for (idx, line) in ctrl_raw.lines().enumerate() {
        assert_eq!(
            line.split('\t').count(),
            expected_cols,
            "row {idx} column count mismatch with --gene-priors + --control-mask: {line}"
        );
    }
    let base_priors_rows = read_tsv(&priors_base);
    let ctrl_priors_rows = read_tsv(&priors_ctrl);
    assert!(
        ctrl_priors_rows
            .iter()
            .any(|r| r["MASK"] == "N" && r["PRIOR_W"] != "NA" && r["Q_WBH"] != "NA"),
        "control mask row must receive PRIOR_W and Q_WBH"
    );
    let all_base: Vec<_> = base_priors_rows
        .iter()
        .filter(|r| r["MASK"] == "ALL")
        .collect();
    let all_ctrl: Vec<_> = ctrl_priors_rows
        .iter()
        .filter(|r| r["MASK"] == "ALL")
        .collect();
    assert_eq!(
        all_base, all_ctrl,
        "MASK = ALL (including PRIOR_W/Q_BH/Q_WBH) must match with and without --control-mask"
    );

    // 7. M2 run-record redaction & prefix output hashing for `--export-summary`.
    let rec_path = store.path_str("export_run_record.json");
    let rec_out = store.path_str("rec_gt.tsv");
    let rec_prefix = store.path_str("rec_meta_prefix");
    let rec_cmd = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args([
            "--run-record",
            &rec_path,
            "gene-test",
            "--store",
            &store.path_str("store"),
            "--plaintext",
            "--phenotypes",
            &qt_path,
            "--mask",
            "M1=HIGH",
            "--max-af",
            "0.1",
            "--export-summary",
            &rec_prefix,
            "--out",
            &rec_out,
        ])
        .output()
        .unwrap();
    assert!(
        rec_cmd.status.success(),
        "run-record export-summary failed: {}",
        String::from_utf8_lossy(&rec_cmd.stderr)
    );
    let rec_text = std::fs::read_to_string(&rec_path).unwrap();
    let temp_dir_str = store.path_str("");
    let temp_dir_trimmed = temp_dir_str.trim_end_matches('/');
    assert!(
        !rec_text.contains(temp_dir_trimmed),
        "run-record leaked directory path {temp_dir_trimmed}: {rec_text}"
    );
    let rec_json: Value = serde_json::from_str(&rec_text).unwrap();
    let graph = rec_json["@graph"].as_array().unwrap();
    let has_hashed_file = |name: &str| {
        graph.iter().any(|node| {
            node.get("@id").and_then(Value::as_str) == Some(name)
                && node.get("sha256").and_then(Value::as_str).is_some()
        })
    };
    assert!(
        has_hashed_file("rec_meta_prefix.sumstats.tsv"),
        "missing hashed sumstats.tsv in run-record: {rec_text}"
    );
    assert!(
        has_hashed_file("rec_meta_prefix.cov.tsv"),
        "missing hashed cov.tsv in run-record: {rec_text}"
    );
}
