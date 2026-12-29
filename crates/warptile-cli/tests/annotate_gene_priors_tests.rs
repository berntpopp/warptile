//! End-to-end integration tests for issue #75:
//! 1. `warptile annotate --gene-table` (in-place `LayerHeader` gene fields, `--where`, `--mask-where`, compat)
//! 2. `warptile annotate --merge` (streaming variant-score merge, provenance preservation, `--staar-weights`)
//! 3. `warptile gene-test --gene-priors` (Genovese et al. 2006 `wBH` + `BH` from layer field and file)
//! 4. `warptile gene-test --genes @FILE` (plain + gzip, comments, blank lines, mixed tokens)
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::cast_precision_loss
)]

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Output};

use flate2::Compression;
use flate2::write::GzEncoder;
use serde_json::Value;

const PEOPLE: usize = 200;
type Row = BTreeMap<String, String>;

struct TestStore {
    dir: tempfile::TempDir,
}

impl TestStore {
    fn new() -> Self {
        let store = Self {
            dir: tempfile::tempdir().unwrap(),
        };
        store.run("init", &[]);
        store
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    fn path_str(&self, name: &str) -> String {
        self.path(name).to_str().unwrap().to_owned()
    }

    fn write(&self, name: &str, text: &str) -> String {
        let path = self.path(name);
        fs::write(&path, text).unwrap();
        path.to_str().unwrap().to_owned()
    }

    fn write_gz(&self, name: &str, text: &str) -> String {
        let path = self.path(name);
        let mut enc = GzEncoder::new(File::create(&path).unwrap(), Compression::default());
        enc.write_all(text.as_bytes()).unwrap();
        enc.finish().unwrap();
        path.to_str().unwrap().to_owned()
    }

    fn output(&self, command: &str, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_warptile"))
            .args([command, "--plaintext", "--store"])
            .arg(self.path("store"))
            .args(args)
            .output()
            .unwrap()
    }

    fn run(&self, command: &str, args: &[&str]) -> Value {
        let out = self.output(command, args);
        assert!(
            out.status.success(),
            "{command} {args:?} failed:\n{}",
            String::from_utf8_lossy(&out.stderr)
        );
        serde_json::from_slice(&out.stdout).unwrap()
    }

    fn error(&self, command: &str, args: &[&str]) -> String {
        let out = self.output(command, args);
        assert!(
            !out.status.success(),
            "{command} {args:?} unexpectedly passed"
        );
        String::from_utf8_lossy(&out.stderr).into_owned()
    }

    fn wann_path(&self, name: &str) -> PathBuf {
        self.path("store")
            .join("warptile_meta/annotations")
            .join(format!("{name}.wann"))
    }

    fn query_summary(&self, out_name: &str, expr: Option<&str>) -> (Vec<String>, Vec<Row>) {
        let out = self.path_str(out_name);
        let base = [
            "--mode",
            "summary",
            "--annotation",
            "default",
            "--out",
            &out,
        ];
        let mut args = base.to_vec();
        if let Some(expr) = expr {
            args.extend(["--where", expr]);
        }
        self.run("query", &args);
        parse_tsv(&self.path(out_name))
    }

    fn gt(&self, traits: &str, out_name: &str, extra: &[&str]) -> (Value, Vec<String>, Vec<Row>) {
        let out = self.path_str(out_name);
        let mut args = vec!["--phenotypes", traits, "--out", &out];
        args.extend_from_slice(extra);
        let status = self.run("gene-test", &args);
        let (hdr, rows) = parse_tsv(&self.path(out_name));
        (status, hdr, rows)
    }

    fn gt_err(&self, traits: &str, extra: &[&str]) -> String {
        let out = self.path_str("err.tsv");
        let mut args = vec!["--phenotypes", traits, "--out", &out];
        args.extend_from_slice(extra);
        self.error("gene-test", &args)
    }
}

fn parse_tsv(path: &PathBuf) -> (Vec<String>, Vec<Row>) {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let hdr: Vec<String> = lines
        .next()
        .unwrap()
        .split('\t')
        .map(str::to_owned)
        .collect();
    let rows = lines
        .filter(|l| !l.is_empty())
        .map(|l| {
            hdr.iter()
                .cloned()
                .zip(l.split('\t').map(str::to_owned))
                .collect()
        })
        .collect();
    (hdr, rows)
}

fn gene_names(rows: &[Row]) -> Vec<&str> {
    rows.iter().map(|r| r["GENE"].as_str()).collect()
}

fn sorted_unique_genes(rows: &[Row]) -> Vec<&str> {
    let mut out = gene_names(rows);
    out.sort_unstable();
    out.dedup();
    out
}

/// Builds a 200-sample cohort with 4 finite-P genes + 1 low-call-rate gene across chr1 & chr2.
fn build_renal_cohort(store: &TestStore) -> String {
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chr2,length=242193529>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..PEOPLE {
        let _ = write!(vcf, "\tS{i}");
    }
    let mut vep = String::from(
        "##fileformat=VCFv4.2\n##VEP=\"v112\" assembly=\"GRCh38.p14\"\n\
         ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. \
         Format: Allele|Consequence|IMPACT|SYMBOL|Gene|LoF|CADD|CLIN_SIG\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    let specs = "\
chr1\t1000\tstop_gained|HIGH|PKD1|ENSG00000008710.18|HC|35.0|pathogenic\t0\t4\t6\t0
chr1\t1200\tmissense_variant|MODERATE|PKD1|ENSG00000008710.18||26.0|likely_pathogenic\t2\t5\t5\t0
chr1\t70000\tframeshift_variant|HIGH|COL4A4|ENSG00000081052|HC|32.0|pathogenic\t1\t7\t5\t0
chr1\t70200\tstop_gained|HIGH|HGS|ENSG00000185359|HC|31.0|uncertain_significance\t3\t6\t5\t0
chr2\t5000\tstop_gained|HIGH|UNSCORED|ENSG00000999999|HC|29.0|uncertain_significance\t100\t11\t4\t0
chr2\t9000\tstop_gained|HIGH|LOWCR|ENSG00000888888|HC|28.0|uncertain_significance\t1\t1\t2\t1";
    for line in specs.lines() {
        let p: Vec<&str> = line.split('\t').collect();
        let (chrom, pos, csq) = (p[0], p[1], p[2]);
        let (start, step, n): (usize, usize, usize) = (
            p[3].parse().unwrap(),
            p[4].parse().unwrap(),
            p[5].parse().unwrap(),
        );
        let low_cr = p[6] == "1";
        let carriers: Vec<usize> = (0..n).map(|i| start + i * step).collect();
        let _ = write!(vcf, "\n{chrom}\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
        for i in 0..PEOPLE {
            let gt = if low_cr && (10..120).contains(&i) {
                "\t./."
            } else if carriers.contains(&i) {
                "\t0/1"
            } else {
                "\t0/0"
            };
            vcf.push_str(gt);
        }
        let _ = writeln!(vep, "{chrom}\t{pos}\t.\tA\tG\t.\t.\tCSQ=G|{csq}");
    }
    vcf.push('\n');

    let mut traits = String::from("SAMPLE\tegfr\tuacr\n");
    for i in 0..PEOPLE {
        let egfr = if i < 30 {
            -2.5 + (i % 7) as f64 * 0.1
        } else {
            ((i * 13) % 23) as f64 * 0.05
        };
        let uacr = if i % 5 == 1 && i < 40 {
            3.0
        } else {
            ((i * 17) % 19) as f64 * 0.04
        };
        let _ = writeln!(traits, "S{i}\t{egfr:.4}\t{uacr:.4}");
    }

    let vcf_p = store.write("cohort.vcf", &vcf);
    let vep_p = store.write("vep.vcf", &vep);
    let traits_p = store.write("traits.tsv", &traits);
    store.run("ingest", &["--input", &vcf_p, "--bulk-load"]);
    store.run(
        "annotate",
        &[
            "--input",
            &vep_p,
            "--fields",
            "CADD",
            "--text-fields",
            "CLIN_SIG",
        ],
    );
    traits_p
}

fn blocks_section(wann: &[u8]) -> &[u8] {
    let hdr_len = usize::try_from(u32::from_le_bytes(wann[8..12].try_into().unwrap())).unwrap();
    &wann[16 + hdr_len..]
}

#[test]
fn gene_table_in_place_join_filters_and_compatibility() {
    let store = TestStore::new();
    let traits = build_renal_cohort(&store);

    // Baseline legacy `.wann` (without GFLD block) reads cleanly.
    let before_blocks = blocks_section(&fs::read(store.wann_path("default")).unwrap()).to_vec();
    let (base_hdr, base_rows) = store.query_summary("base.tsv", None);
    assert_eq!(base_rows.len(), 6);
    assert!(base_hdr.contains(&"CADD".to_owned()) && !base_hdr.contains(&"ngs".to_owned()));

    // Attach gzipped gene table with auto-detected SYMBOL key column.
    let gene_tsv = store.write_gz(
        "ncs.tsv.gz",
        "SYMBOL\tngs\tevidence_tier\nPKD1\t0.981\ttier1\nCOL4A4\t0.950\ttier1\n\
         HGS\t0.534\ttier3\nOTHER_GENE\t0.999\ttier1\n",
    );
    let report = store.run(
        "annotate",
        &[
            "--gene-table",
            &gene_tsv,
            "--fields",
            "ngs",
            "--text-fields",
            "evidence_tier",
        ],
    );
    assert_eq!(report["mode"], "gene_table");
    assert_eq!(report["gene_key"], "SYMBOL");
    assert_eq!(report["genes_matched"], 3);

    // Per-window compressed blocks were NOT rewritten (byte-for-byte identical!).
    let after_wann = fs::read(store.wann_path("default")).unwrap();
    assert_eq!(blocks_section(&after_wann), before_blocks.as_slice());

    // `--where` on gene-level numeric, text, and missing() fields.
    assert_eq!(
        gene_names(&store.query_summary("w_ngs.tsv", Some("ngs >= 0.90")).1),
        ["PKD1", "PKD1", "COL4A4"]
    );
    assert_eq!(
        store
            .query_summary("w_tier.tsv", Some("evidence_tier == 'tier1'"))
            .1
            .len(),
        3
    );
    assert_eq!(
        gene_names(&store.query_summary("w_miss.tsv", Some("missing(ngs)")).1),
        ["UNSCORED", "LOWCR"]
    );

    // `--where` and `--mask-where` in `gene-test`.
    let m = "tier1_hi=evidence_tier == 'tier1' and impact == HIGH";
    let (_, _, gt_rows) = store.gt(
        &traits,
        "gt_filt.tsv",
        &[
            "--max-af",
            "0.05",
            "--where",
            "ngs >= 0.90",
            "--mask-where",
            m,
        ],
    );
    assert_eq!(sorted_unique_genes(&gt_rows), ["COL4A4", "PKD1"]);

    // Variant-field collisions are rejected cleanly.
    let collide = store.write("collide.tsv", "SYMBOL\tCADD\tCLIN_SIG\nPKD1\t99\tfoo\n");
    let e1 = store.error("annotate", &["--gene-table", &collide, "--fields", "CADD"]);
    let e2 = store.error(
        "annotate",
        &["--gene-table", &collide, "--text-fields", "CLIN_SIG"],
    );
    assert!(e1.contains("collides") && e2.contains("collides"));

    // Overwrite existing gene-level field via explicit Ensembl ID key (version-stripped match).
    let upd = store.write(
        "upd.tsv",
        "ENSEMBL_GENE_ID\tngs\nENSG00000008710\t0.10\nENSG00000185359\t0.99\n",
    );
    store.run(
        "annotate",
        &[
            "--gene-table",
            &upd,
            "--gene-key",
            "ENSEMBL_GENE_ID",
            "--fields",
            "ngs",
        ],
    );
    let (_, upd_rows) = store.query_summary("w_upd.tsv", Some("ngs >= 0.90"));
    assert_eq!(upd_rows.len(), 1);
    assert_eq!(upd_rows[0]["GENE"], "HGS");
    assert_eq!(upd_rows[0]["evidence_tier"], "tier3");
}

#[test]
fn additive_variant_score_merge_preserves_vep_and_feeds_staar_weights() {
    let store = TestStore::new();
    let traits = build_renal_cohort(&store);

    let gene_tsv = store.write("g.tsv", "SYMBOL\tngs\nPKD1\t0.98\nCOL4A4\t0.95\n");
    store.run("annotate", &["--gene-table", &gene_tsv, "--fields", "ngs"]);

    let score_tsv = store.write(
        "nvs.tsv",
        "CHROM\tPOS\tREF\tALT\tcustom_variant_score\tnvs_bin\n\
         chr1\t1000\tA\tG\t0.94\thigh\nchr1\t1200\tA\tG\t0.65\tmid\n\
         chr1\t70000\tA\tG\t0.88\thigh\nchr1\t70200\tA\tG\t0.15\tlow\n",
    );
    let err_missing = store.error(
        "annotate",
        &[
            "--merge",
            "--name",
            "no_such_layer",
            "--input",
            &score_tsv,
            "--fields",
            "custom_variant_score",
        ],
    );
    assert!(err_missing.contains("no_such_layer"));

    let bad = store.write(
        "bad.tsv",
        "CHROM\tPOS\tREF\tALT\tngs\nchr1\t1000\tA\tG\t0.5\n",
    );
    assert!(
        store
            .error("annotate", &["--merge", "--input", &bad, "--fields", "ngs"])
            .contains("collides")
    );

    let report = store.run(
        "annotate",
        &[
            "--merge",
            "--input",
            &score_tsv,
            "--fields",
            "custom_variant_score",
            "--text-fields",
            "nvs_bin",
        ],
    );
    assert_eq!(report["mode"], "merge");
    assert_eq!(report["alleles_matched"], 4);
    assert!(report["origin"]["annotator"].to_string().contains("v112"));
    assert_eq!(report["origin"]["merged"].as_array().unwrap().len(), 1);

    let (_, q_rows) = store.query_summary(
        "merged_q.tsv",
        Some("custom_variant_score >= 0.80 and nvs_bin == 'high'"),
    );
    assert_eq!(q_rows.len(), 2);
    let r0 = &q_rows[0];
    let got = [
        "GENE",
        "LOF",
        "CONSEQUENCE",
        "CADD",
        "CLIN_SIG",
        "ngs",
        "custom_variant_score",
        "nvs_bin",
    ]
    .map(|k| r0[k].as_str());
    assert_eq!(
        got,
        [
            "PKD1",
            "HC",
            "stop_gained",
            "35",
            "pathogenic",
            "0.98",
            "0.94",
            "high"
        ]
    );

    // Overwrite merged numeric field cleanly and verify `--staar-weights custom_variant_score:prob`.
    let v2 = store.write("v2.tsv", "CHROM\tPOS\tREF\tALT\tcustom_variant_score\nchr1\t1000\tA\tG\t0.99\nchr1\t1200\tA\tG\t0.77\nchr1\t70000\tA\tG\t0.91\n");
    store.run(
        "annotate",
        &[
            "--merge",
            "--input",
            &v2,
            "--fields",
            "custom_variant_score",
        ],
    );

    let (_, hdr, rows) = store.gt(
        &traits,
        "staar.tsv",
        &[
            "--max-af",
            "0.05",
            "--staar-weights",
            "custom_variant_score:prob",
        ],
    );
    assert!(hdr.contains(&"P_STAAR_O".to_owned()));
    let pkd1 = rows
        .iter()
        .find(|r| r["GENE"] == "PKD1" && r["MASK"] == "high_moderate" && r["TRAIT"] == "egfr")
        .unwrap();
    let p_staar: f64 = pkd1["P_STAAR_O"].parse().unwrap();
    assert!(p_staar.is_finite() && (0.0..=1.0).contains(&p_staar));
}

#[test]
fn gene_priors_wbh_parity_and_genes_at_file() {
    let store = TestStore::new();
    let traits = build_renal_cohort(&store);

    // Default `gene-test` output has NO PRIOR_W / Q_BH / Q_WBH columns.
    let (_, def_hdr, _) = store.gt(&traits, "def.tsv", &["--max-af", "0.05,0.1"]);
    assert!(
        !def_hdr
            .iter()
            .any(|c| matches!(c.as_str(), "PRIOR_W" | "Q_BH" | "Q_WBH"))
    );

    // Attach gene-level `ngs` onto layer AND write identical external gzipped priors file.
    let prior_text = "SYMBOL\tngs\nPKD1\t0.981\nCOL4A4\t0.960\nHGS\t0.200\n";
    let prior_tsv = store.write("priors.tsv", prior_text);
    let prior_gz = store.write_gz("priors.tsv.gz", prior_text);
    store.run("annotate", &["--gene-table", &prior_tsv, "--fields", "ngs"]);

    let (field_status, hdr, rows) = store.gt(
        &traits,
        "p_field.tsv",
        &["--max-af", "0.05,0.1", "--gene-priors", "ngs"],
    );
    assert!(
        field_status["gene_priors"]["source"]
            .as_str()
            .unwrap()
            .contains("ngs")
    );
    let (_, file_hdr, file_rows) = store.gt(
        &traits,
        "p_file.tsv",
        &["--max-af", "0.05,0.1", "--gene-priors", &prior_gz],
    );
    assert_eq!((&hdr, rows.len()), (&file_hdr, file_rows.len()));
    for (a_row, b_row) in rows.iter().zip(&file_rows) {
        assert_eq!(
            (&a_row["GENE"], &a_row["MASK"], &a_row["TRAIT"]),
            (&b_row["GENE"], &b_row["MASK"], &b_row["TRAIT"])
        );
        for col in ["PRIOR_W", "Q_BH", "Q_WBH"] {
            if a_row[col] == "NA" {
                assert_eq!(b_row[col], "NA");
            } else {
                let (a, b): (f64, f64) = (a_row[col].parse().unwrap(), b_row[col].parse().unwrap());
                assert!(
                    (a - b).abs() <= 1e-5 * a.max(b).max(1e-12),
                    "{col}: {a} vs {b}"
                );
            }
        }
    }
    assert_eq!(&hdr[hdr.len() - 3..], &["PRIOR_W", "Q_BH", "Q_WBH"]);

    // Non-finite / missing P (`LOWCR`) -> NA for PRIOR_W, Q_BH, Q_WBH.
    let lowcr: Vec<&Row> = rows.iter().filter(|r| r["GENE"] == "LOWCR").collect();
    assert_ne!(lowcr.len(), 0);
    for r in lowcr {
        assert_eq!([&r["P"], &r["PRIOR_W"], &r["Q_BH"], &r["Q_WBH"]], ["NA"; 4]);
    }

    // Verify exact Genovese et al. (2006) math per (TRAIT, MASK, MAX_AF) group.
    let mut groups: BTreeMap<(String, String, String), Vec<&Row>> = BTreeMap::new();
    for r in rows.iter().filter(|r| r["P"] != "NA") {
        groups
            .entry((r["TRAIT"].clone(), r["MASK"].clone(), r["MAX_AF"].clone()))
            .or_default()
            .push(r);
    }
    assert!(groups.len() >= 4);
    let scores = BTreeMap::from([
        ("PKD1", Some(0.981_f64)),
        ("COL4A4", Some(0.960)),
        ("HGS", Some(0.200)),
        ("UNSCORED", None),
    ]);
    for (key, grp) in &groups {
        let m = grp.len();
        assert_eq!(m, 4, "group {key:?}");
        let mean_w = grp
            .iter()
            .map(|r| r["PRIOR_W"].parse::<f64>().unwrap())
            .sum::<f64>()
            / (m as f64);
        assert!((mean_w - 1.0).abs() < 1e-4, "mean(w)={mean_w} for {key:?}");
        let raw_w: Vec<f64> = grp
            .iter()
            .map(|r| match *scores.get(r["GENE"].as_str()).unwrap() {
                Some(v) => 0.05 + v.max(0.0).powf(3.0),
                None => 0.05,
            })
            .collect();
        let raw_sum: f64 = raw_w.iter().sum();
        let norm_w: Vec<f64> = raw_w.iter().map(|w| w * (m as f64) / raw_sum).collect();
        let p_vals: Vec<f64> = grp.iter().map(|r| r["P"].parse::<f64>().unwrap()).collect();
        let expected_bh = ref_bh(&p_vals);
        let u_vals: Vec<f64> = p_vals.iter().zip(&norm_w).map(|(p, w)| p / w).collect();
        let expected_weighted = ref_bh(&u_vals);
        for (i, r) in grp.iter().enumerate() {
            let got_w: f64 = r["PRIOR_W"].parse().unwrap();
            let got_bh: f64 = r["Q_BH"].parse().unwrap();
            let got_weighted: f64 = r["Q_WBH"].parse().unwrap();
            assert!((got_w - norm_w[i]).abs() < 1e-4);
            assert!((0.0..=1.0).contains(&got_bh) && (0.0..=1.0).contains(&got_weighted));
            assert!((got_bh - expected_bh[i]).abs() <= 1e-5 * expected_bh[i].max(1.0));
            assert!(
                (got_weighted - expected_weighted[i]).abs() <= 1e-5 * expected_weighted[i].max(1.0)
            );
        }
    }

    // Uniform weights => PRIOR_W == 1.0 and Q_WBH == Q_BH identically.
    let unif = store.write(
        "unif.tsv",
        "GENE\tSCORE\nPKD1\t0.5\nCOL4A4\t0.5\nHGS\t0.5\nUNSCORED\t0.5\n",
    );
    for r in store
        .gt(
            &traits,
            "unif_gt.tsv",
            &["--max-af", "0.05", "--gene-priors", &unif],
        )
        .2
        .iter()
        .filter(|r| r["P"] != "NA")
    {
        assert!((r["PRIOR_W"].parse::<f64>().unwrap() - 1.0).abs() < 1e-6);
        assert_eq!(r["Q_BH"], r["Q_WBH"]);
    }

    // Invalid prior floor rejected cleanly.
    assert!(
        store
            .gt_err(&traits, &["--gene-priors", "ngs", "--prior-floor=-0.1"])
            .contains("--prior-floor")
    );

    // `--genes @FILE` (plain + gz, comments, blank lines, mixed literal + file).
    let panel_plain = store.write("panel.txt", "# renal panel\n\nCOL4A4  # alport\n");
    let panel_gz = store.write_gz("panel2.txt.gz", "HGS,COL4A4\n");
    let mixed = format!("PKD1,@{panel_plain},@{panel_gz}");
    let (_, _, panel_rows) = store.gt(
        &traits,
        "panel_gt.tsv",
        &["--max-af", "0.05", "--genes", &mixed],
    );
    assert_eq!(sorted_unique_genes(&panel_rows), ["COL4A4", "HGS", "PKD1"]);

    // Missing and empty `@FILE` fail cleanly.
    let empty_arg = format!("@{}", store.write("empty.txt", "# only comments\n\n"));
    assert!(
        store
            .gt_err(&traits, &["--genes", &empty_arg])
            .contains("no genes")
    );
    let _ = store.gt_err(&traits, &["--genes", "@/no/such/panel.txt"]);
}

fn ref_bh(values: &[f64]) -> Vec<f64> {
    let m = values.len();
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| values[a].total_cmp(&values[b]));
    let mut q = vec![1.0; m];
    let mut run = 1.0_f64;
    for (i, &orig) in order.iter().enumerate().rev() {
        run = run.min(((m as f64) * values[orig] / ((i + 1) as f64)).clamp(0.0, 1.0));
        q[orig] = run;
    }
    q
}
