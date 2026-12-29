//! End-to-end tests for Issue #70: variant-only single-sample VCF stores (`total_ref_blocks == 0`),
//! automatic actionable warning, and centralized opt-in `--assume-hom-ref` / `--assume-hom-ref-bed`
//! across `query`, `gwas`, `gene-test`, `pca`, `relatedness`, and `sex-check`.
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
use warptile_analytics::{AnalyticsEngine, GwasRegion, KinshipOptions, PcaOptions, SitePlan};
use warptile_catalog::{AssumeHomRef, EngineConfig, WarptileEngine};
use warptile_core::{ContigId, VariantClass};

type Row = BTreeMap<String, String>;

struct Store(tempfile::TempDir);

impl Store {
    fn new() -> Self {
        let s = Self(tempfile::tempdir().unwrap());
        s.run_raw("init", &["--plaintext"]);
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

    fn run_raw(&self, command: &str, args: &[&str]) -> (bool, Value, String) {
        let out = Command::new(env!("CARGO_BIN_EXE_warptile"))
            .arg(command)
            .arg("--store")
            .arg(self.path("store"))
            .args(args)
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        let val = serde_json::from_slice(&out.stdout).unwrap_or(Value::Null);
        (out.status.success(), val, stderr)
    }

    fn run(&self, command: &str, args: &[&str]) -> (Value, String) {
        let (ok, val, stderr) = self.run_raw(command, args);
        assert!(ok, "{command} {args:?}: {stderr}");
        (val, stderr)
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

fn mix(a: usize, b: usize) -> usize {
    let x = (a * 7_919 + b * 104_729 + 12_345) as u64;
    let x = (x ^ (x >> 7)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    usize::try_from(x >> 48).unwrap()
}

/// Builds a variant-only single-sample VCF store (`total_ref_blocks == 0`, zero `0/0` calls):
/// - 40 samples (`S00`..`S39`): `S00` & `S01` are identical duplicates; `S00..S20` vs `S20..S40`
///   differ in allele frequencies (for PCA); even samples are female, odd samples are male on chrX.
/// - 120 autosomal sites on `chr1` (positions `10_000 + 200 * i`) + 1 singleton at `50_000`
///   + 120 non-PAR `chrX` sites (`5_000_000 + 400_000 * i`).
fn build_variant_only_store() -> Store {
    let store = Store::new();
    let n = 40_usize;
    let mut list = String::new();
    for s in 0..n {
        let sample_name = format!("S{s:02}");
        let mut vcf = format!(
            "##fileformat=VCFv4.3\n\
             ##contig=<ID=chr1,length=240000000>\n\
             ##contig=<ID=chrX,length=160000000>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
             ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}\n"
        );
        // S01 is a duplicate of S00.
        let src = if s == 1 { 0 } else { s };
        let pop = usize::from(src >= 20);
        for site in 0..120_usize {
            let pos = 10_000 + site * 200;
            // Population-differentiated frequencies (0.15 vs 0.65) for PCA + KING kinship.
            let p_pct = if site % 2 == pop { 65 } else { 15 };
            let a0 = usize::from(mix(site, src * 2) % 100 < p_pct);
            let a1 = usize::from(mix(site, src * 2 + 1) % 100 < p_pct);
            let copies = a0 + a1;
            if copies > 0 {
                let gt = if copies == 2 { "1/1" } else { "0/1" };
                let _ = writeln!(vcf, "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t{gt}:50");
            }
        }
        // Singleton at pos 50_000 carried only by S00.
        if s == 0 {
            let _ = writeln!(vcf, "chr1\t50000\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:50");
        }
        // Rare causal variants at pos 60_000..60_200 carried by S00..S05 (for gene-test/GWAS).
        if s < 6 {
            let pos = 60_000 + (s % 3) * 100;
            let _ = writeln!(vcf, "chr1\t{pos}\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t0/1:50");
        }
        // 120 non-PAR chrX sites (odd = male hom-alt only, even = female het+hom-alt).
        let is_male = s % 2 == 1;
        for site in 0..120_usize {
            let pos = 5_000_000 + site * 400_000;
            let a0 = usize::from(mix(site + 500, s * 2) % 100 < 35);
            let a1 = if is_male {
                a0
            } else {
                usize::from(mix(site + 500, s * 2 + 1) % 100 < 35)
            };
            let copies = a0 + a1;
            if copies > 0 {
                let gt = if copies == 2 { "1/1" } else { "0/1" };
                let _ = writeln!(vcf, "chrX\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t{gt}:50");
            }
        }
        let path = store.write(&format!("{sample_name}.vcf"), &vcf);
        let _ = writeln!(list, "{path}");
    }
    let list_path = store.write("inputs.list", &list);
    store.run("ingest", &["--input-list", &list_path, "--plaintext"]);
    store
}

#[tokio::test]
#[allow(clippy::too_many_lines)]
async fn variant_only_store_warns_and_assume_hom_ref_restores_all_cohort_analytics() {
    let store = build_variant_only_store();

    // 1. Engine detects variant-only store (`total_ref_blocks == 0`).
    let mut engine = WarptileEngine::open_existing(&store.path("store"), EngineConfig::default())
        .await
        .unwrap();
    assert!(
        engine.is_variant_only_store(),
        "single-sample variant-only store must be detected"
    );

    // 2. Query summary WITHOUT `--assume-hom-ref`: emits warning and reports corrupted singleton
    //    `AN = 2, AF = 0.50`.
    let out_no = store.path("sum_no.tsv");
    let (_, stderr_no) = store.run(
        "query",
        &[
            "--plaintext",
            "--mode",
            "summary",
            "--contig",
            "chr1",
            "--out",
            &out_no,
        ],
    );
    assert!(
        stderr_no.contains("total_ref_blocks == 0") && stderr_no.contains("--assume-hom-ref"),
        "expected variant-only warning, got: {stderr_no}"
    );
    let rows_no = read_tsv(&out_no);
    let singleton_no = rows_no.iter().find(|r| r["POS"] == "50000").unwrap();
    assert_eq!(singleton_no["AN"], "2");
    assert_eq!(singleton_no["AC"], "1");

    // 3. Centralized `AssumeHomRef::genome_wide()` vs target-BED scoping on `WarptileEngine`:
    let rows_off = engine
        .query_region_summary(ContigId(1), 49_000, 61_000, VariantClass::Snv)
        .unwrap();
    let s_off = rows_off.iter().find(|r| r.pos_0based == 49_999).unwrap();
    assert_eq!(s_off.an_non_star, 2);
    assert_eq!(s_off.hwe_hom_ref, 0);

    engine.set_assume_hom_ref(Some(AssumeHomRef::genome_wide()));
    let rows_on = engine
        .query_region_summary(ContigId(1), 49_000, 61_000, VariantClass::Snv)
        .unwrap();
    let s_on = rows_on.iter().find(|r| r.pos_0based == 49_999).unwrap();
    assert_eq!(s_on.ac, 1);
    assert_eq!(s_on.an_non_star, 80);
    assert_eq!(s_on.hwe_hom_ref, 39);
    assert!(
        (s_on.hwe_mid_p - 0.5).abs() < 1e-12,
        "singleton mid-p={}",
        s_on.hwe_mid_p
    );

    // Target-BED scoped `AssumeHomRef`: cover [49_900, 50_100) only -> singleton gets AN=80,
    // while site at 60_000 outside BED stays AN = 2 * carriers (unassumed)!
    let mut targets = BTreeMap::new();
    targets.insert(ContigId(1), vec![(49_900_u32, 50_100_u32)]);
    engine.set_assume_hom_ref(Some(AssumeHomRef::with_targets(targets)));
    let rows_bed = engine
        .query_region_summary(ContigId(1), 49_000, 61_000, VariantClass::Snv)
        .unwrap();
    let bed_in = rows_bed.iter().find(|r| r.pos_0based == 49_999).unwrap();
    let bed_out = rows_bed.iter().find(|r| r.pos_0based == 59_999).unwrap();
    assert_eq!(bed_in.an_non_star, 80);
    assert!(bed_out.an_non_star < 80, "outside BED must stay unassumed");

    // 4. GWAS and PCA via centralized `AssumeHomRef::genome_wide()` on `WarptileEngine`:
    engine.set_assume_hom_ref(Some(AssumeHomRef::genome_wide()));
    let subjects = engine.live_subjects(None).unwrap();
    assert_eq!(subjects.len(), 40);
    let mut plan = SitePlan::new(subjects.clone(), None).unwrap();
    plan.restrict(
        GwasRegion {
            contig: Some(ContigId(1)),
            start_0based: Some(0),
            end_0based_excl: Some(40_000),
        },
        None,
    );
    let pca = engine
        .pca(
            &plan,
            PcaOptions {
                components: 2,
                tolerance: 1e-3,
                keep: 16 << 20,
            },
        )
        .unwrap();
    assert!(pca.alleles >= 80, "PCA must recover autosomal sites");
    // Population 0 (0..20) vs Population 1 (20..40) cleanly separated on PC1!
    let mean0: f64 = (0..20).map(|i| pca.scores[i * 2]).sum::<f64>() / 20.0;
    let mean1: f64 = (20..40).map(|i| pca.scores[i * 2]).sum::<f64>() / 20.0;
    assert!(
        (mean0 - mean1).abs() > 0.15,
        "PCA PC1 must separate populations under AssumeHomRef: {mean0:.3} vs {mean1:.3}"
    );

    // GWAS on causal carrier sites (`60_000..60_200`): tests all 40 subjects (N=40), NOT just carriers!
    let y: Vec<Option<f64>> = (0..40)
        .map(|i| Some(if i < 6 { 5.0 } else { 0.0 }))
        .collect();
    let gwas_plan = engine.gwas_plan(&[y], None, None).unwrap();
    let gwas_win = warptile_core::WindowId::from_linear_pos(ContigId(1), 60_000).0;
    let gwas_sites = engine
        .gwas_window(
            &gwas_plan,
            GwasRegion {
                contig: Some(ContigId(1)),
                start_0based: Some(59_000),
                end_0based_excl: Some(61_000),
            },
            gwas_win,
            None,
        )
        .unwrap();
    assert_eq!(gwas_sites.len(), 3);
    for site in &gwas_sites {
        let tr = &site.traits[0];
        assert_eq!(tr.n, 40, "GWAS must evaluate all 40 subjects");
        assert!(tr.beta.unwrap() > 3.0);
    }

    // 5. CLI `relatedness` without vs with `--assume-hom-ref`:
    let rel_fail = store.path("rel_fail.tsv");
    let (ok_no, _, stderr_rel_no) = store.run_raw(
        "relatedness",
        &["--plaintext", "--out", &rel_fail, "--contig", "chr1"],
    );
    assert!(
        !ok_no,
        "relatedness without --assume-hom-ref must fail on 0 usable sites"
    );
    assert!(stderr_rel_no.contains("total_ref_blocks == 0"));

    let rel_ok = store.path("rel_ok.tsv");
    let (rel_status, stderr_rel_ok) = store.run(
        "relatedness",
        &[
            "--plaintext",
            "--assume-hom-ref",
            "--contig",
            "chr1",
            "--out",
            &rel_ok,
        ],
    );
    assert!(!stderr_rel_ok.contains("total_ref_blocks == 0"));
    assert_eq!(rel_status["assume_hom_ref"], true);
    let rel_rows = read_tsv(&rel_ok);
    let dup = rel_rows
        .iter()
        .find(|r| {
            (r["IID1"] == "S00" && r["IID2"] == "S01") || (r["IID1"] == "S01" && r["IID2"] == "S00")
        })
        .expect("S00-S01 duplicate must be recovered");
    assert_eq!(dup["RELATION"], "duplicate");
    let kin: f64 = dup["KINSHIP"].parse().unwrap();
    assert!((kin - 0.5).abs() < 0.05, "dup kinship={kin}");

    // 6. CLI `sex-check --assume-hom-ref` on variant-only store classifies males & females!
    let sex_out = store.path("sex.tsv");
    let (sex_status, stderr_sex) = store.run(
        "sex-check",
        &[
            "--plaintext",
            "--no-genotype-depth",
            "--assume-hom-ref",
            "--out",
            &sex_out,
        ],
    );
    assert!(!stderr_sex.contains("total_ref_blocks == 0"));
    assert_eq!(sex_status["assume_hom_ref"], true);
    let sex_rows = read_tsv(&sex_out);
    let correct = sex_rows
        .iter()
        .filter(|r| {
            let idx: usize = r["IID"][1..].parse().unwrap();
            let expected = if idx % 2 == 1 { "male" } else { "female" };
            r["SEX"] == expected
        })
        .count();
    assert_eq!(
        correct, 40,
        "all 40 samples must be classified under --assume-hom-ref"
    );

    // 7. CLI `--assume-hom-ref` / `--assume-hom-ref-bed` on all wired commands (`query`, `an`,
    //    `gwas`, `gene-test`, `pca`, `relatedness`, `sex-check`), while unwired commands (e.g.
    //    `prs`) reject `--assume-hom-ref` instead of silently ignoring it!
    let rel_bed = store.write("rel_targets.bed", "chr1\t9000\t40000\n");
    let rel_bed_out = store.path("rel_bed.tsv");
    let (rel_bed_status, _) = store.run(
        "relatedness",
        &[
            "--plaintext",
            "--assume-hom-ref-bed",
            &rel_bed,
            "--contig",
            "chr1",
            "--out",
            &rel_bed_out,
        ],
    );
    assert_eq!(rel_bed_status["assume_hom_ref"], true);
    assert_eq!(rel_bed_status["assume_hom_ref_scoped"], true);

    let sex_bed = store.write("sex_targets.bed", "chrX\t4000000\t60000000\n");
    let sex_bed_out = store.path("sex_bed.tsv");
    let (sex_bed_status, _) = store.run(
        "sex-check",
        &[
            "--plaintext",
            "--no-genotype-depth",
            "--assume-hom-ref-bed",
            &sex_bed,
            "--out",
            &sex_bed_out,
        ],
    );
    assert_eq!(sex_bed_status["assume_hom_ref"], true);
    assert_eq!(sex_bed_status["assume_hom_ref_scoped"], true);

    // 7a. CLI `query --mode summary --assume-hom-ref` & `--assume-hom-ref-bed`:
    let q_out = store.path("query_homref.tsv");
    let (q_status, q_stderr) = store.run(
        "query",
        &[
            "--plaintext",
            "--mode",
            "summary",
            "--contig",
            "chr1",
            "--assume-hom-ref",
            "--out",
            &q_out,
        ],
    );
    assert!(!q_stderr.contains("total_ref_blocks == 0"));
    assert_eq!(q_status["assume_hom_ref"], true);
    let q_rows = read_tsv(&q_out);
    let q_single = q_rows.iter().find(|r| r["POS"] == "50000").unwrap();
    assert_eq!(q_single["AC"], "1");
    assert_eq!(q_single["AN"], "80");

    // 7b. CLI `an --assume-hom-ref` at singleton pos 49_999 (0-based):
    let (an_status, an_stderr) = store.run(
        "an",
        &[
            "--plaintext",
            "--contig",
            "chr1",
            "--pos",
            "49999",
            "--assume-hom-ref",
        ],
    );
    assert!(!an_stderr.contains("total_ref_blocks == 0"));
    assert_eq!(an_status["assume_hom_ref"], true);
    assert_eq!(an_status["ac"], 1);
    assert_eq!(an_status["an_non_star"], 80);

    // 7c. CLI `pca --assume-hom-ref` recovers population separation on PC1:
    let pca_out = store.path("pca_homref.tsv");
    let (pca_status, pca_stderr) = store.run(
        "pca",
        &[
            "--plaintext",
            "--components",
            "2",
            "--indep-pairwise",
            "1000kb",
            "1",
            "0.99",
            "--assume-hom-ref",
            "--out",
            &pca_out,
        ],
    );
    assert!(!pca_stderr.contains("total_ref_blocks == 0"));
    assert_eq!(pca_status["assume_hom_ref"], true);
    let pca_rows = read_tsv(&pca_out);
    assert_eq!(pca_rows.len(), 40);
    let cli_mean0: f64 = pca_rows
        .iter()
        .filter(|r| r["SAMPLE"][1..].parse::<usize>().unwrap() < 20)
        .map(|r| r["PC1"].parse::<f64>().unwrap())
        .sum::<f64>()
        / 20.0;
    let cli_mean1: f64 = pca_rows
        .iter()
        .filter(|r| r["SAMPLE"][1..].parse::<usize>().unwrap() >= 20)
        .map(|r| r["PC1"].parse::<f64>().unwrap())
        .sum::<f64>()
        / 20.0;
    assert!(
        (cli_mean0 - cli_mean1).abs() > 0.15,
        "CLI pca --assume-hom-ref PC1 must separate populations: {cli_mean0:.3} vs {cli_mean1:.3}"
    );

    // 7d. CLI `gwas --assume-hom-ref` tests all 40 subjects at causal sites 60_000..60_200:
    let mut pheno_txt = String::from("SAMPLE\tY\n");
    for s in 0..40_usize {
        let val = if s < 6 { 5.0 } else { 0.0 } + (s % 5) as f64 * 0.05;
        let _ = writeln!(pheno_txt, "S{s:02}\t{val:.4}");
    }
    let pheno_path = store.write("pheno.tsv", &pheno_txt);
    let gwas_out = store.path("gwas_homref.tsv");
    let (gwas_status, gwas_stderr) = store.run(
        "gwas",
        &[
            "--plaintext",
            "--phenotypes",
            &pheno_path,
            "--contig",
            "chr1",
            "--start",
            "59000",
            "--end",
            "61000",
            "--assume-hom-ref",
            "--out",
            &gwas_out,
        ],
    );
    assert!(!gwas_stderr.contains("total_ref_blocks == 0"));
    assert_eq!(gwas_status["assume_hom_ref"], true);
    let gwas_rows = read_tsv(&gwas_out);
    assert_eq!(gwas_rows.len(), 3);
    for row in &gwas_rows {
        assert_eq!(row["N"], "40", "CLI gwas must evaluate all 40 subjects");
        let beta: f64 = row["BETA"].parse().unwrap();
        assert!(beta > 3.0, "expected strong positive beta, got {beta}");
    }

    // 7e. CLI `gene-test --assume-hom-ref-bed` tests all 3 rare causal variants in region BED:
    let gene_bed = store.write("gene_regions.bed", "chr1\t59000\t61000\tCAUSAL_GENE\n");
    let gt_out = store.path("gene_test_homref.tsv");
    let (gt_status, gt_stderr) = store.run(
        "gene-test",
        &[
            "--plaintext",
            "--phenotypes",
            &pheno_path,
            "--regions",
            &gene_bed,
            "--max-af",
            "0.25",
            "--assume-hom-ref-bed",
            &gene_bed,
            "--out",
            &gt_out,
        ],
    );
    assert!(!gt_stderr.contains("total_ref_blocks == 0"));
    assert_eq!(gt_status["assume_hom_ref"], true);
    assert_eq!(gt_status["assume_hom_ref_scoped"], true);
    let gt_rows = read_tsv(&gt_out);
    let causal_row = gt_rows
        .iter()
        .find(|r| r["GENE"] == "CAUSAL_GENE" && r["MASK"] != "ALL")
        .expect("CAUSAL_GENE row must be present");
    assert_eq!(causal_row["ALLELES"], "3");
    let p_burden: f64 = causal_row["P_BURDEN"].parse().unwrap();
    assert!(p_burden < 1e-6, "expected strong burden p, got {p_burden}");

    // 7f. Unwired commands (e.g. `prs`) must still reject `--assume-hom-ref` (B3), while `stats`
    //     and `sql` emit the variant-only warning on `total_ref_blocks == 0` stores (M1).
    let (prs_accepted, _, prs_err) = store.run_raw("prs", &["--plaintext", "--assume-hom-ref"]);
    assert!(
        !prs_accepted && prs_err.contains("--assume-hom-ref"),
        "B3: unwired `prs` must reject --assume-hom-ref, got ok={prs_accepted}: {prs_err}"
    );
    let (_, stats_stderr) = store.run("stats", &["--plaintext", "--format", "json"]);
    assert!(
        stats_stderr.contains("total_ref_blocks == 0"),
        "expected variant-only warning from `stats`, got: {stats_stderr}"
    );
    #[cfg(feature = "sql")]
    {
        let (_, sql_stderr) = store.run(
            "sql",
            &["--plaintext", "SELECT count(*) AS n FROM variants"],
        );
        assert!(
            sql_stderr.contains("total_ref_blocks == 0"),
            "expected variant-only warning from `sql`, got: {sql_stderr}"
        );
    }

    // Engine-level gene-test with target-BED `AssumeHomRef`:
    let mut gene_targets = BTreeMap::new();
    gene_targets.insert(ContigId(1), vec![(59_000_u32, 61_000_u32)]);
    engine.set_assume_hom_ref(Some(AssumeHomRef::with_targets(gene_targets)));
    let qt: Vec<Option<f64>> = (0..40)
        .map(|s| Some(if s < 6 { 5.0 } else { 0.0 } + f64::from(s % 5) * 0.05))
        .collect();
    let gplan = engine
        .gene_plan(
            warptile_analytics::TraitKind::Quantitative,
            &[qt],
            None,
            &[],
            None,
        )
        .unwrap();
    let uids: std::collections::BTreeSet<_> = gwas_sites.iter().map(|s| s.allele_uid).collect();
    let gene_alleles = engine.gene_alleles(&gplan, gwas_win, &uids).unwrap();
    assert_eq!(gene_alleles.len(), 3);
    let allele_refs: Vec<&_> = gene_alleles.iter().collect();
    let (tests, _) = gplan.test_sets(
        0,
        &allele_refs,
        &[vec![0, 1, 2]],
        &warptile_analytics::GeneTestOptions::default(),
    );
    assert_eq!(tests[0].alleles, 3);
    assert_eq!(tests[0].low_call_rate, 0);
    assert!(tests[0].p_burden.unwrap() < 1e-6);

    // Also verify `kinship` directly on engine with `AssumeHomRef` enabled.
    engine.set_assume_hom_ref(Some(AssumeHomRef::genome_wide()));
    let kplan = engine
        .kinship_plan(KinshipOptions::default(), None)
        .unwrap();
    let k = engine.kinship(&kplan).unwrap();
    assert!(k.sites >= 80 && k.pairs.iter().any(|p| p.kinship > 0.45));
}
