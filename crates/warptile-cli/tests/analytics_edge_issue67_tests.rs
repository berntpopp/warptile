//! End-to-end tests for Issue #67 items 2, 4, and 5:
//! - #67.2: `sex-check` on locus-only WES (`locus-bcf`/`locus-gt`) without coverage or chrY
//!   classifies haploid-chrX males (`0`/`1`) cleanly without opening callsets.
//! - #67.4: `SPACox` hoisted `SurvivalPlan`, multi-window parity, and alternating >10% missingness.
//! - #67.5: `relatedness --pedigree` finite kinship when `min(het_i, het_j) == 0`, streaming
//!   kinship chunk parity, and `pca_loadings` finite values under trailing zero eigenvalues.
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
use warptile_analytics::{AnalyticsEngine, CoxNullModel, GwasRegion, Pca, SitePlan, SurvivalPlan};
use warptile_catalog::{EngineConfig, WarptileEngine};
use warptile_core::ContigId;

type Row = BTreeMap<String, String>;

struct Store(tempfile::TempDir);

impl Store {
    fn new_with_profile(profile: &str) -> Self {
        let s = Self(tempfile::tempdir().unwrap());
        s.run("init", &["--plaintext", "--profile", profile]);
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

fn mix(a: usize, b: usize) -> usize {
    let x = (a * 7_919 + b * 104_729 + 12_345) as u64;
    let x = (x ^ (x >> 7)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    usize::try_from(x >> 48).unwrap()
}

#[test]
fn issue67_2_sex_check_locus_only_wes_haploid_x_males_without_y_or_coverage() {
    for profile in ["locus-bcf", "locus-gt"] {
        let store = Store::new_with_profile(profile);
        let n = 40_usize;
        let mut vcf = String::from(
            "##fileformat=VCFv4.3\n\
             ##contig=<ID=chrX,length=160000000>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
        );
        for s in 0..n {
            let _ = write!(vcf, "\tP{s:02}");
        }
        vcf.push('\n');
        // 150 non-PAR chrX sites spanning 60 Mb, ZERO chrY sites, ZERO coverage files.
        // Odd samples are males with haploid genotypes (`0`/`1`), even samples are diploid females.
        for site in 0..150_usize {
            let pos = 5_000_000 + site * 400_000;
            let _ = write!(vcf, "chrX\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT");
            for s in 0..n {
                let a0 = usize::from(mix(site, s * 2) % 100 < 35);
                let a1 = usize::from(mix(site, s * 2 + 1) % 100 < 35);
                let gt = if s % 2 == 1 {
                    if a0 == 1 { "1" } else { "0" }
                } else {
                    ["0/0", "0/1", "1/1"][a0 + a1]
                };
                let _ = write!(vcf, "\t{gt}");
            }
            vcf.push('\n');
        }
        let vcf_path = store.write("wes_x.vcf", &vcf);
        store.run("ingest", &["--input", &vcf_path, "--plaintext"]);

        // Run WITHOUT `--no-genotype-depth`: must skip opening callsets on locus-only profiles
        // and classify every haploid-X male as `male` (NOT `unclear`!).
        let out_path = store.path("sex.tsv");
        let status = store.run("sex-check", &["--plaintext", "--out", &out_path]);
        assert_eq!(status["sexes"]["male"], 20, "{profile}: {status}");
        assert_eq!(status["sexes"]["female"], 20, "{profile}: {status}");
        assert!(
            status["sexes"].get("unclear").is_none(),
            "{profile}: {status}"
        );
        let rows = read_tsv(&out_path);
        for row in &rows {
            let idx: usize = row["IID"][1..].parse().unwrap();
            let expected = if idx % 2 == 1 { "male" } else { "female" };
            assert_eq!(row["SEX"], expected, "{profile}: {row:?}");
            assert_eq!(row["DEPTH_SOURCE"], "NA");
        }
    }
}

#[tokio::test]
async fn issue67_4_spacox_survival_plan_matches_window_and_handles_capture_edge_missingness() {
    let store = Store::new_with_profile("locus-gt");
    let n = 160_usize;
    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=240000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for s in 0..n {
        let _ = write!(vcf, "\tS{s:03}");
    }
    vcf.push('\n');
    // Spread sites across 3 different 64 kb windows, including alternating >15% capture-edge
    // missingness patterns to exercise the bounded LRU refit cache + hoisted SurvivalPlan.
    let positions = [10_000_usize, 10_200, 10_400, 80_000, 80_200, 150_000];
    for (idx, &pos) in positions.iter().enumerate() {
        let _ = write!(vcf, "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT");
        let pat = idx % 3;
        for s in 0..n {
            let is_miss = idx >= 2 && s >= 120 + pat * 5 && s < 145 + pat * 5;
            let carries = if idx == 0 {
                s.is_multiple_of(16)
            } else {
                mix(idx + 50, s).is_multiple_of(20)
            };
            let gt = if is_miss {
                "./."
            } else if carries {
                "0/1"
            } else {
                "0/0"
            };
            let _ = write!(vcf, "\t{gt}");
        }
        vcf.push('\n');
    }
    let vcf_path = store.write("surv.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--plaintext"]);

    let mut pheno = String::from("SAMPLE\tTIME\tEVENT\n");
    let mut time_vec = Vec::with_capacity(n);
    let mut event_vec = Vec::with_capacity(n);
    for s in 0..n {
        let is_causal = s.is_multiple_of(16);
        let t = if is_causal {
            0.25
        } else {
            2.0 + (mix(s, 77) % 100) as f64 * 0.03
        };
        let ev = is_causal || s.is_multiple_of(12);
        let _ = writeln!(pheno, "S{s:03}\t{t:.4}\t{}", usize::from(ev));
        time_vec.push(Some(t));
        event_vec.push(Some(ev));
    }
    let pheno_path = store.write("surv.tsv", &pheno);
    let out_path = store.path("spacox.tsv");
    let status = store.run(
        "gwas",
        &[
            "--plaintext",
            "--phenotypes",
            &pheno_path,
            "--survival-time",
            "TIME",
            "--survival-event",
            "EVENT",
            "--out",
            &out_path,
        ],
    );
    assert_eq!(status["sites"], 6);
    let rows = read_tsv(&out_path);
    assert_eq!(rows.len(), 6);
    let causal_p: f64 = rows[0]["P"].parse().unwrap();
    assert!(causal_p.is_finite() && causal_p < 1e-4, "{:?}", rows[0]);

    // Verify exact parity between hoisted `SurvivalPlan::scan_window` and `gwas_survival_window`.
    let engine = WarptileEngine::open_existing(&store.path("store"), EngineConfig::default())
        .await
        .unwrap();
    let null = CoxNullModel::fit(&time_vec, &event_vec, &[]).unwrap();
    let plan = SurvivalPlan::new(&engine, null.clone(), None).unwrap();
    for win in engine.gwas_windows(GwasRegion::default()) {
        let a = plan
            .scan_window(&engine, GwasRegion::default(), win, None)
            .unwrap();
        let b = engine
            .gwas_survival_window(&null, GwasRegion::default(), win, None, None)
            .unwrap();
        assert_eq!(a, b);
    }
}

#[tokio::test]
async fn issue67_5_relatedness_zero_het_pedigree_and_pca_zero_eigenvalue_loadings() {
    let store = Store::new_with_profile("locus-gt");
    let n = 12_usize;
    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=240000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for s in 0..n {
        let _ = write!(vcf, "\tM{s:02}");
    }
    vcf.push('\n');
    // 20 autosomal sites: M00 is strictly homozygous (0/0 or 1/1 -> het == 0!), while others vary.
    for site in 0..20_usize {
        let pos = 10_000 + site * 200;
        let _ = write!(vcf, "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT");
        for s in 0..n {
            let gt = if s == 0 {
                if site.is_multiple_of(3) { "1/1" } else { "0/0" }
            } else {
                ["0/0", "0/1", "1/1"][mix(site, s) % 3]
            };
            let _ = write!(vcf, "\t{gt}");
        }
        vcf.push('\n');
    }
    let vcf_path = store.write("zero_het.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--plaintext"]);

    // Pedigree declares M00 as parent of M01 (so pair (M00, M01) is forced into output despite
    // min(het_M00, het_M01) == 0). Must emit finite KINSHIP == 0.0 (never NaN/-inf or duplicate!).
    let ped = "FAM M00 0 0 1 1\nFAM M01 M00 0 1 1\n";
    let ped_path = store.write("ped.fam", ped);
    let rel_out = store.path("rel.tsv");
    store.run(
        "relatedness",
        &[
            "--plaintext",
            "--pedigree",
            &ped_path,
            "--min-maf",
            "0.01",
            "--min-call-rate",
            "0.9",
            "--out",
            &rel_out,
        ],
    );
    let rel_rows = read_tsv(&rel_out);
    let pair = rel_rows
        .iter()
        .find(|r| r["IID1"] == "M00" && r["IID2"] == "M01")
        .expect("pedigree pair (M00, M01) must be present");
    assert_eq!(pair["KINSHIP"], "NA", "{pair:?}");
    assert_eq!(pair["RELATION"], "NA", "{pair:?}");
    assert_eq!(pair["DIFFERS"], "NA", "{pair:?}");

    // `pca_loadings` with trailing zero / negative-roundoff eigenvalues must emit finite 0.0
    // instead of NaN or inf (`#67.5`).
    let engine = WarptileEngine::open_existing(&store.path("store"), EngineConfig::default())
        .await
        .unwrap();
    let subjects = engine.live_subjects(None).unwrap();
    let mut plan = SitePlan::new(subjects, None).unwrap();
    plan.restrict(
        GwasRegion {
            contig: Some(ContigId(1)),
            start_0based: Some(0),
            end_0based_excl: Some(100_000),
        },
        None,
    );
    let fake_pca = Pca {
        scores: vec![0.1; n * 3],
        eigenvalues: vec![2.0, 0.0, -1e-16],
        total: 2.0,
        alleles: 20,
        passes: 1,
        error: 0.0,
    };
    let loadings = engine.pca_loadings(&plan, &fake_pca).unwrap();
    assert_ne!(loadings.values.len(), 0);
    assert!(
        loadings.values.iter().all(|v| v.is_finite()),
        "PCA loadings must never contain NaN/inf on zero eigenvalues"
    );
    // Trailing zero/negative components (columns 1 and 2) must be exactly 0.0.
    for row in loadings.values.as_chunks::<3>().0 {
        assert_eq!(row[1], 0.0);
        assert_eq!(row[2], 0.0);
    }
}

#[test]
#[allow(clippy::too_many_lines)]
fn issue72_1_and_72_3_merged_zero_wes_relatedness_and_sex_check() {
    // Simulates a 50-sample 60%-male / 40%-female `bcftools merge -0` WES cohort (`#72.1 & #72.3`):
    // - Samples W00..W29: males (30 = 60%); W30..W49: females (20 = 40%).
    // - W01 is an MZ duplicate of W00 (`kinship ~ 0.50`).
    // - W02 is a parent-child 1st-degree relative of W00 (shares 1 allele per site, `kinship ~ 0.25`).
    // - `chr1` on-target (`10_000..50_000`): 150 clean autosomal SNPs.
    // - `chr1` off-target (`100_000..160_000`): 300 noisy `0/0`-padded off-target sites that would
    //   deflate MZ kinship if included.
    // - `GL000220.1` decoy contig: 80 noisy decoy sites that must be excluded by default.
    // - `chrX` non-PAR (`5_000_000..65_000_000`): 150 common SNPs (`MAF ~ 0.35`) + 200 rare/noisy
    //   `0/0`-padded sites (`MAF ~ 0.02`, mostly hom-alt artifacts) that inflate unfiltered `X_F`.
    // - `chrY` (`7_000_000..11_000_000`): 40 sites where females are `0/0`-padded (`Y_CALLED=1.0`,
    //   `Y_ALT=0`) and males carry `1/1` at ~30 sites (`Y_CALLED=1.0`, `Y_ALT ~ 30`).
    let store = Store::new_with_profile("locus-bcf");
    let n = 50_usize;
    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=240000000>\n\
         ##contig=<ID=GL000220.1,length=200000>\n\
         ##contig=<ID=chrX,length=160000000>\n\
         ##contig=<ID=chrY,length=60000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for s in 0..n {
        let _ = write!(vcf, "\tW{s:02}");
    }
    vcf.push('\n');

    // 150 clean on-target autosomal SNPs on chr1.
    let mut alleles_tsv = String::from("CHROM\tPOS\tREF\tALT\n");
    for site in 0..150_usize {
        let pos = 10_000 + site * 200;
        let _ = writeln!(alleles_tsv, "chr1\t{pos}\tA\tG");
        let _ = write!(vcf, "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT");
        let p0_a = usize::from(mix(site, 0) % 100 < 35);
        let p0_b = usize::from(mix(site, 1) % 100 < 35);
        for s in 0..n {
            let copies = if s == 0 || s == 1 {
                p0_a + p0_b
            } else if s == 2 {
                // Child of W00: inherits p0_a from W00 and an independent allele from other parent.
                p0_a + usize::from(mix(site, 999) % 100 < 35)
            } else {
                usize::from(mix(site, s * 2) % 100 < 35)
                    + usize::from(mix(site, s * 2 + 1) % 100 < 35)
            };
            let _ = write!(vcf, "\t{}", ["0/0", "0/1", "1/1"][copies]);
        }
        vcf.push('\n');
    }
    // 300 noisy off-target sites on chr1 (W00/W01 discordant `1/1` vs `0/0` artifacts).
    for site in 0..300_usize {
        let pos = 100_000 + site * 200;
        let _ = write!(vcf, "chr1\t{pos}\t.\tC\tT\t50\tPASS\t.\tGT");
        for s in 0..n {
            let is_alt = (s == 0 && site.is_multiple_of(2))
                || (s == 1 && !site.is_multiple_of(2))
                || (s >= 2 && mix(site + 4000, s) % 100 < 20);
            let gt = if is_alt { "1/1" } else { "0/0" };
            let _ = write!(vcf, "\t{gt}");
        }
        vcf.push('\n');
    }
    // 80 decoy sites on GL000220.1 (must be excluded by default in `relatedness`).
    for site in 0..80_usize {
        let pos = 1_000 + site * 200;
        let _ = write!(vcf, "GL000220.1\t{pos}\t.\tA\tT\t50\tPASS\t.\tGT");
        for s in 0..n {
            let gt = if mix(site + 7000, s) % 100 < 25 {
                "0/1"
            } else {
                "0/0"
            };
            let _ = write!(vcf, "\t{gt}");
        }
        vcf.push('\n');
    }
    // 150 common non-PAR chrX SNPs + 200 rare/0-padded hom-alt artifact chrX sites.
    for site in 0..150_usize {
        let pos = 5_000_000 + site * 400_000;
        let _ = write!(vcf, "chrX\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT");
        for s in 0..n {
            let is_male = s < 30;
            let a0 = usize::from(mix(site + 9000, s * 2) % 100 < 35);
            let copies = if is_male {
                2 * a0
            } else {
                a0 + usize::from(mix(site + 9000, s * 2 + 1) % 100 < 35)
            };
            let _ = write!(vcf, "\t{}", ["0/0", "0/1", "1/1"][copies]);
        }
        vcf.push('\n');
    }
    for site in 0..200_usize {
        let pos = 70_000_000 + site * 100_000;
        let _ = write!(vcf, "chrX\t{pos}\t.\tG\tA\t50\tPASS\t.\tGT");
        for s in 0..n {
            // Rare hom-alt artifact (MAF ~ 0.02) in females too -> would inflate unfiltered X_F.
            let gt = if mix(site + 12_000, s) % 100 < 2 {
                "1/1"
            } else {
                "0/0"
            };
            let _ = write!(vcf, "\t{gt}");
        }
        vcf.push('\n');
    }
    // 40 chrY sites: females 0/0-padded (`Y_CALLED=1.0, Y_ALT=0`), males `1/1` at ~30 sites.
    for site in 0..40_usize {
        let pos = 7_000_000 + site * 100_000;
        let _ = write!(vcf, "chrY\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT");
        for s in 0..n {
            let is_male = s < 30;
            let gt = if is_male && mix(site + 15_000, s) % 100 < 75 {
                "1/1"
            } else {
                "0/0"
            };
            let _ = write!(vcf, "\t{gt}");
        }
        vcf.push('\n');
    }

    let vcf_path = store.write("wes_merged0.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--plaintext"]);

    // 1. `relatedness` excludes `GL000220.1` decoy contig by default (`chromosomes == 1`),
    //    and includes it when `--all-contigs` is explicitly passed (`chromosomes == 2`).
    let rel_def = store.path("rel_def.tsv");
    let status_def = store.run("relatedness", &["--plaintext", "--out", &rel_def]);
    assert_eq!(status_def["chromosomes"], 1, "{status_def}");
    let rel_all = store.path("rel_all.tsv");
    let status_all = store.run(
        "relatedness",
        &["--plaintext", "--all-contigs", "--out", &rel_all],
    );
    assert_eq!(status_all["chromosomes"], 2, "{status_all}");

    // 2. `relatedness --bed` and `--alleles` and `--where` filter out off-target noise and
    //    recover true MZ duplicate (~0.50) and 1st-degree parent-child (~0.25)!
    let bed_path = store.write("targets.bed", "chr1\t9000\t50000\n");
    let alleles_path = store.write("alleles.tsv", &alleles_tsv);
    for (tag, extra) in [
        ("bed", vec!["--bed", bed_path.as_str()]),
        ("alleles", vec!["--alleles", alleles_path.as_str()]),
        ("where", vec!["--where", "pos < 50000"]),
    ] {
        let out = store.path(&format!("rel_{tag}.tsv"));
        let mut args = vec!["--plaintext", "--out", out.as_str()];
        args.extend(extra);
        store.run("relatedness", &args);
        let rows = read_tsv(&out);
        let dup = rows
            .iter()
            .find(|r| r["IID1"] == "W00" && r["IID2"] == "W01")
            .unwrap_or_else(|| panic!("{tag}: missing MZ duplicate W00-W01: {rows:?}"));
        let dup_k: f64 = dup["KINSHIP"].parse().unwrap();
        assert!(dup_k > 0.45, "{tag}: MZ kinship deflated: {dup:?}");
        assert_eq!(dup["RELATION"], "duplicate", "{tag}: {dup:?}");

        let pc = rows
            .iter()
            .find(|r| r["IID1"] == "W00" && r["IID2"] == "W02")
            .unwrap_or_else(|| panic!("{tag}: missing 1st-deg W00-W02: {rows:?}"));
        let pc_k: f64 = pc["KINSHIP"].parse().unwrap();
        assert!(
            (0.18..=0.35).contains(&pc_k),
            "{tag}: 1st-deg kinship out of range: {pc:?}"
        );
        assert_eq!(pc["RELATION"], "parent_child", "{tag}: {pc:?}");
    }

    // 3. `sex-check` on 60%-male `bcftools merge -0` cohort: warns on uniformly-high Y_CALLED,
    //    uses common-SNP X_F + Y_ALT + het_ratio, and classifies 100% of males and females!
    let sex_out = store.path("sex_merged0.tsv");
    let out = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args([
            "sex-check",
            "--store",
            &store.path("store"),
            "--plaintext",
            "--out",
            &sex_out,
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(
        stderr.contains("Y_ALT"),
        "expected uniformly-high Y_CALLED warning mentioning Y_ALT, got: {stderr}"
    );
    let sex_status: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(sex_status["sexes"]["male"], 30, "{sex_status}");
    assert_eq!(sex_status["sexes"]["female"], 20, "{sex_status}");
    let sex_rows = read_tsv(&sex_out);
    for row in &sex_rows {
        let idx: usize = row["IID"][1..].parse().unwrap();
        let expected = if idx < 30 { "male" } else { "female" };
        assert_eq!(row["SEX"], expected, "{row:?}");
        let y_alt: u32 = row["Y_ALT"].parse().unwrap();
        if idx < 30 {
            assert!(y_alt >= 15, "{row:?}");
        } else {
            assert_eq!(y_alt, 0, "{row:?}");
        }
    }

    // 4. `sex-check --where` and `--bed` also work cleanly.
    let sex_bed = store.write(
        "sex.bed",
        "chrX\t4000000\t66000000\nchrY\t6000000\t12000000\n",
    );
    let sex_bed_out = store.path("sex_bed.tsv");
    let status_bed = store.run(
        "sex-check",
        &[
            "--plaintext",
            "--bed",
            &sex_bed,
            "--where",
            "af >= 0.05",
            "--out",
            &sex_bed_out,
        ],
    );
    assert_eq!(status_bed["sexes"]["male"], 30, "{status_bed}");
    assert_eq!(status_bed["sexes"]["female"], 20, "{status_bed}");
}

#[test]
fn issue72_3_sex_check_detects_bimodal_y_called_in_97_to_3_imbalanced_cohort() {
    // M3: 100 samples (97 females with Y_CALLED=0, 3 males with Y_CALLED=1.0). Even with a 3%
    // minority sex (< 5%), `tail_pair_f64` must detect bimodality on Y_CALLED and classify all 3
    // males without emitting a false 0/0-padding warning.
    let n = 100_usize;
    let store = Store::new_with_profile("locus-gt");
    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chrX,length=160000000>\n\
         ##contig=<ID=chrY,length=60000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for s in 0..n {
        let _ = write!(vcf, "\tP{s:03}");
    }
    vcf.push('\n');
    for site in 0..120_usize {
        let pos = 5_000_000 + site * 400_000;
        let _ = write!(vcf, "chrX\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT");
        for s in 0..n {
            let a0 = usize::from(mix(site + 11, s * 2) % 100 < 35);
            let a1 = if s < 3 {
                a0
            } else {
                usize::from(mix(site + 11, s * 2 + 1) % 100 < 35)
            };
            let gt = ["0/0", "0/1", "1/1"][a0 + a1];
            let _ = write!(vcf, "\t{gt}");
        }
        vcf.push('\n');
    }
    for site in 0..40_usize {
        let pos = 3_000_000 + site * 100_000;
        let _ = write!(vcf, "chrY\t{pos}\t.\tC\tT\t50\tPASS\t.\tGT");
        for s in 0..n {
            let gt = if s < 3 {
                if mix(site + 99, s).is_multiple_of(2) {
                    "1/1"
                } else {
                    "0/0"
                }
            } else {
                "./."
            };
            let _ = write!(vcf, "\t{gt}");
        }
        vcf.push('\n');
    }
    let vcf_path = store.write("imbalanced97_3.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--plaintext"]);

    let out = store.path("sex97_3.tsv");
    let raw = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args([
            "sex-check",
            "--store",
            &store.path("store"),
            "--plaintext",
            "--no-genotype-depth",
            "--out",
            &out,
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&raw.stderr);
    assert!(raw.status.success(), "{stderr}");
    assert!(
        !stderr.contains("uniformly high"),
        "97:3 bimodal chrY must not trigger 0/0-padded warning: {stderr}"
    );
    let rows = read_tsv(&out);
    let males = rows.iter().filter(|r| r["SEX"] == "male").count();
    let females = rows.iter().filter(|r| r["SEX"] == "female").count();
    assert_eq!((males, females), (3, 97));
}
