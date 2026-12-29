//! Integration regression tests for v0.5.1 Track 3 (`#78`, `#79.2`, `#79.3`):
//! - `.bed.gz` support across `relatedness --bed`, `sex-check --bed`, `--assume-hom-ref-bed`,
//!   `gene-test --mask-bed`, and `gene-test --regions`
//! - `--gene-priors --prior-power 0` uniform weights (`PRIOR_W == 1.0`, `Q_WBH == Q_BH`)
//! - Safe spool tempfiles beside output / annotation dir (relative path, `/dev/null`, and
//!   `annotate --merge` shared-dictionary promotion)
//! - Upfront `--exclude-from-gene-p` validation before opening the store (with late check retained
//!   for `--set-list` / `--mask-def`)
//! - Deterministic nested `(gene, trait)` Rayon parallelism & identical member-set reuse for
//!   multi-trait SKAT-O in both standard and excluded-mask gene-test runners
//! - `--recessive-compound-het` empty contig-wide phase guard (`WPHS` skipped for `PS` callsets)
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss,
    clippy::too_many_lines
)]

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use flate2::Compression;
use flate2::write::GzEncoder;
use serde_json::Value;

type Row = BTreeMap<String, String>;

struct Store(tempfile::TempDir);

impl Store {
    fn new() -> Self {
        let s = Self(tempfile::tempdir().unwrap());
        s.run("init", &[]);
        s
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.path().join(name)
    }

    fn path_str(&self, name: &str) -> String {
        self.path(name).to_str().unwrap().to_owned()
    }

    fn write(&self, name: &str, text: &str) -> String {
        let p = self.path(name);
        fs::write(&p, text).unwrap();
        p.to_str().unwrap().to_owned()
    }

    fn write_gz(&self, name: &str, text: &str) -> String {
        let p = self.path(name);
        let mut enc = GzEncoder::new(File::create(&p).unwrap(), Compression::default());
        enc.write_all(text.as_bytes()).unwrap();
        enc.finish().unwrap();
        p.to_str().unwrap().to_owned()
    }

    fn raw(&self, cmd: &str, args: &[&str]) -> Output {
        self.raw_in(self.0.path(), &[], cmd, args)
    }

    fn raw_in(&self, dir: &Path, envs: &[(&str, &str)], cmd: &str, args: &[&str]) -> Output {
        let mut c = Command::new(env!("CARGO_BIN_EXE_warptile"));
        c.current_dir(dir)
            .args([cmd, "--plaintext", "--store"])
            .arg(self.path("store"))
            .args(args);
        for &(k, v) in envs {
            c.env(k, v);
        }
        c.output().unwrap()
    }

    fn run(&self, cmd: &str, args: &[&str]) -> Value {
        let out = self.raw(cmd, args);
        assert!(
            out.status.success(),
            "{cmd} {args:?}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        serde_json::from_slice(&out.stdout).unwrap()
    }

    fn gt(&self, pheno: &str, out_name: &str, extra: &[&str]) -> (Value, String) {
        let out = self.path_str(out_name);
        let mut args = vec!["--phenotypes", pheno, "--out", &out];
        args.extend_from_slice(extra);
        (self.run("gene-test", &args), out)
    }
}

fn read_tsv(path: &Path) -> Vec<Row> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let header: Vec<String> = lines
        .next()
        .unwrap()
        .split('\t')
        .map(str::to_owned)
        .collect();
    lines
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let cells: Vec<String> = l.split('\t').map(str::to_owned).collect();
            assert_eq!(cells.len(), header.len(), "{cells:?}");
            header.iter().cloned().zip(cells).collect()
        })
        .collect()
}

fn assert_same_file(a: &str, b: &str) {
    assert_eq!(
        fs::read_to_string(a).unwrap(),
        fs::read_to_string(b).unwrap()
    );
}

fn vcf_header(n: usize, extra_contigs: &[&str], with_ps: bool) -> String {
    let mut text = String::from("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n");
    for c in extra_contigs {
        let _ = writeln!(text, "##contig=<ID={c},length=156040895>");
    }
    text.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    if with_ps {
        text.push_str("##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n");
    }
    text.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for i in 0..n {
        let _ = write!(text, "\tP{i:03}");
    }
    text.push('\n');
    text
}

fn push_site(vcf: &mut String, chrom: &str, pos: u32, carriers: &[usize], n: usize) {
    let _ = write!(vcf, "{chrom}\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
    for s in 0..n {
        vcf.push_str(if carriers.contains(&s) {
            "\t0/1"
        } else {
            "\t0/0"
        });
    }
    vcf.push('\n');
}

/// 100-sample cohort with 3 coding genes (`G1`, `G2`, `G3`), common `chr1`/`chrX` sites, 4
/// quantitative traits (`Q1..Q4`), and 2 binary traits (`B1..B2`).
fn build_cohort_store() -> (Store, String, String) {
    const N: usize = 100;
    let store = Store::new();
    let mut vcf = vcf_header(N, &["chrX"], false);
    for (pos, carriers) in [
        (1000_u32, &[0, 1, 2][..]),
        (1100, &[3, 4]),
        (1200, &[5, 6, 7]),
        (1300, &[8, 9]),
        (1400, &[10, 11]),
        (5000, &[12, 13]),
        (5100, &[14, 15, 16]),
        (5200, &[17, 18]),
        (9000, &[20, 21]),
        (9100, &[22, 23]),
    ] {
        push_site(&mut vcf, "chr1", pos, carriers, N);
    }
    for k in 0_u32..30 {
        let c1: Vec<usize> = (0..N)
            .filter(|&s| (s + k as usize).is_multiple_of(3))
            .collect();
        push_site(&mut vcf, "chr1", 20_000 + k * 100, &c1, N);
    }
    for k in 0_u32..30 {
        let cx: Vec<usize> = (0..N)
            .filter(|&s| s % 2 == 1 && (s + k as usize).is_multiple_of(4))
            .collect();
        push_site(&mut vcf, "chrX", 50_000_000 + k * 100, &cx, N);
    }
    let vcf_path = store.write("cohort.vcf", &vcf);
    store.run("ingest", &["--bulk-load", "--input", &vcf_path]);

    let ann_path = store.write(
        "ann.tsv",
        concat!(
            "CHROM\tPOS\tREF\tALT\tGENE\tGENE_ID\tCONSEQUENCE\tIMPACT\n",
            "chr1\t1000\tA\tG\tG1\tENSG00000000001\tstop_gained\tHIGH\n",
            "chr1\t1100\tA\tG\tG1\tENSG00000000001\tstop_gained\tHIGH\n",
            "chr1\t1200\tA\tG\tG1\tENSG00000000001\tmissense_variant\tMODERATE\n",
            "chr1\t1300\tA\tG\tG1\tENSG00000000001\tmissense_variant\tMODERATE\n",
            "chr1\t1400\tA\tG\tG1\tENSG00000000001\tsynonymous_variant\tLOW\n",
            "chr1\t5000\tA\tG\tG2\tENSG00000000002\tstop_gained\tHIGH\n",
            "chr1\t5100\tA\tG\tG2\tENSG00000000002\tmissense_variant\tMODERATE\n",
            "chr1\t5200\tA\tG\tG2\tENSG00000000002\tsynonymous_variant\tLOW\n",
            "chr1\t9000\tA\tG\tG3\tENSG00000000003\tstop_gained\tHIGH\n",
            "chr1\t9100\tA\tG\tG3\tENSG00000000003\tmissense_variant\tMODERATE\n",
        ),
    );
    store.run("annotate", &["--input", &ann_path]);

    let mut q_pheno = String::from("SAMPLE\tQ1\tQ2\tQ3\tQ4\n");
    let mut b_pheno = String::from("SAMPLE\tB1\tB2\n");
    for s in 0..N {
        let base = ((s * 17 + 3) % 29) as f64 / 10.0;
        let b1 = if s < 8 { 2.5 } else { 0.0 };
        let b2 = if (12..17).contains(&s) { -2.0 } else { 0.0 };
        let _ = writeln!(
            q_pheno,
            "P{s:03}\t{:.3}\t{:.3}\t{:.3}\t{:.3}",
            base + b1,
            base + b2,
            base * 0.5 - b1,
            ((s * 7 + 1) % 13) as f64,
        );
        let _ = writeln!(
            b_pheno,
            "P{s:03}\t{}\t{}",
            usize::from(s < 15),
            usize::from((10..28).contains(&s))
        );
    }
    let q_path = store.write("q_pheno.tsv", &q_pheno);
    let b_path = store.write("b_pheno.tsv", &b_pheno);
    (store, q_path, b_path)
}

#[test]
fn bed_gz_works_for_relatedness_sex_check_homref_mask_bed_and_regions() {
    let (store, q_path, _) = build_cohort_store();

    let target_bed = "chr1\t0\t30000\nchrX\t49999000\t50010000\n";
    let plain_target = store.write("target.bed", target_bed);
    let gz_target = store.write_gz("target.bed.gz", target_bed);

    for (cmd, p_out, g_out) in [
        ("relatedness", "rel_p.tsv", "rel_g.tsv"),
        ("sex-check", "sex_p.tsv", "sex_g.tsv"),
    ] {
        let (po, go) = (store.path_str(p_out), store.path_str(g_out));
        store.run(cmd, &["--bed", &plain_target, "--out", &po]);
        store.run(cmd, &["--bed", &gz_target, "--out", &go]);
        assert_same_file(&po, &go);
    }

    let (_, hr_p) = store.gt(
        &q_path,
        "hr_p.tsv",
        &["--max-af", "0.1", "--assume-hom-ref-bed", &plain_target],
    );
    let (_, hr_g) = store.gt(
        &q_path,
        "hr_g.tsv",
        &["--max-af", "0.1", "--assume-hom-ref-bed", &gz_target],
    );
    assert_same_file(&hr_p, &hr_g);

    let mb = "chr1\t990\t1500\tG1\t15.0\nchr1\t4990\t5400\tG2\t20.0\n";
    let (mb_plain, mb_gz) = (store.write("enh.bed", mb), store.write_gz("enh.bed.gz", mb));
    let (_, mask_bed_plain_out) = store.gt(
        &q_path,
        "mb_p.tsv",
        &["--max-af", "0.1", "--mask-bed", &format!("enh={mb_plain}")],
    );
    let (_, mask_bed_gz_out) = store.gt(
        &q_path,
        "mb_g.tsv",
        &["--max-af", "0.1", "--mask-bed", &format!("enh={mb_gz}")],
    );
    assert_same_file(&mask_bed_plain_out, &mask_bed_gz_out);

    let reg = "chr1\t990\t1500\tR1\nchr1\t4990\t5400\tR2\n";
    let (reg_plain, reg_gz) = (
        store.write("reg.bed", reg),
        store.write_gz("reg.bed.gz", reg),
    );
    let (_, region_plain_out) = store.gt(
        &q_path,
        "reg_p.tsv",
        &["--max-af", "0.1", "--regions", &reg_plain],
    );
    let (_, region_gz_out) = store.gt(
        &q_path,
        "reg_g.tsv",
        &["--max-af", "0.1", "--regions", &reg_gz],
    );
    assert_same_file(&region_plain_out, &region_gz_out);
}

#[test]
fn prior_power_zero_is_uniform_and_spools_work_with_relative_devnull_and_merge() {
    let (store, q_path, _) = build_cohort_store();
    // G1 has high score, G2 has score 0.0, G3 is absent from prior file.
    let priors_path = store.write("priors.tsv", "GENE\tSCORE\nG1\t0.95\nG2\t0.0\n");
    let (_, out_p0) = store.gt(
        &q_path,
        "p0.tsv",
        &[
            "--max-af",
            "0.1",
            "--gene-priors",
            &priors_path,
            "--prior-power",
            "0",
            "--prior-floor",
            "0.05",
        ],
    );
    let rows = read_tsv(Path::new(&out_p0));
    assert_ne!(rows.len(), 0);
    let mut saw_genes = BTreeSet::new();
    for r in &rows {
        if r["P"] != "NA" {
            assert_eq!(r["PRIOR_W"], "1.000000", "row {r:?}");
            assert_eq!(r["Q_WBH"], r["Q_BH"], "row {r:?}");
            saw_genes.insert(r["GENE"].clone());
        }
    }
    assert!(saw_genes.contains("G1") && saw_genes.contains("G2") && saw_genes.contains("G3"));

    // Relative filename (empty parent -> ".") and `/dev/null` spool fallback
    let rel_dir = tempfile::tempdir().unwrap();
    let rel_out = store.raw_in(
        rel_dir.path(),
        &[],
        "gene-test",
        &[
            "--phenotypes",
            &q_path,
            "--max-af",
            "0.1",
            "--gene-priors",
            &priors_path,
            "--prior-power",
            "0",
            "--out",
            "rel_p0.tsv",
        ],
    );
    assert!(
        rel_out.status.success(),
        "{}",
        String::from_utf8_lossy(&rel_out.stderr)
    );
    assert_same_file(rel_dir.path().join("rel_p0.tsv").to_str().unwrap(), &out_p0);

    let devnull = store.raw(
        "gene-test",
        &[
            "--phenotypes",
            &q_path,
            "--max-af",
            "0.1",
            "--gene-priors",
            &priors_path,
            "--prior-power",
            "0",
            "--out",
            "/dev/null",
        ],
    );
    assert!(
        devnull.status.success(),
        "{}",
        String::from_utf8_lossy(&devnull.stderr)
    );

    // `annotate --merge` with numeric + low-cardinality text triggers `rewrite_with_shared_dicts`
    let merge_tsv = store.write(
        "merge.tsv",
        "CHROM\tPOS\tREF\tALT\tSCORE_V\tTIER\n\
         chr1\t1000\tA\tG\t25.5\tT1\n\
         chr1\t1100\tA\tG\t18.2\tT2\n\
         chr1\t5000\tA\tG\t31.0\tT1\n",
    );
    let merged = store.run(
        "annotate",
        &[
            "--merge",
            "--input",
            &merge_tsv,
            "--fields",
            "SCORE_V",
            "--text-fields",
            "TIER",
        ],
    );
    assert_eq!(merged["alleles_matched"], 3);
}

#[test]
fn exclude_from_gene_p_validates_upfront_and_keeps_late_check_for_set_list() {
    let tmp = tempfile::tempdir().unwrap();
    let missing = tmp.path().join("no_such_store");
    let ph = tmp.path().join("ph.tsv");
    fs::write(&ph, "SAMPLE\tY\nP000\t1.0\n").unwrap();
    let out = tmp.path().join("out.tsv");
    let run_missing = |extra: &[&str]| {
        let mut c = Command::new(env!("CARGO_BIN_EXE_warptile"));
        c.args([
            "gene-test",
            "--plaintext",
            "--store",
            missing.to_str().unwrap(),
            "--phenotypes",
            ph.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
        ])
        .args(extra);
        let o = c.output().unwrap();
        assert!(!o.status.success());
        String::from_utf8_lossy(&o.stderr).into_owned()
    };

    let err_bad = run_missing(&["--mask", "M1=HIGH", "--exclude-from-gene-p", "N"]);
    assert!(
        err_bad.contains("unknown mask \"N\" (available masks: M1)"),
        "{err_bad}"
    );

    let err_ok = run_missing(&["--exclude-from-gene-p", "high_moderate"]);
    assert!(err_ok.contains("no Warptile store"), "{err_ok}");

    // With `--set-list` / `--mask-def`, late check still rejects unknown and accepts declared masks.
    let (store, q_path, _) = build_cohort_store();
    let set_list = store.write(
        "sets.txt",
        "G1 chr1 1000 chr1:1000:A:G,chr1:1100:A:G,chr1:1400:A:G\n",
    );
    let anno_file = store.write(
        "anno.txt",
        "chr1:1000:A:G G1 LoF\nchr1:1100:A:G G1 LoF\nchr1:1400:A:G G1 Syn\n",
    );
    let mask_def = store.write("masks.txt", "M_LOF LoF\nM_SYN Syn\n");
    let bad = store.raw(
        "gene-test",
        &[
            "--phenotypes",
            &q_path,
            "--max-af",
            "0.1",
            "--set-list",
            &set_list,
            "--anno-file",
            &anno_file,
            "--mask-def",
            &mask_def,
            "--exclude-from-gene-p",
            "NO_SUCH",
            "--out",
            &store.path_str("bad.tsv"),
        ],
    );
    assert!(!bad.status.success());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("unknown mask \"NO_SUCH\""));

    let (status, _) = store.gt(
        &q_path,
        "good_set.tsv",
        &[
            "--max-af",
            "0.1",
            "--set-list",
            &set_list,
            "--anno-file",
            &anno_file,
            "--mask-def",
            &mask_def,
            "--exclude-from-gene-p",
            "M_SYN",
        ],
    );
    assert_eq!(status["excluded_from_gene_p"], serde_json::json!(["M_SYN"]));
}

#[test]
fn multi_trait_skato_and_identical_sets_match_bit_for_bit_single_vs_multi_thread() {
    let (store, q_path, b_path) = build_cohort_store();
    let cases: [(&str, &str, &[&str]); 4] = [
        (
            "q_std",
            &q_path,
            &[
                "--max-af",
                "0.05,0.1,0.2",
                "--skat-o",
                "--gene-p",
                "--collapse-copies",
                "1",
            ],
        ),
        (
            "q_exc",
            &q_path,
            &[
                "--max-af",
                "0.05,0.1,0.2",
                "--skat-o",
                "--gene-p",
                "--collapse-copies",
                "1",
                "--control-mask",
                "syn=synonymous_variant",
            ],
        ),
        (
            "b_std",
            &b_path,
            &[
                "--case-control",
                "--max-af",
                "0.05,0.1",
                "--skat-o",
                "--collapse-copies",
                "1",
            ],
        ),
        (
            "b_exc",
            &b_path,
            &[
                "--case-control",
                "--max-af",
                "0.05,0.1",
                "--skat-o",
                "--collapse-copies",
                "1",
                "--control-mask",
                "syn=synonymous_variant",
            ],
        ),
    ];
    for (label, pheno, extra) in cases {
        let (o1, o4) = (
            store.path_str(&format!("{label}_t1.tsv")),
            store.path_str(&format!("{label}_t4.tsv")),
        );
        for (threads, out) in [("1", &o1), ("4", &o4)] {
            let mut args = vec!["--phenotypes", pheno, "--out", out];
            args.extend_from_slice(extra);
            let res = store.raw_in(
                store.0.path(),
                &[("RAYON_NUM_THREADS", threads)],
                "gene-test",
                &args,
            );
            assert!(
                res.status.success(),
                "{label} t{threads}: {}",
                String::from_utf8_lossy(&res.stderr)
            );
        }
        assert_same_file(&o1, &o4);

        let rows = read_tsv(Path::new(&o1));
        assert!(!rows.is_empty(), "{label} produced no rows");
        let find_af = |af: &str| {
            rows.iter()
                .find(|r| {
                    r["GENE"] == "G1"
                        && r["MASK"] == "high"
                        && r["MAX_AF"] == af
                        && (r["TRAIT"] == "Q1" || r["TRAIT"] == "B1")
                })
                .unwrap()
        };
        let (r05, r10) = (find_af("0.05"), find_af("0.1"));
        for col in ["ALLELES", "P_BURDEN", "P_SKAT", "P_SKATO", "P_ACATV", "P"] {
            assert_eq!(r05[col], r10[col], "{label} {col} mismatch");
        }
    }
}

#[test]
fn recessive_compound_het_with_ps_header_skips_contig_wide_phase_and_keeps_double_hets() {
    const N: usize = 40;
    let store = Store::new();
    let mut vcf = vcf_header(N, &[], true);
    for (pos, ps) in [(1000_u32, 1000_u32), (2000_u32, 2000_u32)] {
        let _ = write!(vcf, "chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT:PS");
        for s in 0..N {
            if s < 2 {
                let _ = write!(vcf, "\t0|1:{ps}");
            } else {
                vcf.push_str("\t0/0:.");
            }
        }
        vcf.push('\n');
    }
    let vcf_path = store.write("ps.vcf", &vcf);
    store.run("ingest", &["--bulk-load", "--input", &vcf_path]);
    let ann_path = store.write(
        "ann.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\tGENE_ID\tCONSEQUENCE\tIMPACT\n\
         chr1\t1000\tA\tG\tG1\tENSG1\tstop_gained\tHIGH\n\
         chr1\t2000\tA\tG\tG1\tENSG1\tstop_gained\tHIGH\n",
    );
    store.run("annotate", &["--input", &ann_path]);
    let mut ph = String::from("SAMPLE\tY\n");
    for s in 0..N {
        let _ = writeln!(
            ph,
            "P{s:03}\t{}",
            if s < 2 { 5.0 } else { (s % 5) as f64 * 0.2 }
        );
    }
    let ph_path = store.write("ph.tsv", &ph);
    let (_, out_path) = store.gt(
        &ph_path,
        "rec.tsv",
        &[
            "--mask",
            "lof=HIGH",
            "--max-af",
            "0.2",
            "--recessive-compound-het",
        ],
    );
    let rows = read_tsv(Path::new(&out_path));
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0]["CARRIERS"], "2");
    assert_ne!(rows[0]["P_BURDEN"], "NA");
}
