//! End-to-end tests of `warptile coverage` and `--min-depth`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

use serde_json::{Value, json};

const PEOPLE: usize = 90;
const CONTIGS: [&str; 3] = ["chr1", "chrX", "chrY"];

/// Small pseudorandom numbers.
struct Rng(u64);

impl Rng {
    fn below(&mut self, n: u64) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 33) % n
    }
}

struct Site {
    contig: &'static str,
    pos: u32,
    genotypes: Vec<&'static str>,
}

/// Depth of a person: contig, start, end, depth.
type Depths = Vec<(&'static str, u32, u32, u64)>;

struct Cohort {
    dir: tempfile::TempDir,
    sites: Vec<Site>,
    depths: Vec<Depths>,
}

impl Cohort {
    fn new() -> Self {
        let mut rng = Rng(7);
        let mut sites = Vec::new();
        for contig in CONTIGS {
            let mut pos = 0;
            for _ in 0..60 {
                pos += 1 + u32::try_from(rng.below(9000)).unwrap();
                let genotypes = (0..PEOPLE).map(|p| {
                    // Even people are XY.
                    let copies = match (contig, p % 2) {
                        ("chrY", 1) => 0,
                        ("chrX" | "chrY", 0) => 1,
                        _ => 2,
                    };
                    match (copies, rng.below(20)) {
                        (1, 0) => ".",
                        (1, 1..=4) => "1",
                        (1, _) => "0",
                        (0, _) | (2, 0) => "./.",
                        (_, 1..=4) => "0/1",
                        (_, 5) => "1/1",
                        _ => "0/0",
                    }
                });
                let genotypes = genotypes.collect();
                sites.push(Site {
                    contig,
                    pos,
                    genotypes,
                });
            }
        }
        let mut depths = Vec::new();
        for _ in 0..PEOPLE {
            let mut own = Depths::new();
            for contig in CONTIGS {
                let mut start = 0;
                while start < 600_000 {
                    let end = start + 1 + u32::try_from(rng.below(20_000)).unwrap();
                    own.push((contig, start, end, rng.below(40)));
                    start = end;
                }
            }
            depths.push(own);
        }
        Self {
            dir: tempfile::tempdir().unwrap(),
            sites,
            depths,
        }
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    fn write(&self, name: &str, text: &str) -> String {
        fs::write(self.path(name), text).unwrap();
        self.path(name).to_str().unwrap().to_owned()
    }

    fn output(&self, store: &str, command: &str, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_warptile"))
            .args([command, "--plaintext", "--store"])
            .arg(self.path(store))
            .args(args)
            .output()
            .unwrap()
    }

    fn run(&self, store: &str, command: &str, args: &[&str]) -> Value {
        let out = self.output(store, command, args);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{command} {args:?}: {err}");
        serde_json::from_slice(&out.stdout).unwrap()
    }

    fn error(&self, store: &str, command: &str, args: &[&str]) -> String {
        let out = self.output(store, command, args);
        assert!(!out.status.success(), "{command} {args:?} succeeded");
        String::from_utf8_lossy(&out.stderr).into_owned()
    }

    /// Makes a store of the cohort in which the genotypes that `keep` rejects are missing.
    fn store(&self, name: &str, keep: impl Fn(usize, &Site) -> bool) {
        let mut vcf = String::from("##fileformat=VCFv4.2\n");
        for contig in CONTIGS {
            let _ = writeln!(vcf, "##contig=<ID={contig}>");
        }
        vcf.push_str("##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">\n");
        vcf.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
        vcf.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
        let mut sexes = String::from("sample\tsubject_id\tsex\n");
        for i in 0..PEOPLE {
            let _ = write!(vcf, "\tP{i}");
            let _ = writeln!(sexes, "P{i}\t{}\t{}", i + 1, ["M", "F"][i % 2]);
        }
        for site in &self.sites {
            let gene = site.pos / 100_000;
            let _ = write!(
                vcf,
                "\n{}\t{}\t.\tA\tG\t.\tPASS\tCSQ=G|x|HIGH|G{gene}{}|\tGT",
                site.contig,
                site.pos + 1,
                site.contig
            );
            for (i, genotype) in site.genotypes.iter().enumerate() {
                let missing = if genotype.contains('/') { "./." } else { "." };
                let shown = if keep(i, site) { genotype } else { missing };
                let _ = write!(vcf, "\t{shown}");
            }
        }
        let vcf = self.write(&format!("{name}.vcf"), &(vcf + "\n"));
        let sexes = self.write("sex.tsv", &sexes);
        self.run(name, "init", &[]);
        let ingest = ["--input", &vcf, "--bulk-load", "--samples", &sexes];
        self.run(name, "ingest", &ingest);
        self.run(name, "annotate", &["--input", &vcf]);
    }

    fn depth(&self, person: usize, site: &Site) -> u64 {
        let own = self.depths[person].iter();
        let mut here = own.filter(|d| d.0 == site.contig && (d.1..d.2).contains(&site.pos));
        here.next().unwrap().3
    }

    /// Writes one file per person and returns a table of them.
    fn depth_files(&self, line: impl Fn(u64) -> String) -> String {
        let mut list = String::new();
        for (i, own) in self.depths.iter().enumerate() {
            let mut text = String::new();
            for (contig, start, end, depth) in own {
                let _ = writeln!(text, "{contig}\t{start}\t{end}\t{}", line(*depth));
            }
            let _ = writeln!(list, "P{i}\t{}", self.write(&format!("P{i}.bed"), &text));
        }
        self.write("list.tsv", &list)
    }

    fn traits(&self) -> [String; 2] {
        let mut rng = Rng(3);
        let mut quantitative = String::from("sample\tq\n");
        let mut binary = String::from("sample\tb\n");
        for i in 0..PEOPLE {
            let _ = writeln!(quantitative, "P{i}\t{}", rng.below(1000));
            let _ = writeln!(binary, "P{i}\t{}", rng.below(2));
        }
        [
            self.write("q.tsv", &quantitative),
            self.write("b.tsv", &binary),
        ]
    }

    /// Results of all association tests.
    fn results(&self, store: &str, more: &[&str]) -> Vec<Vec<String>> {
        let [quantitative, binary] = self.traits();
        let mut out = Vec::new();
        for command in ["gwas", "gene-test"] {
            for (traits, binary) in [(&quantitative, false), (&binary, true)] {
                let file = self.path("out.tsv");
                let mut args = vec!["--phenotypes", traits, "--out", file.to_str().unwrap()];
                args.extend(binary.then_some("--case-control"));
                if command == "gene-test" {
                    args.extend(["--min-call-rate", "0.3", "--max-af", "0.5"]);
                }
                args.extend(more);
                self.run(store, command, &args);
                let text = fs::read_to_string(&file).unwrap();
                assert!(text.lines().count() > 10, "{command}: {text}");
                let rows = text.lines();
                out.extend(rows.map(|l| l.split('\t').map(ToOwned::to_owned).collect()));
            }
        }
        out
    }
}

/// Compares results with those of a store that has the genotypes missing from the start. That store
/// does not list alleles that nobody carries, which have no statistics.
fn assert_same(ours: &[Vec<String>], expected: &[Vec<String>]) {
    let locus = |row: &Vec<String>| row.iter().take(6).cloned().collect::<Vec<_>>();
    let listed: Vec<_> = expected.iter().map(locus).collect();
    let (ours, others): (Vec<_>, Vec<_>) = ours.iter().partition(|r| listed.contains(&locus(r)));
    for row in others {
        // AC, then BETA, SE and the statistic.
        assert_eq!(
            [&row[7], &row[9], &row[10], &row[11]],
            ["0", "NA", "NA", "NA"]
        );
    }
    assert_eq!(ours.len(), expected.len());
    for (a, b) in ours.iter().zip(expected) {
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter().zip(b) {
            let close = match (x.parse::<f64>(), y.parse::<f64>()) {
                (Ok(x), Ok(y)) => (x - y).abs() <= 1e-9 * x.abs().max(1e-6),
                _ => x == y,
            };
            assert!(close, "{a:?}\n{b:?}");
        }
    }
}

#[test]
fn min_depth_equals_missing_genotypes_in_the_input() {
    let cohort = Cohort::new();
    cohort.store("all", |_, _| true);
    let unfiltered = cohort.results("all", &[]);
    let list = cohort.depth_files(|depth| depth.to_string());
    let done = cohort.run("all", "coverage", &["--list", &list]);
    assert_eq!(done["samples_with_coverage"], PEOPLE);
    assert_eq!(
        done["samples_by_level"],
        json!({"10": PEOPLE, "20": PEOPLE})
    );
    // Coverage alone changes nothing.
    assert_same(&cohort.results("all", &[]), &unfiltered);
    for depth in [10, 20] {
        let name = format!("masked{depth}");
        cohort.store(&name, |i, site| cohort.depth(i, site) >= depth);
        let expected = cohort.results(&name, &[]);
        let ours = cohort.results("all", &["--min-depth", &depth.to_string()]);
        assert_same(&ours, &expected);
        assert_ne!(ours, unfiltered);
    }

    // The classes of `mosdepth --quantize 0:10:20:` say the same.
    let expected = cohort.results("all", &["--min-depth", "20"]);
    let list = cohort.depth_files(|depth| {
        let class = ["0:10", "10:20", "20:inf"][usize::try_from(depth / 10).unwrap().min(2)];
        class.to_owned()
    });
    cohort.run("all", "coverage", &["--list", &list]);
    assert_eq!(cohort.results("all", &["--min-depth", "20"]), expected);
    let args = ["--list", &list, "--levels", "15"];
    let err = cohort.error("all", "coverage", &args);
    assert!(err.contains("at least 15"), "{err}");
}

#[test]
fn kits_are_shared_and_go_with_their_samples() {
    let cohort = Cohort::new();
    cohort.store("s", |_, _| true);
    let kits = [
        cohort.write("a.bed", "chr1\t0\t200000\tx\nchrX\t0\t900000\n"),
        cohort.write("b.bed", "chr1\t100000\t900000\tx\nchrX\t0\t900000\n"),
    ];
    let mut list = String::new();
    for i in 0..PEOPLE {
        let _ = writeln!(list, "P{i}\t{}", kits[i % 2]);
    }
    let list = cohort.write("kits.tsv", &list);
    cohort.run("s", "coverage", &["--list", &list, "--targets"]);
    cohort.store("masked", |i, site| match site.contig {
        "chr1" if i % 2 == 0 => site.pos < 200_000,
        "chr1" => site.pos >= 100_000,
        contig => contig == "chrX",
    });
    let ours = cohort.results("s", &["--min-depth", "10"]);
    assert_same(&ours, &cohort.results("masked", &[]));

    let out = cohort.path("bases.tsv");
    let args = ["--remove", "P3,P4", "--out", out.to_str().unwrap()];
    let left = cohort.run("s", "coverage", &args);
    assert_eq!(left["samples_with_target_regions"], PEOPLE - 2);
    let table = fs::read_to_string(&out).unwrap();
    assert!(table.starts_with("sample\tbases_10x\tbases_20x\nP0\t1100000\t1100000\nP1\t1700000"));
    assert!(table.contains("\nP3\tNA\tNA\nP4\tNA\tNA\nP5\t1700000"));
    cohort.run("s", "samples", &["--input", out.to_str().unwrap()]);
    let [traits, _] = cohort.traits();
    let args = ["--phenotypes", &traits, "--min-depth", "10"];
    let err = cohort.error("s", "gwas", &args);
    assert!(
        err.contains("2 subjects with a trait have no coverage in the store (P3, P4)"),
        "{err}"
    );
    let err = cohort.error("s", "gwas", &["--phenotypes", &traits, "--min-depth", "15"]);
    assert!(err.contains("P3"), "{err}");

    // Nothing about an erased person stays, and a file without people is removed.
    let own = cohort.write("secret-name.bed", "chr1\t5\t900000\t12\n");
    cohort.run("s", "coverage", &["--input", &own, "--sample", "P5"]);
    let dir = cohort.path("s/warptile_meta/coverage");
    assert_eq!(fs::read_dir(&dir).unwrap().count(), 2);
    cohort.run("s", "delete", &["--shred-subject", "6"]);
    assert_eq!(fs::read_dir(&dir).unwrap().count(), 1);
    let status = cohort.run("s", "inspect", &[]);
    assert_eq!(status["coverage"]["samples_with_coverage"], PEOPLE - 3);
}

#[test]
fn bigwig_files_equal_their_text() {
    let cohort = Cohort::new();
    cohort.store("s", |_, _| true);
    let fixtures = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/bigwig");
    let bases = |file: &str| {
        let file = fixtures.join(file);
        let args = ["--input", file.to_str().unwrap(), "--sample", "P1"];
        let out = cohort.path("bases.tsv");
        let out = ["--levels", "3,10,20", "--out", out.to_str().unwrap()];
        cohort.run("s", "coverage", &[&args[..], &out].concat());
        let mut tables = vec![fs::read(cohort.path("bases.tsv")).unwrap()];
        let dir = fs::read_dir(cohort.path("s/warptile_meta/coverage")).unwrap();
        let mut layer: Vec<PathBuf> = dir.map(|e| e.unwrap().path()).collect();
        assert_eq!(layer.len(), 1);
        let layer = fs::read(layer.remove(0)).unwrap();
        // The blocks after the header, which names the input file.
        let at = layer.windows(4).position(|w| w == b"WCVB").unwrap();
        tables.push(layer[at..].to_vec());
        tables
    };
    assert_eq!(bases("depth.bw"), bases("depth.bedgraph.gz"));

    let mut bytes = fs::read(fixtures.join("depth.bw")).unwrap();
    bytes.truncate(bytes.len() / 3);
    let part = cohort.path("part.bw");
    fs::write(&part, bytes).unwrap();
    let args = ["--input", part.to_str().unwrap(), "--sample", "P1"];
    let err = cohort.error("s", "coverage", &args);
    assert!(err.contains("damaged bigWig"), "{err}");
}

#[test]
fn min_depth_applies_to_the_groups_of_expressions() {
    let cohort = Cohort::new();
    cohort.store("all", |_, _| true);
    let list = cohort.depth_files(|depth| depth.to_string());
    cohort.run("all", "coverage", &["--list", &list]);
    cohort.store("masked", |i, site| cohort.depth(i, site) >= 20);
    let [traits, _] = cohort.traits();
    let gwas = |store: &str, args: &[&str]| {
        let out = cohort.path("groups.tsv");
        let args = [args, &["--out", out.to_str().unwrap()]].concat();
        cohort.run(store, "gwas", &args);
        let text = fs::read_to_string(&out).unwrap();
        let rows = text
            .lines()
            .map(|l| l.split('\t').map(ToOwned::to_owned).collect());
        rows.collect::<Vec<Vec<String>>>()
    };
    let condition = "callrate(kit) >= 0.4 and af(kit) >= 0.05 and callrate(everyone) < 0.6";
    let args = ["--phenotypes", &traits, "--group", "kit=sex == 1"];
    let args = [&args[..], &["--where", condition]].concat();
    let limit = ["--min-depth", "20"];
    let expected = gwas("masked", &args);
    let ours = gwas("all", &[&args[..], &limit].concat());
    assert_same(&ours, &expected);
    assert!((10..170).contains(&expected.len()), "{}", expected.len());
}
