//! A store of people from three populations with linked alleles.
#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::must_use_candidate
)]

use std::fmt::Write as _;
use std::path::PathBuf;
use std::process::{Command, Output};

use serde_json::Value;

/// Three populations of 40 people, then a child of two of the first.
pub const PEOPLE: usize = 121;
pub const SITES: usize = 600;

struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        f64::from(u32::try_from(self.0 >> 32).unwrap()) / f64::from(u32::MAX)
    }
}

pub struct Store {
    dir: tempfile::TempDir,
    /// By site and person, `None` if missing.
    pub dosages: Vec<Vec<Option<u32>>>,
}

pub fn name(person: usize) -> String {
    format!("P{person:03}")
}

/// Position of a site. The first half is on chr1, the others on chr2.
pub const fn position(site: usize) -> usize {
    1_000 + 9_000 * (site % (SITES / 2))
}

/// Haplotypes that resemble those at the site before, in populations with other frequencies.
fn genotypes() -> Vec<Vec<Option<u32>>> {
    let mut random = Random(0x9E37_79B9_7F4A_7C15);
    let mut haplotypes = vec![[false; 2]; PEOPLE - 1];
    let site = |_| {
        let frequency = 0.08 + 0.5 * random.next();
        let of_population = [0, 1, 2].map(|_| frequency + 0.6 * (random.next() - 0.25));
        let is_linked = random.next() < 0.7;
        for (person, own) in haplotypes.iter_mut().enumerate() {
            for haplotype in own {
                if !is_linked || random.next() < 0.3 {
                    *haplotype = random.next() < of_population[person / 40];
                }
            }
        }
        let mut dosages: Vec<u32> = haplotypes
            .iter()
            .map(|own| own.iter().map(|h| u32::from(*h)).sum())
            .collect();
        dosages.push(u32::from(haplotypes[0][0]) + u32::from(haplotypes[1][1]));
        let dosages = dosages.into_iter();
        dosages
            .map(|d| (random.next() > 0.01).then_some(d))
            .collect()
    };
    (0..SITES).map(site).collect()
}

impl Store {
    pub fn new() -> Self {
        let dosages = genotypes();
        let mut vcf = String::from("##fileformat=VCFv4.3\n");
        for contig in ["chr1", "chr2", "chrX"] {
            writeln!(vcf, "##contig=<ID={contig},length=100000000>").unwrap();
        }
        vcf.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
        vcf.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
        for person in 0..PEOPLE {
            write!(vcf, "\t{}", name(person)).unwrap();
        }
        let mut line = |contig: &str, pos: usize, alt: &str, site: &[Option<u32>]| {
            write!(vcf, "\n{contig}\t{pos}\t.\tA\t{alt}\t.\tPASS\t.\tGT").unwrap();
            for (person, dosage) in site.iter().enumerate() {
                let genotype = match dosage {
                    _ if alt == "G,T" && person == 7 => "0/2",
                    None => "./.",
                    Some(0) => "0/0",
                    Some(1) => "0/1",
                    Some(_) => "1/1",
                };
                write!(vcf, "\t{genotype}").unwrap();
            }
        };
        for (i, site) in dosages.iter().enumerate() {
            let contig = if i < SITES / 2 { "chr1" } else { "chr2" };
            line(contig, position(i), "G", site);
        }
        // Neither positions with two ALT alleles nor the X chromosome are used.
        line("chr2", 90_000_000, "G,T", &dosages[0]);
        line("chrX", 50_000_000, "G", &dosages[1]);
        vcf.push('\n');
        let out = Self {
            dir: tempfile::tempdir().unwrap(),
            dosages,
        };
        let input = out.write("c.vcf", &vcf);
        if let Ok(copy) = std::env::var("WARPTILE_TEST_VCF") {
            std::fs::copy(&input, copy).unwrap();
        }
        out.run("init", &[]);
        out.run("ingest", &["--bulk-load", "--input", &input]);
        out
    }

    /// Another store with the genotypes of `vcf`.
    pub fn other(vcf: &str) -> Self {
        let out = Self {
            dir: tempfile::tempdir().unwrap(),
            dosages: Vec::new(),
        };
        let input = out.write("c.vcf", vcf);
        out.run("init", &[]);
        out.run("ingest", &["--input", &input]);
        out
    }

    pub fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    pub fn write(&self, name: &str, text: &str) -> String {
        std::fs::write(self.path(name), text).unwrap();
        self.path(name).display().to_string()
    }

    pub fn output(&self, command: &str, args: &[&str], threads: &str) -> Output {
        let mut run = Command::new(env!("CARGO_BIN_EXE_warptile"));
        run.args([command, "--plaintext", "--store"]);
        run.env("RAYON_NUM_THREADS", threads);
        run.arg(self.path("store")).args(args).output().unwrap()
    }

    pub fn run(&self, command: &str, args: &[&str]) -> Value {
        let output = self.output(command, args, "3");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{command} {args:?}: {stderr}");
        serde_json::from_slice(&output.stdout).unwrap()
    }

    /// The status and the text of the output file.
    pub fn table(&self, command: &str, args: &[&str]) -> (Value, String) {
        let out = self.path("out.tsv").display().to_string();
        let status = self.run(command, &[args, &["--out", &out]].concat());
        (status, std::fs::read_to_string(out).unwrap())
    }

    /// Numbers of the sites that `warptile ld` keeps.
    pub fn pruned(&self, rule: [&str; 3]) -> Vec<usize> {
        let (status, text) = self.table("ld", &[&["--indep-pairwise"][..], &rule].concat());
        let site = |line: &str| {
            let columns: Vec<&str> = line.split('\t').collect();
            assert_eq!(columns[2..], ["A", "G"]);
            let first = if columns[0] == "chr1" { 0 } else { SITES / 2 };
            first + (columns[1].parse::<usize>().unwrap() - 1_000) / 9_000
        };
        let kept: Vec<usize> = text.lines().skip(2).map(site).collect();
        assert_eq!(status["independent_alleles"], kept.len());
        kept
    }

    /// Squared correlation over the people with both genotypes, by its definition.
    pub fn r2(&self, a: usize, b: usize) -> f64 {
        let pairs = self.dosages[a].iter().zip(&self.dosages[b]);
        let pairs: Vec<(f64, f64)> = pairs
            .filter_map(|(a, b)| Some((f64::from((*a)?), f64::from((*b)?))))
            .collect();
        let count = f64::from(u32::try_from(pairs.len()).unwrap());
        let mean = |of: &dyn Fn(&(f64, f64)) -> f64| pairs.iter().map(of).sum::<f64>() / count;
        let (x, y) = (mean(&|p| p.0), mean(&|p| p.1));
        let product = mean(&|p| (p.0 - x) * (p.1 - y));
        let squares = mean(&|p| (p.0 - x).powi(2)) * mean(&|p| (p.1 - y).powi(2));
        product * product / squares
    }
}

/// The components by sample.
pub fn components(text: &str) -> Vec<Vec<f64>> {
    let row = |(nth, line): (usize, &str)| {
        let mut columns = line.split('\t');
        assert_eq!(columns.next(), Some(name(nth).as_str()));
        columns.map(|x| x.parse().unwrap()).collect()
    };
    text.lines().skip(1).enumerate().map(row).collect()
}
