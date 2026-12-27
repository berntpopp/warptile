//! End-to-end tests of `warptile relatedness`, and of association tests that account for relatives.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::PathBuf;
use std::process::{Command, Output};

use serde_json::Value;

const FAMILIES: usize = 40;
/// Father, mother and two children.
const PEOPLE: usize = 4 * FAMILIES;
const SITES: usize = 1_500;
type Row = BTreeMap<String, String>;

struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        f64::from(u32::try_from(self.0 >> 32).unwrap()) / f64::from(u32::MAX)
    }

    fn is(&mut self, probability: f64) -> bool {
        self.next() < probability
    }

    /// About normal.
    fn noise(&mut self) -> f64 {
        (0..12).map(|_| self.next()).sum::<f64>() - 6.0
    }
}

struct Store {
    dir: tempfile::TempDir,
    /// By site and person, `None` if missing.
    dosages: Vec<Vec<Option<u32>>>,
}

fn name(person: usize) -> String {
    format!("P{person:03}")
}

/// A cohort in which the genotypes are inherited. The last person is the same as the first.
fn genotypes(random: &mut Random) -> Vec<Vec<Option<u32>>> {
    let site = |_| {
        let frequency = 0.02 + 0.48 * random.next();
        let mut out = Vec::new();
        for _ in 0..FAMILIES {
            let parents = [0, 1].map(|_| [random.is(frequency), random.is(frequency)]);
            let children = [0, 1].map(|_| parents.map(|p| p[usize::from(random.is(0.5))]));
            out.extend([parents[0], parents[1], children[0], children[1]]);
        }
        out[PEOPLE - 1] = out[0];
        let dosage = |g: [bool; 2]| u32::from(g[0]) + u32::from(g[1]);
        out.into_iter()
            .map(|g| (!random.is(0.02)).then(|| dosage(g)))
            .collect()
    };
    (0..SITES).map(site).collect()
}

impl Store {
    fn new() -> Self {
        let mut random = Random(0x9E37_79B9_7F4A_7C15);
        let dosages = genotypes(&mut random);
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
            line(contig, 1_000 + 7_000 * i, "G", site);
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
        out.run("init", &[]);
        out.run("ingest", &["--bulk-load", "--input", &input]);
        out
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    fn write(&self, name: &str, text: &str) -> String {
        std::fs::write(self.path(name), text).unwrap();
        self.path(name).display().to_string()
    }

    fn output(&self, command: &str, args: &[&str]) -> Output {
        let mut run = Command::new(env!("CARGO_BIN_EXE_warptile"));
        run.args([command, "--plaintext", "--store"]);
        run.arg(self.path("store")).args(args).output().unwrap()
    }

    fn run(&self, command: &str, args: &[&str]) -> Value {
        let output = self.output(command, args);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{command} {args:?}: {stderr}");
        serde_json::from_slice(&output.stdout).unwrap()
    }

    /// Status and rows of a command with a table as output.
    fn table(&self, command: &str, args: &[&str]) -> (Value, Vec<Row>) {
        let out = self.path("out.tsv");
        let status = self.run(command, &[args, &["--out", out.to_str().unwrap()]].concat());
        let text = std::fs::read_to_string(out).unwrap();
        let mut lines = text.lines();
        let header: Vec<&str> = lines
            .next()
            .unwrap()
            .trim_start_matches('#')
            .split('\t')
            .collect();
        let row = |line: &str| {
            let fields = header.iter().zip(line.split('\t'));
            fields
                .map(|(c, v)| ((*c).to_owned(), v.to_owned()))
                .collect()
        };
        (status, lines.map(row).collect())
    }

    /// Sites, counts and kinship of a pair as defined for KING.
    fn king(used: &[&Vec<Option<u32>>], a: usize, b: usize) -> (u32, u32, u32, f64) {
        let (mut sites, mut both, mut opposite) = (0, 0, 0);
        let (mut hets, mut squares) = ([0_u32; 2], 0);
        for site in used {
            let (Some(x), Some(y)) = (site[a], site[b]) else {
                continue;
            };
            sites += 1;
            both += u32::from(x == 1 && y == 1);
            opposite += u32::from(x.abs_diff(y) == 2);
            hets[0] += u32::from(x == 1);
            hets[1] += u32::from(y == 1);
            squares += x.abs_diff(y).pow(2);
        }
        let least = f64::from(hets[0].min(hets[1]));
        (
            sites,
            both,
            opposite,
            0.5 - f64::from(squares) / (4.0 * least),
        )
    }

    /// Two traits that run in families: `level` and `status`.
    fn traits(&self) -> [String; 2] {
        let mut random = Random(77);
        let (mut level, mut status) = ("sample\tlevel\n".to_owned(), "sample\tstatus\n".to_owned());
        for family in 0..FAMILIES {
            let shared = random.noise();
            for member in 0..4 {
                let value = shared + random.noise();
                let person = name(4 * family + member);
                writeln!(level, "{person}\t{value:.4}").unwrap();
                let case = if value > 0.3 { "case" } else { "control" };
                writeln!(status, "{person}\t{case}").unwrap();
            }
        }
        [
            self.write("level.tsv", &level),
            self.write("status.tsv", &status),
        ]
    }

    /// The true kinship of all relatives, as `plink2 --make-king-table` names the columns.
    fn relatives(&self) -> String {
        let mut out = String::from("#FID1\tIID1\tFID2\tIID2\tNSNP\tHETHET\tIBS0\tKINSHIP\n");
        for family in 0..FAMILIES {
            for (a, b) in [(0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] {
                let (a, b) = (name(4 * family + a), name(4 * family + b));
                writeln!(out, "0\t{b}\t0\t{a}\t1500\t0.1\t0.0\t0.25").unwrap();
            }
        }
        self.write("true.kin0", &out)
    }
}

/// Whether the rarer allele has a frequency of `least` and the call rate is 0.95.
fn is_used(site: &[Option<u32>], least: f64) -> bool {
    let called: Vec<u32> = site.iter().flatten().copied().collect();
    let count = |n: usize| f64::from(u32::try_from(n).unwrap());
    let frequency = f64::from(called.iter().sum::<u32>()) / (2.0 * count(called.len()));
    frequency.min(1.0 - frequency) >= least && count(called.len()) >= 0.95 * count(site.len())
}

fn number(row: &Row, column: &str) -> f64 {
    row[column]
        .parse()
        .unwrap_or_else(|_| panic!("{column}: {row:?}"))
}

fn person(row: &Row, column: &str) -> usize {
    row[column][1..].parse().unwrap()
}

#[test]
fn kinship_equals_its_definition() {
    let store = Store::new();
    let (status, rows) = store.table("relatedness", &["--min-kinship", "-99"]);
    assert_eq!(rows.len(), PEOPLE * (PEOPLE - 1) / 2);
    let used: Vec<_> = store.dosages.iter().filter(|s| is_used(s, 0.01)).collect();
    assert!(used.len() > 1_000 && used.len() < SITES);
    assert_eq!(status["sites"], used.len());
    for row in &rows {
        let (a, b) = (person(row, "IID1"), person(row, "IID2"));
        let (sites, both, opposite, kinship) = Store::king(&used, a, b);
        assert_eq!(row["NSNP"], sites.to_string());
        let part = |count: u32| format!("{:.6}", f64::from(count) / f64::from(sites));
        assert_eq!(
            (&row["HETHET"], &row["IBS0"]),
            (&part(both), &part(opposite))
        );
        assert!((number(row, "KINSHIP") - kinship).abs() < 1e-6, "{row:?}");
    }
}

#[test]
fn relationships_pedigree_and_unrelated_samples() {
    let store = Store::new();
    // The pedigree knows neither that the last person is the first, nor the family 5.
    let mut pedigree = String::new();
    for person in 0..PEOPLE {
        let first = person - person % 4;
        let parents = match person % 4 {
            2 | 3 if person / 4 != 5 => [name(first), name(first + 1)],
            _ => ["0".to_owned(), "0".to_owned()],
        };
        let family = person / 4;
        let sex = person % 2 + 1;
        writeln!(
            pedigree,
            "F{family} {} {} {} {sex} 0",
            name(person),
            parents[0],
            parents[1]
        )
        .unwrap();
    }
    let pedigree = store.write("c.ped", &pedigree);
    let unrelated = store.path("unrelated.txt");
    let args = [
        "--min-kinship",
        "0.1",
        "--pedigree",
        &pedigree,
        "--unrelated",
    ];
    let (status, rows) = store.table(
        "relatedness",
        &[&args[..], &[unrelated.to_str().unwrap()]].concat(),
    );
    let relation = |a: usize, b: usize| {
        let is_pair = |r: &&Row| (person(r, "IID1"), person(r, "IID2")) == (a, b);
        let row = rows.iter().find(is_pair);
        row.map(|r| (r["RELATION"].as_str(), r["DIFFERS"].as_str()))
    };
    assert_eq!(relation(0, PEOPLE - 1), Some(("duplicate", "yes")));
    for family in 1..FAMILIES - 1 {
        let first = 4 * family;
        let differs = if family == 5 { "yes" } else { "no" };
        for (a, b, expected) in [
            (0, 2, "parent_child"),
            (1, 3, "parent_child"),
            (2, 3, "siblings"),
        ] {
            assert_eq!(relation(first + a, first + b), Some((expected, differs)));
        }
        assert_eq!(relation(first, first + 1), None);
    }
    assert_eq!(status["relations"]["duplicate"], 1);
    // Both parents of every family, except the one that is also a child of the last.
    let unrelated = std::fs::read_to_string(unrelated).unwrap();
    let kept: Vec<usize> = unrelated.lines().map(|l| l[1..].parse().unwrap()).collect();
    assert_eq!(kept.len(), 2 * FAMILIES);
    assert_eq!(status["unrelated_samples"], kept.len());
    for row in rows.iter().filter(|r| number(r, "KINSHIP") >= 0.1) {
        let both = ["IID1", "IID2"].map(|c| kept.contains(&person(row, c)));
        assert_ne!(both, [true, true]);
    }
}

/// Largest differences of the statistics from those of `GENESIS` 2.40 (`fitNullModel` with the kinship
/// matrix, then the score test, with the mean dosage for missing genotypes).
fn differences(rows: &[Row], column: &str, expected: &[(&str, f64, f64)]) -> (f64, f64) {
    let mut out = (0.0_f64, 0.0_f64);
    for (pos, z, beta) in expected {
        let row = rows.iter().find(|r| r["POS"] == *pos).unwrap();
        let mut found = number(row, column);
        if column == "T_STAT" {
            // `GENESIS` takes the variance as known, the t-test does not.
            let n = 160.0;
            found *= ((n - 1.0) / (n - 2.0 + found * found)).sqrt();
        }
        out.0 = out.0.max((found - z).abs());
        out.1 = out.1.max((number(row, "BETA") - beta).abs());
    }
    out
}

#[test]
fn association_accounts_for_relatives() {
    let store = Store::new();
    let [level, status] = store.traits();
    let relatives = store.relatives();
    let related = ["--related", relatives.as_str()];

    let args = [&["--phenotypes", &level], &related[..]].concat();
    let (report, rows) = store.table("gwas", &args);
    assert_eq!(report["related_pairs"], 5 * FAMILIES);
    let model = &report["relatives"][0];
    assert_eq!(
        (&model["subjects_with_relatives"], &model["largest_group"]),
        (&PEOPLE.into(), &4.into())
    );
    let share = model["polygenic_share"].as_f64().unwrap();
    assert!((share - 0.824_014_958).abs() < 1e-6, "{share}");
    let expected = [
        ("1000", -0.578_786_403_3, -0.101_684_552_0),
        ("8000", 2.180_949_192_3, 0.732_451_400_2),
        ("22000", -0.063_797_660_3, -0.011_172_029_4),
        ("2073000", 3.145_818_17, 2.116_238_940),
        ("6672000", 3.320_229_66, 0.600_231_900),
    ];
    let (z, beta) = differences(&rows, "T_STAT", &expected);
    assert!(z < 1e-5 && beta < 1e-5, "{z} {beta}");

    let args = [&["--case-control", "--phenotypes", &status], &related[..]].concat();
    let (report, rows) = store.table("gwas", &args);
    let share = report["relatives"][0]["polygenic_share"].as_f64().unwrap();
    assert!((share - 0.285_312_350_8).abs() < 1e-6, "{share}");
    // Firth's regression replaces the score test of smaller p-values.
    let expected = [
        ("1000", 0.351_782_414_6, 0.107_582_202),
        ("22000", -0.885_538_177_1, -0.247_790_735),
        ("29000", -0.926_942_264_8, -0.268_849_353),
        ("50000", -1.285_628_907_6, -0.410_506_507),
    ];
    let (z, beta) = differences(&rows, "Z", &expected);
    assert!(z < 1e-5 && beta < 1e-5, "{z} {beta}");
    // It is corrected in the same way, so that it stays close.
    let firth = rows.iter().find(|r| r["POS"] == "9549000").unwrap();
    assert_eq!(firth["TEST"], "FIRTH");
    assert!((number(firth, "Z") + 3.443).abs() < 0.3, "{firth:?}");
}

#[test]
fn without_relatives_nothing_changes() {
    let store = Store::new();
    let [level, status] = store.traits();
    let nobody = store.write("none.tsv", "#IID1\tIID2\tKINSHIP\n");
    for trait_args in [
        vec!["--phenotypes", &level],
        vec!["--case-control", "--phenotypes", &status],
    ] {
        let (_, plain) = store.table("gwas", &trait_args);
        let with = [&trait_args[..], &["--related", &nobody]].concat();
        let (_, with) = store.table("gwas", &with);
        let complete = |site: &&(&Row, &Row)| number(site.0, "N") as usize == PEOPLE;
        let both: Vec<_> = plain.iter().zip(&with).collect();
        assert!(both.iter().filter(complete).count() > 20);
        for (a, b) in both.iter().filter(complete) {
            for column in ["BETA", "SE", "P"] {
                let (a, b) = (number(a, column), number(b, column));
                assert!((a - b).abs() <= 1e-5 * a.abs(), "{column}: {a} {b}");
            }
        }
    }
}

#[test]
fn gene_tests_account_for_relatives() {
    let store = Store::new();
    let traits = store.traits();
    let relatives = store.relatives();
    let mut annotation = String::from(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=100000000>\n\
         ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. \
         Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    for i in 0..SITES / 2 {
        let (pos, gene) = (1_000 + 7_000 * i, i / 10);
        let csq = format!("G|stop_gained|HIGH|G{gene:03}|ENSG{gene:03}");
        writeln!(annotation, "chr1\t{pos}\t.\tA\tG\t.\t.\tCSQ={csq}").unwrap();
    }
    let annotation = store.write("a.vcf", &annotation);
    store.run("annotate", &["--input", &annotation]);
    // Burden of the largest dosage, and SKAT, calculated with the null model of `GENESIS`. SKAT of the
    // quantitative trait allows for the estimated variance, which matters with 160 people.
    let expected = [
        [
            ("G000", 0.916_586_25, 0.034_31),
            ("G002", 0.193_259_38, 0.779_8),
            ("G003", 0.491_288_44, 0.108_1),
        ],
        [
            ("G001", 0.302_306_4, 0.653_084_2),
            ("G002", 0.929_454_5, 0.776_031_8),
            ("G003", 0.938_663_7, 0.215_602_4),
        ],
    ];
    for ((path, genes), quantitative) in traits.iter().zip(expected).zip([true, false]) {
        let mut args = vec![
            "--max-af",
            "0.5",
            "--related",
            &relatives,
            "--phenotypes",
            path,
        ];
        if !quantitative {
            args.push("--case-control");
        }
        let (_, rows) = store.table("gene-test", &args);
        for (gene, burden, skat) in genes {
            let is_gene = |r: &&Row| r["GENE"] == gene && r["MASK"] == "high";
            let row = rows.iter().find(is_gene).unwrap();
            assert!((number(row, "P_BURDEN") - burden).abs() < 1e-5, "{row:?}");
            let allowed = if quantitative { 0.03 } else { 1e-5 };
            assert!((number(row, "P_SKAT") - skat).abs() < allowed, "{row:?}");
        }
    }
}

#[test]
fn keep_and_unusable_files() {
    let store = Store::new();
    let [level, _] = store.traits();
    let kept: String = (0..PEOPLE / 2).map(|p| name(p) + "\n").collect();
    let keep = store.write("keep.txt", &kept);
    let (_, rows) = store.table("gwas", &["--phenotypes", &level, "--keep", &keep]);
    let most = rows.iter().map(|r| number(r, "N") as usize).max();
    assert_eq!(most, Some(PEOPLE / 2));

    let out = store.path("not.tsv");
    for (option, text, message) in [
        ("--keep", "somebody\n", "no sample"),
        ("--related", "a\tb\tc\n", "no column"),
        (
            "--related",
            "IID1\tIID2\tKINSHIP\nP000\tP001\tx\n",
            "no kinship",
        ),
        (
            "--related",
            "IID1\tIID2\tKINSHIP\nP000\tP001\n",
            "too few columns",
        ),
    ] {
        let file = store.write("bad.tsv", text);
        let args = [
            "--phenotypes",
            &level,
            option,
            &file,
            "--out",
            out.to_str().unwrap(),
        ];
        let output = store.output("gwas", &args);
        let error = String::from_utf8_lossy(&output.stderr).into_owned();
        assert!(
            !output.status.success() && error.contains(message),
            "{error}"
        );
        assert!(!out.exists());
    }
}

/// Rows of a chromosome.
fn on(rows: &[Row], contig: &str) -> Vec<Row> {
    let rows = rows.iter().filter(|row| row["CHROM"] == contig);
    rows.cloned().collect()
}

#[test]
fn loco_accounts_for_the_other_chromosomes() {
    let store = Store::new();
    let mut random = Random(5);
    // Many small effects on both chromosomes.
    let mut values = vec![0.0; PEOPLE];
    for site in store.dosages.iter().step_by(2) {
        let effect = random.noise();
        for (value, dosage) in values.iter_mut().zip(site) {
            *value += effect * f64::from(dosage.unwrap_or(1));
        }
    }
    let (mut level, mut status) = ("sample\tlevel\n".to_owned(), "sample\tstatus\n".to_owned());
    let mean = values.iter().sum::<f64>() / 160.0;
    for (person, value) in values.iter().enumerate().skip(2) {
        writeln!(level, "{}\t{value:.4}", name(person)).unwrap();
        let case = if *value > mean { "case" } else { "control" };
        writeln!(status, "{}\t{case}", name(person)).unwrap();
    }
    let (level, status) = (
        store.write("own.tsv", &level),
        store.write("own_status.tsv", &status),
    );
    let quantitative = ["--phenotypes", &level];
    let (_, plain) = store.table("gwas", &quantitative);
    let loco = [&quantitative[..], &["--loco"]].concat();
    let (described, rows) = store.table("gwas", &loco);
    // The first two people have no trait.
    let used = |site: &&Vec<Option<u32>>| is_used(&site[2..], 0.05);
    let used = store.dosages.iter().filter(used).count();
    assert_eq!(described["loco"]["sites"], used);
    assert_eq!(described["loco"]["usable_sites"], used);
    assert_eq!(described["loco"]["chromosomes"], 2);
    let explained = &described["loco"]["explained_variance"]["level"];
    assert!(explained.as_f64().unwrap() > 0.2, "{explained}");
    // The same alleles, tested with less noise.
    assert_eq!(rows.len(), plain.len());
    for contig in ["chr1", "chr2", "chrX"] {
        let (own, plain) = (on(&rows, contig), on(&plain, contig));
        let known = |row: &&Row| row["SE"] != "NA";
        assert_eq!(own.len(), plain.len());
        let mut compared = 0;
        for (row, plain) in own.iter().zip(&plain).filter(|(_, p)| known(p)) {
            assert_eq!((&row["POS"], &row["N"]), (&plain["POS"], &plain["N"]));
            assert!(number(row, "SE") < number(plain, "SE"), "{row:?}");
            compared += 1;
        }
        assert_ne!(compared, 0, "{contig}");
    }

    let fewer = [&loco[..], &["--loco-sites", "300"]].concat();
    let (described, rows) = store.table("gwas", &fewer);
    let kept = described["loco"]["sites"].as_u64().unwrap();
    assert!((150..=300).contains(&kept));
    assert_eq!(described["loco"]["usable_sites"], Value::Null);

    // The prediction is from the whole genome for a part of it, too.
    let args = [&fewer[..], &["--contig", "chr2"]].concat();
    assert_eq!(store.table("gwas", &args).1, on(&rows, "chr2"));

    let relatives = store.relatives();
    let cases = ["--phenotypes", &status, "--case-control"];
    let (_, plain) = store.table("gwas", &cases);
    let loco = ["--loco", "--loco-sites", "300"];
    for more in [&loco[..], &[&loco[..], &["--related", &relatives]].concat()] {
        let (_, rows) = store.table("gwas", &[&cases[..], more].concat());
        assert_eq!(rows.len(), plain.len());
        let tested = rows.iter().filter(|row| row["P"] != "NA");
        assert!(tested.count() > SITES * 9 / 10);
        assert_ne!(rows, plain);
    }
}

#[test]
fn loco_needs_people_and_chromosomes() {
    let store = Store::new();
    let mut few = "sample\tlevel\n".to_owned();
    for person in 0..40 {
        writeln!(few, "{}\t{}", name(person), person % 7).unwrap();
    }
    let few = store.write("few.tsv", &few);
    let [level, _] = store.traits();
    for (args, message) in [
        (vec!["--phenotypes", &few, "--loco"], "more people"),
        (
            vec!["--phenotypes", &level, "--loco", "--loco-sites", "1"],
            "at least two autosomes",
        ),
        (
            vec!["--phenotypes", &level, "--loco", "--loco-memory", "0.001"],
            "and it may use 0.00 GB",
        ),
        (vec!["--phenotypes", &level, "--loco-sites", "9"], "--loco"),
    ] {
        let output = store.output("gwas", &args);
        assert!(!output.status.success());
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(stderr.contains(message), "{stderr}");
    }
}
