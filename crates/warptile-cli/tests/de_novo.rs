//! End-to-end tests of `warptile de-novo`, by hand and against a plain evaluation of random genotypes.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;

use common::Store;
use common::trios::{Random, cohort, sexes};

const ALL_IMPORTS: [(&str, bool); 6] = [
    ("clinical-dual", false),
    ("clinical-dual", true),
    ("biobank-dual", false),
    ("biobank-dual", true),
    ("locus-bcf", true),
    ("locus-gt", true),
];

fn import(profile: &str, bulk: bool, vcf: &str, people: &str) -> Store {
    let store = Store::init(&["--plaintext"]);
    let input = store.write("c.vcf", vcf);
    let map = store.write("map.tsv", &sexes(people));
    let mut args = vec!["--input", &input, "--samples", &map, "--profile", profile];
    args.extend(bulk.then_some("--bulk-load"));
    store.run("ingest", &args);
    store
}

/// The lines of a table as values by column.
fn rows(path: &str) -> Vec<BTreeMap<String, String>> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines().map(|line| line.split('\t'));
    let header: Vec<&str> = lines.next().unwrap().collect();
    let named = |line| {
        header
            .iter()
            .copied()
            .map(str::to_owned)
            .zip(line)
            .collect()
    };
    lines
        .map(|line| named(line.map(str::to_owned).collect::<Vec<_>>()))
        .collect()
}

/// `CHILD POS ALT CLASS GENOTYPE PARENTS` of each line.
fn summary(path: &str) -> Vec<String> {
    let columns = ["CHILD", "POS", "ALT", "CLASS", "GENOTYPE", "PARENTS"];
    let of = |row: &BTreeMap<String, String>| columns.map(|column| row[column].clone()).join(" ");
    rows(path).iter().map(of).collect()
}

const PEOPLE: &str = "KID:M DAD:M MOM:F SIS:F";
const PED: &str = "f KID DAD MOM 1 0\nf SIS DAD MOM 2 0\nf DAD GRANDPA 0 1 0\n";
const FORMAT: &str = "GT:GQ:DP:AD";

/// Reads and quality of an ordinary call.
fn call(genotype: &str) -> String {
    let ad = match genotype {
        "0/1" => "15,15",
        "1/1" | "1" => "0,30",
        _ => "30,0",
    };
    format!("{genotype}:50:30:{ad}")
}

fn line(place: &str, alleles: &str, genotypes: &str) -> String {
    let calls = genotypes.split_whitespace().map(|genotype| {
        if genotype.contains(':') {
            genotype.to_owned()
        } else {
            call(genotype)
        }
    });
    let calls: Vec<String> = calls.collect();
    format!("{place} {alleles} {FORMAT} {}", calls.join(" "))
}

#[test]
fn new_alleles_of_two_children() {
    // KID, DAD, MOM, SIS
    let lines = [
        line("chr1 1000", "A G", "0/1 0/0 0/0 0/0"),
        line("chr1 2000", "A G", "0/1 0/1 0/0 0/0"),
        // A mosaic father, and one read by error.
        line("chr1 3000", "A G", "0/1 0/0:50:60:58,2 0/0 0/0"),
        line("chr1 4000", "A G", "0/1 0/0:50:60:59,1 0/0 0/0"),
        // Parents that are not or poorly called.
        line("chr1 5000", "A G", "0/1 ./.:.:.:. 0/0 0/1"),
        line("chr1 6000", "A G", "0/1 0/0:0:0:0,0 0/0 0/0"),
        line("chr1 7000", "A G", "0/1 0/. 0/0 0/0"),
        // Too little evidence in the child.
        line("chr1 8000", "A G", "0/1:10:30:15,15 0/0 0/0 0/0"),
        line("chr1 9000", "A G", "0/1:50:30:27,3 0/0 0/0 0/0"),
        // Both children: the mother can be a mosaic without reads.
        line("chr1 10000", "A G", "0/1 0/0 0/0 0/1"),
        line("chr1 11000", "A G", "1/1 0/0 0/0 0/0"),
        // The pseudoautosomal region is from both parents.
        line("chrX 1000000", "A G", "0/1 0/1 0/0 0/0"),
        line("chrX 1100000", "A G", "0/1 0/0 0/0 0/0"),
        // Outside of the pseudoautosomal region, a son has X from his mother alone, a daughter of both.
        line("chrX 5000000", "A G", "1 1 0/0 0/0"),
        line("chrX 5100000", "A G", "0 1 0/0 0/1"),
        line("chrX 5200000", "A G", "0 0 0/0 0/1"),
        line("chrX 5300000", "A G", "0/1 0 0/0 0/0"),
        line("chrX 5400000", "A G", "1/1 0 ./.:.:.:. 0/0"),
        line("chrY 1000000", "A G", "1 0 ./.:.:.:. ./.:.:.:."),
        line("chrY 7000000", "A G", "1 0 ./.:.:.:. ./.:.:.:."),
        line("chrY 7100000", "A G", "1 1 ./.:.:.:. ./.:.:.:."),
        // From the mother.
        line("chrM 100", "A G", "0/1:50:900:800,100 1/1 0/0 0/0"),
        line("chrM 200", "A G", "0/1 0/0 0/1 0/0"),
        line(
            "chrM 300",
            "A G",
            "0/1:50:900:800,100 0/0 0/0:50:900:890,10 0/0",
        ),
    ];
    let vcf = cohort("KID DAD MOM SIS", &lines);
    let store = import("clinical-dual", false, &vcf, PEOPLE);
    let ped = store.write("p.ped", PED);
    let (out, counts) = (store.path("o"), store.path("n"));
    let args = ["--pedigree", &ped, "--out", &out, "--counts", &counts];
    let status = store.run("de-novo", &args);
    let mut found = summary(&out);
    found.sort();
    let mut expected = vec![
        "KID 1000 G new het both",
        "KID 3000 G possible_mosaic het both",
        "KID 4000 G new het both",
        "KID 10000 G new het both",
        "SIS 10000 G new het both",
        "KID 11000 G new hom both",
        "KID 5000000 G new hemi mother",
        "SIS 5200000 G new het both",
        "KID 1100000 G new het both",
        "KID 7000000 G new hemi father",
        "KID 100 G new het mother",
        "KID 300 G possible_mosaic het mother",
    ];
    expected.sort_unstable();
    assert_eq!(found, expected);
    assert_eq!(status["trios"], 2);
    assert_eq!(status["on_chr_y_par_left_out"], 1);
    let all = &status["alleles_of_children"];
    assert_eq!(all["new"], 10);
    // 5000, once for each child, 6000, 7000 and the mother on X.
    assert_eq!(all["parent_not_called"], 5);
    assert_eq!(all["child_low_quality"], 1);
    assert_eq!(all["child_few_reads"], 1);
    assert_eq!(all["heterozygous_on_one_copy"], 1);
    let mosaic = &rows(&out).into_iter().find(|r| r["POS"] == "3000").unwrap();
    let columns = [
        "GQ",
        "DP",
        "AD",
        "AB",
        "FATHER_DP",
        "FATHER_AD",
        "MOTHER_AD",
    ];
    let values = columns.map(|column| mosaic[column].as_str());
    assert_eq!(values, ["50", "30", "15", "0.500", "60", "2", "0"]);
    let kid = &rows(&counts)[0];
    assert_eq!([&kid["CHILD"], &kid["NEW"]], ["KID", "8"]);

    // The limits, a choice of alleles and of children.
    let more = ["--parent-gq", "0", "--parent-dp", "0", "--samples", "KID"];
    let whole = ["--where", "chrom == chr1 and pos <= 6000"];
    store.run("de-novo", &[&args[..], &more, &whole].concat());
    let found = summary(&out).join(";");
    assert!(found.contains("KID 6000 G new"), "{found}");
    assert!(
        !found.contains("SIS") && !found.contains("10000"),
        "{found}"
    );
    store.run("de-novo", &[&args[..], &["--parent-reads", "2"]].concat());
    assert!(summary(&out).contains(&"KID 3000 G new het both".to_owned()));

    // The parents can be in the sample table.
    store.run("de-novo", &args);
    let from_file = fs::read_to_string(&out).unwrap();
    let samples = "sample\tfather\tmother\nKID\tDAD\tMOM\nSIS\tDAD\tMOM\n";
    let samples = store.write("s.tsv", samples);
    let error = store.fail("de-novo", &["--out", &out]);
    assert!(error.contains("no child has both parents"), "{error}");
    store.run("samples", &["--input", &samples]);
    store.run("de-novo", &["--out", &out]);
    assert_eq!(fs::read_to_string(&out).unwrap(), from_file);
    let error = store.fail("de-novo", &["--out", &out, "--child-ab", "2"]);
    assert!(error.contains("--child-ab"), "{error}");
}

#[test]
fn a_profile_without_reads_says_so() {
    let vcf = cohort(
        "KID DAD MOM SIS",
        &[line("chr1 3000", "A G", "0/1 0/0:50:60:55,5 0/0 0/0")],
    );
    for (profile, class, ad, reads) in [
        ("locus-bcf", "possible_mosaic", "5", "parents only"),
        ("locus-gt", "reads_unknown", "NA", "none"),
    ] {
        let store = import(profile, true, &vcf, PEOPLE);
        let ped = store.write("p.ped", PED);
        let out = store.path("o");
        let output = store.output("de-novo", &["--pedigree", &ped, "--out", &out]);
        let warning = String::from_utf8(output.stderr).unwrap();
        assert!(warning.contains(profile), "{warning}");
        let status: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
        assert_eq!(status["reads"], reads);
        let row = &rows(&out)[0];
        assert_eq!([&row["CLASS"], &row["FATHER_AD"]], [class, ad], "{profile}");
    }
}

/// A genotype and its reads.
struct Call {
    /// `None` for a copy that is not called; empty if there is no genotype.
    copies: Vec<Option<usize>>,
    gq: u32,
    ad: Vec<u32>,
}

impl Call {
    fn random(random: &mut Random, alleles: usize, copies: usize) -> Self {
        let is_missing = random.below(24) == 0;
        let mut allele = || {
            let nth = random.below(24);
            (nth < 23).then(|| if nth < 17 { 0 } else { random.below(alleles) })
        };
        let mut copies: Vec<Option<usize>> = (0..copies).map(|_| allele()).collect();
        if is_missing || copies.iter().all(Option::is_none) {
            copies = vec![None; copies.len()];
        }
        let few = |random: &mut Random| u32::try_from(random.below(20).saturating_sub(16)).unwrap();
        let ad = (0..alleles).map(|allele| {
            let copies = copies.iter().filter(|copy| **copy == Some(allele)).count();
            let reads = if copies > 0 { random.below(30) } else { 0 };
            u32::try_from(reads).unwrap() + few(random)
        });
        let ad = ad.collect();
        Self {
            gq: [5, 25, 50][random.below(3)],
            ad,
            copies,
        }
    }

    fn text(&self) -> String {
        let copy = |copy: &Option<usize>| copy.map_or(".".to_owned(), |c| c.to_string());
        let copies: Vec<String> = self.copies.iter().map(copy).collect();
        let ad: Vec<String> = self.ad.iter().map(ToString::to_string).collect();
        format!(
            "{}:{}:{}:{}",
            copies.join("/"),
            self.gq,
            self.dp(),
            ad.join(",")
        )
    }

    fn dp(&self) -> u32 {
        self.ad.iter().sum()
    }

    fn has(&self, allele: usize) -> bool {
        self.copies.contains(&Some(allele))
    }
}

/// What `de-novo` must say of the allele, with its default limits: nothing, or the class. `min_dp` and
/// `min_ab` are 0 for a store that does not know the reads.
fn class_of(
    trio: [&Call; 3],
    allele: usize,
    (sources, is_one): ([bool; 2], bool),
    (min_dp, min_ab): (u32, f64),
) -> Option<&'static str> {
    let [child, father, mother] = trio;
    let parents = [father, mother].into_iter().zip(sources);
    let parents: Vec<&Call> = parents
        .filter(|(_, is)| *is)
        .map(|(call, _)| call)
        .collect();
    let copies = child.copies.iter().filter(|copy| **copy == Some(allele));
    let is_het = copies.count() < child.copies.len();
    if !child.has(allele) || (is_one && is_het) || child.gq < 20 || child.dp() < min_dp {
        return None;
    }
    if f64::from(child.ad[allele]) / f64::from(child.dp().max(1)) < min_ab {
        return None;
    }
    let is_known = |call: &&Call| call.copies.iter().all(Option::is_some) && call.gq >= 20;
    if !parents.iter().all(is_known) || parents.iter().any(|p| p.has(allele) || p.dp() < min_dp) {
        return None;
    }
    let is_mosaic = parents.iter().any(|parent| parent.ad[allele] > 1);
    Some(if is_mosaic { "possible_mosaic" } else { "new" })
}

#[test]
fn random_trios_agree_with_a_plain_evaluation() {
    let trios = 12;
    let mut random = Random::new(7);
    let (mut people, mut ped) = (Vec::new(), String::new());
    for trio in 0..trios {
        let sex = if trio % 2 == 0 { "M" } else { "F" };
        people.extend([
            format!("C{trio}:{sex}"),
            format!("F{trio}:M"),
            format!("M{trio}:F"),
        ]);
        writeln!(ped, "f C{trio} F{trio} M{trio} 0 0").unwrap();
    }
    let people = people.join(" ");
    let names = people.replace(":M", "").replace(":F", "");
    let mut lines = Vec::new();
    let mut expected: BTreeSet<String> = BTreeSet::new();
    // What the genotypes and qualities alone allow.
    let mut without_reads: BTreeSet<String> = BTreeSet::new();
    for site in 0..1200_u32 {
        let (contig, pos) = match site {
            0..800 => ("chr1", 1000 + site * 700),
            800..1000 => ("chrX", 1_000_000 + site * 700),
            _ => ("chrX", 5_000_000 + site * 700),
        };
        let is_haploid =
            |person: usize| site >= 1000 && (person % 3 == 1 || person.is_multiple_of(6));
        let alts = ["G", "G,T", "G,*", "G,T,C"][random.below(4)];
        let alts: Vec<&str> = alts.split(',').collect();
        let calls = (0..3 * trios).map(|person| {
            let copies = if is_haploid(person) { 1 } else { 2 };
            Call::random(&mut random, alts.len() + 1, copies)
        });
        let calls: Vec<Call> = calls.collect();
        for (trio, calls) in calls.chunks(3).enumerate() {
            let is_one = is_haploid(3 * trio);
            for (nth, alt) in alts.iter().enumerate().filter(|(_, alt)| **alt != "*") {
                let calls = [&calls[0], &calls[1], &calls[2]];
                let place = ([!is_one, true], is_one);
                if let Some(class) = class_of(calls, nth + 1, place, (10, 0.25)) {
                    expected.insert(format!("C{trio} {pos} {alt} {class}"));
                }
                if class_of(calls, nth + 1, place, (0, 0.0)).is_some() {
                    without_reads.insert(format!("C{trio} {pos} {alt}"));
                }
            }
        }
        let calls: Vec<String> = calls.iter().map(Call::text).collect();
        lines.push(format!(
            "{contig} {pos} A {} {FORMAT} {}",
            alts.join(","),
            calls.join(" ")
        ));
    }
    assert!(expected.len() > 200, "{}", expected.len());
    let vcf = cohort(&names, &lines);
    for (profile, bulk) in ALL_IMPORTS {
        let store = import(profile, bulk, &vcf, &people);
        let ped = store.write("p.ped", &ped);
        let out = store.path("o");
        store.run("de-novo", &["--pedigree", &ped, "--out", &out]);
        let short = |line: &String| line.split(' ').take(4).collect::<Vec<_>>().join(" ");
        let found: BTreeSet<String> = summary(&out).iter().map(short).collect();
        let context = format!("{profile} bulk {bulk}");
        if (profile, bulk) == ("clinical-dual", false) {
            let wrong: Vec<&String> = found.symmetric_difference(&expected).collect();
            assert!(wrong.is_empty(), "{context}: {wrong:?}");
            continue;
        }
        // Others know less of the reads or qualities, so that nothing may be missing.
        let known = |line: &String| line.rsplit_once(' ').unwrap().0.to_owned();
        let found_alleles: BTreeSet<String> = found.iter().map(known).collect();
        if profile != "locus-gt" {
            let wrong: Vec<&String> = found_alleles.difference(&without_reads).collect();
            assert!(wrong.is_empty(), "{context}: {wrong:?}");
        }
        for line in &expected {
            assert!(found_alleles.contains(&known(line)), "{context}: {line}");
            let is_same = found.contains(line);
            let is_unknown = found.contains(&format!("{} reads_unknown", known(line)));
            assert!(is_same || is_unknown, "{context}: {line}");
            assert!(
                is_same || !bulk || profile == "locus-gt",
                "{context}: {line}"
            );
        }
    }
}

/// The benchmark calls of GIAB for HG002: `DP` counts the reads of all data sets, `AD` those of a part.
#[test]
fn a_depth_of_more_reads_than_those_of_the_alleles_is_told() {
    let lines = [
        "chr1 10863415 C T GT:GQ:DP:AD 0/1:255:996:302,244 0/0:.:.:. 0/0:.:.:.",
        "chr1 14046040 G T GT:GQ:DP:AD 0/1:255:1383:343,289 0/0:.:.:. 0/0:.:.:.",
    ];
    let vcf = cohort("KID DAD MOM", &lines.map(str::to_owned));
    let store = import("clinical-dual", false, &vcf, "KID:M DAD:M MOM:F");
    let ped = store.write("p.ped", PED);
    let out = store.path("o");
    let args = ["--pedigree", &ped, "--out", &out];
    let status = store.run("de-novo", &args);
    // 244 / 996 = 0.245 and 289 / 1383 = 0.209.
    assert_eq!(status["left_out_by_child_ab"], 2);
    assert_eq!(status["alleles_of_children"]["child_few_reads"], 2);
    let status = store.run("de-novo", &[&args[..], &["--child-ab", "0.2"]].concat());
    assert_eq!(status["left_out_by_child_ab"], 0);
    assert_eq!(summary(&out).len(), 2);
}
