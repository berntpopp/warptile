//! `warptile upd` on simulated trios with known segments.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use std::fmt::Write as _;
use std::fs;

use common::Store;
use common::trios::{Random, cohort, sexes};

/// How the child of a trio inherits a part of `chr1`, which has 100 Mb.
#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Usual,
    /// Both copies are from the parent (0 is the father), the same or both ones.
    Iso(usize),
    Hetero(usize),
    /// One copy is lost, and the caller writes the other one twice.
    Deletion,
    /// The father is somebody else.
    OtherFather,
    /// The parents have a chromosome in common. The child has it from both, so that it is homozygous, or
    /// from the mother alone, so that its genotypes are those of the father.
    RelatedSame,
    RelatedOther,
}

/// By trio: kind, first and last megabase, and the expected lines of the segment as `PARENT TYPE`.
const TRIOS: [(Kind, u32, u32, &[&str]); 12] = [
    (Kind::Usual, 0, 100, &[]),
    (Kind::Iso(0), 0, 100, &["father isodisomy"]),
    (Kind::Iso(1), 0, 100, &["mother isodisomy"]),
    (Kind::Hetero(0), 0, 100, &["father heterodisomy"]),
    (Kind::Hetero(1), 0, 100, &["mother heterodisomy"]),
    (Kind::Iso(0), 30, 50, &["father isodisomy"]),
    (Kind::Hetero(1), 60, 75, &["mother heterodisomy"]),
    // Too short.
    (Kind::Iso(1), 30, 33, &[]),
    // Looks like isodisomy, as the documentation says.
    (Kind::Deletion, 40, 60, &["mother isodisomy"]),
    (Kind::OtherFather, 0, 100, &[]),
    (Kind::RelatedSame, 0, 100, &[]),
    (Kind::RelatedOther, 0, 100, &[]),
];

struct Simulated {
    lines: Vec<String>,
    /// Genotypes on `chr1` by position, child, father and mother of each trio.
    genotypes: Vec<(u32, Vec<Option<[usize; 3]>>)>,
}

fn simulate() -> Simulated {
    let mut random = Random::new(5);
    let (mut lines, mut genotypes) = (Vec::new(), Vec::new());
    for n in 1..5000_u32 {
        let pos = n * 20_000;
        let common = [0.01, 0.1, 0.3, 0.5][random.below(4)];
        // A second allele at the position must not disturb.
        let alts = if n % 10 == 0 { "G,T" } else { "G" };
        let (mut row, mut texts) = (Vec::new(), Vec::new());
        for (kind, first, last, _) in TRIOS {
            let is_there = (first * 1_000_000..last * 1_000_000).contains(&pos);
            let kind = if is_there { kind } else { Kind::Usual };
            let mut copy = || usize::from(random.happens(common));
            let parents = [[copy(), copy()], [copy(), copy()]];
            let other = [copy(), copy()];
            // The parents pass on their first copy. Nothing depends on crossovers.
            let [father, mut mother] = parents;
            let is_related = matches!(kind, Kind::RelatedSame | Kind::RelatedOther);
            if is_related {
                mother[0] = father[0];
            }
            let child = match kind {
                Kind::Usual | Kind::RelatedSame => [father[0], mother[0]],
                Kind::RelatedOther => [father[1], mother[0]],
                Kind::Iso(parent) => [parents[parent][0]; 2],
                Kind::Hetero(parent) => parents[parent],
                Kind::Deletion => [mother[0]; 2],
                Kind::OtherFather => [other[0], mother[0]],
            };
            let calls = [child, father, mother].map(|mut copies| {
                if random.happens(if is_related { 0.01 } else { 0.002 }) {
                    copies[0] = 1 - copies[0];
                }
                (!random.happens(0.01)).then_some(copies)
            });
            for call in calls {
                texts.push(call.map_or("./.".to_owned(), |[a, b]| format!("{a}/{b}")));
            }
            let [child, father, mother] = calls.map(|call| call.map(|c| c[0] + c[1]));
            row.push(child.zip(father).zip(mother).map(|((c, f), m)| [c, f, m]));
        }
        lines.push(format!("chr1 {pos} A {alts} GT {}", texts.join(" ")));
        genotypes.push((pos, row));
    }
    // Nobody has a disomy of the second chromosome, and X is left out: sons would look like one.
    for (contig, sites) in [("chr2", 1500_u32), ("chrX", 1500)] {
        for n in 1..sites {
            let mut texts = Vec::new();
            for trio in 0..TRIOS.len() {
                let mut copy = || usize::from(random.happens(0.3));
                let (father, mother) = ([copy(), copy()], [copy(), copy()]);
                let is_son = contig == "chrX" && trio % 2 == 0;
                let first = if is_son { mother[0] } else { father[0] };
                for [a, b] in [[first, mother[0]], father, mother] {
                    texts.push(format!("{a}/{b}"));
                }
            }
            lines.push(format!(
                "{contig} {} A G GT {}",
                n * 60_000,
                texts.join(" ")
            ));
        }
    }
    Simulated { lines, genotypes }
}

/// Counts of a segment from `parent` by their definitions: sites, only this parent, against, and the
/// child homozygous and heterozygous where the parent is heterozygous.
fn count(simulated: &Simulated, trio: usize, parent: usize, place: [u32; 2]) -> [usize; 5] {
    let gametes = |copies: usize| [&[0][..], &[0, 1], &[1]][copies];
    let mut out = [0; 5];
    for (pos, row) in &simulated.genotypes {
        let Some([child, father, mother]) = row[trio] else {
            continue;
        };
        let is_same = child != 1 && child == father && child == mother;
        if is_same || !(place[0]..=place[1]).contains(pos) {
            continue;
        }
        let this = [father, mother][parent];
        let mut pairs = gametes(father)
            .iter()
            .flat_map(|a| gametes(mother).iter().map(move |b| a + b));
        let is_usual = pairs.any(|sum| sum == child);
        let is_of_one = child == this || gametes(this).iter().any(|a| 2 * a == child);
        out[0] += 1;
        out[1] += usize::from(!is_usual && is_of_one);
        out[2] += usize::from(is_usual && !is_of_one);
        out[3] += usize::from(this == 1 && child != 1);
        out[4] += usize::from(this == 1 && child == 1);
    }
    out
}

/// `PARENT TYPE` of the segments of a child in the output.
fn kinds(text: &str, child: &str) -> Vec<String> {
    let rows = text
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect::<Vec<_>>());
    let own = rows.filter(|row| row[0] == child);
    own.map(|row| format!("{} {}", row[7], row[8])).collect()
}

#[test]
fn a_store_with_one_family_is_enough() {
    let simulated = simulate();
    // The files of a family only have the sites where somebody has an allele.
    for trio in [2, 4, 10, 11] {
        let lines = simulated.lines.iter().filter_map(|line| {
            let fields: Vec<&str> = line.split(' ').collect();
            let calls = &fields[5 + 3 * trio..8 + 3 * trio];
            let has_allele = calls.iter().any(|call| call.contains('1'));
            has_allele.then(|| format!("{} {}", fields[..5].join(" "), calls.join(" ")))
        });
        let lines: Vec<String> = lines.collect();
        let store = Store::init(&["--plaintext"]);
        let input = store.write("c.vcf", &cohort("KID DAD MOM", &lines));
        let map = store.write("map.tsv", &sexes("KID:F DAD:M MOM:F"));
        store.run("ingest", &["--input", &input, "--samples", &map]);
        let ped = store.write("p.ped", "f KID DAD MOM 0 0\n");
        let out = store.path("o");
        store.run("upd", &["--pedigree", &ped, "--out", &out]);
        let text = fs::read_to_string(&out).unwrap();
        assert_eq!(kinds(&text, "KID"), *TRIOS[trio].3, "trio {trio}\n{text}");
    }
}

#[test]
fn simulated_segments_are_found_with_their_counts() {
    let simulated = simulate();
    let (mut people, mut ped) = (Vec::new(), String::new());
    for trio in 0..TRIOS.len() {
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
    let vcf = cohort(&names, &simulated.lines);
    for bulk in [false, true] {
        let store = Store::init(&["--plaintext"]);
        let input = store.write("c.vcf", &vcf);
        let map = store.write("map.tsv", &sexes(&people));
        let mut args = vec!["--input", &input, "--samples", &map];
        args.extend(bulk.then_some("--bulk-load"));
        store.run("ingest", &args);
        let ped = store.write("p.ped", &ped);
        let (out, counts) = (store.path("o"), store.path("n"));
        let args = ["--pedigree", &ped, "--out", &out, "--counts", &counts];
        let status = store.run("upd", &args);
        let text = fs::read_to_string(&out).unwrap();
        let rows: Vec<Vec<&str>> = text
            .lines()
            .skip(1)
            .map(|l| l.split('\t').collect())
            .collect();
        for (trio, (_, first, last, expected)) in TRIOS.iter().enumerate() {
            let own = rows.iter().filter(|row| row[0] == format!("C{trio}"));
            let own: Vec<&Vec<&str>> = own.collect();
            assert_eq!(
                kinds(&text, &format!("C{trio}")),
                *expected,
                "trio {trio}\n{text}"
            );
            for row in own {
                assert_eq!(row[3], "chr1");
                let place = [row[4], row[5]].map(|pos| pos.parse::<u32>().unwrap());
                assert!(place[0].abs_diff(first * 1_000_000) < 700_000, "{row:?}");
                assert!(place[1].abs_diff(last * 1_000_000) < 700_000, "{row:?}");
                let numbers: Vec<usize> = row[9..14].iter().map(|n| n.parse().unwrap()).collect();
                let parent = usize::from(row[7] == "mother");
                assert_eq!(numbers, count(&simulated, trio, parent, place), "{row:?}");
                let part: f64 = row[14].parse().unwrap();
                let expected = f64::from(place[1] - place[0]) / 1e8;
                assert!((part - expected).abs() < 0.1, "{row:?}");
            }
        }
        assert_eq!(status["trios_with_doubtful_parents"], 1);
        let doubtful = fs::read_to_string(&counts).unwrap();
        let doubtful: Vec<&str> = doubtful.lines().filter(|l| l.ends_with("yes")).collect();
        assert!(
            doubtful.len() == 1 && doubtful[0].starts_with("C9\t"),
            "{doubtful:?}"
        );

        // Shorter ones on request, and few sites are not enough.
        store.run(
            "upd",
            &[&args[..], &["--samples", "C7", "--min-length", "1000000"]].concat(),
        );
        let text = fs::read_to_string(&out).unwrap();
        assert!(text.contains("mother\tisodisomy"), "{text}");
        store.run("upd", &[&args[..], &["--min-evidence", "100000"]].concat());
        assert_eq!(fs::read_to_string(&out).unwrap().lines().count(), 1);
        let error = store.fail("upd", &[&args[..], &["--error-rate", "0"]].concat());
        assert!(error.contains("error rate"), "{error}");
    }
}
