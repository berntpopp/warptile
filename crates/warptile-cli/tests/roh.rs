//! `warptile roh` against a plain evaluation of simulated genotypes.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;

use common::Store;
use common::trios::{Random, cohort, sexes};

const PERSONS: usize = 60;
/// Every third person is male, and one is of unknown sex.
const UNKNOWN: usize = 5;
const GAP: u32 = 3_000_000;

/// A site with the genotypes as written.
struct Site {
    contig: &'static str,
    pos: u32,
    alts: &'static str,
    calls: Vec<String>,
}

const fn is_male(person: usize) -> bool {
    person.is_multiple_of(3)
}

const fn is_x_alone(contig: &str, pos: u32) -> bool {
    contig.as_bytes()[3] == b'X' && pos > 2_781_479
}

/// Persons with planted runs: person `n` has one on `chr1` from `n` Mb on, 4 Mb long.
fn is_planted(contig: &str, person: usize, pos: u32) -> bool {
    let start = u32::try_from(person % 40).unwrap() * 1_000_000;
    contig != "chr2" && person % 4 == 1 && (start..start + 4_000_000).contains(&pos)
}

/// With `lists_all`, also the persons without an alternate allele have a genotype.
fn simulate(lists_all: bool) -> Vec<Site> {
    let mut random = Random::new(11);
    let mut out = Vec::new();
    // `chr1` has a gap from 20 to 24 Mb.
    let chr1 = (1..4000_u32).map(|n| ("chr1", n * 10_000));
    let chr1 = chr1.filter(|(_, pos)| !(20_000_000..24_000_000).contains(pos));
    let chr2 = (1..500_u32).map(|n| ("chr2", n * 10_000));
    let chr_x = (1..1500_u32).map(|n| ("chrX", n * 10_000));
    for (contig, pos) in chr1.chain(chr2).chain(chr_x) {
        let alts = ["G", "G", "G", "G,T", "G,*"][random.below(5)];
        let common = [0.0005, 0.1, 0.3, 0.45][random.below(4)];
        let number = alts.split(',').count();
        let calls = (0..PERSONS).map(|person| {
            let mut copy = || {
                if random.happens(common) {
                    1 + random.below(number)
                } else {
                    0
                }
            };
            let (one, mut two) = (copy(), copy());
            if is_planted(contig, person, pos) {
                two = one;
            }
            if random.happens(0.002) {
                two = 1;
            }
            let is_one = is_male(person) && is_x_alone(contig, pos);
            match random.below(100) {
                1 if one > 0 || lists_all => format!("{one}/."),
                0 | 1 => "./.".to_owned(),
                // Some callers write two alleles for the X of a male.
                _ if is_one && person > 30 => format!("{one}/{one}"),
                _ if is_one => one.to_string(),
                _ if !lists_all && one + two == 0 => "./.".to_owned(),
                _ => format!("{one}/{two}"),
            }
        });
        out.push(Site {
            contig,
            pos,
            alts,
            calls: calls.collect(),
        });
    }
    out
}

/// The two copies of a genotype, unless it is missing, half called, haploid or has a `*`.
fn copies(site: &Site, person: usize) -> Option<[usize; 2]> {
    let copies = site.calls[person].split_once('/')?;
    let copies = [copies.0.parse().ok()?, copies.1.parse().ok()?];
    let alts: Vec<&str> = site.alts.split(',').collect();
    let is_star = |copy: usize| copy > 0 && alts[copy - 1] == "*";
    let is_left_out = is_x_alone(site.contig, site.pos) && (is_male(person) || person == UNKNOWN);
    (!is_left_out && !copies.iter().any(|copy| is_star(*copy))).then_some(copies)
}

/// Frequencies of all alleles, without `*`, the reference first, and whether only carriers have a genotype.
fn frequencies(site: &Site) -> (Vec<f64>, bool) {
    let mut counts = vec![0_u32; site.alts.split(',').count() + 1];
    // As written, also where a male has two alleles on X. So are `AC` and `AN` of `query`.
    for call in &site.calls {
        for copy in call
            .split('/')
            .filter_map(|copy| copy.parse::<usize>().ok())
        {
            counts[copy] += 1;
        }
    }
    if site.alts.ends_with('*') {
        counts.pop();
    }
    let called = counts.iter().sum::<u32>();
    // The number of the only alternate allele that somebody has.
    let present: Vec<usize> = (1..counts.len()).filter(|n| counts[*n] > 0).collect();
    let only = (present.len() == 1).then(|| present[0].to_string());
    let has_only = |call: &&String| call.split('/').any(|copy| Some(copy) == only.as_deref());
    let carriers = site.calls.iter().filter(has_only).count();
    let has_carriers_only = only.is_some()
        && !is_x_alone(site.contig, site.pos)
        && usize::try_from(called).unwrap() <= 2 * carriers;
    let mut out: Vec<f64> = counts
        .iter()
        .map(|n| f64::from(*n) / f64::from(called))
        .collect();
    if has_carriers_only {
        // `AC / AN` of carriers is `(2 p^2 + 2 p q) / (2 p^2 + 4 p q) = 1 / (2 - p)`.
        out[present[0]] = (2.0 - 1.0 / out[present[0]]).max(0.0);
        out[0] = 1.0 - out[present[0]];
    }
    (out, has_carriers_only)
}

/// Position, copies, and logarithms of the probabilities of the genotype outside and in a run.
type Observed = (u32, [usize; 2], [f64; 2]);
/// A site with [`frequencies`].
type Known<'a> = (&'a Site, (Vec<f64>, bool));

/// Runs of a person on a contig: first and last position, sites, homozygous for an alternate allele,
/// heterozygous, quality. The path is found forwards and then followed back.
fn runs(sites: &[Known<'_>], person: usize) -> Vec<(u32, u32, usize, usize, usize, f64)> {
    let observed: Vec<Observed> = sites
        .iter()
        .filter_map(|(site, (all, has_carriers_only))| {
            let [a, b] = copies(site, person)?;
            let largest = all.iter().copied().fold(0.0, f64::max);
            if 1.0 - largest < 0.01 {
                return None;
            }
            let both = if a == b {
                [all[a] * all[a], all[a]]
            } else {
                [1.0 - all.iter().map(|p| p * p).sum::<f64>(), 0.0]
            };
            let observed = |p: f64| 0.998 * p + 0.001 * (1.0 - p);
            let hom_ref = [all[0] * all[0], all[0]];
            let share = |state: usize| {
                let seen = 1.0 - f64::from(*has_carriers_only) * observed(hom_ref[state]);
                (observed(both[state]) / seen).ln()
            };
            Some((site.pos, [a, b], [share(0), share(1)]))
        })
        .collect();
    let mut out = Vec::new();
    for part in observed.chunk_by(|a, b| b.0 - a.0 <= GAP) {
        // 5 runs begin in 1000 Mb, and one ends in 10 Mb.
        let inside = 5.0 / 105.0;
        let mut scores = [
            f64::ln(1.0 - inside) + part[0].2[0],
            f64::ln(inside) + part[0].2[1],
        ];
        let mut before = vec![[0, 1]];
        for pair in part.windows(2) {
            let change = 1.0 - (-1.05e-7 * f64::from(pair[1].0 - pair[0].0)).exp();
            let step = |from: usize, to: usize| match (from, to) {
                (0, 0) => (1.0 - change * inside).ln(),
                (0, _) => (change * inside).ln(),
                (_, 0) => (change * (1.0 - inside)).ln(),
                _ => (1.0 - change * (1.0 - inside)).ln(),
            };
            let best = [0, 1].map(|to| {
                let of = |from: usize| scores[from] + step(from, to);
                if of(1 - to) > of(to) {
                    (1 - to, of(1 - to))
                } else {
                    (to, of(to))
                }
            });
            before.push(best.map(|(from, _)| from));
            scores = [best[0].1 + pair[1].2[0], best[1].1 + pair[1].2[1]];
        }
        let mut state = usize::from(scores[1] > scores[0]);
        let mut path = vec![state];
        for before in before.iter().skip(1).rev() {
            state = before[state];
            path.push(state);
        }
        path.reverse();
        let states: Vec<(usize, &Observed)> = path.into_iter().zip(part).collect();
        for run in states
            .chunk_by(|a, b| a.0 == b.0)
            .filter(|run| run[0].0 == 1)
        {
            let count =
                |keep: &dyn Fn([usize; 2]) -> bool| run.iter().filter(|(_, s)| keep(s.1)).count();
            let gain: f64 = run.iter().map(|(_, site)| site.2[1] - site.2[0]).sum();
            out.push((
                run[0].1.0,
                run[run.len() - 1].1.0,
                run.len(),
                count(&|[a, b]| a == b && a > 0),
                count(&|[a, b]| a != b),
                10.0 * gain.max(0.0) / std::f64::consts::LN_10,
            ));
        }
    }
    out.retain(|run| run.2 >= 10 && run.1 + 1 - run.0 >= 1_000_000);
    out
}

#[test]
fn runs_agree_with_a_plain_evaluation() {
    check_runs(true);
}

#[test]
fn runs_are_found_where_only_carriers_have_genotypes() {
    check_runs(false);
}

fn check_runs(lists_all: bool) {
    let sites = simulate(lists_all);
    let person = |n: usize| match n {
        UNKNOWN => format!("P{n}:unknown"),
        _ if is_male(n) => format!("P{n}:M"),
        _ => format!("P{n}:F"),
    };
    let people: Vec<String> = (0..PERSONS).map(person).collect();
    let names: Vec<String> = (0..PERSONS).map(|n| format!("P{n}")).collect();
    let line = |s: &Site| {
        format!(
            "{} {} A {} GT {}",
            s.contig,
            s.pos,
            s.alts,
            s.calls.join(" ")
        )
    };
    let lines: Vec<String> = sites.iter().map(line).collect();
    let mut expected = Vec::new();
    let mut planted = 0;
    let of_contig = |contig: &'static str| {
        let here = sites.iter().filter(|site| site.contig == contig);
        (contig, here.map(|site| (site, frequencies(site))).collect())
    };
    let contigs: [(&str, Vec<Known<'_>>); 3] = ["chr1", "chr2", "chrX"].map(of_contig);
    for (person, name) in names.iter().enumerate() {
        for (contig, here) in &contigs {
            for (first, last, sites, hom, het, quality) in runs(here, person) {
                planted += usize::from(is_planted(contig, person, u32::midpoint(first, last)));
                assert!(*contig != "chrX" || !is_male(person) || last < 2_781_479);
                assert!(last < 20_000_000 || first >= 24_000_000 || *contig != "chr1");
                let place = format!("{name} {contig} {first} {last} {}", last - first + 1);
                expected.push((format!("{place} {sites} {hom} {het}"), quality));
            }
        }
    }
    // All the planted ones that are not cut by the gap or by an end of a contig. With carriers alone, one
    // that is cut to 1 Mb has too few sites.
    let least = if lists_all { 20 } else { 19 };
    assert!(
        planted >= least && expected.len() <= planted + 2,
        "{planted} of {}: {expected:?}",
        expected.len()
    );

    for bulk in [false, true] {
        let store = Store::init(&["--plaintext"]);
        let input = store.write("c.vcf", &cohort(&names.join(" "), &lines));
        let map = store.write("map.tsv", &sexes(&people.join(" ")));
        let mut args = vec!["--input", &input, "--samples", &map];
        args.extend(bulk.then_some("--bulk-load"));
        store.run("ingest", &args);
        let (out, totals) = (store.path("o"), store.path("t"));
        let args = ["--out", &out, "--totals", &totals];
        let status = store.run("roh", &args);
        assert_eq!(status["runs"], expected.len());
        assert_eq!(status["persons_of_unknown_sex"], 1);
        let text = fs::read_to_string(&out).unwrap();
        let mut lengths: BTreeMap<String, u64> = BTreeMap::new();
        for (line, (values, quality)) in text.lines().skip(1).zip(&expected) {
            let (found, phred) = line.rsplit_once('\t').unwrap();
            assert_eq!(found.replace('\t', " "), *values);
            assert!(
                (phred.parse::<f64>().unwrap() - quality).abs() < 0.051,
                "{line}"
            );
            let fields: Vec<&str> = line.split('\t').collect();
            *lengths.entry(fields[0].to_owned()).or_default() += fields[4].parse::<u64>().unwrap();
        }
        let totals = fs::read_to_string(&totals).unwrap();
        assert_eq!(totals.lines().count(), PERSONS + 1);
        for line in totals.lines().skip(1) {
            let fields: Vec<&str> = line.split('\t').collect();
            let expected = lengths.get(fields[0]).copied().unwrap_or(0);
            assert_eq!(fields[2], expected.to_string(), "{line}");
        }

        // Of one person, with the frequencies of all.
        store.run("roh", &[&args[..], &["--samples", "P1"]].concat());
        let one = fs::read_to_string(&out).unwrap();
        let own: String =
            text.lines()
                .filter(|l| l.starts_with("P1\t"))
                .fold(String::new(), |mut all, line| {
                    writeln!(all, "{line}").unwrap();
                    all
                });
        assert!(
            !own.is_empty()
                && one.ends_with(&own)
                && one.lines().count() == own.lines().count() + 1
        );
        store.run("roh", &[&args[..], &["--where", "chrom == chr2"]].concat());
        assert_eq!(fs::read_to_string(&out).unwrap().lines().count(), 1);
        let error = store.fail("roh", &[&args[..], &["--fixed-af", "1.5"]].concat());
        assert!(error.contains("fixed_af"), "{error}");
    }
}

#[test]
fn few_persons_need_a_fixed_frequency() {
    // A single person, homozygous from 1 to 5 Mb: the store alone cannot tell that these are common.
    let line = |n: u32| {
        let is_same = (100..500).contains(&n);
        let genotype = match n % 5 {
            0 | 1 | 3 if !is_same => "0/1",
            0 | 2 | 4 => "1/1",
            _ => "0/0",
        };
        format!("chr1 {} A G GT {genotype}", n * 10_000)
    };
    let lines: Vec<String> = (1..1000).map(line).collect();
    let store = Store::init(&["--plaintext"]);
    let input = store.write("c.vcf", &cohort("ONE", &lines));
    let map = store.write("map.tsv", &sexes("ONE:F"));
    store.run("ingest", &["--input", &input, "--samples", &map]);
    let out = store.path("o");
    let output = store.output("roh", &["--out", &out]);
    let warning = String::from_utf8(output.stderr).unwrap();
    assert!(warning.contains("--fixed-af"), "{warning}");
    store.run("roh", &["--out", &out, "--fixed-af", "0.4"]);
    let text = fs::read_to_string(&out).unwrap();
    let runs: Vec<Vec<&str>> = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(runs.len(), 1, "{text}");
    let place = [runs[0][2], runs[0][3]].map(|pos| pos.parse::<u32>().unwrap());
    assert!(place[0].abs_diff(1_000_000) <= 50_000, "{text}");
    assert!(place[1].abs_diff(4_990_000) <= 50_000, "{text}");
}

#[test]
fn a_run_of_1_mb_with_few_sites_is_found() {
    // One site in 25 kb, as on small arrays, and 44 of them in the run.
    let mut random = Random::new(3);
    let run = 10_000_000..11_100_000;
    let line = |n: u32| {
        let calls = (0..PERSONS).map(|person| {
            let one = u8::from(random.happens(0.3));
            let two = u8::from(random.happens(0.3));
            let is_same = person == 7 && run.contains(&(n * 25_000));
            format!("{one}/{}", if is_same { one } else { two })
        });
        let calls: Vec<String> = calls.collect();
        format!("chr1 {} A G GT {}", n * 25_000, calls.join(" "))
    };
    let lines: Vec<String> = (1..1000).map(line).collect();
    let names: Vec<String> = (0..PERSONS).map(|n| format!("P{n}")).collect();
    let store = Store::init(&["--plaintext"]);
    let input = store.write("c.vcf", &cohort(&names.join(" "), &lines));
    let map = store.write("map.tsv", &sexes(&(names.join(":F ") + ":F")));
    store.run("ingest", &["--input", &input, "--samples", &map]);
    let out = store.path("o");
    store.run("roh", &["--out", &out]);
    let text = fs::read_to_string(&out).unwrap();
    let runs: Vec<Vec<&str>> = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(runs.len(), 1, "{text}");
    assert_eq!(runs[0][0], "P7");
    let [first, last] = [runs[0][2], runs[0][3]].map(|pos| pos.parse::<u32>().unwrap());
    assert!(first <= 10_000_000 && last >= 11_075_000, "{text}");
}

#[test]
fn an_impossible_sum_of_frequencies_does_not_hide_runs() {
    // Files without `0/0`, and two alleles of a position on lines of their own: persons 0 to 9 have one copy
    // of both, the others two of `G`. AC / AN is 110 / 120 for `G` and 10 / 20 for `C`, and the sum of the
    // squares is above 1. Person 0 has a run from 1 to 4 Mb.
    let mut random = Random::new(5);
    let mut lines = Vec::new();
    for n in 1..=600_u32 {
        if n == 50 {
            let line = |alt: &str, call: &dyn Fn(usize) -> &'static str| {
                let calls: Vec<&str> = (0..PERSONS).map(call).collect();
                format!("chr1 500000 A {alt} GT {}", calls.join(" "))
            };
            lines.push(line("C", &|p| if p < 10 { "0/1" } else { "./." }));
            lines.push(line("G", &|p| if p < 10 { "0/1" } else { "1/1" }));
            continue;
        }
        let calls = (0..PERSONS).map(|person| {
            let one = random.happens(0.4);
            let is_same = person == 0 && (100..=400).contains(&n);
            match (one, if is_same { one } else { random.happens(0.4) }) {
                (true, true) => "1/1",
                (false, false) => "./.",
                _ => "0/1",
            }
        });
        let calls: Vec<&str> = calls.collect();
        lines.push(format!("chr1 {} A G GT {}", n * 10_000, calls.join(" ")));
    }
    let names: Vec<String> = (0..PERSONS).map(|n| format!("P{n}")).collect();
    let store = Store::init(&["--plaintext"]);
    let input = store.write("c.vcf", &cohort(&names.join(" "), &lines));
    let map = store.write("map.tsv", &sexes(&(names.join(":F ") + ":F")));
    store.run("ingest", &["--input", &input, "--samples", &map]);
    let out = store.path("o");
    store.run("roh", &["--out", &out]);
    let text = fs::read_to_string(&out).unwrap();
    let run: Vec<&str> = text.lines().find(|l| l.starts_with("P0\t")).map_or_else(
        || panic!("no run of P0: {text}"),
        |line| line.split('\t').collect(),
    );
    let [first, last] = [run[2], run[3]].map(|pos| pos.parse::<u32>().unwrap());
    assert!(first <= 1_100_000 && last >= 3_900_000, "{text}");
}
