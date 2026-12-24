//! Cohort exports repeat separator and allele order of every genotype. Expected genotypes are the
//! text of the ingested files.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;

use common::{HEADER, Store};
use warptile_io::read_vcz_store;

const SAMPLES: [&str; 6] = ["F1", "F2", "F3", "F4", "M1", "M2"];
const MODES: [&[&str]; 6] = [
    &[],
    &["--collapse-hom-ref"],
    &["--profile", "locus-bcf"],
    &["--bulk-load"],
    &["--bulk-load", "--profile", "locus-bcf"],
    &["--bulk-load", "--profile", "locus-gt"],
];

/// Next value below `below` of a linear congruential generator.
fn next(state: &mut u64, below: usize) -> usize {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    usize::try_from(*state >> 33).unwrap() % below
}

#[derive(Clone)]
struct Line {
    contig: &'static str,
    pos: u32,
    reference: &'static str,
    alts: Vec<&'static str>,
    calls: Vec<String>,
}

fn line(contig: &'static str, pos: u32, alts: &[&'static str], calls: &[&str]) -> Line {
    Line {
        contig,
        pos,
        reference: "A",
        alts: alts.to_vec(),
        calls: calls.iter().map(|&c| c.to_owned()).collect(),
    }
}

/// `VCF` text of the samples in `columns`. `quality` adds `GQ` and `DP`, which takes the general
/// parser instead of the one for genotype-only files.
fn vcf(lines: &[Line], columns: &[usize], quality: bool) -> String {
    let mut out = format!("{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for &c in columns {
        let _ = write!(out, "\t{}", SAMPLES[c]);
    }
    for l in lines {
        let format = if quality { "GT:GQ:DP" } else { "GT" };
        let _ = write!(
            out,
            "\n{}\t{}\t.\t{}\t{}\t.\tPASS\t.\t{format}",
            l.contig,
            l.pos,
            l.reference,
            l.alts.join(",")
        );
        for &c in columns {
            let _ = write!(out, "\t{}", l.calls[c]);
            if quality {
                out.push_str(":50:30");
            }
        }
    }
    out.push('\n');
    out
}

/// `gt` with bases instead of allele numbers.
fn spelled(gt: &str, reference: &str, alts: &[&str]) -> String {
    let mut out = String::new();
    for part in gt.split_inclusive(['|', '/']) {
        let allele = part.trim_end_matches(['|', '/']);
        out.push_str(match allele.parse::<usize>() {
            Ok(0) => reference,
            Ok(n) => alts[n - 1],
            Err(_) => ".",
        });
        out.push_str(&part[allele.len()..]);
    }
    out
}

fn text_of(store: &Store, format: &str) -> String {
    let out = store.path("out.vcf");
    store.run("export", &["--format", format, "--output", &out]);
    fs::read_to_string(&out).unwrap()
}

/// Compares the exported cohort with the calls of the samples in `columns`.
fn check(store: &Store, lines: &[Line], columns: &[usize], context: &str) {
    let text = text_of(store, "vcf");
    let mut names: Vec<&str> = Vec::new();
    let mut found: BTreeMap<(&str, u32), Vec<Vec<&str>>> = BTreeMap::new();
    for l in text.lines() {
        let fields: Vec<&str> = l.split('\t').collect();
        if l.starts_with("#CHROM") {
            names = fields[9..].to_vec();
        } else if !l.starts_with('#') {
            let key = (fields[0], fields[1].parse().unwrap());
            found.entry(key).or_default().push(fields);
        }
    }
    let expected_names: BTreeSet<&str> = columns.iter().map(|&c| SAMPLES[c]).collect();
    assert_eq!(
        names.iter().copied().collect::<BTreeSet<_>>(),
        expected_names
    );
    let mut compared = 0;
    for l in lines {
        let is_carried = |gt: &String| {
            gt.split(['|', '/']).any(|a| {
                a.parse::<usize>()
                    .is_ok_and(|n| n > 0 && l.alts[n - 1] != "*")
            })
        };
        let records = found.remove(&(l.contig, l.pos)).unwrap_or_default();
        if !columns.iter().any(|&c| is_carried(&l.calls[c])) {
            continue;
        }
        assert_eq!(records.len(), 1, "{context} {}:{}\n{text}", l.contig, l.pos);
        let alts: Vec<&str> = records[0][4].split(',').collect();
        for &c in columns {
            let at = names.iter().position(|n| *n == SAMPLES[c]).unwrap();
            let gt = records[0][9 + at].split(':').next().unwrap();
            assert_eq!(
                spelled(gt, l.reference, &alts),
                spelled(&l.calls[c], l.reference, &l.alts),
                "{context} {}:{} {} exported {gt} source {}",
                l.contig,
                l.pos,
                SAMPLES[c],
                l.calls[c]
            );
            compared += 1;
        }
    }
    assert!(compared > 0, "{context}");
}

fn new_store(lines: &[Line], mode: &[&str], quality: bool) -> Store {
    let store = Store::init(&["--plaintext"]);
    let columns: Vec<usize> = (0..SAMPLES.len()).collect();
    let input = store.write("in.vcf", &vcf(lines, &columns, quality));
    let mut map = "sample\tsubject_id\tsex\n".to_owned();
    for (i, name) in SAMPLES.iter().enumerate() {
        let _ = writeln!(map, "{name}\t{}\t{}", i + 1, &name[..1]);
    }
    let map = store.write("map.tsv", &map);
    let mut args = vec!["--input", &input, "--samples", &map];
    args.extend_from_slice(mode);
    store.run("ingest", &args);
    store
}

#[test]
fn every_way_to_write_a_genotype_survives() {
    let lines = [
        line(
            "chr1",
            100,
            &["C"],
            &["0|1", "1|0", "0/1", "1/0", "0|0", "0/0"],
        ),
        line(
            "chr1",
            200,
            &["C", "G"],
            &["1|2", "2|1", "1/2", "2/1", "0|2", "2|0"],
        ),
        line(
            "chr1",
            300,
            &["C"],
            &["1|1", "1/1", "0|0", "0/0", ".|.", "./."],
        ),
        line(
            "chr1",
            400,
            &["C"],
            &[".|1", "1|.", "./1", "1/.", "0|.", ".|0"],
        ),
        line(
            "chr1",
            500,
            &["C", "*"],
            &["1|2", "2|1", "2/1", "0|2", "2|0", "2|2"],
        ),
        line(
            "chr1",
            600,
            &["C"],
            &["0/.", "./0", "1|0", "0|0", "0/0", "0|0"],
        ),
        line(
            "chrX",
            50_000_000,
            &["C"],
            &["0|1", "1|0", "0/0", "0|0", "1", "0"],
        ),
    ];
    let all: Vec<usize> = (0..SAMPLES.len()).collect();
    for mode in MODES {
        for quality in [false, true] {
            let context = format!("{mode:?} quality {quality}");
            let store = new_store(&lines, mode, quality);
            check(&store, &lines, &all, &context);
            store.run("compact", &["--force"]);
            check(&store, &lines, &all, &format!("{context} compacted"));
        }
    }
}

#[test]
fn vcz_keeps_order_and_separator() {
    let calls = ["0|1", "1|0", "0/1", "1/0", "0|0", ".|."];
    let store = new_store(
        &[line("chr1", 100, &["C"], &calls)],
        &["--bulk-load"],
        false,
    );
    let out = store.path("cohort.vcz");
    store.run("export", &["--format", "vcz", "--output", &out]);
    let ds = read_vcz_store(std::path::Path::new(&out)).unwrap();
    assert_eq!(
        ds.variants[0].genotypes,
        [[0, 1], [1, 0], [0, 1], [1, 0], [0, 0], [-1, -1]]
    );
    let phased = [true, true, false, false, true, true];
    assert_eq!(ds.variants[0].phased, phased);
}

/// `style`: 0 unphased, 1 phased, 2 mixed, 3 phase changes along each sample.
fn random_call(rng: &mut u64, style: usize, sample: usize, line: &Line, at: usize) -> String {
    if line.contig == "chrX" && SAMPLES[sample].starts_with('M') {
        return ["0", "1", "."][next(rng, 3)].to_owned();
    }
    let phased = match style {
        0 => false,
        1 => true,
        2 => next(rng, 2) == 0,
        _ => (at / 7 + sample).is_multiple_of(2),
    };
    let mut allele = || match next(rng, 12) {
        0 => ".".to_owned(),
        1..=6 => "0".to_owned(),
        _ => (1 + next(rng, line.alts.len())).to_string(),
    };
    let (first, second) = (allele(), allele());
    format!("{first}{}{second}", if phased { '|' } else { '/' })
}

fn random_lines(rng: &mut u64, style: usize) -> Vec<Line> {
    let mut lines = Vec::new();
    let mut pos = 60_000;
    for at in 0..40 {
        pos += 1 + u32::try_from(next(rng, 900)).unwrap();
        // Three windows of chr1, then chrX.
        if at == 32 {
            pos = 50_000_000;
        }
        let deletion = next(rng, 6) == 0;
        let mut alts = if deletion {
            vec!["A"]
        } else {
            vec!["C", "G", "T"]
        };
        alts.truncate(1 + next(rng, 3));
        if next(rng, 5) == 0 {
            alts.push("*");
        }
        let mut l = line(if at < 32 { "chr1" } else { "chrX" }, pos, &alts, &[]);
        l.reference = if deletion { "ACCTGA" } else { "A" };
        l.calls = (0..SAMPLES.len())
            .map(|s| random_call(rng, style, s, &l, at))
            .collect();
        lines.push(l);
    }
    lines
}

#[test]
fn random_cohorts_survive_every_operation() {
    let mut rng = 11;
    let all: Vec<usize> = (0..SAMPLES.len()).collect();
    for round in 0..12 {
        let style = round % 4;
        let lines = random_lines(&mut rng, style);
        for mode in MODES {
            let quality = next(&mut rng, 3) == 0;
            let context = format!("round {round} {mode:?} quality {quality}");
            let store = new_store(&lines, mode, quality);
            check(&store, &lines, &all, &context);

            // New calls for one sample, on top of tiles or of uncompacted data.
            let compact_first = next(&mut rng, 2) == 0;
            if compact_first {
                store.run("compact", &["--force"]);
            }
            let sample = next(&mut rng, SAMPLES.len());
            let new_style = next(&mut rng, 4);
            let mut changed = lines.clone();
            for (at, l) in changed.iter_mut().enumerate() {
                l.calls[sample] = random_call(&mut rng, new_style, sample, l, at);
            }
            let input = store.write("new.vcf", &vcf(&changed, &[sample], quality));
            // Ingest numbers callsets like the subjects.
            let old = (sample + 1).to_string();
            store.run(
                "replace",
                &[
                    "--old-callset-id",
                    &old,
                    "--new-callset-id",
                    "101",
                    "--input",
                    &input,
                ],
            );
            check(
                &store,
                &changed,
                &all,
                &format!("{context} replaced {sample}"),
            );

            let gone = (sample + 1) % SAMPLES.len();
            if next(&mut rng, 2) == 0 {
                store.run("delete", &["--callset-id", &(gone + 1).to_string()]);
            } else {
                store.run("delete", &["--shred-subject", &(gone + 1).to_string()]);
            }
            let left: Vec<usize> = all.iter().copied().filter(|&c| c != gone).collect();
            check(
                &store,
                &changed,
                &left,
                &format!("{context} without {gone}"),
            );
            store.run("compact", &["--force"]);
            check(&store, &changed, &left, &format!("{context} compacted"));
        }
    }
}

/// Trimmed alleles of one line have different `REF`s, so they go to separate records. There the
/// other allele counts as `REF`, in its place.
#[test]
fn alleles_in_separate_records_keep_their_places() {
    let calls = ["1|.", "./1", "2|1", "1/2", "2/.", "0|2"];
    let mut l = line("chr1", 100, &["GAT", "A"], &calls);
    l.reference = "AAT";
    for mode in MODES {
        let store = new_store(std::slice::from_ref(&l), mode, false);
        let text = text_of(&store, "vcf");
        let rows: Vec<Vec<&str>> = text
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.split('\t').collect())
            .collect();
        let calls_of = |alt: &str| {
            let row = rows.iter().find(|r| r[4] == alt).unwrap();
            let gts = row[9..].iter().map(|c| c.split(':').next().unwrap());
            gts.collect::<Vec<_>>()
        };
        assert_eq!(calls_of("G"), ["1|.", "./1", "0|1", "1/0", "0/.", "0|0"]);
        assert_eq!(calls_of("A"), ["0|.", "./0", "1|0", "0/1", "1/.", "0|1"]);
    }
}
