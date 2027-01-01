//! Cohort exports state exactly the genotypes that were ingested. Expected values are read off the
//! input `VCF` by hand.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

mod common;

use std::fs;
use std::path::Path;

use common::{HEADER, Store};
use warptile_io::{decode_pgen_variant_dosages, parse_pgen_header, read_vcz_store};

/// Samples: female A, male B, unknown C. Rows cover missing, multi-allelic and hemizygous calls.
const RECORDS: &str = "\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC
chr1\t100\trs1\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t./.:.:.\t0/0:40:20
chr1\t200\t.\tC\tT,G\t.\tPASS\t.\tGT:GQ:DP\t1/2:60:30\t0/2:45:22\t0/1:33:9
chr1\t300\t.\tG\tA\t.\tLowQual\t.\tGT:GQ:DP\t1/1:70:31\t0/0:99:30\t0/0:5:3
chrX\t50000000\t.\tT\tC\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t1:50:15\t0/0:50:30
";

fn store_with_records(extra: &[&str]) -> Store {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("in.vcf", &format!("{HEADER}{RECORDS}"));
    let map = store.write(
        "map.tsv",
        "sample\tsubject_id\tsex\nC\t30\tunknown\nA\t10\tF\nB\t20\tM\n",
    );
    let mut args = vec!["--input", &vcf, "--samples", &map];
    args.extend_from_slice(extra);
    store.run("ingest", &args);
    store
}

/// `(CHROM, POS, REF, ALT, FILTER, genotypes)` of each record.
fn rows(vcf: &str) -> Vec<(String, String, String, String, String, Vec<String>)> {
    vcf.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let gts = f[9..]
                .iter()
                .map(|s| s.split(':').next().unwrap().to_owned())
                .collect();
            (
                f[0].to_owned(),
                f[1].to_owned(),
                f[3].to_owned(),
                f[4].to_owned(),
                f[6].to_owned(),
                gts,
            )
        })
        .collect()
}

fn info(vcf: &str, pos: &str, key: &str) -> String {
    let line = vcf
        .lines()
        .find(|l| l.split('\t').nth(1) == Some(pos))
        .unwrap();
    line.split('\t')
        .nth(7)
        .unwrap()
        .split(';')
        .find_map(|kv| kv.strip_prefix(&format!("{key}=")))
        .unwrap()
        .to_owned()
}

#[test]
fn cohort_vcf_keeps_missing_multiallelic_and_haploid_calls() {
    for extra in [&[][..], &["--collapse-hom-ref"][..], &["--bulk-load"][..]] {
        let store = store_with_records(extra);
        let out = store.path("cohort.vcf");
        let status = store.run("export", &["--format", "vcf", "--output", &out]);
        assert_eq!(status["samples"], 3);
        assert!(
            status["phase"]
                .as_str()
                .unwrap()
                .contains("as in the source")
        );
        let vcf = fs::read_to_string(&out).unwrap();
        assert!(vcf.contains("\tFORMAT\tA\tB\tC\n"), "{extra:?}: {vcf}");
        let got = rows(&vcf);
        // ALT order within a joint record is by allele identity, so index the calls by base.
        assert_eq!(got.len(), 4, "{extra:?}: {vcf}");
        assert_eq!(got[0].5, ["0/1", "./.", "0/0"], "{extra:?}");
        assert_eq!(got[2].5, ["1/1", "0/0", "0/0"], "{extra:?}");
        assert_eq!(got[3].5, ["0/1", "1", "0/0"], "{extra:?}");
        let alts: Vec<&str> = got[1].3.split(',').collect();
        let index = |base: &str| alts.iter().position(|a| *a == base).unwrap() + 1;
        assert_eq!(alts.len(), 2);
        let both = format!("{}/{}", index("T"), index("G"));
        assert_eq!(got[1].5[0], both, "{extra:?}: source order T/G");
        assert_eq!(got[1].5[1], format!("0/{}", index("G")), "{extra:?}");
        assert_eq!(got[1].5[2], format!("0/{}", index("T")), "{extra:?}");
        // Called alleles: 4 at chr1:100, 6 at chr1:200, 6 at chr1:300, 2 + 1 + 2 on chrX.
        for (pos, an) in [("100", "4"), ("200", "6"), ("300", "6"), ("50000000", "5")] {
            assert_eq!(info(&vcf, pos, "AN"), an, "{extra:?} AN at {pos}");
        }
        assert_eq!(info(&vcf, "300", "AC"), "2");
        assert_eq!(info(&vcf, "200", "AC"), "2,2");
        // The only carrier at chr1:300 failed its filter.
        assert_eq!(got[2].4, "WARP_NONPASS", "{extra:?}");
        assert_eq!(got[0].4, "PASS");
    }
}

#[test]
fn pgen_marks_missing_calls_missing() {
    let store = store_with_records(&[]);
    let prefix = store.path("cohort");
    let status = store.run("export", &["--format", "pgen", "--output", &prefix]);
    assert_eq!(status["variants"], 5);
    let bytes = fs::read(format!("{prefix}.pgen")).unwrap();
    let header = parse_pgen_header(&bytes).unwrap();
    let pvar = fs::read_to_string(format!("{prefix}.pvar")).unwrap();
    let mut seen = Vec::new();
    for (idx, line) in pvar.lines().skip(1).enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        let codes = decode_pgen_variant_dosages(&bytes, &header, idx).unwrap();
        seen.push((format!("{}:{}", f[1], f[4]), codes));
    }
    seen.sort_by(|a, b| a.0.cmp(&b.0));
    let (r, h, a, m) = (Some(0), Some(1), Some(2), None);
    let expected = [
        ("100:G", vec![h, m, r]),
        ("200:G", vec![h, h, r]),
        ("200:T", vec![h, r, h]),
        ("300:A", vec![a, r, r]),
        ("50000000:C", vec![h, a, r]),
    ];
    let expected: Vec<_> = expected
        .into_iter()
        .map(|(k, v)| (k.to_owned(), v))
        .collect();
    assert_eq!(seen, expected);
    let psam = fs::read_to_string(format!("{prefix}.psam")).unwrap();
    let sexes: Vec<&str> = psam
        .lines()
        .skip(1)
        .map(|l| l.split('\t').next_back().unwrap())
        .collect();
    assert_eq!(sexes, ["2", "1", "NA"], "{psam}");
}

#[test]
fn vcz_marks_missing_calls() {
    let store = store_with_records(&[]);
    let out = store.path("cohort.vcz");
    store.run("export", &["--format", "vcz", "--output", &out]);
    let ds = read_vcz_store(std::path::Path::new(&out)).unwrap();
    let find = |pos: i32, alt: &str| {
        ds.variants
            .iter()
            .find(|v| v.position_1based == pos && v.alleles[1] == alt)
            .unwrap()
    };
    let v = find(100, "G");
    assert_eq!(v.genotypes, [vec![0, 1], vec![-1, -1], vec![0, 0]]);
    let dosages = v.dosages.as_ref().unwrap();
    assert!(dosages[1].is_nan());
    assert_eq!((dosages[0], dosages[2]), (1.0, 0.0));
    assert_eq!(
        find(200, "T").genotypes,
        [vec![1, 0], vec![0, 0], vec![0, 1]],
        "the source writes T first in T/G"
    );
    assert_eq!(
        find(50_000_000, "C").genotypes,
        [vec![0, 1], vec![1, -2], vec![0, 0]]
    );
    // A second export replaces the first one.
    store.run("export", &["--format", "vcz", "--output", &out]);
}

#[test]
fn sites_only_samples_and_regions_filters() {
    let store = store_with_records(&[]);
    let out = store.path("sites.vcf");
    store.run(
        "export",
        &["--format", "vcf", "--output", &out, "--sites-only"],
    );
    let vcf = fs::read_to_string(&out).unwrap();
    assert!(vcf.contains("\tFILTER\tINFO\n"), "{vcf}");
    assert_eq!(info(&vcf, "100", "AN"), "4");

    store.run(
        "export",
        &[
            "--format",
            "vcf",
            "--output",
            &out,
            "--samples",
            "C,A",
            "--regions",
            "chr1:101-300,chrX",
        ],
    );
    let vcf = fs::read_to_string(&out).unwrap();
    assert!(vcf.contains("\tFORMAT\tC\tA\n"));
    let got = rows(&vcf);
    let positions: Vec<&str> = got.iter().map(|r| r.1.as_str()).collect();
    assert_eq!(positions, ["200", "300", "50000000"]);
    assert_eq!(got[1].5, ["0/0", "1/1"]);
    assert_eq!(info(&vcf, "200", "AN"), "4", "counts follow the selection");

    for (option, value) in [("--samples", "nobody"), ("--regions", "chr9999:1-2")] {
        let err = store.fail(
            "export",
            &["--format", "vcf", "--output", &out, option, value],
        );
        assert!(err.contains(option), "{err}");
    }
}

#[test]
fn split_alleles_have_the_same_records_for_any_samples() {
    let store = store_with_records(&[]);
    let out = store.path("split.vcf");
    let records = |more: &[&str]| {
        let mut args = vec!["--format", "vcf", "--output", &out];
        args.extend_from_slice(more);
        store.run("export", &args);
        rows(&fs::read_to_string(&out).unwrap())
    };
    let all = records(&["--split-alleles"]);
    assert_eq!(all.len(), 5);
    // The source has T,G here: A is 1/2, B 0/2 and C 0/1. `bcftools norm -m -any` splits them alike.
    for (alt, gts) in [("T", ["1/0", "0/0", "0/1"]), ("G", ["0/1", "0/1", "0/0"])] {
        let row = all.iter().find(|r| r.1 == "200" && r.3 == alt).unwrap();
        assert_eq!(row.5, gts, "{alt}");
    }
    let alleles = |more: &[&str]| -> Vec<_> {
        let rows = records(more).into_iter();
        rows.map(|r| (r.1, r.2, r.3)).collect()
    };
    let expected = alleles(&["--split-alleles"]);
    for samples in ["A", "B,C", "C"] {
        let some = alleles(&["--split-alleles", "--samples", samples]);
        assert_eq!(some, expected, "{samples}");
    }
    assert_eq!(records(&[]).len(), 4);
    let err = store.fail(
        "export",
        &["--format", "pgen", "--output", &out, "--split-alleles"],
    );
    assert!(err.contains("--split-alleles"), "{err}");
}

#[test]
fn deleted_callsets_leave_the_cohort() {
    let store = store_with_records(&[]);
    store.run("delete", &["--callset-id", "1"]);
    let out = store.path("cohort.vcf");
    let status = store.run("export", &["--format", "vcf", "--output", &out]);
    assert_eq!(status["samples"], 2);
    let vcf = fs::read_to_string(&out).unwrap();
    assert!(vcf.contains("\tFORMAT\tB\tC\n"));
    // A was the only carrier at chr1:100 and chr1:300.
    let got = rows(&vcf);
    let positions: Vec<&str> = got.iter().map(|r| r.1.as_str()).collect();
    assert_eq!(positions, ["200", "50000000"]);
    let table = store.path("table.tsv");
    store.run("samples", &["--out", &table]);
    let table = fs::read_to_string(table).unwrap();
    assert!(
        !table.contains("\nA\t") && table.contains("\nB\t"),
        "{table}"
    );
}

#[test]
fn an_reports_every_allele_of_a_multiallelic_site() {
    let store = store_with_records(&[]);
    let out = store.run("an", &["--contig", "chr1", "--pos", "199"]);
    let alleles = out["alleles"].as_array().unwrap();
    assert_eq!(alleles.len(), 2);
    assert!(out.get("ac").is_none(), "no single AC exists: {out}");
    for allele in alleles {
        assert_eq!(allele["ac"], 2);
        assert_eq!(allele["an_total_with_star"], 6);
    }
    let single = store.run("an", &["--contig", "chr1", "--pos", "99"]);
    assert_eq!(single["ac"], 1);
    assert_eq!(single["alleles"].as_array().unwrap().len(), 1);
}

#[test]
fn min_gq_filters_reference_calls_only_when_asked() {
    let store = store_with_records(&[]);
    // chr1:300: A is 1/1 (GQ 70), B 0/0 (GQ 99), C 0/0 (GQ 5).
    let an = |gq: &str| {
        let out = store.run("an", &["--contig", "chr1", "--pos", "299", "--min-gq", gq]);
        out["an_total_with_star"].as_u64().unwrap()
    };
    assert_eq!(an("0"), 6);
    assert_eq!(an("20"), 4);
    store.fail(
        "an",
        &["--contig", "chr1", "--pos", "299", "--min-gq", "25"],
    );
}

/// The allele `GTC>GTT` changes the base two positions right of its `POS`, inside the deletion of
/// the next line. Sample A has no call there, so the deletion must not imply `*`.
#[test]
fn a_no_call_before_the_line_of_its_deletion_stays_missing() {
    for mode in [
        &[][..],
        &["--collapse-hom-ref"],
        &["--bulk-load"],
        &["--bulk-load", "--profile", "locus-gt"],
    ] {
        for no_call in ["./.", ".|."] {
            let store = Store::init(&["--plaintext"]);
            let vcf = format!(
                "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n\
                 chr1\t100\t.\tGTC\tGTT\t.\tPASS\t.\tGT\t{no_call}\t0/1\n\
                 chr1\t101\t.\tTCAG\tT\t.\tPASS\t.\tGT\t1/1\t0/0\n"
            );
            let input = store.write("in.vcf", &vcf);
            let mut args = vec!["--input", &input];
            args.extend_from_slice(mode);
            store.run("ingest", &args);
            let out = store.path("out.vcf");
            store.run("export", &["--format", "vcf", "--output", &out]);
            let text = fs::read_to_string(&out).unwrap();
            let got = rows(&text);
            let snv = got.iter().find(|r| r.2 != "TCAG").unwrap();
            assert_eq!(snv.5, [no_call, "0/1"], "{mode:?}: {text}");
            assert_eq!(snv.3, "T", "{mode:?}: {text}");
        }
    }
}

/// `--samples` finds a person by the name that the export of everybody uses, also if several have
/// the same name in the store.
#[test]
fn a_sample_is_found_by_its_name_in_the_export_of_everybody() {
    let store = Store::init(&["--plaintext"]);
    let people = [
        ("A", 10),
        ("A", 11),
        ("A.S11", 12),
        ("A.S9", 13),
        ("S14", 15),
        ("S16", 16),
        ("B.S", 17),
        ("B", 200_000),
    ];
    for (i, (name, subject)) in people.iter().enumerate() {
        let calls = ["0/1", "1/1", "0/0"];
        let (a, b) = (calls[i % 3], calls[i / 3]);
        let head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        let text = format!(
            "{HEADER}{head}\t{name}\nchr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t{a}\nchr1\t200\t.\tC\tT\t.\tPASS\t.\tGT\t{b}\n"
        );
        let file = store.write(&format!("{i}.vcf"), &text);
        let map = store.write(
            "map.tsv",
            &format!("sample\tsubject_id\tsex\n{name}\t{subject}\tunknown\n"),
        );
        let args = ["--profile", "locus-gt", "--input", &file, "--samples", &map];
        store.run("ingest", &args);
    }
    store.run("delete", &["--callset-id", "7"]);
    let export = |samples: &[&str]| {
        let out = store.path("out.vcf");
        store.run(
            "export",
            &[&["--format", "vcf", "--output", out.as_str()], samples].concat(),
        );
        let text = fs::read_to_string(&out).unwrap();
        let lines = text.lines().filter(|l| !l.starts_with("##"));
        let columns = lines.map(|l| l.split('\t').skip(9).map(str::to_owned).collect::<Vec<_>>());
        columns.collect::<Vec<_>>()
    };
    let all = export(&[]);
    let names = ["A.S10", "A.S11", "A.S11", "A.S9", "S14", "S16", "B"];
    assert_eq!(all[0], names);
    for (i, name) in names.iter().enumerate() {
        // Of two persons with one output name, the last one is found.
        let i = if i == 1 { 2 } else { i };
        let want: Vec<_> = all.iter().map(|row| vec![row[i].clone()]).collect();
        assert_eq!(export(&["--samples", name]), want, "{name}");
    }
    let two = export(&["--samples", "B,A.S10"]);
    let want = all.iter().map(|r| vec![r[6].clone(), r[0].clone()]);
    assert_eq!(two, want.collect::<Vec<_>>());
    let out = store.path("none.vcf");
    for unknown in ["A", "B.S", "S15", "S10", "x"] {
        let args = ["--format", "vcf", "--output", &out, "--samples", unknown];
        let error = store.fail("export", &args);
        assert!(error.contains("no active sample named"), "{error}");
    }
}

#[test]
fn compressed_exports_get_an_index() {
    let store = store_with_records(&[]);
    for (format, name, extension) in [("vcf", "o.vcf.gz", "tbi"), ("bcf", "o.bcf", "csi")] {
        let output = store.path(name);
        let index = format!("{output}.{extension}");
        for scope in [&[][..], &["--callset-id", "1"]] {
            let args = [&["--format", format, "--output", &output], scope].concat();
            let status = store.run("export", &args);
            assert_eq!(status["index"], index.as_str(), "{status}");
            assert!(fs::read(&index).unwrap().starts_with(&[0x1f, 0x8b]));
            let status = store.run("export", &[&args[..], &["--no-index"]].concat());
            assert!(status.get("index").is_none());
            assert!(!Path::new(&index).exists(), "an old index stays");
        }
    }
    let status = store.run(
        "export",
        &["--format", "vcf", "--output", &store.path("o.vcf")],
    );
    assert!(status.get("index").is_none());
}

#[test]
fn insertions_of_different_lengths_stay_apart_after_an_export() {
    let store = Store::init(&["--plaintext"]);
    let text = format!(
        "{HEADER}##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         ##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"Length\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n\
         chr1\t500\t.\tT\t<INS>\t.\tPASS\tSVLEN=120\tGT\t0/1\t0/0\n\
         chr1\t500\t.\tT\t<INS>\t.\tPASS\tSVLEN=900\tGT\t0/0\t1/1\n\
         chr1\t700\t.\tG\t<DEL>\t.\tPASS\tEND=5000;SVLEN=-4300\tGT\t0/1\t0/0\n"
    );
    let vcf = store.write("in.vcf", &text);
    store.run("ingest", &["--input", &vcf]);
    let counts = |store: &Store, format: &str| {
        let out = store.path(&format!("out.{format}"));
        store.run("export", &["--format", format, "--output", &out]);
        out
    };
    let lengths = |path: &str| {
        let text = fs::read_to_string(path).unwrap();
        let lines = text.lines().filter(|l| !l.starts_with('#'));
        let info = lines.map(|l| l.split('\t').nth(7).unwrap().to_owned());
        let value = |info: &str, key: &str| {
            let mut pairs = info.split(';');
            let value = pairs.find_map(|kv| kv.strip_prefix(key));
            value.unwrap_or("none").to_owned()
        };
        let mut out: Vec<[String; 2]> = info
            .map(|i| [value(&i, "SVLEN="), value(&i, "AC=")])
            .collect();
        out.sort();
        out
    };
    let expected = [["120", "1"], ["4300", "1"], ["900", "2"]];
    assert_eq!(lengths(&counts(&store, "vcf")), expected);
    for format in ["vcf", "bcf"] {
        let again = Store::init(&["--plaintext"]);
        again.run("ingest", &["--input", &counts(&store, format)]);
        assert_eq!(lengths(&counts(&again, "vcf")), expected, "{format}");
    }
    // The sites of a region are read from the catalog of a `V9` store, which has no lengths.
    store.run("migrate", &["--to-v9"]);
    let out = store.path("region.vcf");
    let region = ["--format", "vcf", "--regions", "chr1:400-800"];
    store.run("export", &[&region[..], &["--output", &out]].concat());
    assert_eq!(lengths(&out), expected);
}

#[test]
fn rare_allele_frequencies_keep_six_significant_digits() {
    const SAMPLES: usize = 1_500;
    let names: Vec<_> = (0..SAMPLES).map(|i| format!("s{i}")).collect();
    let names = names.join("\t");
    let calls = "\t0/0".repeat(SAMPLES - 1);
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write(
        "in.vcf",
        &format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{names}\n\
             chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1{calls}\n"
        ),
    );
    store.run("ingest", &["--input", &vcf, "--bulk-load"]);
    let [summary, prefix, sites, stats] =
        ["summary.tsv", "qc", "sites.tsv", "stats.tsv"].map(|name| store.path(name));
    store.run("query", &["--mode", "summary", "--out", &summary]);
    store.run("qc", &["--out", &prefix, "--site-out", &sites]);
    store.run("stats", &["--format", "tsv", "--out", &stats]);
    // 1 / 3,000 had only three digits left with six decimals: 0.000333.
    for path in [summary, sites, stats] {
        let text = fs::read_to_string(&path).unwrap();
        let fields = text.split(['\t', '\n']);
        assert!(fields.clone().any(|c| c == "0.000333333"), "{path}: {text}");
    }
}

/// Lengths are written for a declared assembly and for one that the input confirms, never for the
/// default alone.
#[test]
fn cohort_headers_have_lengths_of_a_known_assembly_only() {
    let contig = |name: &str, length: &str| format!("##contig=<ID={name}{length}>\n");
    let (b37, b38) = (",length=249250621", ",length=248956422");
    let chr_m = contig("chrM", ",length=16569");
    for (lines, declared, expected) in [
        (contig("chr1", b38), None, b38),
        (contig("chr1", b38), Some("GRCh38"), b38),
        // GRCh37 without --coord-system, with and without lengths.
        (contig("1", b37), None, ""),
        (contig("1", ""), None, ""),
        (contig("1", ""), Some("GRCh37"), b37),
        (contig("1", b37), Some("GRCh37"), b37),
        (contig("1", b38), Some("GRCh37"), ""),
        // `chrM` has this length in b37, too.
        (format!("{}{chr_m}", contig("chr1", "")), None, ""),
        (String::new(), None, ""),
    ] {
        for flags in [&[][..], &["--bulk-load"], &["--profile", "locus-bcf"]] {
            let store = Store::init(&["--plaintext"]);
            let name = if lines.contains("ID=1") { "1" } else { "chr1" };
            let vcf = format!(
                "##fileformat=VCFv4.2\n{lines}\
                 ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n\
                 {name}\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"
            );
            let vcf = store.write("in.vcf", &vcf);
            let mut args = vec!["--input", &vcf];
            args.extend_from_slice(flags);
            args.extend(declared.iter().flat_map(|name| ["--coord-system", name]));
            store.run("ingest", &args);
            for region in [&[][..], &["--regions", "chr1:1-200"]] {
                let out = store.path("out.vcf");
                let args = [&["--format", "vcf", "--output", &out], region].concat();
                store.run("export", &args);
                let header = fs::read_to_string(&out).unwrap();
                let line = header.lines().find(|l| l.starts_with("##contig=")).unwrap();
                assert!(
                    line.ends_with(&format!("chr1{expected}>"))
                        || line.ends_with(&format!("=1{expected}>")),
                    "{lines} {declared:?} {flags:?}: {line}"
                );
            }
        }
    }
}
