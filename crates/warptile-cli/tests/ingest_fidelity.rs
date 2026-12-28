//! What a file says reaches the exports, and what cannot be stored is reported. Expected values are
//! the input text.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::fmt::Write as _;
use std::fs;

use common::{HEADER, Store};
use serde_json::Value;

/// Modes that keep exact qualities.
const EXACT: [&[&str]; 5] = [
    &[],
    &["--collapse-hom-ref"],
    &["--profile", "biobank-dual"],
    &["--bulk-load"],
    &["--bulk-load", "--profile", "biobank-dual"],
];

/// `VCF` text; the fields of `rows` are separated by spaces.
fn vcf(samples: usize, rows: &[String]) -> String {
    let mut out = format!("{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for s in 1..=samples {
        let _ = write!(out, "\tS{s}");
    }
    for row in rows {
        out.push('\n');
        out.push_str(&row.replace(' ', "\t"));
    }
    out.push('\n');
    out
}

/// Data lines of an export, with spaces between the fields.
fn exported(store: &Store, args: &[&str]) -> Vec<String> {
    let out = store.path("out.vcf");
    let mut all = vec!["--format", "vcf", "--output", &out];
    all.extend_from_slice(args);
    store.run("export", &all);
    let text = fs::read_to_string(&out).unwrap();
    let lines = text.lines().filter(|l| !l.starts_with('#'));
    lines.map(|l| l.replace('\t', " ")).collect()
}

#[test]
fn a_quality_of_zero_is_not_a_missing_one() {
    // Calls in groups of six; the first line has more than 512 carriers, the second one few.
    let calls = |carrier: usize| {
        let mut row = String::new();
        for s in 0..700 {
            let gt = if s % carrier == 0 { "0/1" } else { "0/0" };
            let gq = [".", "0", "7", "0", "99", "."][s / carrier % 6];
            let _ = write!(row, " {gt}:{gq}:20");
        }
        row
    };
    let rows: Vec<String> = [(100, 1), (200, 50)]
        .iter()
        .map(|(pos, carrier)| format!("chr1 {pos} . A C . PASS . GT:GQ:DP{}", calls(*carrier)))
        .collect();
    let text = vcf(700, &rows);
    for mode in EXACT {
        let store = Store::init(&["--plaintext"]);
        let input = store.write("in.vcf", &text);
        let mut args = vec!["--input", &input, "--subject-id", "1"];
        args.extend_from_slice(mode);
        store.run("ingest", &args);
        for compacted in [false, true] {
            if compacted {
                store.run("compact", &["--force"]);
            }
            for (got, want) in exported(&store, &[]).iter().zip(&rows) {
                let (got, want): (Vec<&str>, Vec<&str>) =
                    (got.split(' ').collect(), want.split(' ').collect());
                assert_eq!(got.len(), want.len());
                for (got, want) in got[9..].iter().zip(&want[9..]) {
                    let want: Vec<&str> = want.split(':').collect();
                    // The quality of a call without the allele is not in the cohort export.
                    let gq = if want[0] == "0/1" { want[1] } else { "." };
                    assert_eq!(*got, format!("{}:{gq}", want[0]), "{mode:?} {compacted}");
                }
            }
        }
    }
}

/// Lines without `ALT` keep their columns in lossless mode, and count like before.
#[test]
fn a_line_without_alt_keeps_its_columns() {
    let rows = [
        "chr1 100 rs1 C . 31.5 PASS DP=7 GT:GQ:DP 0/0:40:7 ./.:.:. 0:3:.",
        "chr1 101 . CA . . LowQual . GT:GQ:DP 0/0:0:0 0/0:9:1 0|0:.:.",
        "chr1 102 . A . 3 PASS . GT 0/0 0/0 0/0",
        "chr1 102 . A G . PASS . GT:GQ:DP 0/1:40:7 0/0:.:. ./.:.:.",
        "chr1 104 . T . 5 . DP=1 GT:GQ:DP 0/0:40:7 0/0:40:7 0/0:40:7",
        "chrX 50000000 . T . 5 . DP=1 GT:GQ:DP 0/0:40:7 0:40:7 ./.:.:7",
    ]
    .map(str::to_owned);
    let info = "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n#CHROM";
    let text = vcf(3, &rows).replace("#CHROM", info);
    let store = Store::init(&["--plaintext"]);
    let input = store.write("in.vcf", &text);
    let args = ["--input", &input, "--subject-id", "1", "--callset-id", "1"];
    store.run("ingest", &args);
    for sample in 0..3 {
        let id = (sample + 1).to_string();
        let got = exported(&store, &["--callset-id", &id]);
        assert_eq!(got.len(), rows.len(), "{got:#?}");
        for (got, row) in got.iter().zip(&rows) {
            let f: Vec<&str> = row.split(' ').collect();
            let mut want = f[..9].join(" ");
            want.push(' ');
            want.push_str(f[9 + sample]);
            if f[8] == "GT" {
                // Declared quality fields are always written.
                want = want.replacen(" GT ", " GT:GQ:DP ", 1) + ":.:.";
            }
            assert_eq!(*got, want);
        }
    }
}

/// A call without the only allele at a position says that it is covered, which is stored as a
/// block. The export has no line for it, and blocks of the source beside it stay as they are.
#[test]
fn calls_without_an_allele_of_the_line_add_no_lines() {
    let calls = [
        "100 G <NON_REF> 0/0", // END=149
        "150 C *,A,<NON_REF> 0/1",
        "151 G <NON_REF> 0/0", // END=199
        "200 C *,A 0/1",
        "201 TCC *,T 1|0",
        "210 C A,* 0/2",
        "220 C * 0/1",
        "230 C *,A ./1",
        "240 GCTA G,GCTC 0/1",
        "250 GCTA G,GCTC 0/2",
        "260 C *,A 0/2",
        "270 C *,A 0/0",
        "280 C A 0/1",
    ];
    let rows = calls.map(|call| {
        let [pos, bases, alt, gt] = call.split(' ').collect::<Vec<_>>()[..] else {
            unreachable!()
        };
        let info = match pos {
            "100" => "END=149",
            "151" => "END=199",
            _ => ".",
        };
        format!("chr1 {pos} . {bases} {alt} . PASS {info} GT:GQ:DP {gt}:99:42")
    });
    let info = "##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n\
        ##ALT=<ID=NON_REF,Description=\"n\">\n#CHROM";
    let text = vcf(1, &rows).replace("#CHROM", info);
    let store = Store::init(&["--plaintext"]);
    load(&store, &text, &[]);
    let mut lossless_cohort = Vec::new();
    for compacted in [false, true] {
        if compacted {
            store.run("compact", &["--force"]);
        }
        let got = exported(&store, &["--callset-id", "1"]);
        // The base and filter of a block are not kept.
        let want = rows.clone().map(|row| {
            if row.contains("END=") {
                row.replace(" G <NON_REF> . PASS", " N <NON_REF> . .")
            } else {
                row
            }
        });
        assert_eq!(got, want, "{compacted}");
        // Cohort export must still see `AN` and genotypes at every variant site (listed blocks
        // preserve callability/AN).
        let cohort = exported(&store, &[]);
        assert!(!cohort.is_empty(), "cohort export empty ({compacted})");
        for line in &cohort {
            let f: Vec<&str> = line.split(' ').collect();
            let pos = f[1];
            let an = f[7]
                .split(';')
                .find_map(|kv| kv.strip_prefix("AN="))
                .unwrap();
            let want_an = if pos == "230" { "1" } else { "2" };
            assert_eq!(an, want_an, "cohort AN at pos {pos} ({compacted}): {line}");
        }
        if compacted {
            assert_eq!(cohort, lossless_cohort);
        } else {
            lossless_cohort = cohort;
        }
    }
    // Under `--collapse-hom-ref` and `--profile biobank-dual`, `*` records must neither corrupt
    // adjacent gVCF blocks (`END=149`, `END=199`) nor emit duplicate `N <NON_REF>` lines at the
    // `*` positions.
    for mode in [&["--collapse-hom-ref"][..], &["--profile", "biobank-dual"]] {
        let store = Store::init(&["--plaintext"]);
        load(&store, &text, mode);
        for compacted in [false, true] {
            if compacted {
                store.run("compact", &["--force"]);
            }
            let got = exported(&store, &["--callset-id", "1"]);
            assert!(
                got.iter()
                    .any(|r| r.starts_with("chr1 100 . N <NON_REF> . . END=149 ")),
                "{mode:?} {compacted}: {got:#?}"
            );
            assert!(
                got.iter()
                    .any(|r| r.starts_with("chr1 151 . N <NON_REF> . . END=199 ")),
                "{mode:?} {compacted}: {got:#?}"
            );
            for star_pos in ["150", "200", "201", "210", "220", "230"] {
                let at_pos: Vec<&String> = got
                    .iter()
                    .filter(|r| r.split(' ').nth(1) == Some(star_pos))
                    .collect();
                assert_eq!(
                    at_pos.len(),
                    1,
                    "{mode:?} {compacted} pos {star_pos}: {at_pos:#?}"
                );
                assert!(
                    !at_pos[0].contains(" N <NON_REF> "),
                    "{mode:?} {compacted} pos {star_pos}: {at_pos:#?}"
                );
            }
        }
    }
}

/// Collapsed reference calls come back as blocks with `INFO/END`, which the source does not define.
#[test]
fn every_exported_field_is_defined_in_the_header() {
    let rows = [
        "chr1 100 . A C . PASS . GT 0/1",
        "chr1 101 . A C . q1 . GT 0/0",
    ]
    .map(str::to_owned);
    let text = vcf(1, &rows);
    for mode in EXACT {
        let store = Store::init(&["--plaintext"]);
        let input = store.write("in.vcf", &text);
        let mut args = vec!["--input", &input, "--callset-id", "1", "--subject-id", "1"];
        args.extend_from_slice(mode);
        store.run("ingest", &args);
        let lines = exported(&store, &["--callset-id", "1"]);
        let header = fs::read_to_string(store.path("out.vcf")).unwrap();
        for line in &lines {
            let f: Vec<&str> = line.split(' ').collect();
            let info = f[7].split(';').filter(|k| *k != ".");
            let info = info.map(|k| ("INFO", k.split('=').next().unwrap()));
            let format = f[8].split(':').map(|k| ("FORMAT", k));
            let filter = f[6].split(';').filter(|k| !matches!(*k, "." | "PASS"));
            for (kind, key) in info.chain(format).chain(filter.map(|k| ("FILTER", k))) {
                let count = header.matches(&format!("##{kind}=<ID={key},")).count();
                assert_eq!(count, 1, "{mode:?} {kind}/{key}\n{header}");
            }
        }
        assert_eq!(header.matches("#CHROM").count(), 1);
    }
}

/// Every mode, those without exact qualities included.
const ALL: [&[&str]; 7] = [
    EXACT[0],
    EXACT[1],
    EXACT[2],
    EXACT[3],
    EXACT[4],
    &["--profile", "locus-bcf"],
    &["--bulk-load", "--profile", "locus-gt"],
];

/// Report and warnings of a load of `text`.
fn load(store: &Store, text: &str, mode: &[&str]) -> (Value, String) {
    let input = store.write("in.vcf", text);
    let mut args = vec!["--input", &input, "--subject-id", "1", "--callset-id", "1"];
    args.extend_from_slice(mode);
    let out = store.output("ingest", &args);
    let warnings = String::from_utf8(out.stderr).unwrap();
    assert!(out.status.success(), "{warnings}");
    (serde_json::from_slice(&out.stdout).unwrap(), warnings)
}

#[test]
fn a_quality_above_255_is_reported() {
    // Three values above 255; 255.4 rounds to 255.
    let rows = [
        "chr1 100 . A C . PASS . GT:GQ:DP 0/1:256:9 0/0:999:9 0/1:255:9",
        "chr1 200 . A C . PASS . GT:GQ:DP 1/1:255.4:9 0/1:300.5:9 ./.:.:9",
    ]
    .map(str::to_owned);
    for mode in ALL {
        let store = Store::init(&["--plaintext"]);
        let (report, warnings) = load(&store, &vcf(3, &rows), mode);
        let want = if mode.contains(&"locus-gt") { 0 } else { 3 };
        assert_eq!(report["capped_gq_calls"], want, "{mode:?}");
        let warned = warnings.contains("3 calls have GQ above 255");
        assert_eq!(warned, want > 0, "{mode:?} {warnings}");
    }
}

/// Modes that keep all columns of calls with an allele give back the quality as it was written.
#[test]
fn a_quality_that_does_not_fit_is_exported_as_written() {
    let calls = ["0/1:256:9", "1/1:625:9", "0/1:255:9", "0/1:99:9", "0/1:.:9"];
    let row = format!("chr1 100 . A C . PASS . GT:GQ:DP {}", calls.join(" "));
    let fractions = [
        "0/1:300.5:9",
        "1/1:40.25:9",
        "0/1:0.5:9",
        "0/1:99:9",
        "0/1:.:9",
    ];
    let of_fractions = format!("chr1 100 . A C . PASS . GT:GQ:DP {}", fractions.join(" "));
    let float = HEADER.replace("ID=GQ,Number=1,Type=Integer", "ID=GQ,Number=1,Type=Float");
    assert_ne!(float, HEADER);
    let text = vcf(5, &[row]);
    let with_fractions = vcf(5, &[of_fractions]).replace(HEADER, &float);
    for mode in [&[][..], &["--collapse-hom-ref"], &["--bulk-load"]] {
        for (text, calls) in [(&text, calls), (&with_fractions, fractions)] {
            let store = Store::init(&["--plaintext"]);
            load(&store, text, mode);
            for compacted in [false, true] {
                if compacted {
                    store.run("compact", &["--force"]);
                }
                for (id, want) in (1..).zip(calls) {
                    let id = i32::to_string(&id);
                    let got = exported(&store, &["--callset-id", &id]);
                    let columns: Vec<&str> = got[0].split(' ').collect();
                    assert_eq!(columns[8..], ["GT:GQ:DP", want], "{mode:?} {compacted}");
                    let bcf = store.path("out.bcf");
                    let args = ["--format", "bcf", "--output", &bcf, "--callset-id", &id];
                    store.run("export", &args);
                }
            }
        }
    }
}

#[test]
fn contradicting_calls_of_one_allele_are_reported() {
    let rows = [
        "chr1 100 . A C . PASS . GT 0/1 0/1 0|1 ./. 0/0 0/.",
        // Copies differ in the first and fifth, the haplotype in the third.
        "chr1 100 . A C . PASS . GT 1/1 0/1 1|0 0/1 0/1 0/0",
        // The first allele is that of the next line: one contradiction in the second sample.
        "chr1 200 . AT AG,A . PASS . GT 1/2 0/1 0/0 0/0 0/2 ./.",
        "chr1 201 . T G . PASS . GT 0/1 0/0 0/0 0/0 0/0 0/1",
        "chr1 300 . A C . PASS . GT 0/1 0/1 0/1 0/1 0/1 0/1",
        "chr1 300 . A G . PASS . GT 0/0 0/0 0/0 0/0 0/0 0/0",
    ]
    .map(str::to_owned);
    for mode in ALL {
        let store = Store::init(&["--plaintext"]);
        let (report, warnings) = load(&store, &vcf(6, &rows), mode);
        assert_eq!(report["conflicting_duplicate_calls"], 4, "{mode:?}");
        assert!(warnings.contains("4 calls differ"), "{mode:?} {warnings}");
    }
}

#[test]
fn an_alt_listed_twice_is_rejected() {
    for alt in ["C,G,C", "c,C", "C,<NON_REF>,C"] {
        let row = format!("chr1 100 . A {alt} . PASS . GT 0/1");
        for mode in ALL {
            let store = Store::init(&["--plaintext"]);
            let input = store.write("in.vcf", &vcf(1, std::slice::from_ref(&row)));
            let mut args = vec!["--input", &input];
            args.extend_from_slice(mode);
            let error = store.fail("ingest", &args);
            assert!(error.contains("twice"), "{mode:?} {error}");
        }
    }
}

#[test]
fn replace_needs_the_same_sample_name() {
    let store = Store::init(&["--plaintext"]);
    let text = vcf(1, &["chr1 100 . A C . PASS . GT 0/1".to_owned()]);
    load(&store, &text, &[]);
    let input = store.write("other.vcf", &text.replace("FORMAT\tS1", "FORMAT\tT1"));
    let args = |new| {
        [
            "--old-callset-id",
            "1",
            "--new-callset-id",
            new,
            "--input",
            &input,
        ]
        .map(str::to_owned)
    };
    let args: Vec<String> = args("2").into();
    let mut args: Vec<&str> = args.iter().map(String::as_str).collect();
    let error = store.fail("replace", &args);
    assert!(error.contains("S1") && error.contains("T1"), "{error}");
    assert_eq!(exported(&store, &["--callset-id", "1"]).len(), 1);
    args.push("--allow-sample-rename");
    store.run("replace", &args);
    // Without the option, the new name is the one to match.
    let input = store.write("same.vcf", &text.replace("FORMAT\tS1", "FORMAT\tT1"));
    let same = [
        "--old-callset-id",
        "2",
        "--new-callset-id",
        "3",
        "--input",
        &input,
    ];
    store.run("replace", &same);
}

#[test]
fn shredding_needs_a_known_subject() {
    for flags in [&["--plaintext"][..], &[]] {
        let store = Store::init(flags);
        let row = "chr1 100 . A C . PASS . GT 0/1".to_owned();
        load(&store, &vcf(2, &[row + " 0/1"]), &[]);
        let error = store.fail("delete", &["--shred-subject", "77"]);
        assert!(error.contains("not found"), "{error}");
        // A subject without active callsets still has data to erase.
        store.run("delete", &["--callset-id", "2"]);
        store.run("compact", &["--force"]);
        let report = store.run("delete", &["--shred-subject", "2"]);
        assert_eq!(report["newly_shredded"], true);
        for new in [true, false] {
            let report = store.run("delete", &["--shred-subject", "1"]);
            assert_eq!(report["newly_shredded"], new);
        }
    }
}

/// Files whose header differs from the specification are read and written like others.
#[test]
fn unusual_headers_and_files_are_read_with_warnings() {
    let row = "chr1 100 . A C . PASS . GT:GQ 0/1:35.4 0/0:20";
    let text = vcf(2, &[row.to_owned()]);
    let version = text.lines().next().unwrap().to_owned();
    let text = text.replace(&version, "##fileformat=VCFv4.3");
    let gq = text
        .lines()
        .find(|l| l.contains("<ID=GQ"))
        .unwrap()
        .to_owned();
    let text = text.replace(
        &gq,
        "##FORMAT=<ID=GQ,Number=1,Type=Float,Description=\"q\">",
    );
    let warnings = |text: &str, bulk: bool| {
        let store = Store::init(&["--plaintext"]);
        let input = store.write("in.vcf", text);
        let mut args = vec!["--input", &input, "--subject-id", "1", "--callset-id", "1"];
        args.extend(bulk.then_some("--bulk-load"));
        let out = store.command("ingest", &args).output().unwrap();
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{err}");
        (store, err)
    };
    for bulk in [false, true] {
        let (store, err) = warnings(&text, bulk);
        assert!(!err.contains("warning"), "{err}");
        let got = exported(&store, &["--callset-id", "1"]);
        assert!(got[0].ends_with("GT:GQ:DP 0/1:35.4:."), "{got:?}");
        let bcf = store.path("out.bcf");
        store.run(
            "export",
            &["--format", "bcf", "--callset-id", "1", "--output", &bcf],
        );
        let copy = Store::init(&["--plaintext"]);
        copy.run(
            "ingest",
            &["--input", &bcf, "--subject-id", "1", "--callset-id", "1"],
        );
        assert_eq!(exported(&copy, &["--callset-id", "1"]), got);
    }
    let (_, err) = warnings(text.trim_end(), false);
    assert!(err.contains("may be cut off"), "{err}");
    let columns: Vec<String> = text
        .lines()
        .map(|l| {
            if l.starts_with("##") {
                l.to_owned()
            } else {
                l.split('\t').take(8).collect::<Vec<_>>().join("\t")
            }
        })
        .collect();
    let (_, err) = warnings(&(columns.join("\n") + "\n"), false);
    assert!(err.contains("no samples"), "{err}");
    let store = Store::init(&["--plaintext"]);
    let input = store.write("in.vcf", &text.replace(",Type=Float", ""));
    let err = store.fail("ingest", &["--input", &input, "--subject-id", "1"]);
    assert!(
        err.contains("header line") && err.contains("<ID=GQ"),
        "{err}"
    );
}

/// A multi-site callset mixing float `GQ` (`35.4`) and integer `GQ` (`99`, `20` including ref
/// calls/blocks) exports valid BCF and round-trips cleanly.
#[test]
fn mixed_integer_and_float_gq_roundtrips_through_bcf() {
    let rows = [
        "chr1 100 . A C . PASS . GT:GQ:DP 0/1:35.4:30",
        "chr1 200 . A G . PASS . GT:GQ:DP 0/1:99:30",
        "chr1 300 . A T . PASS . GT:GQ:DP 0/0:20:30",
    ]
    .map(str::to_owned);
    let float_hdr = HEADER.replace("ID=GQ,Number=1,Type=Integer", "ID=GQ,Number=1,Type=Float");
    let text = vcf(1, &rows).replace(HEADER, &float_hdr);
    for mode in [&[][..], &["--collapse-hom-ref"]] {
        let store = Store::init(&["--plaintext"]);
        load(&store, &text, mode);
        let want_vcf = exported(&store, &["--callset-id", "1"]);
        let bcf = store.path("mixed_gq.bcf");
        store.run(
            "export",
            &["--format", "bcf", "--callset-id", "1", "--output", &bcf],
        );
        let copy = Store::init(&["--plaintext"]);
        copy.run(
            "ingest",
            &["--input", &bcf, "--subject-id", "1", "--callset-id", "1"],
        );
        let got_vcf = exported(&copy, &["--callset-id", "1"]);
        assert_eq!(got_vcf, want_vcf, "{mode:?}");
    }
}

/// `FORMAT` fields declared `Type=Float` (`DP`, `GP`) that hold integers or integer-valued arrays
/// at some sites and fractional values at others export valid BCF and round-trip cleanly.
#[test]
fn float_declared_dp_and_gp_array_roundtrip_through_bcf() {
    let rows = [
        "chr1 100 . A C . PASS . GT:GQ:DP:GP 0/1:40:30:1,0,0",
        "chr1 200 . A G . PASS . GT:GQ:DP:GP 0/1:50:25:0.9,0.1,0",
        "chr1 300 . A T . PASS . GT:GQ:DP:GP 0/0:20:15:1,0,0",
    ]
    .map(str::to_owned);
    let float_hdr = format!(
        "{}##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Genotype posterior probabilities\">\n",
        HEADER.replace("ID=DP,Number=1,Type=Integer", "ID=DP,Number=1,Type=Float"),
    );
    let text = vcf(1, &rows).replace(HEADER, &float_hdr);
    for mode in [&[][..], &["--collapse-hom-ref"], &["--bulk-load"]] {
        let store = Store::init(&["--plaintext"]);
        load(&store, &text, mode);
        let want_vcf = exported(&store, &["--callset-id", "1"]);
        let bcf = store.path("float_dp_gp.bcf");
        store.run(
            "export",
            &["--format", "bcf", "--callset-id", "1", "--output", &bcf],
        );
        let copy = Store::init(&["--plaintext"]);
        copy.run(
            "ingest",
            &["--input", &bcf, "--subject-id", "1", "--callset-id", "1"],
        );
        let got_vcf = exported(&copy, &["--callset-id", "1"]);
        assert_eq!(got_vcf, want_vcf, "{mode:?}");
    }
}

#[test]
fn default_ingest_above_and_below_bulk_threshold_match_with_existing_and_deleted_callsets() {
    let mk = |names: &[String], rows: &[(&str, &[&str])]| {
        let mut s = format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}",
            names.join("\t")
        );
        for (head, calls) in rows {
            let _ = write!(s, "\n{}\t{}", head.replace(' ', "\t"), calls.join("\t"));
        }
        s + "\n"
    };
    let ingest = |st: &Store, file, txt: &str, id| {
        let p = st.write(file, txt);
        let args = ["--input", &p, "--subject-id", id, "--callset-id", id];
        st.run("ingest", &args)
    };
    let (h0, h1) = (
        "chr1 100 . A C . PASS . GT:GQ:DP",
        "chr1 70000 rs7 T G . PASS . GT:GQ:DP",
    );
    let init = vcf(
        2,
        &[
            "chr1 100 rs1 A C . PASS . GT:GQ:DP 0/1:50:20 0/0:40:25".to_owned(),
            "chr1 200 . G T . PASS . GT:GQ:DP 0/0:30:15 1/1:60:30".to_owned(),
        ],
    )
    .replace("\tS1\tS2", "\tI1\tI2");
    let names: Vec<String> = (1..=17).map(|i| format!("S{i}")).collect();
    let gts = [
        "0/1:45:20",
        "0/0:35:18",
        "1/1:70:28",
        "./.:.:.",
        "0|1:55:22",
    ];
    let r0: Vec<&str> = (0..17).map(|i| gts[i % 5]).collect();
    let r1: Vec<&str> = (0..17).map(|i| gts[(i + 2) % 5]).collect();
    let (a, b) = (Store::init(&["--plaintext"]), Store::init(&["--plaintext"]));
    for st in [&a, &b] {
        ingest(st, "init.vcf", &init, "1");
        st.run("delete", &["--callset-id", "1"]);
    }
    let ra = ingest(&a, "all.vcf", &mk(&names, &[(h0, &r0), (h1, &r1)]), "3");
    let p9 = mk(&names[..9], &[(h0, &r0[..9]), (h1, &r1[..9])]);
    let p8 = mk(&names[9..], &[(h0, &r0[9..]), (h1, &r1[9..])]);
    let rb1 = ingest(&b, "p9.vcf", &p9, "3");
    let rb2 = ingest(&b, "p8.vcf", &p8, "12");
    let ca = ra["callsets"].as_array().unwrap();
    let mut cb = rb1["callsets"].as_array().unwrap().clone();
    cb.extend_from_slice(rb2["callsets"].as_array().unwrap());
    assert_eq!(ca.len(), 17);
    assert!(ca.iter().all(|c| c["added_events"].as_u64().unwrap() > 0));
    assert_eq!(ca, &cb);
    let cat = |st: &Store, args: &[&str]| {
        let fields = "subject_id sample callset_id technology partition status replaces label";
        st.run("callsets", args)["callsets"]
            .as_array()
            .unwrap()
            .iter()
            .map(|r| fields.split(' ').map(|k| r[k].clone()).collect::<Vec<_>>())
            .collect::<Vec<_>>()
    };
    assert_eq!(cat(&a, &["--json"]), cat(&b, &["--json"]));
    assert_eq!(cat(&a, &["--all", "--json"]), cat(&b, &["--all", "--json"]));
    for args in [&[][..], &["--callset-id", "3"], &["--callset-id", "19"]] {
        assert_eq!(exported(&a, args), exported(&b, args));
    }
    let (ba, bb) = (a.path("out.bcf"), b.path("out.bcf"));
    a.run("export", &["--format", "bcf", "--output", &ba]);
    b.run("export", &["--format", "bcf", "--output", &bb]);
    assert_eq!(fs::read(&ba).unwrap(), fs::read(&bb).unwrap());
}
