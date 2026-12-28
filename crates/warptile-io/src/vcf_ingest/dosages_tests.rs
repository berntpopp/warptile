#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::io::Write as _;

use noodles::vcf::variant::io::Write as _;
use noodles::{bcf, vcf};

use super::*;

const HEADER: &str = "##fileformat=VCFv4.2
##contig=<ID=1,length=1000000>
##contig=<ID=X,length=1000000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"\">
##FORMAT=<ID=FIELD,Number=.,Type=Float,Description=\"\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC
";

type Read = (Vec<AlleleDosages>, DosageCounts);

fn read_file(path: &Path) -> Result<Read, CoreError> {
    let mut out = Vec::new();
    let options = VcfIngestOptions::default();
    let add = |alleles| {
        out.extend::<Vec<_>>(alleles);
        Ok(())
    };
    let (_, counts) = read_dosages(path, &options, &mut ContigRegistry::new(), add)?;
    Ok((out, counts))
}

/// Reads lines, given as `CHROM POS REF ALT FORMAT` and cells, as `VCF` and as `BCF`.
fn read(field: &str, lines: &[&str]) -> Result<Read, CoreError> {
    let dir = tempfile::tempdir().unwrap();
    let mut text = HEADER.replace("FIELD", field);
    for line in lines {
        let c: Vec<&str> = line.split(' ').collect();
        let cells = c[5..].join("\t");
        let site = [c[0], c[1], ".", c[2], c[3], ".", ".", ".", c[4]].join("\t");
        text.extend([&site, "\t", &cells, "\n"]);
    }
    let path = dir.path().join("a.vcf");
    std::fs::File::create(&path)
        .unwrap()
        .write_all(text.as_bytes())
        .unwrap();
    let of_text = read_file(&path);

    let mut source = vcf::io::Reader::new(text.as_bytes());
    let header = source.read_header().unwrap();
    let bcf_path = dir.path().join("a.bcf");
    let mut writer = bcf::io::Writer::new(std::fs::File::create(&bcf_path).unwrap());
    writer.write_header(&header).unwrap();
    for record in source.record_bufs(&header) {
        writer
            .write_variant_record(&header, &record.unwrap())
            .unwrap();
    }
    writer.try_finish().unwrap();
    drop(writer);
    let of_bcf = read_file(&bcf_path);
    assert_eq!(of_text.as_ref().ok(), of_bcf.as_ref().ok());
    of_text
}

fn message(field: &str, line: &str) -> String {
    read(field, &[line]).unwrap_err().to_string()
}

#[test]
fn dosages_become_differences_from_the_genotypes() {
    let (alleles, counts) = read(
        "DS",
        &[
            "1 100 A C GT:DS 0|0:0.123 0|1:1 1|1:1.9",
            // Not in thousandths: 0.00004 * 16384 = 0.66, 1.00003 * 16384 = 16384.49.
            "1 200 A G GT:DS 0/0:0.00004 0/1:1.00003 1/1:1.5",
            // One copy: 0.00004 * 32768 = 1.3.
            "X 250 A G GT:DS 0:0.00004 1:0.5 0|1:1",
            "X 300 A G GT:DS 0:0.25 1:0.9 0|1:1.2",
            // Several alleles, one of them deleted.
            "X 400 A G,*,T GT:DS 0|1:0.9,0.1,0 2|3:0,1,1 1|3:0.8,0,1.1",
        ],
    )
    .unwrap();
    let differences: Vec<_> = alleles
        .iter()
        .map(|a| (a.pos, a.is_thousandths, a.differences.clone()))
        .collect();
    assert_eq!(
        differences,
        [
            (99, true, vec![(0, 123), (2, -100)]),
            (199, false, vec![(0, 2), (2, -16_384)]),
            (249, false, vec![(0, 1), (1, -16_384)]),
            (299, true, vec![(0, 250), (1, -100), (2, 200)]),
            (399, true, vec![(0, -100), (2, -200)]),
            (399, true, vec![(2, 100)]),
        ]
    );
    assert_eq!(
        counts,
        DosageCounts {
            alleles: 7,
            // T at 400 and `*` are in genotypes.
            only_dosages: 0,
            ..DosageCounts::default()
        }
    );
}

#[test]
fn missing_values_are_counted() {
    let (alleles, counts) = read(
        "DS",
        &[
            "1 100 A C GT:DS 0|0:. ./.:0.8 .|1:1.2",
            "1 150 A C GT:DS 0|0:0.1 0|0:0 .|.:.",
            "1 200 A C GT 0|0 0|1 0|1",
            "1 300 A . GT 0|0 0|0 0|0",
        ],
    )
    .unwrap();
    assert_eq!(alleles.len(), 2);
    assert_eq!(alleles[0].differences, []);
    let expected = DosageCounts {
        alleles: 2,
        only_dosages: 1,
        lines_without: 1,
        without_dosage: 1,
        without_genotype: 2,
    };
    assert_eq!(counts, expected);
}

#[test]
fn probabilities_give_the_expected_copies() {
    // 0.3 + 2 * 0.6; one copy: 0.2; the sum 0.999 is made 1: (0.3 + 2 * 0.399) / 0.999 = 1.0991.
    let (alleles, _) = read(
        "GP",
        &[
            "X 100 A C GT:GP 1|1:0.1,0.3,0.6 0:0.8,0.2 0|0:1,0,0",
            "X 200 A C GT:GP 0|1:0.3,0.3,0.399 0:1,0 0|0:1,0,0",
            // Order of the genotypes: 00, 01, 11, 02, 12, 22.
            "X 300 A C,G GT:GP 0|1:0,0.5,0.1,0,0.25,0.15 0:1,0,0 0|0:1,0,0,0,0,0",
        ],
    )
    .unwrap();
    assert_eq!(alleles[0].differences, [(0, -500), (1, 200)]);
    assert!(!alleles[1].is_thousandths);
    // 0.0991 * 16384 = 1623.6
    assert_eq!(alleles[1].differences, [(0, 2 * 1624)]);
    assert_eq!(alleles[2].differences, [(0, -50)]);
    assert_eq!(alleles[3].differences, [(0, 550)]);
}

#[test]
fn values_that_do_not_fit_are_refused() {
    let cases = [
        (
            "DS",
            "1 100 A C GT:DS 0|0:2.1 0|0:0 0|0:0",
            "not between 0 and 2",
        ),
        (
            "DS",
            "1 100 A C GT:DS 0|0:-0.1 0|0:0 0|0:0",
            "not between 0 and 2",
        ),
        (
            "DS",
            "X 100 A C GT:DS 1:1.9 0|0:0 0|0:0",
            "not between 0 and 1",
        ),
        (
            "DS",
            "1 100 A C,G GT:DS 0|0:0.1 0|0:0 0|0:0",
            "has 1 instead of 2 values",
        ),
        (
            "DS",
            "1 100 A C,G GT:DS 1|2:1.5,1.5 0|0:0,0 0|0:0,0",
            "add up to 3",
        ),
        (
            "DS",
            "1 100 A C GT:DS 0|0|1:0.1 0|0:0 0|0:0",
            "more than two alleles",
        ),
        ("DS", "1 100 A C DS 0.1 0 0", "without GT"),
        (
            "GP",
            "1 100 A C GT:GP 0|0:0,30,60 0|0:1,0,0 0|0:1,0,0",
            "not between 0 and 1",
        ),
        (
            "GP",
            "1 100 A C GT:GP 0|0:0.5,0.3,0 0|0:1,0,0 0|0:1,0,0",
            "add up to 0.8",
        ),
        (
            "GP",
            "X 100 A C GT:GP 0:0.5,0.5,0 0|0:1,0,0 0|0:1,0,0",
            "3 instead of 2 values",
        ),
    ];
    for (field, line, expected) in cases {
        let text = message(field, line);
        assert!(text.contains(expected), "{line}: {text}");
        assert!(text.contains("line 7"), "names the line: {text}");
    }
    assert!(message("XY", "1 100 A C GT 0|0 0|0 0|0").contains("neither FORMAT/DS nor"));
}

#[test]
fn numbers_are_those_of_the_standard_parser() {
    let texts = [
        "0",
        "1",
        "2.",
        ".5",
        "0.1",
        "1.999",
        "0.000061",
        "1.00003",
        "123456789012345",
        "0.12345678901234",
        "0.300000000000000",
        "00.70",
    ];
    for text in texts {
        let expected: f64 = text.parse().unwrap();
        let found = number_of_text(text.as_bytes()).unwrap();
        assert_eq!(found.to_bits(), expected.to_bits(), "{text}");
    }
    for n in 0..=2_000_u32 {
        let text = format!("{}.{:03}", n / 1000, n % 1000);
        let expected: f64 = text.parse().unwrap();
        assert_eq!(plain_number(text.as_bytes()), Some(expected), "{text}");
        assert_eq!(rounded(expected * 1000.0), i32::try_from(n).unwrap());
        assert_eq!(
            f64::from(rounded(expected * 32_768.0)),
            (expected * 32_768.0).round()
        );
    }
    // One more digit than an exact float has.
    for text in [
        "0.1234567890123456",
        "1e-3",
        "+1",
        "1.2.3",
        "",
        ".",
        "-0.5",
        "nan",
    ] {
        assert_eq!(
            plain_number(text.as_bytes()).filter(|_| text != "."),
            None,
            "{text}"
        );
    }
    assert!(number_of_text(b".").unwrap().is_nan());
    for text in ["", "nan", "inf", "1.2.3", "x"] {
        assert!(number_of_text(text.as_bytes()).is_err(), "{text}");
    }
}
