#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use super::*;
use crate::vcf_ingest::VcfIngestOptions;
use crate::vcf_ingest::bulk_parse::{HeaderInfo, parse_gq, parse_u32_opt};
use crate::vcf_ingest::bulk_reads::has_alt_witness;

const CELLS: [&str; 34] = [
    "0/0:30:20:20,0:18:7",
    "0|0:0:0:0,0:0:7",
    "0:99:65535:1,0:.:7",
    "0/0:255:70000:1,0:9:7",
    "0/0:256:5:1,0:9:7",
    "0/0:12:70000:1,0:.:7",
    "0/0:1.5:7:1,0:9:7",
    "0/0:-1:7:1,0:9:7",
    "0/0:+1:7:1,0:9:7",
    "0/0:7:x:1,0:9:7",
    "0/0:7:7:30,2:9:7",
    "0/0:7:7:30,1:9:7",
    "0/0:7:7:30:9:7",
    "0/0:7:7:30,.:9:7",
    "0/0:7:7:30,0,0:9:7",
    "0/0:7:7:,0:9:7",
    "0/0:7:7:30,00:9:7",
    "0/0:.:.:.:.:.",
    "0/0::::",
    "0/0",
    "0/0:0000000007:7:.:.",
    "0/0:7:7:.:.:7:8",
    "0/0:7:7:.:.:7:",
    "./.:x:x:x:x:7",
    "./.:.:.:.:.:.:.",
    ".|.",
    ".",
    "",
    "0/",
    "0/00:1",
    "0/1:99:20:10,10:9:7",
    "./1:99:20:10,10:9:7",
    "0/.:1:2",
    "00:1:2",
];

fn layout() -> FormatLayout {
    let options = VcfIngestOptions::default();
    FormatLayout::parse("GT:GQ:DP:AD:MIN_DP:XX", &options, &HeaderInfo::default()).unwrap()
}

/// Every code says the same as the text, and all plain cells have one.
#[test]
fn codes_equal_the_text() {
    let format = layout();
    let line = CELLS.join("\t");
    let cells = CodedCells::new(&line, &format, CELLS.len(), 2, true).unwrap();
    assert_eq!(cells.len(), CELLS.len());
    assert!(!cells.mostly_phased);
    let notes = VcfIngestOptions::default().notes;
    let mut coded = 0;
    for ((at, text), code) in CELLS.iter().enumerate().zip(cells.all()) {
        assert_eq!(cells.get(at), Some(*text));
        assert_eq!(cells.coded(at), code);
        let fields: Vec<&str> = text.split(':').collect();
        let field = |at: usize| fields.get(at).copied().unwrap_or_default();
        match code {
            Coded::Text => {}
            Coded::NoCall { phased } => {
                assert!(matches!(field(0), "." | "./." | ".|."), "{text}");
                assert_eq!(phased, field(0) == ".|.");
                assert!(fields.len() <= 6);
                coded += 1;
            }
            Coded::Ref(call) => {
                let depth = parse_u32_opt("DP", field(2)).unwrap();
                let min_dp = parse_u32_opt("MIN_DP", field(4)).unwrap();
                assert_eq!(call.gt.text(), field(0));
                assert_eq!(call.gq, parse_gq(field(1), &notes).unwrap(), "{text}");
                assert_eq!(call.min_dp, min_dp.or(depth), "{text}");
                assert_eq!(call.has_depth, depth.is_some_and(|d| d > 0), "{text}");
                assert!(!has_alt_witness(field(3), depth).unwrap(), "{text}");
                let numbers = field(3).split(',').filter(|n| n.parse::<u32>().is_ok());
                assert_eq!(call.has_ad, numbers.count() == 2, "{text}");
                assert!(fields.len() <= 6);
                coded += 1;
            }
        }
    }
    assert_eq!(coded, 12);
    assert_eq!(cells.get(CELLS.len()), None);
}

#[test]
fn cells_are_counted_like_columns() {
    let format = layout();
    for line in [
        "",
        "\t",
        "0/0",
        "0|0\t",
        "0/0:1:2\t\t0/1:3",
        "0/1:1:1:1:1:1:1:1\t.",
    ] {
        let cells = CodedCells::new(line, &format, 1, 2, true).unwrap();
        let expected: Vec<&str> = line.split('\t').collect();
        assert_eq!(cells.len(), expected.len());
        for (at, text) in expected.iter().enumerate() {
            assert_eq!(cells.get(at), Some(*text));
        }
        assert_eq!(cells.mostly_phased, line.starts_with("0|0"));
    }
}
