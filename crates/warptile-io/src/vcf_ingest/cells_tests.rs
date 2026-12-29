#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;
use crate::vcf_ingest::VcfIngestOptions;
use crate::vcf_ingest::bulk_parse::HeaderInfo;
use crate::vcf_ingest::format_fields::parse_gt_str;
use crate::vcf_ingest::text_cells::list_genotypes;

const CELLS: [&str; 36] = [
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
    "0/0:7:70:69,1:9:7",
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
    "0/1/1:7:3:1,2:3:4",
];

fn layout() -> FormatLayout {
    let options = VcfIngestOptions::default();
    FormatLayout::parse("GT:GQ:DP:AD:MIN_DP:XX", &options, &HeaderInfo::default()).unwrap()
}

fn read<'a>(line: &'a str, format: &FormatLayout) -> Samples<'a> {
    TextColumns::read(line, format, (1, 2), None, 1).unwrap()
}

/// Every cell says the same as all of its values, and all plain calls are found.
#[test]
fn cells_equal_all_values() {
    let format = layout();
    let line = CELLS.join("\t");
    let samples = read(&line, &format);
    let notes = VcfIngestOptions::default().notes;
    let mut plain = 0;
    for (at, text) in CELLS.iter().enumerate() {
        let cell = samples.cell(at).unwrap();
        let gt = text.split(':').next().unwrap();
        let gt = if gt.is_empty() { "." } else { gt };
        let has_too_many = text.split(':').count() > 6;
        assert_eq!(
            cell.gt.is_long(),
            Gt::of_text(gt.as_bytes()).is_long() || has_too_many
        );
        assert_eq!(
            samples.genotype(at, &format),
            parse_gt_str(gt).ok(),
            "{text}"
        );
        let fields = samples.fields(at, &format, &notes);
        let Some(hom_ref) = cell.plain_ref() else {
            continue;
        };
        plain += 1;
        let fields = fields.unwrap();
        assert!(fields.gt.is_called_ref_only(), "{text}");
        assert_eq!(hom_ref.copies, fields.gt.called_ploidy(), "{text}");
        assert_eq!(
            (hom_ref.gq, hom_ref.depth),
            (fields.gq, fields.min_depth()),
            "{text}"
        );
        assert_eq!(cell.has_depth(), fields.dp.is_some_and(|d| d > 0), "{text}");
        let known = fields.ad.iter().flatten().count();
        assert_eq!(
            cell.has_all_reads(),
            known == 2 && fields.ad.len() == 2,
            "{text}"
        );
        let mut alts = fields.ad.iter().skip(1).flatten();
        assert!(!alts.any(|n| is_witness_depth(*n, fields.dp, 1)), "{text}");
    }
    assert_eq!(plain, 15);
    assert_eq!(samples.cell(CELLS.len()), None);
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
        let samples = read(line, &format);
        let count = line.split('\t').count();
        assert!(samples.cell(count - 1).is_some(), "{line}");
        assert_eq!(samples.cell(count), None, "{line}");
    }
}

/// A depth of the site counts for cells without one, and only there.
#[test]
fn cells_have_the_depth_of_their_line() {
    let format = layout();
    let depth = |line| {
        let samples = TextColumns::read(line, &format, (1, 2), Some(9), 1).unwrap();
        samples.cell(0).unwrap().plain_ref().unwrap().depth
    };
    assert_eq!(depth("0/0:1"), Some(9));
    assert_eq!(depth("0/0:1:5"), Some(5));
}

/// Texts of the cells other than the usual one, by sample.
fn list(cells: &[&str], max_allele: usize) -> Option<Vec<(u32, Gt)>> {
    let found = list_genotypes(&cells.join("\t"), cells.len(), max_allele)?;
    Some(found.cells.iter().map(|c| (c.sample, c.gt)).collect())
}

#[test]
fn genotypes_are_listed_whatever_the_width_of_cells() {
    let gt = |text: &str| Gt::of_text(text.as_bytes());
    for count in [1_usize, 15, 16, 17, 33, 48] {
        for (at, text) in (0..count).zip(["0|1", "1/1", "./.", ".|1", "1", "12/0"].iter().cycle()) {
            for plain in ["0|0", "0/0"] {
                let mut cells = vec![plain; count];
                cells[at] = text;
                let want = vec![(u32::try_from(at).unwrap(), gt(text))];
                assert_eq!(list(&cells, 12), Some(want), "{count} {at} {text}");
                let with_quality: Vec<String> =
                    cells.iter().map(|c| format!("{c}:9:1,2")).collect();
                let with_quality: Vec<&str> = with_quality.iter().map(String::as_str).collect();
                assert_eq!(list(&with_quality, 12), list(&cells, 12));
            }
        }
    }
    for bad in ["0|2", "10|0", "0|:0", "0|", "a|b", "0-1", "0|0|1", " "] {
        let mut cells = vec!["0|0"; 20];
        cells[18] = bad;
        assert_eq!(list(&cells, 1), None, "{bad:?}");
    }
    assert_eq!(list_genotypes("0|0\t0|1", 3, 1), None);
    assert_eq!(list_genotypes("0|0\t0|1", 1, 1), None);
    // As long as three-byte cells would be.
    assert_eq!(list(&["0", "0", "0|1"], 1).unwrap().len(), 3);
    assert_eq!(list(&["0:1", "1", "0/1:3"], 1).unwrap().len(), 3);
}
