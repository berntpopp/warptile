//! Exported sample columns hold the values of the source line or nothing, on every ingest path.
//! Expected values are the columns of the source text.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::io::Cursor;

use warptile_capsule::{CapsuleMode, HeaderTemplateStore, WarpCapsuleData, WarpCapsuleReader};
use warptile_io::{
    CallsetExport, CohortVcfFormat, ContigRegistry, SiteList, StreamingBulkConfig,
    VcfExportOptions, VcfIngestOptions, ingest_vcf_str, ingest_vcf_str_collapsing,
    stream_vcf_reader_bulk_collapsing,
};

const HEADER: &str = "##fileformat=VCFv4.3\n##contig=<ID=chr1>\n\
    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
    ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
    ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
    ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"p\">\n\
    ##FORMAT=<ID=MQ,Number=1,Type=Integer,Description=\"m\">\n\
    ##FORMAT=<ID=VQ,Number=1,Type=Integer,Description=\"v\">\n\
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Path {
    Default,
    Collapsed,
    Bulk,
}

/// Exported data lines of the single sample of `lines` (`POS REF ALT FORMAT SAMPLE`).
fn export(lines: &[&str], path: Path, mode: CapsuleMode) -> Vec<[String; 5]> {
    let mut text = HEADER.to_owned();
    for line in lines {
        let f: Vec<&str> = line.split(' ').collect();
        let line = ["chr1", f[0], ".", f[1], f[2], ".", "PASS", ".", f[3], f[4]];
        text.push_str(&line.join("\t"));
        text.push('\n');
    }
    let (mut headers, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::grch38_default());
    let options = VcfIngestOptions {
        mode,
        ..VcfIngestOptions::default()
    };
    let read = |bytes: &[u8]| -> WarpCapsuleData {
        let reader = WarpCapsuleReader::open(bytes, None).unwrap();
        reader.read_all().unwrap()
    };
    let (data, list) = if path == Path::Bulk {
        let config = StreamingBulkConfig {
            site_list: Some(7),
            ..StreamingBulkConfig::default()
        };
        let out = stream_vcf_reader_bulk_collapsing(
            Cursor::new(text),
            &options,
            &mut headers,
            &mut contigs,
            None,
            config,
            |_| Ok(()),
        )
        .unwrap();
        (read(&out.capsules[0].capsule_bytes), out.site_list)
    } else {
        let ingest = if path == Path::Default {
            ingest_vcf_str
        } else {
            ingest_vcf_str_collapsing
        };
        let out = ingest(&text, &options, &mut headers, &mut contigs, None).unwrap();
        (read(&out[0].capsule_bytes), None)
    };
    let list = list.as_deref().map(|l| SiteList::open(l).unwrap());
    let mut out = Vec::new();
    CallsetExport {
        data: &data,
        template: headers.get(&data.header_template_sha256).unwrap(),
        contigs: &contigs,
        options: VcfExportOptions::default(),
        sites: list.as_ref(),
    }
    .write(&mut out, CohortVcfFormat::Vcf)
    .unwrap();
    let text = String::from_utf8(out).unwrap();
    let rows = text.lines().filter(|l| !l.starts_with('#'));
    rows.map(|l| {
        let f: Vec<&str> = l.split('\t').collect();
        [1, 3, 4, 8, 9].map(|i| f[i].to_owned())
    })
    .collect()
}

/// `gt` with the alleles of a line spelled out.
fn spelled(gt: &str, ref_bases: &str, alt: &str) -> String {
    let alleles: Vec<&str> = std::iter::once(ref_bases).chain(alt.split(',')).collect();
    let pieces = gt.split_inclusive(['/', '|']);
    let spell = |piece: &str| {
        let number = piece.trim_end_matches(['/', '|']);
        let allele = number.parse().map_or(number, |n: usize| alleles[n]);
        format!("{allele}{}", &piece[number.len()..])
    };
    pieces.map(spell).collect()
}

/// Every path and mode must give back the lines of `lines` with these genotypes, and no value that
/// the source does not have.
///
/// Without a site list, collapsed and quantized capsules only know the alleles that the sample
/// carries, so they leave out the others, and the values that count them.
fn check(lines: &[&str]) {
    for path in [Path::Default, Path::Collapsed, Path::Bulk] {
        for mode in [CapsuleMode::LosslessClinical, CapsuleMode::QuantizedBiobank] {
            let lossless = mode == CapsuleMode::LosslessClinical;
            let complete = path == Path::Bulk || (path == Path::Default && lossless);
            let mut got = export(lines, path, mode);
            // Calls that are not listed as lines are reference blocks.
            got.retain(|row| row[2] != "<*>");
            let lines: Vec<&&str> = lines
                .iter()
                .filter(|l| complete || !l.ends_with(" 0/0"))
                .collect();
            assert_eq!(got.len(), lines.len(), "{path:?} {mode:?} {got:?}");
            for (row, line) in got.iter().zip(lines) {
                let want: Vec<&str> = line.split(' ').collect();
                let at = format!("{path:?} {mode:?} {line} -> {row:?}");
                assert_eq!(row[..2], want[..2], "{at}");
                let (alts, all): (Vec<&str>, Vec<&str>) =
                    (row[2].split(',').collect(), want[2].split(',').collect());
                assert!(alts == all || !complete, "{at}");
                let source: Vec<_> = want[3].split(':').zip(want[4].split(':')).collect();
                let keys: Vec<&str> = row[3].split(':').collect();
                let values: Vec<&str> = row[4].split(':').collect();
                assert_eq!(keys.len(), values.len(), "{at}");
                assert_eq!(
                    spelled(values[0], &row[1], &row[2]),
                    spelled(source[0].1, want[1], want[2]),
                    "{at}"
                );
                for (key, value) in keys.iter().zip(&values).skip(1) {
                    let stored = source.iter().find(|(k, _)| k == key);
                    let stored = stored.map_or(".", |(_, v)| v);
                    if *key != "AD" {
                        // A quantized depth is at most 255.
                        let capped = stored.parse().is_ok_and(|n: u32| n > 255) && *value == "255";
                        assert!(
                            *value == "." || *value == stored || !lossless && capped || alts != all,
                            "{key} {at}"
                        );
                        continue;
                    }
                    if *value == "." {
                        continue;
                    }
                    // The reference, then the alleles of the exported line.
                    let depths: Vec<&str> = stored.split(',').collect();
                    let places = alts
                        .iter()
                        .map(|a| all.iter().position(|b| a == b).unwrap() + 1);
                    let places: Vec<usize> = std::iter::once(0).chain(places).collect();
                    assert_eq!(value.split(',').count(), places.len(), "{at}");
                    for (got, place) in value.split(',').zip(places) {
                        assert!(got == "." || got == depths[place], "{at}");
                    }
                }
                if complete && lossless {
                    for (key, stored) in source.iter().skip(1) {
                        let place = keys.iter().position(|k| k == key);
                        assert_eq!(place.map(|i| values[i]), Some(*stored), "{key} {at}");
                    }
                }
            }
        }
    }
}

#[test]
fn partly_missing_lists_do_not_shift_or_invent_values() {
    check(&[
        "100 A C GT:DP:AD:MQ:VQ 0/1:20:.,3:60:33",
        "101 A C,G GT:AD:DP:PL 0/2:10,.,3:13:50,.,.,0,.,90",
        "102 A C GT:AD:MQ 1/1:.,3:60",
        "103 A C,G GT:DP:AD 0/2:13:.,.,3",
        "104 A C GT:DP:AD:PL 0/1:20:.,3:9,0,9",
        "105 A C GT:AD:PL 0/1:7,3:9,.,9",
        "106 A C,G GT:AD:DP:PL 1/2:0,5,6:11:9,8,7,6,5,4",
        // Reads that `DP` does not count, and a depth above what a quantized capsule stores.
        "107 A C GT:AD:DP 0/1:9,12:10",
        "108 A C GT:AD:DP 0/1:400,300:700",
        "109 A C GT:AD:DP 0/1:.,.:12",
        "110 A C GT:DP 1/1:15",
    ]);
}

#[test]
fn quantized_records_keep_their_line() {
    check(&[
        // The two alleles have different positions once trimmed.
        "14 GC G,GA GT 1/2",
        "20 ACGT ACTT,A,* GT 1|2",
        "20 A G GT 0/0",
        "30 A C,G,T GT 3|2",
        "31 A C,G GT 2|0",
        "40 AT A GT 0/1",
        "40 A T GT 1/0",
    ]);
}
