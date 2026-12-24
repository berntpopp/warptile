#![allow(clippy::unwrap_used)]

use std::fmt::Write as _;

use super::*;

fn vcf(sites: u32) -> String {
    let mut text = String::from(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1>\n##contig=<ID=chr2>\n\
         ##INFO=<ID=NOTE,Number=1,Type=String,Description=\"n\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n",
    );
    for contig in ["chr1", "chr2"] {
        for i in 0..sites {
            let gt = if i % 3 == 0 {
                "0/1:30:20\t0/0:.:9"
            } else {
                "0/0:40:0\t./.:.:."
            };
            let pos = 100 + i;
            writeln!(
                text,
                "{contig}\t{pos}\t.\tA\tG,T\t.\t.\tNOTE=0{i}\tGT:GQ:DP\t{gt}"
            )
            .unwrap();
        }
    }
    text
}

/// Sealing after every batch must give the same callsets as keeping everything in memory.
#[test]
fn spooled_and_unspooled_callsets_are_equal() {
    let text = vcf(300);
    let run = |limit: usize, collapse: bool| {
        let source = VariantSource::from_vcf(text.as_bytes()).unwrap();
        let options = VcfIngestOptions::default();
        let mut headers = HeaderTemplateStore::new();
        let mut contigs = ContigRegistry::grch38_default();
        SpooledCallsets::parse_with_limit(
            source,
            &options,
            collapse,
            &mut headers,
            &mut contigs,
            limit,
        )
        .unwrap()
        .collect(None)
        .unwrap()
    };
    for collapse in [false, true] {
        let whole = run(usize::MAX, collapse);
        let spooled = run(1, collapse);
        assert_eq!(whole.len(), 2);
        for (a, b) in whole.iter().zip(&spooled) {
            assert_eq!(a.data.records, b.data.records, "collapse={collapse}");
            assert_eq!(a.data.ref_blocks, b.data.ref_blocks, "collapse={collapse}");
            assert_eq!(a.data, b.data, "collapse={collapse}");
            assert_eq!(a.capsule_bytes, b.capsule_bytes);
        }
    }
}

/// `INFO` parsed once for all samples must equal `INFO` parsed for each sample.
#[test]
fn kept_and_repeated_info_parsing_are_equal() {
    let run = |keep: bool| {
        let mut callsets = SpooledCallsets::parse(
            VariantSource::from_vcf(vcf(5).leak().as_bytes()).unwrap(),
            &VcfIngestOptions::default(),
            false,
            &mut HeaderTemplateStore::new(),
            &mut ContigRegistry::grch38_default(),
        )
        .unwrap();
        assert_eq!(callsets.parsed_info.len(), 10);
        if !keep {
            callsets.parsed_info.clear();
        }
        let callsets = callsets.collect(None).unwrap();
        callsets
            .into_iter()
            .map(|c| (c.data, c.capsule_bytes))
            .collect::<Vec<_>>()
    };
    let kept = run(true);
    assert!(kept.iter().all(|(data, _)| {
        let note = ("INFO:NOTE".to_owned(), ExtTagValue::Str("03".to_owned()));
        data.records.iter().any(|r| r.ext_tags.contains(&note))
    }));
    assert_eq!(kept, run(false));
}

/// Encoding a capsule in several chunks, and leaving `INFO` out of the rows, loses nothing.
#[test]
fn capsules_keep_info_that_the_rows_leave_out() {
    let text = vcf(300);
    let run = |chunk_info: usize, info_in_rows: bool| {
        let source = VariantSource::from_vcf(text.as_bytes()).unwrap();
        let options = VcfIngestOptions::default();
        let mut headers = HeaderTemplateStore::new();
        let mut contigs = ContigRegistry::grch38_default();
        let mut spool =
            SpooledCallsets::parse(source, &options, false, &mut headers, &mut contigs).unwrap();
        spool.chunk_info = chunk_info;
        if !info_in_rows {
            spool = spool.without_info_in_rows();
        }
        spool.collect(None).unwrap()
    };
    let whole = run(CHUNK_INFO, true);
    for (chunk_info, info_in_rows) in [(1, true), (1000, false), (CHUNK_INFO, false)] {
        for (a, b) in whole.iter().zip(&run(chunk_info, info_in_rows)) {
            let stored = WarpCapsuleReader::open(&b.capsule_bytes, None).unwrap();
            assert_eq!(stored.read_all().unwrap(), a.data);
            assert_eq!(stored.directory().len() > 2, chunk_info < CHUNK_INFO);
            let mut expected = a.data.clone();
            if !info_in_rows {
                for rec in &mut expected.records {
                    rec.ext_tags.retain(|(k, _)| !k.starts_with("INFO:"));
                }
            }
            assert_eq!(b.data, expected);
        }
    }
}
