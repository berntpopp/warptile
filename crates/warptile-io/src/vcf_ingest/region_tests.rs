#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::fs::File;
use std::io::{Read as _, Write as _};

use noodles::bgzf;

use super::*;
use crate::vcf_ingest::source::NumberedLine;

#[test]
fn region_parsing_disjoint_clipping_format_len_and_header_validation() {
    let r1 = IngestRegion::parse("chr1:100-200").unwrap();
    let r2 = IngestRegion::parse("chr1:300-400").unwrap();
    assert_eq!((r1.start_0based, r1.end_0based_excl), (99, 200));
    assert!(r1.matches_contig("1"));
    assert!(!r1.matches_contig("chr2"));

    // Variant inside region passes unchanged.
    let var = "1\t150\t.\tA\tG\t.\tPASS\t.\tGT\t0/1";
    assert_eq!(filter_and_clip_line(var, std::slice::from_ref(&r1)), [var]);
    let outside = "1\t201\t.\tA\tG\t.\tPASS\t.\tGT\t0/1";
    assert_eq!(
        filter_and_clip_line(outside, std::slice::from_ref(&r1)),
        Vec::<Cow<'_, str>>::new()
    );

    // <NON_REF> ref block spanning 50..=500 across TWO disjoint regions emits TWO clipped
    // lines and never marks the gap 201..299 callable.
    let blk = "chr1\t50\t.\tA\t<NON_REF>\t.\t.\tEND=500\tGT:GQ\t0/0:40";
    let clipped = filter_and_clip_line(blk, &[r2.clone(), r1.clone()]);
    assert_eq!(
        clipped,
        [
            "chr1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=200\tGT:GQ\t0/0:40",
            "chr1\t300\t.\tA\t<NON_REF>\t.\t.\tEND=400\tGT:GQ\t0/0:40",
        ]
    );

    // Multi-sample FORMAT/LEN block (B-H1):
    // Sample 1 has LEN=451 (50..=500) -> clipped to 100..=200 => LEN=101.
    // Sample 2 has LEN=30 (50..=79, ended before clip start 100!) -> turned into no-call `./.:.:40`.
    // Sample 3 has LEN=70 (50..=119, ends inside clip) -> clipped to 100..=119 => LEN=20.
    let len_blk = "chr1\t50\t.\tA\t<*>\t.\t.\t.\tGT:LEN:GQ\t0/0:451:40\t0/0:30:40\t0/0:70:40";
    let len_clipped = filter_and_clip_line(len_blk, std::slice::from_ref(&r1));
    assert_eq!(
        len_clipped,
        ["chr1\t100\t.\tA\t<*>\t.\t.\t.\tGT:LEN:GQ\t0/0:101:40\t./.:.:40\t0/0:20:40"]
    );

    // Disjoint-region fragment ordering: block 101-400 + inner variant 250 under
    // `--region chr1:200-260 --region chr1:300-350` MUST emit in sorted order (200, 250, 300).
    let d1 = IngestRegion::parse("chr1:200-260").unwrap();
    let d2 = IngestRegion::parse("chr1:300-350").unwrap();
    let mut stream_clip = RegionClipper::default();
    let mut out: Vec<NumberedLine<'static>> = Vec::new();
    stream_clip.push_line(
        1,
        "chr1\t101\t.\tA\t<NON_REF>\t.\t.\tEND=400\tGT:GQ\t0/0:40",
        None,
        &[d1.clone(), d2.clone()],
        &mut out,
    );
    stream_clip.push_line(
        2,
        "chr1\t250\t.\tG\tA,<NON_REF>\t50\tPASS\t.\tGT:GQ\t0/1:50",
        None,
        &[d1, d2],
        &mut out,
    );
    stream_clip.finish(&mut out);
    let emitted_pos: Vec<u32> = out
        .iter()
        .map(|l| l.text.split('\t').nth(1).unwrap().parse().unwrap())
        .collect();
    assert_eq!(emitted_pos, vec![200, 250, 300]);

    // M1: First clipped fragment whose start moved forward (101->200) MUST defer past a 10-bp
    // deletion at 195 overlapping region 200-350 so output order is strictly (195, 200).
    let single_reg = IngestRegion::parse("chr1:200-350").unwrap();
    let mut del_clip = RegionClipper::default();
    let mut del_out: Vec<NumberedLine<'static>> = Vec::new();
    del_clip.push_line(
        1,
        "chr1\t101\t.\tA\t<NON_REF>\t.\t.\tEND=400\tGT:GQ\t0/0:40",
        None,
        std::slice::from_ref(&single_reg),
        &mut del_out,
    );
    del_clip.push_line(
        2,
        "chr1\t195\t.\tACGTACGTAC\tA,<NON_REF>\t50\tPASS\t.\tGT:GQ\t0/1:50",
        None,
        std::slice::from_ref(&single_reg),
        &mut del_out,
    );
    del_clip.finish(&mut del_out);
    let del_pos: Vec<u32> = del_out
        .iter()
        .map(|l| l.text.split('\t').nth(1).unwrap().parse().unwrap())
        .collect();
    assert_eq!(del_pos, vec![195, 200]);

    // Missing region contig fails header validation cleanly.
    assert!(validate_regions_against_header(&[r1], &["chr2".to_owned()]).is_err());
}

#[test]
fn indexed_bgzf_body_strictly_stops_at_chunk_end_offset() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("chunked.vcf.gz");
    let mut vpos_starts = Vec::new();
    {
        let file = File::create(&path).unwrap();
        let mut w = bgzf::io::Writer::new(file);
        for line in ["A_FIRST_RECORD\n", "B_SECOND_RECORD\n", "C_THIRD_RECORD\n"] {
            vpos_starts.push(w.virtual_position());
            w.write_all(line.as_bytes()).unwrap();
        }
        vpos_starts.push(w.virtual_position());
        w.finish().unwrap();
    }
    // Two non-adjacent chunks inside the SAME BGZF block: [0..1] and [2..3], skipping B!
    let mut body = IndexedBgzfBody::from_file_and_chunks(
        File::open(&path).unwrap(),
        vec![
            (vpos_starts[0], vpos_starts[1]),
            (vpos_starts[2], vpos_starts[3]),
        ],
    );
    let mut got = String::new();
    body.read_to_string(&mut got).unwrap();
    assert_eq!(got, "A_FIRST_RECORD\nC_THIRD_RECORD\n");
}

#[test]
fn indexed_bgzf_body_errors_on_truncation_at_block_boundary_before_end() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("trunc.vcf.gz");
    let block1_start;
    let block2_start;
    let end_vpos;
    {
        let file = File::create(&path).unwrap();
        let mut w = bgzf::io::Writer::new(file);
        block1_start = w.virtual_position();
        w.write_all(b"BLOCK_1_LINE\n").unwrap();
        w.flush().unwrap();
        block2_start = w.virtual_position();
        w.write_all(b"BLOCK_2_LINE\n").unwrap();
        end_vpos = w.virtual_position();
        w.finish().unwrap();
    }
    // Truncate right at block 2's compressed offset so block 1 is valid but block 2 is missing!
    let full = std::fs::read(&path).unwrap();
    let cut = usize::try_from(block2_start.compressed()).unwrap();
    assert!(cut > 0 && cut < full.len());
    std::fs::write(&path, &full[..cut]).unwrap();

    let mut body = IndexedBgzfBody::from_file_and_chunks(
        File::open(&path).unwrap(),
        vec![(block1_start, end_vpos)],
    );
    let mut got = String::new();
    let err = body.read_to_string(&mut got).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);
}
