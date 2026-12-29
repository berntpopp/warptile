#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::io::Cursor;

use warptile_capsule::{CapsuleMode, HeaderTemplateStore, WarpCapsuleData, WarpCapsuleReader};
use warptile_core::{CallabilityBand, CallsetId, GlobalSubjectId, ModalitySlot, StorageProfile};

use super::super::site::{IngestStreamState, stage_line};
use super::super::{
    StreamingBulkConfig, VcfIngestOptions, ingest_vcf_str, ingest_vcf_str_collapsing,
    stream_vcf_reader_bulk_collapsing,
};
use super::{BlockMerge, CallabilityRun, RefEvidence};
use crate::contig::ContigRegistry;

const GVCF_HEADER: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
##ALT=<ID=NON_REF,Description=\"Non-ref\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
";

#[test]
fn coalesces_adjacent_same_band_gvcf_blocks_and_preserves_min_gq() {
    let gvcf = format!(
        "{GVCF_HEADER}\
chr1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=120\tGT:DP:GQ\t0/0:32:39
chr1\t121\t.\tC\t<NON_REF>\t.\t.\tEND=140\tGT:DP:GQ\t0/0:28:36
chr1\t141\t.\tG\t<NON_REF>\t.\t.\tEND=160\tGT:DP:GQ\t0/0:35:33
"
    );
    let opts = VcfIngestOptions::default();
    let (mut hs, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let collapsed = ingest_vcf_str_collapsing(&gvcf, &opts, &mut hs, &mut contigs, None).unwrap();
    let blocks = &collapsed[0].data.ref_blocks;
    assert_eq!(blocks.len(), 1);
    assert_eq!(blocks[0].start_0based, 99);
    assert_eq!(blocks[0].end_0based_excl, 160);
    assert_eq!(blocks[0].band, CallabilityBand::Band3HighPass);
    assert_eq!(blocks[0].min_dp, 28);
    assert_eq!(blocks[0].min_gq, 33);

    // Strict lossless ClinicalDual (!collapse_hom_ref) preserves separate MIN_DP/GQ blocks.
    let (mut hs2, mut contigs2) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let lossless = ingest_vcf_str(&gvcf, &opts, &mut hs2, &mut contigs2, None).unwrap();
    let lossless_blocks = &lossless[0].data.ref_blocks;
    assert_eq!(lossless_blocks.len(), 3);
    assert_eq!(lossless_blocks[0].min_gq, 39);
    assert_eq!(lossless_blocks[1].min_gq, 36);
    assert_eq!(lossless_blocks[2].min_gq, 33);

    // QuantizedBiobank coalesces even without collapse_hom_ref.
    let q_opts = VcfIngestOptions {
        mode: CapsuleMode::QuantizedBiobank,
        ..opts
    };
    let (mut hs3, mut contigs3) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let quant = ingest_vcf_str(&gvcf, &q_opts, &mut hs3, &mut contigs3, None).unwrap();
    assert_eq!(quant[0].data.ref_blocks.len(), 1);
    assert_eq!(quant[0].data.ref_blocks[0].min_gq, 33);
}

#[test]
fn different_bands_gaps_and_intervening_calls_do_not_merge() {
    let gvcf = format!(
        "{GVCF_HEADER}\
chr1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=120\tGT:DP:GQ\t0/0:30:40
chr1\t121\t.\tC\t<NON_REF>\t.\t.\tEND=140\tGT:DP:GQ\t0/0:30:10
chr1\t145\t.\tG\t<NON_REF>\t.\t.\tEND=160\tGT:DP:GQ\t0/0:30:10
chr1\t161\t.\tT\tA,<NON_REF>\t99\tPASS\t.\tGT:DP:GQ\t0/1:30:50
chr1\t162\t.\tA\t<NON_REF>\t.\t.\tEND=180\tGT:DP:GQ\t0/0:30:40
"
    );
    let opts = VcfIngestOptions::default();
    let (mut hs, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let collapsed = ingest_vcf_str_collapsing(&gvcf, &opts, &mut hs, &mut contigs, None).unwrap();
    let blocks = &collapsed[0].data.ref_blocks;
    assert_eq!(blocks.len(), 4);
    let got: Vec<_> = blocks
        .iter()
        .map(|b| (b.start_0based, b.end_0based_excl, b.band))
        .collect();
    assert_eq!(
        got,
        [
            (99, 120, CallabilityBand::Band3HighPass),
            (120, 140, CallabilityBand::Band1Low),
            (144, 160, CallabilityBand::Band1Low),
            (161, 180, CallabilityBand::Band3HighPass),
        ]
    );

    // Explicit `run.stop()` prevents merging even touching same-band blocks.
    let mut st = IngestStreamState::default();
    let mut ctg = ContigRegistry::new();
    let s1 = stage_line(
        "chr1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=120\tGT\t0/0",
        &mut st,
        &mut ctg,
    )
    .unwrap()
    .site;
    let s2 = stage_line(
        "chr1\t121\t.\tC\t<NON_REF>\t.\t.\tEND=140\tGT\t0/0",
        &mut st,
        &mut ctg,
    )
    .unwrap()
    .site;
    let ev = RefEvidence::new(Some(40), Some(30), None, &opts);
    let merge = BlockMerge {
        coalesce_blocks: true,
        ignore_missing: false,
    };
    let mut cap = WarpCapsuleData::new(
        CallsetId(1),
        GlobalSubjectId(1),
        ModalitySlot::HiFiWgs,
        CapsuleMode::LosslessClinical,
    );
    let mut run = CallabilityRun::default();
    run.push_block(&s1, 120, ev, merge, &mut cap);
    run.stop();
    run.push_block(&s2, 140, ev, merge, &mut cap);
    assert_eq!(cap.ref_blocks.len(), 2);
}

#[test]
fn coalesces_touching_uncallable_and_site_listed_gvcf_blocks() {
    let gvcf = format!(
        "{GVCF_HEADER}\
chr1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=120\tGT:DP:GQ\t./.:0:0
chr1\t121\t.\tC\t<NON_REF>\t.\t.\tEND=150\tGT:DP:GQ\t./.:0:0
chr1\t151\t.\tG\t<NON_REF>\t.\t.\tEND=170\tGT:DP:GQ\t0/0:30:40
chr1\t171\t.\tT\t<NON_REF>\t.\t.\tEND=200\tGT:DP:GQ\t0/0:25:35
"
    );
    let opts = VcfIngestOptions::default();
    let (mut hs, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let cfg = StreamingBulkConfig {
        site_list: Some(7),
        ..StreamingBulkConfig::default()
    };
    let streamed = stream_vcf_reader_bulk_collapsing(
        Cursor::new(gvcf.as_bytes()),
        &opts,
        &mut hs,
        &mut contigs,
        None,
        cfg,
        |_| Ok(()),
    )
    .unwrap();
    let data = WarpCapsuleReader::open(&streamed.capsules[0].capsule_bytes, None)
        .unwrap()
        .read_all()
        .unwrap();
    assert_eq!(data.ref_blocks.len(), 2);
    assert_eq!(
        (
            data.ref_blocks[0].start_0based,
            data.ref_blocks[0].end_0based_excl,
            data.ref_blocks[0].band,
        ),
        (99, 150, CallabilityBand::Band0Uncallable)
    );
    assert_eq!(
        (
            data.ref_blocks[1].start_0based,
            data.ref_blocks[1].end_0based_excl,
            data.ref_blocks[1].band,
        ),
        (150, 200, CallabilityBand::Band3HighPass)
    );

    // LocusGt ignores missing quality differences when coalescing.
    let mixed = format!(
        "{GVCF_HEADER}\
chr1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=120\tGT:DP:GQ\t0/0:30:40
chr1\t121\t.\tC\t<NON_REF>\t.\t.\tEND=150\tGT:DP:GQ\t0/0:.:.
"
    );
    let gt_opts = VcfIngestOptions {
        storage_profile: StorageProfile::LocusGt,
        ..opts
    };
    let (mut hs2, mut contigs2) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let gt_out = ingest_vcf_str(&mixed, &gt_opts, &mut hs2, &mut contigs2, None).unwrap();
    assert_eq!(gt_out[0].data.ref_blocks.len(), 1);
    assert_eq!(
        (
            gt_out[0].data.ref_blocks[0].start_0based,
            gt_out[0].data.ref_blocks[0].end_0based_excl
        ),
        (99, 150)
    );
}
