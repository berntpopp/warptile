//! Unit tests for `LocusDirectState` mid-window `bound_fallback` ploidy reconciliation (M-3)
//! and per-record line-number preservation across interleaved fallback/direct duplicates (LOW-1).
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::BTreeMap;
use std::io::Cursor;

use warptile_capsule::HeaderTemplateStore;
use warptile_catalog::Fact;
use warptile_core::StorageProfile;

use crate::contig::ContigRegistry;
use crate::vcf_ingest::{
    StreamingBulkConfig, VcfIngestOptions, ingest_vcf_str, stream_vcf_reader_bulk_collapsing,
};

fn collect_facts(vcf: &str, max_open_records: usize) -> BTreeMap<(u32, u32), Vec<Fact>> {
    facts_of(StorageProfile::LocusBcf, vcf, max_open_records)
}

fn facts_of(
    storage_profile: StorageProfile,
    vcf: &str,
    max_open_records: usize,
) -> BTreeMap<(u32, u32), Vec<Fact>> {
    let mut headers = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::new();
    let opts = VcfIngestOptions {
        storage_profile,
        ..VcfIngestOptions::default()
    };
    let cfg = StreamingBulkConfig {
        max_open_records,
        storage_profile,
        ..StreamingBulkConfig::default()
    };
    let mut by_win: BTreeMap<(u32, u32), Vec<Fact>> = BTreeMap::new();
    let _out = stream_vcf_reader_bulk_collapsing(
        Cursor::new(vcf.as_bytes()),
        &opts,
        &mut headers,
        &mut contigs,
        None,
        cfg,
        |chunk| {
            for ((stripe, win), facts) in chunk.facts_by_stripe_window {
                by_win
                    .entry((stripe.0, win.window_idx))
                    .or_default()
                    .extend(facts);
            }
            Ok(())
        },
    )
    .unwrap();
    for v in by_win.values_mut() {
        v.sort();
        v.dedup();
    }
    by_win
}

#[test]
fn m3_mid_window_fallback_drain_reconciles_ploidy_and_interleaved_duplicates() {
    // Line 1 (fallback via half-call 0/.): emits Ploidy(copies=1) at pos 1000.
    // Line 2 (fallback via LAA/LAD + 0/1): triggers bound_fallback (max_open_records=1) mid-window
    //   and also starts a duplicate normalized allele A>G at pos 2000 (GQ=20, LowQual).
    // Line 3 (direct plain diploid 0/1 at pos 1000): must reconcile against early-drained
    //   Ploidy(1) at pos 1000 so AN=2 (zero leftover Ploidy(1) at pos 1000!).
    // Line 4 (direct plain diploid 0/1 at pos 2000, AT>GT, GQ=60, PASS): interleaved between
    //   fallback line 2 and fallback line 5 for the same normalized AlleleUid A>G!
    // Line 5 (fallback via LAA/LAD at pos 2000, ATC>GTC, 1/1, GQ=80, PASS): must merge strictly
    //   in ascending file order 2 -> 4 -> 5.
    let vcf = "\
##fileformat=VCFv4.3
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=LowQual,Description=\"LowQual\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=LAA,Number=.,Type=Integer,Description=\"Local alt alleles\">
##FORMAT=<ID=LAD,Number=.,Type=Integer,Description=\"Local allelic depths\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1
chr1\t1000\t.\tA\tC\t30\tPASS\t.\tGT:GQ:DP\t0/.:30:20\t0/0:40:25
chr1\t1000\t.\tA\tT\t50\tPASS\t.\tGT:GQ:DP:LAA:LAD\t0/0:40:20:1:20,0\t0/1:50:25:1:12,13
chr1\t1000\t.\tA\tG\t60\tPASS\t.\tGT:GQ:DP\t0/1:60:30\t0/0:50:30
chr1\t2000\t.\tA\tG\t20\tLowQual\t.\tGT:GQ:DP:LAA:LAD\t0/1:20:15:1:7,8\t0/0:50:30:.:30
chr1\t2000\t.\tAT\tGT\t60\tPASS\t.\tGT:GQ:DP\t0/1:60:30\t0/0:50:30
chr1\t2000\t.\tATC\tGTC\t80\tPASS\t.\tGT:GQ:DP:LAA:LAD\t1/1:80:35:1:0,35\t0/0:50:30:.:30
";

    let undrained = collect_facts(vcf, 1_000_000);
    let drained = collect_facts(vcf, 1);
    assert_eq!(
        drained, undrained,
        "mid-window bound_fallback drain (max_open_records=1) must match undrained facts identically"
    );
    // Explicitly verify zero leftover Ploidy(copies=1) at 0-based pos 999 (1-based 1000).
    let leftover_single = drained
        .values()
        .flatten()
        .any(|f| matches!(f, Fact::Ploidy(p) if p.copies == 1 && p.start_0based <= 999 && p.end_0based_excl > 999));
    assert!(
        !leftover_single,
        "diploid call after mid-window drain must clear earlier half-call Ploidy(1) at pos 999"
    );
}

/// `locus-gt` keeps neither quality nor depth, so a file with them has the facts of one without,
/// also where usual lines and those that need the full parser (`LAA`) follow each other.
#[test]
fn quality_does_not_decide_about_genotypes_alone() {
    let vcf = |calls: [&str; 5]| {
        let mut text = String::from(
            "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=248956422>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
             ##FORMAT=<ID=LAA,Number=.,Type=Integer,Description=\"Local alt alleles\">\n\
             ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
             ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\n",
        );
        for (pos, call) in (1_u32..).zip(calls) {
            let keys = if pos % 2 == 0 { "GT:LAA" } else { "GT" };
            let rated = call.matches(':').count() > keys.matches(':').count();
            let more = if rated { ":GQ:DP" } else { "" };
            let site = format!("chr1\t{pos}00\t.\tA\tC\t.\tPASS\t.");
            text.extend([site.as_str(), "\t", keys, more, "\t", call, "\n"]);
        }
        facts_of(StorageProfile::LocusGt, &text, 1_000)
    };
    let plain = vcf(["0/0", "0/0:1", "0/1", "0/1:1", "0/0"]);
    let rated = vcf([
        "0/0:30:20",
        "0/0:1:0:3",
        "0/1:25:9",
        "0/1:1:12:40",
        "0/0:60:1",
    ]);
    assert_eq!(rated, plain);
}

/// Regression test: `locus-gt` fallback (`LAA`/`LAD`) must drop `dp`, `alt_depth`, and
/// `SubthresholdWitness` identically to the fast path, including `0/0` + `LAA` and multiallelic
/// `0/2` calls with sub-threshold reads on uncalled alleles.
#[test]
fn locus_gt_fallback_matches_fast_path_for_dp_alt_depth_and_witnesses() {
    let header = "\
##fileformat=VCFv4.3
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">
##FORMAT=<ID=LAA,Number=.,Type=Integer,Description=\"Local alt alleles\">
##FORMAT=<ID=LAD,Number=.,Type=Integer,Description=\"Local allelic depths\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0
";
    let plain = format!(
        "{header}\
chr1\t100\t.\tA\tC,G\t.\tPASS\t.\tGT\t0/0
chr1\t200\t.\tA\tC,G\t.\tPASS\t.\tGT\t0/2
chr1\t300\t.\tA\tC\t.\tPASS\t.\tGT\t0/1
chr1\t300\t.\tA\tG\t.\tPASS\t.\tGT\t0/0
"
    );
    let fast_with_reads = format!(
        "{header}\
chr1\t100\t.\tA\tC,G\t.\tPASS\t.\tGT:GQ:DP:AD\t0/0:20:3:1,2,0
chr1\t200\t.\tA\tC,G\t.\tPASS\t.\tGT:GQ:DP:AD\t0/2:40:30:10,5,15
chr1\t300\t.\tA\tC\t.\tPASS\t.\tGT:GQ:DP:AD\t0/1:35:25:12,13
chr1\t300\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP:AD\t0/0:15:3:1,2
"
    );
    let fallback_laa = format!(
        "{header}\
chr1\t100\t.\tA\tC,G\t.\tPASS\t.\tGT:GQ:DP:LAA:LAD\t0/0:20:3:1:1,2
chr1\t200\t.\tA\tC,G\t.\tPASS\t.\tGT:GQ:DP:LAA:LAD\t0/2:40:30:1,2:10,5,15
chr1\t300\t.\tA\tC\t.\tPASS\t.\tGT:GQ:DP:LAA:LAD\t0/1:35:25:1:12,13
chr1\t300\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP:LAA:LAD\t0/0:15:3:1:1,2
"
    );

    let plain_facts = facts_of(StorageProfile::LocusGt, &plain, 1_000);
    let fast_facts = facts_of(StorageProfile::LocusGt, &fast_with_reads, 1_000);
    let fallback_facts = facts_of(StorageProfile::LocusGt, &fallback_laa, 1_000);
    assert_eq!(fast_facts, plain_facts, "fast path must ignore GQ/DP/AD");
    assert_eq!(
        fallback_facts, fast_facts,
        "LAA/LAD fallback must produce identical facts to fast path under locus-gt"
    );
    assert!(
        fallback_facts
            .values()
            .flatten()
            .all(|f| !matches!(f, Fact::Witness(_))),
        "locus-gt must never emit SubthresholdWitness facts"
    );

    // Also verify non-collapsing record emission strips dp, alt_depth, gq, and witnesses under locus-gt.
    let mut headers = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::new();
    let opts = VcfIngestOptions {
        storage_profile: StorageProfile::LocusGt,
        ..VcfIngestOptions::default()
    };
    let ingested = ingest_vcf_str(&fallback_laa, &opts, &mut headers, &mut contigs, None).unwrap();
    let cap = &ingested[0].data;
    assert!(
        cap.witnesses.is_empty(),
        "locus-gt must not emit capsule witnesses, got {:?}",
        cap.witnesses
    );
    for rec in &cap.records {
        assert_eq!(rec.gq, 0);
        assert_eq!(rec.gq_opt(), None);
        assert_eq!(rec.dp, 0);
        assert_eq!(rec.dp_opt(), None);
        assert_eq!(rec.alt_depth, None);
    }
}
