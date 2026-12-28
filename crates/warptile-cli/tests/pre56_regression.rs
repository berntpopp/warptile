//! Regression tests for replace/delete/shred/compact against pre-#56 uncoalesced stores.
//!
//! Before PR #56, GATK4-style gVCF capsules persisted adjacent same-GQ-band `<NON_REF>`
//! [`ReferenceBlockInterval`]s individually without coalescing. When such a pre-#56 callset is
//! replaced by a post-#56 coalesced gVCF (via `CapsuleDiffer` + `plan_replacement`) or deleted /
//! shredded / compacted, Axis 3 complement-polarity callability bitplanes and Axis 2 allele counts
//! must transition with zero stale bits and exact parity against a freshly built store.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::format_push_string
)]

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use common::{HEADER, Store};
use warptile_capsule::{
    CapsuleDiffer, CapsuleMode, HeaderTemplateStore, WarpCapsuleData, WarpCapsuleWriter,
};
use warptile_catalog::{CallsetSubmission, EngineConfig, LocusQuery, QueryPolicy, WarptileEngine};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocusAnchor, MissingQuality,
    ModalitySlot, PartitionKind, PhaseInfo, RefBlockAttrs, ReferenceBlockInterval,
    SpanningDeletionInterval, VariantClass,
};
use warptile_io::{ContigRegistry, VcfIngestOptions, ingest_vcf_str, into_callset_submission};

const GVCF_HEADER: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##ALT=<ID=NON_REF,Description=\"Non-ref\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"MIN_DP\">
";

fn unpack_fixture(fixture: &str) -> Store {
    let store = Store::init(&["--plaintext"]);
    let root = store.path("store");
    fs::remove_dir_all(&root).unwrap();
    let files: BTreeMap<String, String> = serde_json::from_str(fixture).unwrap();
    for (name, hex) in files {
        let path = Path::new(&root).join(name);
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        let bytes: Vec<u8> = (0..hex.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
            .collect();
        fs::write(path, bytes).unwrap();
    }
    store
}

fn make_variant(
    coord: CoordSystemDigest,
    contig: ContigId,
    pos_0based: u32,
    ref_b: &[u8],
    alt_b: &[u8],
    gt: GenotypeCall,
    gq: u8,
) -> CapsuleVariantRecord {
    let uid = AlleleUid::compute_linear(coord, contig, pos_0based, ref_b, alt_b);
    CapsuleVariantRecord {
        allele_uid: uid,
        anchor: LocusAnchor::Linear {
            contig,
            pos_0based,
            ref_len: u32::try_from(ref_b.len()).unwrap(),
        },
        payload: AllelePayload::LinearAlt {
            ref_bases: ref_b.to_vec(),
            alt_bases: alt_b.to_vec(),
        },
        flags: AlleleFlags::empty(),
        partition: PartitionKind::GermlineDiploid,
        gt,
        ploidy_override: None,
        gq,
        dp: 30,
        missing: MissingQuality::default(),
        qual: Some(50.0),
        filter: Vec::new(),
        record_id: None,
        source_alt_index: 1,
        alt_depth: None,
        local_alleles: None,
        somatic_vaf: None,
        heteroplasmy: None,
        m5mc: None,
        m5hmc: None,
        phase: PhaseInfo::default(),
        ext_tags: Vec::new(),
    }
}

/// Constructs a genuine pre-#56 uncoalesced `WarpCapsuleData` with 85+ adjacent same-band
/// `ReferenceBlockInterval`s spanning windows 0 and 1 (including the `65_536` window boundary),
/// plus SNVs and a 4-bp spanning deletion.
fn build_pre56_uncoalesced_capsule(
    coord: CoordSystemDigest,
    callset_id: CallsetId,
    subject: GlobalSubjectId,
    contig: ContigId,
) -> (WarpCapsuleData, Vec<u8>) {
    let mut cap = WarpCapsuleData::new(
        callset_id,
        subject,
        ModalitySlot::SrsWgs,
        CapsuleMode::LosslessClinical,
    );

    let push_block = |cap: &mut WarpCapsuleData, start: u32, end: u32, min_gq: u8, min_dp: u32| {
        cap.ref_blocks.push(ReferenceBlockInterval {
            contig,
            start_0based: start,
            end_0based_excl: end,
            band: CallabilityBand::from_call(Some(min_gq), Some(min_dp), 0),
            min_dp,
            min_gq,
            attrs: RefBlockAttrs::default(),
        });
    };

    // 0..999: 10 adjacent Band-3 blocks (GQ 39, 36, 33) — uncoalesced pre-#56 layout.
    let mut p = 0_u32;
    let mut i = 0_usize;
    while p < 999 {
        let end = (p + 100).min(999);
        push_block(&mut cap, p, end, [39_u8, 36, 33][i % 3], 28);
        p = end;
        i += 1;
    }

    // Variant at chr1:1000 (0-based 999): A>G 0/1 GQ=50.
    cap.records.push(make_variant(
        coord,
        contig,
        999,
        b"A",
        b"G",
        GenotypeCall::diploid(Some(0), Some(1), false),
        50,
    ));

    // 1000..1999: 10 adjacent Band-2 blocks (GQ 29, 25, 21) — uncoalesced pre-#56 layout.
    p = 1_000;
    while p < 1_999 {
        let end = (p + 100).min(1_999);
        push_block(&mut cap, p, end, [29_u8, 25, 21][i % 3], 22);
        p = end;
        i += 1;
    }

    // Spanning deletion at chr1:2000 (0-based 1999): ACGTT>A 0/1 GQ=60 -> deleted [2000, 2004).
    let del = make_variant(
        coord,
        contig,
        1_999,
        b"ACGTT",
        b"A",
        GenotypeCall::diploid(Some(0), Some(1), false),
        60,
    );
    cap.spanning_deletions.push(SpanningDeletionInterval {
        contig,
        start_0based: 2_000,
        end_0based_excl: 2_004,
        is_hom: false,
        origin_allele: del.allele_uid,
        called_ploidy: None,
    });
    cap.records.push(del);

    // 2004..65_599: ~64 adjacent Band-3 blocks crossing the 65_536 window boundary.
    p = 2_004;
    while p < 65_599 {
        let end = (p + 1_000).min(65_599);
        push_block(&mut cap, p, end, [38_u8, 34, 31][i % 3], 30);
        p = end;
        i += 1;
    }

    // Variant at chr1:65600 (0-based 65599) in window 1: C>T 1/1 GQ=70.
    cap.records.push(make_variant(
        coord,
        contig,
        65_599,
        b"C",
        b"T",
        GenotypeCall::diploid(Some(1), Some(1), false),
        70,
    ));

    // 65_600..66_600: 10 adjacent Band-1 blocks (GQ 18, 14, 11) in window 1.
    p = 65_600;
    while p < 66_600 {
        let end = (p + 100).min(66_600);
        push_block(&mut cap, p, end, [18_u8, 14, 11][i % 3], 15);
        p = end;
        i += 1;
    }

    assert!(
        cap.ref_blocks.len() > 80,
        "pre-#56 capsule must have >80 uncoalesced ref blocks, got {}",
        cap.ref_blocks.len()
    );
    let bytes = WarpCapsuleWriter::write(&cap, None).unwrap();
    (cap, bytes)
}

fn capsule_to_submission(cap: &WarpCapsuleData, bytes: Vec<u8>) -> CallsetSubmission {
    let mut sub = CallsetSubmission::new(cap.callset_id, cap.subject, cap.modality, cap.partition);
    sub.header_template_sha256 = Some(cap.header_template_sha256);
    sub.capsule_bytes = bytes;
    sub.records.clone_from(&cap.records);
    sub.ref_blocks.clone_from(&cap.ref_blocks);
    sub.spanning_deletions.clone_from(&cap.spanning_deletions);
    sub.witnesses.clone_from(&cap.witnesses);
    sub
}

/// Builds a post-#56 gVCF text for `sample` with adjacent same-band `<NON_REF>` lines that
/// `warptile-io` coalesces on ingest. When `modified` is `true`, drops the spanning deletion,
/// downgrades `[300, 500)` from Band 3 to Band 1, and adds a new variant at `chr1:4000`.
fn build_post56_gvcf(sample: &str, modified: bool) -> String {
    let mut text =
        format!("{GVCF_HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n");
    let mut pos = 1_u32;
    let mut i = 0_usize;
    while pos <= 999 {
        let end = (pos + 99).min(999);
        let gq = if modified && pos >= 301 && end <= 500 {
            15_u8
        } else {
            [39_u8, 36, 33][i % 3]
        };
        writeln!(
            text,
            "chr1\t{pos}\t.\tA\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP\t0/0:28:{gq}:28"
        )
        .unwrap();
        pos = end + 1;
        i += 1;
    }
    writeln!(
        text,
        "chr1\t1000\t.\tA\tG,<NON_REF>\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"
    )
    .unwrap();
    pos = 1_001;
    while pos <= 1_999 {
        let end = (pos + 99).min(1_999);
        let gq = [29_u8, 25, 21][i % 3];
        writeln!(
            text,
            "chr1\t{pos}\t.\tA\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP\t0/0:22:{gq}:22"
        )
        .unwrap();
        pos = end + 1;
        i += 1;
    }
    if modified {
        writeln!(
            text,
            "chr1\t2000\t.\tA\t<NON_REF>\t.\t.\tEND=3999\tGT:DP:GQ:MIN_DP\t0/0:30:35:30"
        )
        .unwrap();
        writeln!(
            text,
            "chr1\t4000\t.\tG\tC,<NON_REF>\t55\tPASS\t.\tGT:DP:GQ\t0/1:30:55"
        )
        .unwrap();
        pos = 4_001;
    } else {
        writeln!(
            text,
            "chr1\t2000\t.\tACGTT\tA,<NON_REF>\t60\tPASS\t.\tGT:DP:GQ\t0/1:30:60"
        )
        .unwrap();
        pos = 2_005;
    }
    while pos <= 65_599 {
        let end = (pos + 999).min(65_599);
        let gq = [38_u8, 34, 31][i % 3];
        writeln!(
            text,
            "chr1\t{pos}\t.\tA\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP\t0/0:30:{gq}:30"
        )
        .unwrap();
        pos = end + 1;
        i += 1;
    }
    writeln!(
        text,
        "chr1\t65600\t.\tC\tT,<NON_REF>\t70\tPASS\t.\tGT:DP:GQ\t1/1:30:70"
    )
    .unwrap();
    pos = 65_601;
    while pos <= 66_600 {
        let end = (pos + 99).min(66_600);
        let gq = [18_u8, 14, 11][i % 3];
        writeln!(
            text,
            "chr1\t{pos}\t.\tA\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP\t0/0:15:{gq}:15"
        )
        .unwrap();
        pos = end + 1;
        i += 1;
    }
    text
}

fn assert_engine_parity(
    a: &mut WarptileEngine,
    b: &mut WarptileEngine,
    contig: ContigId,
    probes: &[u32],
    alleles: &[(u32, AlleleUid)],
    label: &str,
) {
    for min_gq in [0_u8, 20, 30] {
        let band = CallabilityBand::from_call(Some(min_gq), Some(30), 0);
        let pol = QueryPolicy {
            min_ref_band: band,
            min_dp: 0,
        };
        a.set_query_override(Some(pol));
        b.set_query_override(Some(pol));
        for &pos in probes {
            let mut q = LocusQuery::at(contig, pos, VariantClass::Snv);
            if let Some((_, uid)) = alleles.iter().find(|(p, _)| *p == pos) {
                q = q.with_allele(*uid);
            }
            let ra = a.query_locus_an(&q).unwrap();
            let rb = b.query_locus_an(&q).unwrap();
            assert_eq!(
                (ra.an, ra.ac, ra.ac_pass, ra.carrier_subjects),
                (rb.an, rb.ac, rb.ac_pass, rb.carrier_subjects),
                "{label}: mismatch at pos={pos} band={band:?}"
            );
        }
    }
    a.set_query_override(None);
    b.set_query_override(None);
}

fn coalesce_same_band_blocks(cap: &mut WarpCapsuleData) {
    let mut out: Vec<ReferenceBlockInterval> = Vec::with_capacity(cap.ref_blocks.len());
    for blk in cap.ref_blocks.drain(..) {
        if let Some(last) = out.last_mut()
            && last.contig == blk.contig
            && last.end_0based_excl == blk.start_0based
            && last.band == blk.band
            && last.attrs == blk.attrs
        {
            last.end_0based_excl = blk.end_0based_excl;
            last.min_gq = last.min_gq.min(blk.min_gq);
            last.min_dp = last.min_dp.min(blk.min_dp);
        } else {
            out.push(blk);
        }
    }
    cap.ref_blocks = out;
}

#[tokio::test]
#[allow(clippy::too_many_lines)]
async fn pre56_uncoalesced_capsule_replace_delete_shred_has_exact_parity() {
    let mut contigs = ContigRegistry::grch38_default();
    let chr1 = contigs.id_of("chr1").unwrap();
    let mut headers = HeaderTemplateStore::new();
    let coord = VcfIngestOptions::default().coord_system;

    // 1. Build pre-#56 store containing uncoalesced capsules for alice (1) and bob (2).
    let (alice_pre56, alice_bytes) =
        build_pre56_uncoalesced_capsule(coord, CallsetId(1), GlobalSubjectId(1), chr1);
    let (bob_pre56, bob_bytes) =
        build_pre56_uncoalesced_capsule(coord, CallsetId(2), GlobalSubjectId(2), chr1);

    let mut pre56_engine = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    pre56_engine
        .ingest_callset(capsule_to_submission(&alice_pre56, alice_bytes))
        .await
        .unwrap();
    pre56_engine
        .ingest_callset(capsule_to_submission(&bob_pre56, bob_bytes.clone()))
        .await
        .unwrap();
    pre56_engine.flush().await.unwrap();

    // 2. Replace uncoalesced alice (1) with content-equivalent post-#56 coalesced alice (10).
    let v2_same_text = build_post56_gvcf("ALICE", false);
    let mut opts = VcfIngestOptions {
        base_callset_id: CallsetId(10),
        base_subject_id: GlobalSubjectId(1),
        modality: ModalitySlot::SrsWgs,
        ..VcfIngestOptions::default()
    };
    let mut v2_same_ing =
        ingest_vcf_str(&v2_same_text, &opts, &mut headers, &mut contigs, None).unwrap();
    let mut v2_same = v2_same_ing.pop().unwrap();
    // Apply PR #56 adjacent same-band coalescing and re-seal the capsule.
    coalesce_same_band_blocks(&mut v2_same.data);
    v2_same.capsule_bytes = WarpCapsuleWriter::write(&v2_same.data, None).unwrap();
    assert!(
        v2_same.data.ref_blocks.len() < 15,
        "expected post-#56 coalescing, got {} ref blocks",
        v2_same.data.ref_blocks.len()
    );
    let diff = CapsuleDiffer::diff_replace(&alice_pre56, &v2_same.data).unwrap();
    assert_ne!(diff.len(), 0);

    let change_same = pre56_engine
        .plan_replacement(CallsetId(1), into_callset_submission(v2_same.clone()), None)
        .unwrap();
    pre56_engine
        .change_callsets(vec![change_same])
        .await
        .unwrap();
    pre56_engine.flush().await.unwrap();

    let mut fresh_engine = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    fresh_engine
        .ingest_callset(into_callset_submission(v2_same))
        .await
        .unwrap();
    fresh_engine
        .ingest_callset(capsule_to_submission(&bob_pre56, bob_bytes))
        .await
        .unwrap();
    fresh_engine.flush().await.unwrap();

    let probes = [
        0_u32, 99, 100, 350, 499, 500, 998, 999, 1_000, 1_500, 1_999, 2_001, 2_003, 2_004, 3_999,
        65_535, 65_536, 65_599, 65_600, 66_050, 66_599, 66_600,
    ];
    let alleles = [
        (
            999_u32,
            AlleleUid::compute_linear(coord, chr1, 999, b"A", b"G"),
        ),
        (
            1_999_u32,
            AlleleUid::compute_linear(coord, chr1, 1_999, b"ACGTT", b"A"),
        ),
        (
            3_999_u32,
            AlleleUid::compute_linear(coord, chr1, 3_999, b"G", b"C"),
        ),
        (
            65_599_u32,
            AlleleUid::compute_linear(coord, chr1, 65_599, b"C", b"T"),
        ),
    ];
    assert_engine_parity(
        &mut pre56_engine,
        &mut fresh_engine,
        chr1,
        &probes,
        &alleles,
        "after identical-content coalesced replace",
    );

    // 3. Replace alice (10) with modified coalesced v3 (20), then delete uncoalesced bob (2).
    let v3_mod_text = build_post56_gvcf("ALICE", true);
    opts.base_callset_id = CallsetId(20);
    let mut v3_ing = ingest_vcf_str(&v3_mod_text, &opts, &mut headers, &mut contigs, None).unwrap();
    let mut v3_mod = v3_ing.pop().unwrap();
    coalesce_same_band_blocks(&mut v3_mod.data);
    v3_mod.capsule_bytes = WarpCapsuleWriter::write(&v3_mod.data, None).unwrap();
    let change_mod = pre56_engine
        .plan_replacement(CallsetId(10), into_callset_submission(v3_mod.clone()), None)
        .unwrap();
    pre56_engine
        .change_callsets(vec![change_mod])
        .await
        .unwrap();
    pre56_engine.delete_callset(CallsetId(2)).unwrap();
    pre56_engine.flush().await.unwrap();

    let mut fresh_after_del = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    fresh_after_del
        .ingest_callset(into_callset_submission(v3_mod))
        .await
        .unwrap();
    fresh_after_del.flush().await.unwrap();

    assert_engine_parity(
        &mut pre56_engine,
        &mut fresh_after_del,
        chr1,
        &probes,
        &alleles,
        "after modified replace + delete uncoalesced bob",
    );

    // 4. Shred alice (subject 1) -> every probe across min_gq=0 must be AN=0, AC=0, STAR=0.
    pre56_engine
        .shred_and_scrub_subject(GlobalSubjectId(1))
        .await
        .unwrap();
    pre56_engine.flush().await.unwrap();
    pre56_engine.set_query_override(Some(QueryPolicy::default()));
    for &pos in &probes {
        let q = LocusQuery::at(chr1, pos, VariantClass::Snv);
        let r = pre56_engine.query_locus_an(&q).unwrap();
        assert_eq!(
            r.an.an_total_with_star, 0,
            "leaked AN after shred at pos={pos}"
        );
        assert_eq!(r.an.star_ac, 0, "leaked STAR_AC after shred at pos={pos}");
        assert_eq!(r.ac, 0, "leaked AC after shred at pos={pos}");
    }
}

#[test]
fn historical_pre56_cli_stores_survive_replace_delete_shred_and_compact() {
    let v2_alice = format!(
        "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\talice\n\
         chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t1/1:55:32\n\
         chr1\t200\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/0:45:28\n"
    );

    for (name, fixture) in [
        ("store_9c19180", include_str!("fixtures/store_9c19180.json")),
        ("store_0857bac", include_str!("fixtures/store_0857bac.json")),
    ] {
        let store = unpack_fixture(fixture);
        let v2_path = store.write("alice_v2.vcf", &v2_alice);

        let rep = store.run(
            "replace",
            &[
                "--old-callset-id",
                "1",
                "--new-callset-id",
                "10",
                "--input",
                &v2_path,
            ],
        );
        assert_eq!(rep["status"], "replaced", "{name}");
        assert_eq!(rep["new_callset_id"], 10, "{name}");

        store.run("delete", &["--callset-id", "2"]);
        store.run("delete", &["--shred-subject", "3"]);
        store.run("compact", &["--force"]);

        let fresh = Store::init(&["--plaintext"]);
        let fresh_in = fresh.write("alice_v2.vcf", &v2_alice);
        fresh.run(
            "ingest",
            &[
                "--input",
                &fresh_in,
                "--subject-id",
                "1",
                "--callset-id",
                "10",
            ],
        );

        let old_vcf = store.path("after_old.vcf");
        let fresh_vcf = fresh.path("after_fresh.vcf");
        store.run("export", &["--format", "vcf", "--output", &old_vcf]);
        fresh.run("export", &["--format", "vcf", "--output", &fresh_vcf]);
        assert_eq!(
            fs::read_to_string(&old_vcf).unwrap(),
            fs::read_to_string(&fresh_vcf).unwrap(),
            "{name}: cohort VCF diverged after replace/delete/shred/compact"
        );

        for pos in ["99", "199"] {
            for min_gq in ["0", "20", "30"] {
                let args = ["--contig", "chr1", "--pos", pos, "--min-gq", min_gq];
                let got = store.run("an", &args);
                let want = fresh.run("an", &args);
                assert_eq!(
                    (
                        got["an_non_star"].as_u64(),
                        got["star_ac"].as_u64(),
                        got["an_total_with_star"].as_u64(),
                    ),
                    (
                        want["an_non_star"].as_u64(),
                        want["star_ac"].as_u64(),
                        want["an_total_with_star"].as_u64(),
                    ),
                    "{name}: AN mismatch at pos={pos} min_gq={min_gq}"
                );
            }
        }
    }
}
