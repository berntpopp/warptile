//! Multi-wave `BulkWindowIngestSession` tests for #62 ($O(W)$ tile write amplification & zero
//! orphaned `.wtls` files) and #65.3 (in-memory `CountedTile` handover with zero post-commit
//! `.wtls` re-reads during `refresh_window_summaries`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use tempfile::TempDir;
use warptile_catalog::{
    CallsetSubmission, CompactionOptions, EngineConfig, Fact, LocusQuery, PloidyInterval,
    RegionSiteSummary, SiteCounts, WarptileEngine, allele_list_digest, derive_callset_facts,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, CoordSystemDigest, CoreError, GenotypeCall, GlobalSubjectId, LocalSubjectId,
    LocusAnchor, LogMicroVaf, MissingQuality, ModalitySlot, PartitionKind, PhaseInfo,
    PloidyException, RefBlockAttrs, ReferenceBlockInterval, SexKaryotype, SpanningDeletionInterval,
    StorageProfile, SubjectStripeId, SubthresholdWitness, SuperTileId, VariantClass, WindowId,
};

const CHR1: ContigId = ContigId(1);
const CHR2: ContigId = ContigId(2);
const CHR1_W0_POS: u32 = 1_000;
const CHR1_W0_BOUNDARY_POS: u32 = 65_530;
const CHR1_W1_STAR_POS: u32 = 65_540;
const CHR1_W1_POS: u32 = 70_000;
const CHR1_W2_POS: u32 = 132_000;
const CHR2_W0_POS: u32 = 2_000;
const CHR2_W1_POS: u32 = 72_000;

type MetaTuple = (
    CallsetId,
    GlobalSubjectId,
    ModalitySlot,
    PartitionKind,
    Option<[u8; 32]>,
);
type ChunkMap = BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>;

fn subj(stripe: u32, local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(stripe), LocalSubjectId(local))
}

fn allele_uid(contig: ContigId, pos: u32, ref_b: Vec<u8>, alt_b: Vec<u8>) -> AlleleUid {
    let ref_len = u32::try_from(ref_b.len()).unwrap_or(1);
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-multi-wave-bulk"),
        &LocusAnchor::Linear {
            contig,
            pos_0based: pos,
            ref_len,
        },
        &AllelePayload::LinearAlt {
            ref_bases: ref_b,
            alt_bases: alt_b,
        },
    )
}

fn snv_uid(contig: ContigId, pos: u32, alt: &[u8]) -> AlleleUid {
    allele_uid(contig, pos, b"A".to_vec(), alt.to_vec())
}

fn snv_rec(
    contig: ContigId,
    pos: u32,
    alt: &[u8],
    gt: GenotypeCall,
    gq: u8,
    part: PartitionKind,
) -> CapsuleVariantRecord {
    CapsuleVariantRecord {
        allele_uid: snv_uid(contig, pos, alt),
        anchor: LocusAnchor::Linear {
            contig,
            pos_0based: pos,
            ref_len: 1,
        },
        payload: AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: alt.to_vec(),
        },
        flags: AlleleFlags::IS_SNV,
        partition: part,
        gt,
        phase: PhaseInfo::default(),
        filter: vec!["PASS".to_owned()],
        gq,
        dp: 30,
        alt_depth: None,
        somatic_vaf: (part == PartitionKind::SomaticDisjoint)
            .then_some(LogMicroVaf::from_fraction(0.05)),
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: Some(90.0),
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        missing: MissingQuality::empty(),
        ext_tags: Vec::new(),
    }
}

fn make_sub(
    cid: CallsetId,
    subject: GlobalSubjectId,
    modality: ModalitySlot,
    idx: usize,
) -> CallsetSubmission {
    let mut sub = CallsetSubmission::new(cid, subject, modality, PartitionKind::GermlineDiploid);
    sub.header_template_sha256 = Some([u8::try_from((idx % 3) + 1).unwrap_or(1); 32]);
    sub.capsule_bytes = format!("WARP-WAVE-cs={}-s={}-i={idx}", cid.0, subject.0).into_bytes();
    let band = if idx.is_multiple_of(5) {
        CallabilityBand::Band3HighPass
    } else {
        CallabilityBand::Band2Medium
    };
    for (contig, start_0based, end_0based_excl, b) in [
        (CHR1, 500, 75_000, band),
        (CHR1, 130_000, 140_000, CallabilityBand::Band3HighPass),
        (CHR2, 1_000, 78_000, band),
    ] {
        sub.ref_blocks.push(ReferenceBlockInterval {
            contig,
            start_0based,
            end_0based_excl,
            band: b,
            min_gq: 30,
            min_dp: 20,
            attrs: RefBlockAttrs::default(),
        });
    }
    let gt0 = match idx % 4 {
        0 => GenotypeCall::diploid(Some(0), Some(1), false),
        1 => GenotypeCall::diploid(Some(1), Some(1), true),
        _ => GenotypeCall::diploid(Some(0), Some(0), false),
    };
    let gq0 = 35_u8.saturating_add(u8::try_from(idx % 30).unwrap_or(0));
    let germ = PartitionKind::GermlineDiploid;
    sub.records
        .push(snv_rec(CHR1, CHR1_W0_POS, b"G", gt0, gq0, germ));
    for (contig, pos, alt, step, hom, phased, gq) in [
        (
            CHR1,
            CHR1_W1_POS,
            b"C".as_slice(),
            2_usize,
            false,
            true,
            42_u8,
        ),
        (CHR1, CHR1_W2_POS, b"T".as_slice(), 3, true, false, 50),
        (CHR2, CHR2_W0_POS, b"T".as_slice(), 2, false, false, 44),
        (CHR2, CHR2_W1_POS, b"C".as_slice(), 4, true, false, 46),
    ] {
        if idx.is_multiple_of(step) {
            let gt = GenotypeCall::diploid(Some(u16::from(hom)), Some(1), phased);
            sub.records.push(snv_rec(contig, pos, alt, gt, gq, germ));
        }
    }
    if idx.is_multiple_of(6) {
        sub.spanning_deletions.push(SpanningDeletionInterval {
            contig: CHR1,
            start_0based: CHR1_W0_BOUNDARY_POS + 1,
            end_0based_excl: CHR1_W0_BOUNDARY_POS + 25,
            is_hom: idx.is_multiple_of(12),
            origin_allele: allele_uid(CHR1, CHR1_W0_BOUNDARY_POS, vec![b'A'; 25], b"A".to_vec()),
            called_ploidy: None,
        });
    }
    if idx.is_multiple_of(7) {
        sub.witnesses.push(SubthresholdWitness {
            allele_uid: snv_uid(CHR1, CHR1_W1_STAR_POS, b"T"),
            contig: CHR1,
            pos_0based: CHR1_W1_STAR_POS,
            ad_alt: 3,
            dp: 40,
            vaf_bps: 750,
        });
    }
    if idx.is_multiple_of(11) {
        sub.ploidy_exceptions.push(PloidyInterval {
            contig: CHR1,
            start_0based: CHR1_W2_POS,
            end_0based_excl: CHR1_W2_POS + 100,
            exception: PloidyException::Haploid,
        });
    }
    sub
}

const fn meta_tuple(s: &CallsetSubmission) -> MetaTuple {
    (
        s.callset_id,
        s.subject,
        s.modality,
        s.partition,
        s.header_template_sha256,
    )
}

fn test_cfg() -> EngineConfig {
    EngineConfig {
        durable_wal: false,
        storage_profile: StorageProfile::ClinicalDual,
        ..EngineConfig::default()
    }
}

fn list_tile_files(store_root: &Path) -> Vec<(String, u64)> {
    let dir = store_root.join("data").join("tiles");
    let Ok(entries) = std::fs::read_dir(dir) else {
        return Vec::new();
    };
    let mut out: Vec<(String, u64)> = entries
        .filter_map(Result::ok)
        .filter_map(|e| {
            let name = e.file_name().into_string().ok()?;
            let len = e.metadata().ok()?.len();
            Some((name, len))
        })
        .collect();
    out.sort();
    out
}

fn referenced_tile_filenames(engine: &WarptileEngine) -> BTreeSet<String> {
    let mut names = BTreeSet::new();
    for contig in [CHR1, CHR2] {
        for window in engine.region_windows(contig, &(0..u32::MAX)) {
            for stripe in engine.known_stripes() {
                let id = SuperTileId::from_window_and_stripe(window, stripe);
                let Some(tile) = engine.super_tile(id) else {
                    continue;
                };
                for sref in tile.stripes.values() {
                    for key in [Some(&sref.object_key), sref.aux_column_key.as_ref()]
                        .into_iter()
                        .flatten()
                        .chain(sref.parts.iter().flat_map(|p| {
                            [Some(&p.object_key), p.aux_column_key.as_ref()]
                                .into_iter()
                                .flatten()
                        }))
                    {
                        let base = key.split('#').next().unwrap_or(key);
                        if let Some(name) = base.rsplit('/').next() {
                            names.insert(name.to_owned());
                        }
                    }
                }
            }
        }
    }
    names
}

fn derive_wave_chunks(wave: &[CallsetSubmission], min_dp: u32) -> Result<Vec<ChunkMap>, CoreError> {
    let mut by_win: BTreeMap<WindowId, BTreeMap<SubjectStripeId, Vec<Fact>>> = BTreeMap::new();
    for sub in wave {
        let stripe = sub.subject.stripe_id()?;
        for (win, fact) in derive_callset_facts(sub, min_dp)? {
            by_win
                .entry(win)
                .or_default()
                .entry(stripe)
                .or_default()
                .push(fact);
        }
    }
    let mut chunks = Vec::new();
    let wins: Vec<WindowId> = by_win.keys().copied().collect();
    for pair in wins.chunks(2) {
        let mut map = BTreeMap::new();
        for &w in pair {
            if let Some(stripes) = by_win.remove(&w) {
                for (s, facts) in stripes {
                    map.insert((s, w), facts);
                }
            }
        }
        chunks.push(map);
    }
    Ok(chunks)
}

async fn assert_exact_parity(
    lhs: &WarptileEngine,
    rhs: &WarptileEngine,
    callset_ids: &[CallsetId],
    stripes: &[SubjectStripeId],
    label: &str,
) -> Result<(), CoreError> {
    assert_eq!(
        lhs.current_snapshot().counts,
        rhs.current_snapshot().counts,
        "{label}: counts"
    );
    for &stripe in stripes {
        assert_eq!(
            lhs.stripe_vector(stripe),
            rhs.stripe_vector(stripe),
            "{label}: vector"
        );
    }
    for (c, pos, cls, alt) in [
        (CHR1, CHR1_W0_POS, VariantClass::Snv, Some(b"G".as_slice())),
        (CHR1, CHR1_W0_BOUNDARY_POS, VariantClass::SmallIndel, None),
        (CHR1, CHR1_W1_STAR_POS, VariantClass::Snv, None),
        (CHR1, CHR1_W1_POS, VariantClass::Snv, Some(b"C".as_slice())),
        (CHR1, CHR1_W2_POS, VariantClass::Snv, Some(b"T".as_slice())),
        (CHR2, CHR2_W0_POS, VariantClass::Snv, Some(b"T".as_slice())),
        (CHR2, CHR2_W1_POS, VariantClass::Snv, Some(b"C".as_slice())),
    ] {
        let mut q = LocusQuery::at(c, pos, cls);
        if let Some(a) = alt {
            q = q.with_allele(snv_uid(c, pos, a));
        }
        assert_eq!(
            lhs.query_locus_an(&q)?,
            rhs.query_locus_an(&q)?,
            "{label}: an"
        );
        assert_eq!(
            lhs.query_carriers(&q)?,
            rhs.query_carriers(&q)?,
            "{label}: carriers"
        );
    }
    for (contig, end_excl) in [(CHR1, 196_608_u32), (CHR2, 131_072_u32)] {
        let l = lhs.query_region_summary(contig, 0, end_excl, VariantClass::Snv)?;
        let r = rhs.query_region_summary(contig, 0, end_excl, VariantClass::Snv)?;
        assert_eq!(l, r, "{label}: region summary");
        assert_ne!(l.len(), 0);
    }
    let w_uid = snv_uid(CHR1, CHR1_W1_STAR_POS, b"T");
    assert_eq!(
        lhs.query_subthreshold_witnesses(CHR1, CHR1_W1_STAR_POS, Some(w_uid))?,
        rhs.query_subthreshold_witnesses(CHR1, CHR1_W1_STAR_POS, Some(w_uid))?,
        "{label}: witnesses"
    );
    for &cid in callset_ids {
        assert_eq!(
            lhs.read_callset_capsule(cid).await?,
            rhs.read_callset_capsule(cid).await?,
            "{label}: capsule {}",
            cid.0
        );
    }
    Ok(())
}

fn assert_wsum_parity(
    multi: &WarptileEngine,
    mono_reopened: &WarptileEngine,
) -> Result<(), CoreError> {
    for contig in [CHR1, CHR2] {
        for window in multi.region_windows(contig, &(0..u32::MAX)) {
            let rows_m =
                multi.query_window_summary(window, &(0..u32::MAX), VariantClass::Snv, &[])?;
            let rows_r = mono_reopened.query_window_summary(
                window,
                &(0..u32::MAX),
                VariantClass::Snv,
                &[],
            )?;
            assert_eq!(rows_m, rows_r);
            let alleles: Vec<AlleleUid> = rows_m.iter().map(|r| r.allele_uid).collect();
            let digest = allele_list_digest(&alleles);
            let sum_m = multi
                .window_summary_of(window, VariantClass::Snv, &digest, || Ok(alleles.clone()))?
                .expect("multi summary present");
            let sum_r = mono_reopened
                .window_summary_of(window, VariantClass::Snv, &digest, || Ok(alleles.clone()))?
                .expect("mono summary present");
            let counts_m: Vec<SiteCounts> = sum_m
                .rows()
                .iter()
                .map(|&i| sum_m.distinct()[i as usize])
                .collect();
            let counts_r: Vec<SiteCounts> = sum_r
                .rows()
                .iter()
                .map(|&i| sum_r.distinct()[i as usize])
                .collect();
            assert_eq!(counts_m, counts_r, "wsum-v4 counts parity on {window:?}");
            let expected: Vec<SiteCounts> =
                rows_m.iter().map(RegionSiteSummary::site_counts).collect();
            assert_eq!(counts_m, expected);
        }
    }
    Ok(())
}

/// Verifies #62 (10 disjoint waves write zero `.wtls` files during waves, leave zero orphaned
/// `.wtls` files after commit, have $O(W)$ tile write bytes matching single-wave ingest, and
/// achieve exact parity) AND #65.3 (post-commit `refresh_window_summaries` performs ZERO cold
/// `.wtls` re-reads and produces bit-for-bit identical `wsum-v4` summaries).
#[tokio::test]
async fn ten_wave_session_has_zero_orphaned_wtls_and_zero_summary_rereads() -> Result<(), CoreError>
{
    let multi_dir = TempDir::new().unwrap();
    let mono_dir = TempDir::new().unwrap();
    let mut multi = WarptileEngine::open_local(multi_dir.path(), test_cfg()).await?;
    let mut mono = WarptileEngine::open_local(mono_dir.path(), test_cfg()).await?;

    // 10 disjoint waves x 12 subjects = 120 subjects across 2 stripes.
    let mut submissions = Vec::with_capacity(120);
    let mut callset_ids = Vec::with_capacity(120);
    for idx in 0_usize..120 {
        let stripe = u32::try_from(idx % 2).unwrap();
        let local = u16::try_from(idx / 2).unwrap();
        let cid = CallsetId(u64::try_from(idx + 1).unwrap());
        let slot = if idx.is_multiple_of(3) {
            ModalitySlot::SrsWes
        } else {
            ModalitySlot::SrsWgs
        };
        submissions.push(make_sub(cid, subj(stripe, local), slot, idx));
        callset_ids.push(cid);
    }

    let min_dp = multi.current_snapshot().policy.min_dp;
    let mut session =
        multi.begin_bulk_window_ingest(submissions.iter().map(meta_tuple), SexKaryotype::XX)?;
    session.enable_wave_spool(None);
    for wave in submissions.chunks(12) {
        for chunk in derive_wave_chunks(wave, min_dp)? {
            let n = session.start_window_chunk(&mut multi, chunk).await?;
            assert!(n > 0);
        }
        assert!(
            list_tile_files(multi_dir.path()).is_empty(),
            "waves must spool locally and not write intermediate .wtls into <store>/data/tiles/"
        );
        assert_eq!(multi.cold_tile_fetches(), 0);
    }
    let _rep = session
        .finish_with_capsules(
            &mut multi,
            submissions
                .iter()
                .map(|s| (s.callset_id, s.subject, s.capsule_bytes.clone())),
        )
        .await?;
    let _mono_rep = mono
        .ingest_bulk_and_compact(submissions.clone(), SexKaryotype::XX)
        .await?;

    let multi_files = list_tile_files(multi_dir.path());
    let mono_files = list_tile_files(mono_dir.path());
    assert_ne!(multi_files.len(), 0);
    let live_names = referenced_tile_filenames(&multi);
    for (name, _) in &multi_files {
        assert!(
            live_names.contains(name),
            "orphaned tile file {name} in data/tiles (live: {live_names:?})"
        );
    }
    assert_eq!(multi_files.len(), mono_files.len());
    let multi_bytes: u64 = multi_files.iter().map(|(_, b)| *b).sum();
    let mono_bytes: u64 = mono_files.iter().map(|(_, b)| *b).sum();
    assert!(
        multi_bytes <= mono_bytes.saturating_mul(11) / 10 + 1024,
        "10-wave bytes ({multi_bytes}) must match 1-wave ({mono_bytes}), not quadratic 10x"
    );
    assert_eq!(multi.cold_tile_fetches(), 0);

    let fetches_before = multi.cold_tile_fetches();
    let written_multi = multi.refresh_window_summaries(&|_| Vec::new()).await?;
    assert!(written_multi > 0);
    assert_eq!(
        multi.cold_tile_fetches(),
        fetches_before,
        "#65.3: refresh_window_summaries must do ZERO post-commit .wtls re-reads"
    );

    let mut mono_reopened = WarptileEngine::open_local(mono_dir.path(), test_cfg()).await?;
    let written_mono = mono_reopened
        .refresh_window_summaries(&|_| Vec::new())
        .await?;
    assert_eq!(written_multi, written_mono);
    assert!(mono_reopened.cold_tile_fetches() > 0);
    assert_wsum_parity(&multi, &mono_reopened)?;

    let stripes = [SubjectStripeId(0), SubjectStripeId(1)];
    assert_exact_parity(&multi, &mono, &callset_ids, &stripes, "10-wave vs mono").await?;
    let reopened = WarptileEngine::open_local(multi_dir.path(), test_cfg()).await?;
    assert_exact_parity(&reopened, &mono, &callset_ids, &stripes, "reopen vs mono").await?;
    Ok(())
}

/// Verifies incremental multi-wave ingest on top of a pre-existing compacted store + WAL +
/// deleted callset matches sequential ingest and produces zero intermediate orphaned `.wtls` files.
#[tokio::test]
async fn incremental_multi_wave_over_compacted_and_wal_matches_sequential() -> Result<(), CoreError>
{
    let multi_dir = TempDir::new().unwrap();
    let seq_dir = TempDir::new().unwrap();
    let mut multi = WarptileEngine::open_local(multi_dir.path(), test_cfg()).await?;
    let mut seq = WarptileEngine::open_local(seq_dir.path(), test_cfg()).await?;

    let mut active_ids = Vec::new();
    for idx in 0_usize..10 {
        let cid = CallsetId(u64::try_from(idx + 1).unwrap());
        let s = subj(u32::try_from(idx % 2).unwrap(), u16::try_from(idx).unwrap());
        let sub = make_sub(cid, s, ModalitySlot::SrsWgs, idx);
        let _ = multi.ingest_callset(sub.clone()).await?;
        let _ = seq.ingest_callset(sub).await?;
        active_ids.push(cid);
    }
    let stripes = [SubjectStripeId(0), SubjectStripeId(1)];
    let _ = multi
        .compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await?;
    let _ = seq
        .compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await?;

    // Uncompacted WAL entry + tombstone before the multi-wave bulk session.
    let wal_sub = make_sub(CallsetId(11), subj(0, 11), ModalitySlot::SrsWgs, 11);
    let _ = multi.ingest_callset(wal_sub.clone()).await?;
    let _ = seq.ingest_callset(wal_sub).await?;
    active_ids.push(CallsetId(11));
    multi.delete_callset(CallsetId(1))?;
    seq.delete_callset(CallsetId(1))?;
    active_ids.retain(|id| *id != CallsetId(1));

    let pre_files: BTreeSet<String> = list_tile_files(multi_dir.path())
        .into_iter()
        .map(|(n, _)| n)
        .collect();

    // 5 waves x 8 subjects = 40 new subjects in one BulkWindowIngestSession.
    let mut new_subs = Vec::with_capacity(40);
    for idx in 0_usize..40 {
        let cid = CallsetId(u64::try_from(100 + idx).unwrap());
        let s = subj(
            u32::try_from(idx % 2).unwrap(),
            u16::try_from(50 + idx).unwrap(),
        );
        new_subs.push(make_sub(cid, s, ModalitySlot::SrsWgs, 100 + idx));
        active_ids.push(cid);
    }

    let min_dp = multi.current_snapshot().policy.min_dp;
    let mut session =
        multi.begin_bulk_window_ingest(new_subs.iter().map(meta_tuple), SexKaryotype::XX)?;
    session.enable_wave_spool(None);
    for wave in new_subs.chunks(8) {
        for chunk in derive_wave_chunks(wave, min_dp)? {
            let _ = session
                .compact_and_upload_window_chunk(&mut multi, chunk)
                .await?;
        }
        // No new `.wtls` files written during intermediate waves.
        let now_files: BTreeSet<String> = list_tile_files(multi_dir.path())
            .into_iter()
            .map(|(n, _)| n)
            .collect();
        assert_eq!(now_files, pre_files);
    }
    let _ = session
        .finish_with_capsules(
            &mut multi,
            new_subs
                .iter()
                .map(|s| (s.callset_id, s.subject, s.capsule_bytes.clone())),
        )
        .await?;

    for sub in new_subs {
        let _ = seq.ingest_callset(sub).await?;
    }
    let _ = seq
        .compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await?;

    assert_exact_parity(&multi, &seq, &active_ids, &stripes, "inc multi-wave").await?;
    let w_m = multi.refresh_window_summaries(&|_| Vec::new()).await?;
    let w_s = seq.refresh_window_summaries(&|_| Vec::new()).await?;
    assert_eq!(w_m, w_s);
    assert_wsum_parity(&multi, &seq)?;
    Ok(())
}

/// Verifies safe fact-level fallback if a caller sends overlapping subjects for the same window
/// across multiple chunks within one session.
#[tokio::test]
async fn overlapping_subject_chunks_in_same_session_fallback_cleanly() -> Result<(), CoreError> {
    let mut split = WarptileEngine::init_in_memory(test_cfg()).await?;
    let mut mono = WarptileEngine::init_in_memory(test_cfg()).await?;

    let sub = make_sub(CallsetId(1), subj(0, 0), ModalitySlot::SrsWgs, 0);
    let min_dp = split.current_snapshot().policy.min_dp;
    let all_facts = derive_callset_facts(&sub, min_dp)?;
    let (mut first_half, mut second_half) = (BTreeMap::new(), BTreeMap::new());
    for (idx, (win, fact)) in all_facts.into_iter().enumerate() {
        let target = if idx % 2 == 0 {
            &mut first_half
        } else {
            &mut second_half
        };
        target
            .entry((SubjectStripeId(0), win))
            .or_insert_with(Vec::new)
            .push(fact);
    }

    let mut session = split.begin_bulk_window_ingest([meta_tuple(&sub)], SexKaryotype::XX)?;
    session.enable_wave_spool(None);
    let _ = session
        .compact_and_upload_window_chunk(&mut split, first_half)
        .await?;
    let _ = session
        .compact_and_upload_window_chunk(&mut split, second_half)
        .await?;
    let _ = session
        .finish_with_capsules(
            &mut split,
            [(sub.callset_id, sub.subject, sub.capsule_bytes.clone())],
        )
        .await?;
    let _ = mono
        .ingest_bulk_and_compact(vec![sub], SexKaryotype::XX)
        .await?;

    assert_exact_parity(
        &split,
        &mono,
        &[CallsetId(1)],
        &[SubjectStripeId(0)],
        "overlap fallback",
    )
    .await
}
