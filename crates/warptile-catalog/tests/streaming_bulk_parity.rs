//! Differential parity tests comparing window-chunked streaming bulk ingest
//! (`begin_bulk_window_ingest` / `ingest_bulk_window_stream`) at `chunk_windows = 1` and
//! `chunk_windows = 2` against monolithic `ingest_bulk_and_compact` AND sequential
//! `ingest_callset` + `compact_stripes_batch`.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use tempfile::TempDir;
use warptile_capsule::ChaCha20EnvelopeCryptor;
use warptile_catalog::{
    BulkIngestReport, CallsetSubmission, CompactionOptions, EngineConfig, Fact, LocusQuery,
    PloidyInterval, WarptileEngine, derive_callset_facts,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, CoordSystemDigest, CoreError, GenotypeCall, GlobalSubjectId, LocalSubjectId,
    LocusAnchor, LogMicroVaf, ModalitySlot, PartitionKind, PhaseInfo, PloidyException,
    ReferenceBlockInterval, SexKaryotype, SpanningDeletionInterval, SubjectStripeId,
    SubthresholdWitness, VariantClass, WindowId,
};

const CHR1: ContigId = ContigId(1);
const CHR2: ContigId = ContigId(2);
const CHR1_W0_POS: u32 = 1_000;
const CHR1_W0_BOUNDARY_POS: u32 = 65_530;
const CHR1_W1_STAR_POS: u32 = 65_540;
const CHR1_W1_POS: u32 = 70_000;
const CHR1_W2_POS: u32 = 132_000;
const CHR1_W3_POS: u32 = 200_000;
const CHR2_W0_POS: u32 = 2_000;
const CHR2_W1_POS: u32 = 72_000;
const CHR2_W2_POS: u32 = 135_000;

type MetaTuple = (
    CallsetId,
    GlobalSubjectId,
    ModalitySlot,
    PartitionKind,
    Option<[u8; 32]>,
);
type ChunkMap = BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>;
type SiteSpec = (ContigId, u32, &'static [u8], usize, bool, bool, u8);

fn subj(stripe: u32, local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(stripe), LocalSubjectId(local))
}

fn allele_uid(contig: ContigId, pos: u32, ref_b: Vec<u8>, alt_b: Vec<u8>) -> AlleleUid {
    let ref_len = u32::try_from(ref_b.len()).unwrap_or(1);
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-stream-bulk-parity"),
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
        ext_tags: Vec::new(),
    }
}

fn make_multi_contig_sub(
    cid: CallsetId,
    subject: GlobalSubjectId,
    modality: ModalitySlot,
    idx: usize,
) -> CallsetSubmission {
    let mut sub = CallsetSubmission::new(cid, subject, modality, PartitionKind::GermlineDiploid);
    sub.header_template_sha256 = Some([u8::try_from((idx % 3) + 1).unwrap_or(1); 32]);
    sub.capsule_bytes = format!("WARP-STREAM-cs={}-s={}-i={idx}", cid.0, subject.0).into_bytes();
    let band = if idx.is_multiple_of(5) {
        CallabilityBand::Band3HighPass
    } else {
        CallabilityBand::Band2Medium
    };
    for (contig, start_0based, end_0based_excl, b, min_gq, min_dp) in [
        (CHR1, 500, 75_000, band, 30, 20),
        (
            CHR1,
            130_000,
            205_000,
            CallabilityBand::Band3HighPass,
            35,
            25,
        ),
        (CHR2, 1_000, 140_000, band, 32, 22),
    ] {
        sub.ref_blocks.push(ReferenceBlockInterval {
            contig,
            start_0based,
            end_0based_excl,
            band: b,
            min_gq,
            min_dp,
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
    let specs: [SiteSpec; 6] = [
        (CHR1, CHR1_W1_POS, b"C", 2, false, idx.is_multiple_of(4), 42),
        (CHR1, CHR1_W2_POS, b"T", 3, true, false, 50),
        (CHR1, CHR1_W3_POS, b"G", 4, false, true, 48),
        (CHR2, CHR2_W0_POS, b"T", 2, false, false, 44),
        (CHR2, CHR2_W1_POS, b"C", 3, true, false, 46),
        (CHR2, CHR2_W2_POS, b"G", 5, false, true, 52),
    ];
    for (contig, pos, alt, step, hom, phased, gq) in specs {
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

fn build_cohort_submissions() -> (Vec<CallsetSubmission>, Vec<CallsetId>) {
    let (mut subs, mut ids, mut next_cid) =
        (Vec::with_capacity(145), Vec::with_capacity(145), 1_u64);
    for stripe_idx in 0_u32..3 {
        for local in 0_u16..35 {
            let subject = subj(stripe_idx, local);
            for (slot, ok) in [
                (ModalitySlot::SrsWgs, true),
                (ModalitySlot::SrsWes, local % 3 == 0),
            ] {
                if ok {
                    let cid = CallsetId(next_cid);
                    next_cid = next_cid.saturating_add(1);
                    let idx = subs.len();
                    subs.push(make_multi_contig_sub(cid, subject, slot, idx));
                    ids.push(cid);
                }
            }
        }
    }
    (subs, ids)
}

fn partition_into_window_chunks(
    submissions: &[CallsetSubmission],
    min_dp: u32,
    chunk_windows: usize,
) -> Result<Vec<ChunkMap>, CoreError> {
    let mut by_window: BTreeMap<WindowId, BTreeMap<SubjectStripeId, Vec<Fact>>> = BTreeMap::new();
    for sub in submissions {
        let stripe = sub.subject.stripe_id()?;
        for (win, fact) in derive_callset_facts(sub, min_dp)? {
            by_window
                .entry(win)
                .or_default()
                .entry(stripe)
                .or_default()
                .push(fact);
        }
    }
    let all_windows: Vec<WindowId> = by_window.keys().copied().collect();
    let mut chunks = Vec::new();
    for group in all_windows.chunks(chunk_windows.max(1)) {
        let mut map = BTreeMap::new();
        for &win in group {
            if let Some(stripes) = by_window.remove(&win) {
                for (stripe, facts) in stripes {
                    map.insert((stripe, win), facts);
                }
            }
        }
        chunks.push(map);
    }
    Ok(chunks)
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

async fn ingest_streaming_with_chunks(
    engine: &mut WarptileEngine,
    submissions: Vec<CallsetSubmission>,
    karyotype: SexKaryotype,
    chunk_windows: usize,
) -> Result<BulkIngestReport, CoreError> {
    let min_dp = engine.current_snapshot().policy.min_dp;
    let chunks = partition_into_window_chunks(&submissions, min_dp, chunk_windows)?;
    let total_records: usize = submissions.iter().map(|s| s.records.len()).sum();
    let total_ref_blocks: usize = submissions.iter().map(|s| s.ref_blocks.len()).sum();
    let mut sess =
        engine.begin_bulk_window_ingest(submissions.iter().map(meta_tuple), karyotype)?;
    sess.record_counts(total_records, total_ref_blocks);
    let mut prev_tiles = 0_usize;
    for chunk in chunks {
        let uploaded = sess.compact_and_upload_window_chunk(engine, chunk).await?;
        assert!(uploaded > 0 && sess.compacted_tile_count() >= prev_tiles);
        prev_tiles = sess.compacted_tile_count();
    }
    sess.finish_with_capsules(
        engine,
        submissions
            .into_iter()
            .map(|s| (s.callset_id, s.subject, s.capsule_bytes)),
    )
    .await
}

async fn ingest_sequential_and_compact(
    engine: &mut WarptileEngine,
    submissions: Vec<CallsetSubmission>,
    karyotype: SexKaryotype,
) -> Result<(), CoreError> {
    let mut touched = BTreeSet::new();
    for sub in submissions {
        touched.insert(sub.subject.stripe_id()?);
        if karyotype != SexKaryotype::Unknown {
            engine.register_subject_karyotype(sub.subject, karyotype);
        }
        let _ = engine.ingest_callset(sub).await?;
    }
    let stripes: Vec<_> = touched.into_iter().collect();
    let _ = engine
        .compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await?;
    Ok(())
}

async fn assert_engines_exact_parity(
    lhs: &WarptileEngine,
    rhs: &WarptileEngine,
    active_callsets: &[CallsetId],
    stripes: &[SubjectStripeId],
    label: &str,
) -> Result<(), CoreError> {
    assert_eq!(
        lhs.current_snapshot().counts,
        rhs.current_snapshot().counts,
        "{label}: counts"
    );
    assert_eq!(
        lhs.current_snapshot().header_templates,
        rhs.current_snapshot().header_templates,
        "{label}: headers"
    );
    assert!(
        lhs.current_snapshot().wal_segments.is_empty(),
        "{label}: zero .wal"
    );
    for &stripe in stripes {
        assert_eq!(
            lhs.stripe_vector(stripe),
            rhs.stripe_vector(stripe),
            "{label}: vector"
        );
    }
    let qspecs: [(ContigId, u32, VariantClass, Option<&[u8]>); 9] = [
        (CHR1, CHR1_W0_POS, VariantClass::Snv, Some(b"G")),
        (CHR1, CHR1_W0_BOUNDARY_POS, VariantClass::SmallIndel, None),
        (CHR1, CHR1_W1_STAR_POS, VariantClass::Snv, None),
        (CHR1, CHR1_W1_POS, VariantClass::Snv, Some(b"C")),
        (CHR1, CHR1_W2_POS, VariantClass::Snv, Some(b"T")),
        (CHR1, CHR1_W3_POS, VariantClass::Snv, Some(b"G")),
        (CHR2, CHR2_W0_POS, VariantClass::Snv, Some(b"T")),
        (CHR2, CHR2_W1_POS, VariantClass::Snv, Some(b"C")),
        (CHR2, CHR2_W2_POS, VariantClass::Snv, Some(b"G")),
    ];
    for (c, pos, cls, alt) in qspecs {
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
    for (contig, end_excl) in [(CHR1, 262_144_u32), (CHR2, 196_608_u32)] {
        for class in [VariantClass::Snv, VariantClass::SmallIndel] {
            let l_sum = lhs.query_region_summary(contig, 0, end_excl, class)?;
            assert_eq!(
                l_sum,
                rhs.query_region_summary(contig, 0, end_excl, class)?,
                "{label}: region"
            );
            assert_ne!(l_sum.len(), 0);
        }
    }
    let w_uid = snv_uid(CHR1, CHR1_W1_STAR_POS, b"T");
    assert_eq!(
        lhs.query_subthreshold_witnesses(CHR1, CHR1_W1_STAR_POS, Some(w_uid))
            .unwrap(),
        rhs.query_subthreshold_witnesses(CHR1, CHR1_W1_STAR_POS, Some(w_uid))
            .unwrap(),
        "{label}: witnesses"
    );
    for &cid in active_callsets {
        assert_eq!(
            lhs.read_callset_capsule(cid).await?,
            rhs.read_callset_capsule(cid).await?
        );
    }
    Ok(())
}

fn test_cfg() -> EngineConfig {
    EngineConfig {
        durable_wal: false,
        ..EngineConfig::default()
    }
}

#[tokio::test]
async fn streaming_bulk_exact_parity_chunk1_and_chunk2_vs_monolithic_and_sequential()
-> Result<(), CoreError> {
    let (submissions, callset_ids) = build_cohort_submissions();
    let stripes = [SubjectStripeId(0), SubjectStripeId(1), SubjectStripeId(2)];
    let mut stream_c1 = WarptileEngine::init_in_memory(test_cfg()).await?;
    let mut stream_c2 = WarptileEngine::init_in_memory(test_cfg()).await?;
    let mut mono = WarptileEngine::init_in_memory(test_cfg()).await?;
    let mut seq = WarptileEngine::init_in_memory(test_cfg()).await?;

    let rep_c1 =
        ingest_streaming_with_chunks(&mut stream_c1, submissions.clone(), SexKaryotype::XX, 1)
            .await?;
    let rep_c2 =
        ingest_streaming_with_chunks(&mut stream_c2, submissions.clone(), SexKaryotype::XX, 2)
            .await?;
    let rep_mono = mono
        .ingest_bulk_and_compact(submissions.clone(), SexKaryotype::XX)
        .await?;
    ingest_sequential_and_compact(&mut seq, submissions, SexKaryotype::XX).await?;

    for rep in [&rep_c1, &rep_c2] {
        assert_eq!(
            (
                rep.callset_count,
                rep.total_records,
                rep.total_ref_blocks,
                rep.total_added_events,
                rep.compacted_stripes
            ),
            (
                rep_mono.callset_count,
                rep_mono.total_records,
                rep_mono.total_ref_blocks,
                rep_mono.total_added_events,
                3
            ),
        );
    }
    assert_engines_exact_parity(&stream_c1, &mono, &callset_ids, &stripes, "c1 vs mono").await?;
    assert_engines_exact_parity(&stream_c1, &seq, &callset_ids, &stripes, "c1 vs seq").await?;
    assert_engines_exact_parity(&stream_c2, &mono, &callset_ids, &stripes, "c2 vs mono").await?;
    assert_engines_exact_parity(&stream_c2, &seq, &callset_ids, &stripes, "c2 vs seq").await?;
    Ok(())
}

#[tokio::test]
async fn streaming_bulk_encrypted_chunked_capsules_and_convenience_stream() -> Result<(), CoreError>
{
    let (s_crypt, m_crypt) = (
        Arc::new(ChaCha20EnvelopeCryptor::new()),
        Arc::new(ChaCha20EnvelopeCryptor::new()),
    );
    let mut stream = WarptileEngine::init_in_memory(test_cfg())
        .await?
        .with_cryptor(s_crypt.clone());
    let mut mono = WarptileEngine::init_in_memory(test_cfg())
        .await?
        .with_cryptor(m_crypt.clone());

    let (mut submissions, mut callset_ids) = (Vec::with_capacity(76), Vec::with_capacity(76));
    for i in 0_u16..75 {
        let subject = subj(u32::from(i % 2), i);
        s_crypt.keyring().provision_subject(subject)?;
        m_crypt.keyring().provision_subject(subject)?;
        let cid = CallsetId(u64::from(i) + 100);
        let slot = if i % 2 == 0 {
            ModalitySlot::SrsWgs
        } else {
            ModalitySlot::SrsWes
        };
        submissions.push(make_multi_contig_sub(cid, subject, slot, usize::from(i)));
        callset_ids.push(cid);
    }
    let mut somatic = CallsetSubmission::new(
        CallsetId(999),
        subj(0, 0),
        ModalitySlot::SrsWgs,
        PartitionKind::SomaticDisjoint,
    );
    somatic.capsule_bytes = b"SOMATIC-STREAM-ENCRYPTED".to_vec();
    somatic.records.push(snv_rec(
        CHR1,
        CHR1_W0_POS,
        b"G",
        GenotypeCall::diploid(Some(0), Some(1), false),
        45,
        PartitionKind::SomaticDisjoint,
    ));
    submissions.push(somatic);
    callset_ids.push(CallsetId(999));

    let min_dp = stream.current_snapshot().policy.min_dp;
    let mut session =
        stream.begin_bulk_window_ingest(submissions.iter().map(meta_tuple), SexKaryotype::XY)?;
    for chunk in partition_into_window_chunks(&submissions, min_dp, 2)? {
        let _ = session
            .compact_and_upload_window_chunk(&mut stream, chunk)
            .await?;
    }
    for batch in submissions.chunks(20) {
        let n = session
            .seal_and_upload_capsule_chunk(
                &mut stream,
                batch
                    .iter()
                    .map(|s| (s.callset_id, s.subject, s.capsule_bytes.clone())),
            )
            .await?;
        assert_eq!(n, batch.len());
    }
    assert_eq!(session.uploaded_capsule_count(), submissions.len());
    let rep_stream = session.finish(&mut stream).await?;
    let rep_mono = mono
        .ingest_bulk_and_compact(submissions.clone(), SexKaryotype::XY)
        .await?;
    assert_eq!(rep_stream.callset_count, rep_mono.callset_count);

    let stripes = [SubjectStripeId(0), SubjectStripeId(1)];
    assert_engines_exact_parity(&stream, &mono, &callset_ids, &stripes, "enc vs mono").await?;

    let mut conv = WarptileEngine::init_in_memory(test_cfg()).await?;
    let rep_conv = conv
        .ingest_bulk_window_stream(
            submissions.iter().map(meta_tuple),
            SexKaryotype::XY,
            partition_into_window_chunks(&submissions, min_dp, 3)?,
            submissions
                .iter()
                .map(|s| (s.callset_id, s.subject, s.capsule_bytes.clone())),
        )
        .await?;
    assert_eq!(rep_conv.callset_count, submissions.len());
    assert_engines_exact_parity(&conv, &mono, &callset_ids, &stripes, "conv vs mono").await?;
    Ok(())
}

#[tokio::test]
async fn streaming_bulk_incremental_over_compacted_and_wal_with_disk_reopen()
-> Result<(), CoreError> {
    let stream_dir = TempDir::new().map_err(|e| CoreError::Storage(e.to_string()))?;
    let seq_dir = TempDir::new().map_err(|e| CoreError::Storage(e.to_string()))?;
    let mut stream = WarptileEngine::open_local(stream_dir.path(), test_cfg()).await?;
    let mut seq = WarptileEngine::open_local(seq_dir.path(), test_cfg()).await?;

    let (mut wave1, mut active_ids) = (Vec::new(), Vec::new());
    for i in 0_u16..20 {
        let cid = CallsetId(u64::from(i) + 1);
        let s = subj(u32::from(i % 2), i);
        wave1.push(make_multi_contig_sub(
            cid,
            s,
            ModalitySlot::SrsWgs,
            usize::from(i),
        ));
        active_ids.push(cid);
    }
    ingest_sequential_and_compact(&mut stream, wave1.clone(), SexKaryotype::XX).await?;
    ingest_sequential_and_compact(&mut seq, wave1, SexKaryotype::XX).await?;
    for i in 20_u16..22 {
        let cid = CallsetId(u64::from(i) + 1);
        let sub = make_multi_contig_sub(cid, subj(0, i), ModalitySlot::SrsWgs, usize::from(i));
        let _ = stream.ingest_callset(sub.clone()).await?;
        let _ = seq.ingest_callset(sub).await?;
        active_ids.push(cid);
    }
    stream.delete_callset(CallsetId(1))?;
    seq.delete_callset(CallsetId(1))?;
    active_ids.retain(|id| *id != CallsetId(1));

    let mut wave2 = Vec::with_capacity(80);
    let mut next_cid = 100_u64;
    let mut push_sub = |s: GlobalSubjectId, slot: ModalitySlot, idx: usize| {
        let cid = CallsetId(next_cid);
        next_cid = next_cid.saturating_add(1);
        wave2.push(make_multi_contig_sub(cid, s, slot, idx));
        active_ids.push(cid);
    };
    for local in 2_u16..12 {
        push_sub(
            subj(u32::from(local % 2), local),
            ModalitySlot::SrsWes,
            usize::from(local) + 50,
        );
    }
    for i in 0_u16..70 {
        push_sub(
            subj(u32::from(i % 3), 100 + i),
            ModalitySlot::SrsWgs,
            usize::from(i) + 100,
        );
    }
    let rep = ingest_streaming_with_chunks(&mut stream, wave2.clone(), SexKaryotype::XX, 2).await?;
    assert_eq!((rep.callset_count, rep.compacted_stripes), (80, 3));
    ingest_sequential_and_compact(&mut seq, wave2, SexKaryotype::XX).await?;

    let stripes = [SubjectStripeId(0), SubjectStripeId(1), SubjectStripeId(2)];
    assert_engines_exact_parity(&stream, &seq, &active_ids, &stripes, "inc vs seq").await?;
    let reopened = WarptileEngine::open_local(stream_dir.path(), test_cfg()).await?;
    assert_engines_exact_parity(&reopened, &seq, &active_ids, &stripes, "reopen vs seq").await?;
    Ok(())
}

#[tokio::test]
async fn streaming_bulk_validation_rejects_errors_cleanly() -> Result<(), CoreError> {
    let mut engine = WarptileEngine::init_in_memory(test_cfg()).await?;
    let empty = engine
        .begin_bulk_window_ingest(std::iter::empty::<MetaTuple>(), SexKaryotype::Unknown)?
        .finish(&mut engine)
        .await?;
    assert_eq!(empty.callset_count, 0);

    let m = |cid, s| {
        (
            CallsetId(cid),
            s,
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
            None,
        )
    };
    let dup =
        engine.begin_bulk_window_ingest([m(1, subj(0, 1)), m(1, subj(0, 2))], SexKaryotype::XX);
    assert!(matches!(dup, Err(CoreError::Storage(_))));
    let _ = engine.shred_subject(subj(0, 9))?;
    let shredded = engine.begin_bulk_window_ingest([m(9, subj(0, 9))], SexKaryotype::XX);
    assert!(matches!(shredded, Err(CoreError::CryptoShredded(_))));
    let missing = engine.begin_bulk_window_ingest([m(2, subj(0, 2))], SexKaryotype::XX)?;
    assert!(matches!(
        missing.finish(&mut engine).await,
        Err(CoreError::Storage(_))
    ));

    let mut sess = engine.begin_bulk_window_ingest([m(3, subj(0, 3))], SexKaryotype::XX)?;
    let foreign = make_multi_contig_sub(CallsetId(99), subj(5, 1), ModalitySlot::SrsWgs, 0);
    let facts: Vec<Fact> = derive_callset_facts(&foreign, 1)?
        .into_iter()
        .map(|(_, f)| f)
        .collect();
    let win = WindowId {
        contig: CHR1,
        window_idx: 0,
    };
    let bad = BTreeMap::from([((SubjectStripeId(5), win), facts)]);
    assert!(matches!(
        sess.compact_and_upload_window_chunk(&mut engine, bad).await,
        Err(CoreError::Codec(_))
    ));
    Ok(())
}
