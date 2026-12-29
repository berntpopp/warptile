//! Edge-case parity tests for multi-wave spooling (#62 / #24-M1 & M2):
//! - 2-wave runs (`Fact::Run`) + distinct `Fact::Cover` sets + WAL rebuild (`separate_covers`)
//! - Odd wave counts (3 waves) with somatic + germline calls and encrypted wave spooling
//! - Rare -> Common (`k_stripe >= 512`) threshold crossing across waves (`keep_exact_attrs`)
//! - Columnar chunk followed by `Added::Facts` in the same window
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::sync::Arc;

use tempfile::TempDir;
use warptile_capsule::ChaCha20EnvelopeCryptor;
use warptile_catalog::{
    BandFact, CallColumn, CallFact, CallsetSubmission, Carrier, Carriers, ColumnarWindow,
    CompactionOptions, CoverFact, EngineConfig, Fact, LocusQuery, SharedFact, SlotKind,
    WarptileEngine, derive_callset_facts,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, CoordSystemDigest, CoreError, GenotypeCall, GlobalSubjectId, LocalSubjectId,
    LocusAnchor, LogMicroVaf, MissingQuality, ModalitySlot, PartitionKind, PhaseInfo,
    RefBlockAttrs, ReferenceBlockInterval, SexKaryotype, StorageProfile, SubjectStripeId,
    VariantClass, WindowId,
};

const CHR1: ContigId = ContigId(1);
const POS_A: u32 = 1_000;
const POS_B: u32 = 2_000;

type MetaTuple = (
    CallsetId,
    GlobalSubjectId,
    ModalitySlot,
    PartitionKind,
    Option<[u8; 32]>,
);

fn subj(stripe: u32, local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(stripe), LocalSubjectId(local))
}

fn snv_uid(pos: u32, alt: &[u8]) -> AlleleUid {
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-multi-wave-edges"),
        &LocusAnchor::Linear {
            contig: CHR1,
            pos_0based: pos,
            ref_len: 1,
        },
        &AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: alt.to_vec(),
        },
    )
}

fn snv_rec(
    pos: u32,
    alt: &[u8],
    gt: GenotypeCall,
    gq: u8,
    part: PartitionKind,
) -> CapsuleVariantRecord {
    CapsuleVariantRecord {
        allele_uid: snv_uid(pos, alt),
        anchor: LocusAnchor::Linear {
            contig: CHR1,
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
            .then_some(LogMicroVaf::from_fraction(0.08)),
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

fn cfg() -> EngineConfig {
    EngineConfig {
        durable_wal: false,
        storage_profile: StorageProfile::ClinicalDual,
        ..EngineConfig::default()
    }
}

const fn meta_of(s: &CallsetSubmission) -> MetaTuple {
    (
        s.callset_id,
        s.subject,
        s.modality,
        s.partition,
        s.header_template_sha256,
    )
}

fn make_germline_sub(
    cid: CallsetId,
    subject: GlobalSubjectId,
    span: (u32, u32),
    call: Option<(u32, &[u8], GenotypeCall, u8)>,
) -> CallsetSubmission {
    let mut s = CallsetSubmission::new(
        cid,
        subject,
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    s.capsule_bytes = format!("cap-{}", cid.0).into_bytes();
    s.ref_blocks.push(ReferenceBlockInterval {
        contig: CHR1,
        start_0based: span.0,
        end_0based_excl: span.1,
        band: CallabilityBand::Band3HighPass,
        min_gq: 30,
        min_dp: 20,
        attrs: RefBlockAttrs::default(),
    });
    if let Some((pos, alt, gt, gq)) = call {
        s.records
            .push(snv_rec(pos, alt, gt, gq, PartitionKind::GermlineDiploid));
    }
    s
}

fn run_cover_wave_facts(
    stripe: SubjectStripeId,
    subject: GlobalSubjectId,
    span: (u32, u32),
    pos: u32,
    alt: &[u8],
    dosage: u8,
    gq: u8,
) -> Vec<Fact> {
    vec![
        Fact::Cover(CoverFact::new(stripe, ModalitySlot::SrsWgs, span.0, span.1)),
        Fact::Run(BandFact {
            subject,
            modality: ModalitySlot::SrsWgs,
            start_0based: span.0,
            end_0based_excl: span.1,
            band: CallabilityBand::Band3HighPass,
        }),
        Fact::Call(CallFact {
            subject,
            modality: ModalitySlot::SrsWgs,
            allele_uid: snv_uid(pos, alt),
            dosage,
            hom: dosage == 2,
            phased: false,
            written_first: false,
            pass: true,
            gq,
            zero_gq: false,
            somatic: false,
            slot: SlotKind::Germline,
            somatic_vaf: None,
            heteroplasmy: None,
        }),
    ]
}

/// M1: 2 waves with distinct `Fact::Cover` intervals + `Fact::Run` intervals + an uncompacted WAL
/// entry force `rebuild_from_spooled_parts`; folding each wave with `separate_covers` must yield
/// exact `AN` parity with sequential ingest (no AN overcount).
#[tokio::test]
async fn multi_wave_runs_and_covers_with_wal_rebuild_preserve_exact_an() -> Result<(), CoreError> {
    let mut wave_eng = WarptileEngine::init_in_memory(cfg()).await?;
    let mut ref_eng = WarptileEngine::init_in_memory(cfg()).await?;

    let wal_sub = make_germline_sub(CallsetId(1), subj(0, 0), (500, 3_000), None);
    let _ = wave_eng.ingest_callset(wal_sub.clone()).await?;
    let _ = ref_eng.ingest_callset(wal_sub).await?;

    let (win0, s0, sub1, sub2) = (
        WindowId::from_linear_pos(CHR1, POS_A).0,
        SubjectStripeId(0),
        subj(0, 1),
        subj(0, 2),
    );
    let s1 = make_germline_sub(
        CallsetId(2),
        sub1,
        (500, 1_500),
        Some((
            POS_A,
            b"G",
            GenotypeCall::diploid(Some(0), Some(1), false),
            45,
        )),
    );
    let s2 = make_germline_sub(
        CallsetId(3),
        sub2,
        (1_500, 2_500),
        Some((
            POS_B,
            b"C",
            GenotypeCall::diploid(Some(1), Some(1), false),
            50,
        )),
    );
    let w1 = run_cover_wave_facts(s0, sub1, (500, 1_500), POS_A, b"G", 1, 45);
    let w2 = run_cover_wave_facts(s0, sub2, (1_500, 2_500), POS_B, b"C", 2, 50);

    let mut session =
        wave_eng.begin_bulk_window_ingest([meta_of(&s1), meta_of(&s2)], SexKaryotype::XX)?;
    session.enable_wave_spool(None);
    let _ = session
        .start_window_chunk(&mut wave_eng, BTreeMap::from([((s0, win0), w1)]))
        .await?;
    let _ = session
        .start_window_chunk(&mut wave_eng, BTreeMap::from([((s0, win0), w2)]))
        .await?;
    let _ = session
        .finish_with_capsules(
            &mut wave_eng,
            [
                (s1.callset_id, s1.subject, s1.capsule_bytes.clone()),
                (s2.callset_id, s2.subject, s2.capsule_bytes.clone()),
            ],
        )
        .await?;

    let _ = ref_eng.ingest_callset(s1).await?;
    let _ = ref_eng.ingest_callset(s2).await?;
    let _ = ref_eng
        .compact_stripes_batch(&[s0], CompactionOptions { force: true })
        .await?;

    for (pos, alt) in [(POS_A, b"G".as_slice()), (POS_B, b"C".as_slice())] {
        let q = LocusQuery::at(CHR1, pos, VariantClass::Snv).with_allele(snv_uid(pos, alt));
        let an_w = wave_eng.query_locus_an(&q)?;
        assert_eq!(an_w, ref_eng.query_locus_an(&q)?, "AN parity at {pos}");
        assert_eq!(an_w.an.an_total_with_star, 4, "no AN overcount at {pos}");
        assert_eq!(wave_eng.query_carriers(&q)?, ref_eng.query_carriers(&q)?);
    }
    Ok(())
}

fn build_rare_to_common_and_somatic_cohort(
    c_w: &ChaCha20EnvelopeCryptor,
    c_m: &ChaCha20EnvelopeCryptor,
) -> Result<Vec<CallsetSubmission>, CoreError> {
    let mut subs = Vec::with_capacity(609);
    let mut next_cid = 1_u64;
    for i in 0_u16..600 {
        let s = subj(0, i);
        c_w.keyring().provision_subject(s)?;
        c_m.keyring().provision_subject(s)?;
        let gt = if i % 5 == 0 {
            GenotypeCall::diploid(Some(1), Some(1), false)
        } else {
            GenotypeCall::diploid(Some(0), Some(1), true)
        };
        let gq = 31_u8.saturating_add(u8::try_from(i % 60).unwrap_or(0));
        subs.push(make_germline_sub(
            CallsetId(next_cid),
            s,
            (500, 3_000),
            Some((POS_A, b"G", gt, gq)),
        ));
        next_cid += 1;
    }
    for j in 0_u16..9 {
        let mut som = CallsetSubmission::new(
            CallsetId(next_cid),
            subj(0, j * 50),
            ModalitySlot::SrsWgs,
            PartitionKind::SomaticDisjoint,
        );
        next_cid += 1;
        som.capsule_bytes = format!("som-{j}").into_bytes();
        som.records.push(snv_rec(
            POS_B,
            b"T",
            GenotypeCall::diploid(Some(0), Some(1), false),
            44,
            PartitionKind::SomaticDisjoint,
        ));
        subs.push(som);
    }
    Ok(subs)
}

/// M2: Odd wave count (3 waves), rare->common (`k_stripe >= 512`) threshold crossing on unite,
/// somatic calls across waves, and encrypted wave spooling match single-wave monolithic ingest.
#[tokio::test]
async fn three_wave_encrypted_rare_to_common_and_somatic_exact_parity() -> Result<(), CoreError> {
    let dir_w = TempDir::new().unwrap();
    let dir_m = TempDir::new().unwrap();
    let c_w = Arc::new(ChaCha20EnvelopeCryptor::new());
    let c_m = Arc::new(ChaCha20EnvelopeCryptor::new());
    let mut wave_eng = WarptileEngine::open_local(dir_w.path(), cfg())
        .await?
        .with_cryptor(c_w.clone());
    let mut mono_eng = WarptileEngine::open_local(dir_m.path(), cfg())
        .await?
        .with_cryptor(c_m.clone());

    let subs = build_rare_to_common_and_somatic_cohort(&c_w, &c_m)?;
    let min_dp = wave_eng.current_snapshot().policy.min_dp;
    let mut session =
        wave_eng.begin_bulk_window_ingest(subs.iter().map(meta_of), SexKaryotype::XX)?;
    let spool_dir = dir_w.path().join("spool");
    std::fs::create_dir_all(&spool_dir).unwrap();
    session.enable_wave_spool(Some(spool_dir));
    for wave in subs.chunks(203) {
        let mut map: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>> = BTreeMap::new();
        for sub in wave {
            for (win, fact) in derive_callset_facts(sub, min_dp)? {
                map.entry((SubjectStripeId(0), win)).or_default().push(fact);
            }
        }
        let _ = session.start_window_chunk(&mut wave_eng, map).await?;
    }
    let _ = session
        .finish_with_capsules(
            &mut wave_eng,
            subs.iter()
                .map(|s| (s.callset_id, s.subject, s.capsule_bytes.clone())),
        )
        .await?;
    let _ = mono_eng
        .ingest_bulk_and_compact(subs, SexKaryotype::XX)
        .await?;

    let fetches_before = wave_eng.cold_tile_fetches();
    let written = wave_eng.refresh_window_summaries(&|_| Vec::new()).await?;
    assert!(written > 0);
    assert_eq!(wave_eng.cold_tile_fetches(), fetches_before);

    let q_common = LocusQuery::at(CHR1, POS_A, VariantClass::Snv).with_allele(snv_uid(POS_A, b"G"));
    assert_eq!(
        wave_eng.query_locus_an(&q_common)?,
        mono_eng.query_locus_an(&q_common)?
    );
    assert_eq!(wave_eng.query_carriers(&q_common)?.len(), 600);
    assert_eq!(
        wave_eng.query_carriers(&q_common)?,
        mono_eng.query_carriers(&q_common)?
    );
    let q_som = LocusQuery::at(CHR1, POS_B, VariantClass::Snv).with_allele(snv_uid(POS_B, b"T"));
    let som_w = wave_eng.query_locus_an(&q_som)?;
    assert_eq!(som_w.somatic, mono_eng.query_locus_an(&q_som)?.somatic);
    assert_eq!(som_w.somatic.len(), 9);
    Ok(())
}

/// M2: `compact_and_upload_columns` followed by `start_window_chunk` (`Added::Facts`) for the
/// exact same `(stripe, window)` unites cleanly and matches monolithic ingest.
#[tokio::test]
async fn columns_followed_by_facts_in_same_window_match_monolithic() -> Result<(), CoreError> {
    let mut mixed = WarptileEngine::init_in_memory(cfg()).await?;
    let mut mono = WarptileEngine::init_in_memory(cfg()).await?;

    let (s0, win0, uid) = (
        SubjectStripeId(0),
        WindowId::from_linear_pos(CHR1, POS_A).0,
        snv_uid(POS_A, b"G"),
    );
    // `ColumnarWindow` encodes genotype-only calls (gq = 0); pass gq = 0 on `sub0` for exact parity.
    let sub0 = make_germline_sub(
        CallsetId(1),
        subj(0, 0),
        (500, 2_000),
        Some((
            POS_A,
            b"G",
            GenotypeCall::diploid(Some(0), Some(1), false),
            0,
        )),
    );
    let sub1 = make_germline_sub(
        CallsetId(2),
        subj(0, 1),
        (500, 2_000),
        Some((
            POS_A,
            b"G",
            GenotypeCall::diploid(Some(1), Some(1), false),
            50,
        )),
    );

    let mut sub0_bm = warptile_codec::RoaringBitmap::new();
    sub0_bm.add(0);
    let col_win = ColumnarWindow {
        modality: ModalitySlot::SrsWgs,
        columns: vec![CallColumn {
            allele_uid: uid,
            pass: true,
            carriers: Carriers::List(vec![Carrier::new(LocalSubjectId(0), false, false, false)]),
        }],
        shared: vec![SharedFact {
            fact: Fact::Run(BandFact {
                subject: subj(0, 0),
                modality: ModalitySlot::SrsWgs,
                start_0based: 500,
                end_0based_excl: 2_000,
                band: CallabilityBand::Band3HighPass,
            }),
            subjects: sub0_bm,
        }],
        facts: vec![Fact::Cover(CoverFact::new(
            s0,
            ModalitySlot::SrsWgs,
            500,
            2_000,
        ))],
    };

    let min_dp = mixed.current_snapshot().policy.min_dp;
    let sub1_facts: Vec<Fact> = derive_callset_facts(&sub1, min_dp)?
        .into_iter()
        .map(|(_, f)| f)
        .collect();

    let mut session =
        mixed.begin_bulk_window_ingest([meta_of(&sub0), meta_of(&sub1)], SexKaryotype::XX)?;
    session.enable_wave_spool(None);
    let _ = session
        .compact_and_upload_columns(
            &mut mixed,
            BTreeMap::from([((s0, win0), col_win)]),
            BTreeMap::new(),
        )
        .await?;
    let _ = session
        .start_window_chunk(&mut mixed, BTreeMap::from([((s0, win0), sub1_facts)]))
        .await?;
    let _ = session
        .finish_with_capsules(
            &mut mixed,
            [
                (sub0.callset_id, sub0.subject, sub0.capsule_bytes.clone()),
                (sub1.callset_id, sub1.subject, sub1.capsule_bytes.clone()),
            ],
        )
        .await?;
    let _ = mono
        .ingest_bulk_and_compact(vec![sub0, sub1], SexKaryotype::XX)
        .await?;

    let q = LocusQuery::at(CHR1, POS_A, VariantClass::Snv).with_allele(uid);
    assert_eq!(mixed.query_locus_an(&q)?, mono.query_locus_an(&q)?);
    assert_eq!(mixed.query_carriers(&q)?, mono.query_carriers(&q)?);
    Ok(())
}
