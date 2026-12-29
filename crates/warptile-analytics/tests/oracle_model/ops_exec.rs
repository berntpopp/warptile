//! Execution of randomized [`Op`]s against both [`WarptileEngine`] and [`ReferenceOracle`].

use std::collections::BTreeSet;

use warptile_catalog::{
    CallsetSubmission, CompactionOptions, ConsequenceSet, ModalityQcState, PloidyInterval,
    QueryPolicy, WarptileEngine,
};
use warptile_core::{
    AlleleFlags, AssayScope, CallabilityBand, CallsetId, CoreError, GenotypeCall, GlobalSubjectId,
    LogMicroVaf, ModalitySlot, PartitionKind, PloidyException, ReferenceBlockInterval,
    SpanningDeletionInterval, SubthresholdWitness, WindowId,
};

use super::ops::{GermlinePayloadGen, Op, QcToggleGen, SomaticCallGen};
use super::oracle::ReferenceOracle;
use super::{
    CHR1, CHRX, CHRY, ProbeLocus, SnvRecordSpec, TRACKED_FIELDS, Universe, build_snv_record,
    make_del_uid, modality_from_idx,
};

/// Executes one [`Op`] on both `engine` and `oracle`, asserting immediate return invariants.
pub async fn apply_op(
    engine: &mut WarptileEngine,
    oracle: &mut ReferenceOracle,
    op: &Op,
    universe: &Universe,
    next_callset_id: &mut u64,
) {
    match op {
        Op::IngestOrReplaceGermline {
            subject_idx,
            modality_idx,
            payload,
        } => {
            let sub = build_germline_submission(
                alloc_callset_id(next_callset_id),
                universe.subjects[*subject_idx % universe.subjects.len()],
                modality_from_idx(*modality_idx),
                payload,
                universe,
            );
            exec_ingest_or_replace(engine, oracle, sub).await;
        }
        Op::IngestOrReplaceSomatic {
            subject_idx,
            modality_idx,
            calls,
            attach_decoy_germline_fields,
        } => {
            let sub = build_somatic_submission(
                alloc_callset_id(next_callset_id),
                universe.subjects[*subject_idx % universe.subjects.len()],
                modality_from_idx(*modality_idx),
                calls,
                *attach_decoy_germline_fields,
                universe,
            );
            exec_ingest_or_replace(engine, oracle, sub).await;
        }
        Op::SwapDetachedColumn {
            tile_idx,
            field_idx,
            payload,
        } => exec_swap_column(engine, oracle, universe, *tile_idx, *field_idx, payload).await,
        Op::CompactStripe { stripe_idx, force } => {
            exec_compact_stripe(engine, oracle, universe, *stripe_idx, *force).await;
        }
        Op::WriteSummaries => {
            for stripe_idx in 0..universe.stripes.len() {
                exec_compact_stripe(engine, oracle, universe, stripe_idx, true).await;
            }
            engine
                .refresh_window_summaries(&|window| universe.listed_alleles(window))
                .await
                .expect("refresh_window_summaries");
        }
        Op::Flush => {
            engine.flush().await.expect("flush");
        }
        other => apply_sync_op(engine, oracle, other, universe),
    }
}

fn apply_sync_op(
    engine: &mut WarptileEngine,
    oracle: &mut ReferenceOracle,
    op: &Op,
    universe: &Universe,
) {
    match op {
        Op::SetKaryotype {
            subject_idx,
            karyotype,
        } => {
            let subject = universe.subjects[*subject_idx % universe.subjects.len()];
            let result = engine.register_subject_karyotype(subject, *karyotype);
            assert_eq!(result.is_err(), oracle.shredded.contains(&subject));
            if result.is_ok() {
                oracle.register_subject_karyotype(subject, *karyotype);
            }
        }
        Op::DeleteCallset {
            subject_idx,
            modality_idx,
            somatic,
        } => exec_delete(
            engine,
            oracle,
            universe,
            *subject_idx,
            *modality_idx,
            *somatic,
        ),
        Op::ShredSubject { subject_idx } => {
            let subject = universe.subjects[*subject_idx % universe.subjects.len()];
            let eng_newly = engine.shred_subject(subject).expect("shred_subject");
            let orc_newly = oracle.shred_subject(subject);
            assert_eq!(
                eng_newly, orc_newly,
                "shred_subject newly_shredded mismatch"
            );
        }
        Op::SetAssayScope {
            modality_idx,
            scope_kind,
        } => {
            let modality = modality_from_idx(*modality_idx);
            let scope = scope_from_kind(*scope_kind);
            engine.set_assay_scope(modality, scope.clone());
            oracle.set_assay_scope(modality, scope);
        }
        Op::SetModalitySiteQc(toggle) => {
            let window = universe.windows[toggle.window_idx % universe.windows.len()];
            let modality = modality_from_idx(toggle.modality_idx);
            let qc = build_qc_state(window, toggle, universe);
            engine.set_modality_site_qc(window, modality, qc.clone());
            oracle.set_modality_site_qc(window, modality, qc);
        }
        Op::SetQueryPolicy {
            min_ref_band,
            min_dp,
        } => {
            let policy = QueryPolicy {
                min_ref_band: *min_ref_band,
                min_dp: *min_dp,
            };
            engine.set_query_policy(policy);
            oracle.set_query_policy(policy);
        }
        Op::SetAlleleConsequence {
            locus_idx,
            alt_idx,
            consequence_mask,
        } => exec_set_consequence(
            engine,
            oracle,
            universe,
            *locus_idx,
            *alt_idx,
            *consequence_mask,
        ),
        _ => unreachable!("async ops handled in apply_op"),
    }
}

fn exec_delete(
    engine: &mut WarptileEngine,
    oracle: &mut ReferenceOracle,
    universe: &Universe,
    subject_idx: usize,
    modality_idx: usize,
    somatic: bool,
) {
    let subject = universe.subjects[subject_idx % universe.subjects.len()];
    let modality = modality_from_idx(modality_idx);
    let partition = if somatic {
        PartitionKind::SomaticDisjoint
    } else {
        PartitionKind::GermlineDiploid
    };
    if let Some(cid) = oracle.active_callset_id(subject, modality, partition) {
        engine.delete_callset(cid).expect("delete_callset");
        oracle.delete_callset(cid);
    }
}

async fn exec_swap_column(
    engine: &mut WarptileEngine,
    oracle: &mut ReferenceOracle,
    universe: &Universe,
    tile_idx: usize,
    field_idx: usize,
    payload: &[u8],
) {
    let tiles = universe.tracked_super_tiles();
    let tile = tiles[tile_idx % tiles.len()];
    let field = TRACKED_FIELDS[field_idx % TRACKED_FIELDS.len()];
    let name = format!("COL_{}", field.0);
    let ver_ref = engine
        .swap_detached_column(tile, field, &name, payload)
        .await
        .expect("swap_detached_column");
    let expected_ver = oracle.swap_detached_column(tile, field, payload);
    assert_eq!(
        ver_ref.version, expected_ver,
        "detached column version mismatch"
    );
}

fn exec_set_consequence(
    engine: &mut WarptileEngine,
    oracle: &mut ReferenceOracle,
    universe: &Universe,
    locus_idx: usize,
    alt_idx: u8,
    consequence_mask: u16,
) {
    let locus = universe.loci[locus_idx % universe.loci.len()];
    let allele = locus.allele(alt_idx % 2);
    let set = ConsequenceSet::from_bits_truncate(consequence_mask);
    engine
        .set_allele_consequence(allele, set)
        .expect("set_allele_consequence");
    oracle.set_allele_consequence(allele, set);
}

async fn exec_compact_stripe(
    engine: &mut WarptileEngine,
    oracle: &mut ReferenceOracle,
    universe: &Universe,
    stripe_idx: usize,
    force: bool,
) {
    let stripe = universe.stripes[stripe_idx % universe.stripes.len()];
    let opts = CompactionOptions { force };
    let eng_res = engine
        .compact_stripe(stripe, opts)
        .await
        .expect("compact_stripe");
    let orc_gen = oracle.compact_stripe(stripe, opts);
    assert_eq!(
        eng_res.as_ref().map(|r| r.generation),
        orc_gen,
        "compact_stripe decision/generation mismatch for stripe {}",
        stripe.0
    );
    for &s in &universe.stripes {
        assert_eq!(
            engine.stripe_generation(s),
            oracle.stripe_generation(s),
            "sibling/target stripe {} generation mismatch",
            s.0
        );
    }
}

async fn exec_ingest_or_replace(
    engine: &mut WarptileEngine,
    oracle: &mut ReferenceOracle,
    sub: CallsetSubmission,
) {
    let subject = sub.subject;
    if oracle.shredded.contains(&subject) {
        let err = engine.ingest_callset(sub).await.unwrap_err();
        assert!(
            matches!(err, CoreError::CryptoShredded(s) if s == subject),
            "expected CryptoShredded({subject}), got {err:?}"
        );
        return;
    }
    if let Some(old_id) = oracle.active_callset_id(subject, sub.modality, sub.partition) {
        engine
            .replace_callset(old_id, sub.clone())
            .await
            .expect("replace_callset");
        oracle.replace_callset(old_id, &sub);
    } else {
        engine
            .ingest_callset(sub.clone())
            .await
            .expect("ingest_callset");
        oracle.ingest_callset(&sub);
    }
}

pub const fn alloc_callset_id(next: &mut u64) -> CallsetId {
    let id = *next;
    *next += 1;
    CallsetId(id)
}

const fn span_bounds(span_kind: u8) -> (u32, u32) {
    match span_kind % 8 {
        0 => (4_995, 5_010),     // Window 0 non-PAR
        1 => (65_525, 65_535),   // Window 0 PAR near boundary
        2 => (65_531, 65_545),   // Boundary-crossing Window 0 -> 1
        3 => (65_536, 70_020),   // Window 1 crossing PAR -> non-PAR
        4 => (131_068, 131_080), // Boundary-crossing Window 1 -> 2
        5 => (65_531, 131_080),  // Multi-window 0 -> 1 -> 2
        6 => (4_995, 70_020),    // Wide Window 0 -> 1 covering PAR & non-PAR
        _ => (4_995, 131_085),   // Full 3-window span 0 -> 1 -> 2
    }
}

pub fn build_germline_submission(
    callset_id: CallsetId,
    subject: GlobalSubjectId,
    modality: ModalitySlot,
    payload: &GermlinePayloadGen,
    universe: &Universe,
) -> CallsetSubmission {
    let mut sub = CallsetSubmission::new(
        callset_id,
        subject,
        modality,
        PartitionKind::GermlineDiploid,
    );
    sub.capsule_bytes = format!(
        "warp-germ-{}-{}-m{}",
        callset_id.0,
        subject.0,
        modality.as_u8()
    )
    .into_bytes();

    let mut seen_alleles = BTreeSet::new();
    for r in &payload.records {
        let locus = universe.loci[r.locus_idx % universe.loci.len()];
        let alt_idx = r.alt_idx % 3;
        if !seen_alleles.insert((locus.contig, locus.pos_0based, alt_idx)) {
            continue;
        }
        let (gt, dp, alt_depth) = r.gt.to_genotype_and_depth();
        let is_star = alt_idx == 2;
        let mut record = build_snv_record(&SnvRecordSpec {
            contig: locus.contig,
            pos_0based: locus.pos_0based,
            alt: if is_star {
                b"*"
            } else {
                ProbeLocus::alt_bases(alt_idx)
            },
            gt,
            partition: PartitionKind::GermlineDiploid,
            pass: r.pass,
            gq: r.gq,
            dp,
            alt_depth,
            somatic_vaf: None,
            ploidy_override: r.ploidy_override,
        });
        if is_star {
            record.flags = AlleleFlags::IS_SPANNING_DEL_STAR;
        }
        sub.records.push(record);
    }

    let contigs = [CHR1, CHRX, CHRY];
    for b in &payload.ref_blocks {
        let contig = contigs[b.contig_idx % contigs.len()];
        let (start_0based, end_0based_excl) = span_bounds(b.span_kind);
        sub.ref_blocks.push(ReferenceBlockInterval {
            contig,
            start_0based,
            end_0based_excl,
            band: b.band,
            min_dp: 20,
            min_gq: 30,
            attrs: warptile_core::RefBlockAttrs::default(),
        });
    }

    for s in &payload.stars {
        let contig = contigs[s.contig_idx % contigs.len()];
        let (start_0based, end_0based_excl) = span_bounds(s.span_kind);
        let anchor_pos = start_0based.saturating_sub(1);
        let ref_len = end_0based_excl.saturating_sub(anchor_pos).max(2);
        sub.spanning_deletions.push(SpanningDeletionInterval {
            contig,
            start_0based,
            end_0based_excl,
            is_hom: s.is_hom,
            origin_allele: make_del_uid(contig, anchor_pos, ref_len),
            called_ploidy: None,
        });
    }

    for w in &payload.witnesses {
        let locus = universe.loci[w.locus_idx % universe.loci.len()];
        sub.witnesses.push(SubthresholdWitness {
            allele_uid: locus.allele(w.alt_idx % 2),
            contig: locus.contig,
            pos_0based: locus.pos_0based,
            ad_alt: w.ad_alt,
            dp: w.dp,
            vaf_bps: w.vaf_bps,
        });
    }

    for p in &payload.ploidy_exceptions {
        let contig = contigs[p.contig_idx % contigs.len()];
        let (start_0based, end_0based_excl) = span_bounds(p.span_kind);
        sub.ploidy_exceptions.push(PloidyInterval {
            contig,
            start_0based,
            end_0based_excl,
            exception: p.exception,
        });
    }
    sub
}

pub fn build_somatic_submission(
    callset_id: CallsetId,
    subject: GlobalSubjectId,
    modality: ModalitySlot,
    calls: &[SomaticCallGen],
    attach_decoy: bool,
    universe: &Universe,
) -> CallsetSubmission {
    let mut sub = CallsetSubmission::new(
        callset_id,
        subject,
        modality,
        PartitionKind::SomaticDisjoint,
    );
    sub.capsule_bytes = format!(
        "warp-som-{}-{}-m{}",
        callset_id.0,
        subject.0,
        modality.as_u8()
    )
    .into_bytes();

    let mut seen = BTreeSet::new();
    for c in calls {
        let locus = universe.loci[c.locus_idx % universe.loci.len()];
        let alt_idx = c.alt_idx % 2;
        if !seen.insert((locus.contig, locus.pos_0based, alt_idx)) {
            continue;
        }
        sub.records.push(build_snv_record(&SnvRecordSpec {
            contig: locus.contig,
            pos_0based: locus.pos_0based,
            alt: ProbeLocus::alt_bases(alt_idx),
            gt: GenotypeCall::diploid(Some(0), Some(1), false),
            partition: PartitionKind::SomaticDisjoint,
            pass: true,
            gq: 40,
            dp: 100,
            alt_depth: Some(5),
            somatic_vaf: Some(LogMicroVaf(c.vaf_byte.max(1))),
            ploidy_override: None,
        }));
    }

    if attach_decoy {
        let locus = universe.loci[0];
        sub.ref_blocks.push(ReferenceBlockInterval {
            contig: CHR1,
            start_0based: 4_990,
            end_0based_excl: 131_090,
            band: CallabilityBand::Band3HighPass,
            min_dp: 50,
            min_gq: 50,
            attrs: warptile_core::RefBlockAttrs::default(),
        });
        sub.spanning_deletions.push(SpanningDeletionInterval {
            contig: CHR1,
            start_0based: 65_530,
            end_0based_excl: 65_545,
            is_hom: true,
            origin_allele: make_del_uid(CHR1, 65_529, 16),
            called_ploidy: None,
        });
        sub.witnesses.push(SubthresholdWitness {
            allele_uid: locus.alt_c,
            contig: locus.contig,
            pos_0based: locus.pos_0based,
            ad_alt: 4,
            dp: 100,
            vaf_bps: 400,
        });
        sub.ploidy_exceptions.push(PloidyInterval {
            contig: CHR1,
            start_0based: 4_990,
            end_0based_excl: 131_090,
            exception: PloidyException::ZeroCopy,
        });
    }
    sub
}

fn scope_from_kind(kind: u8) -> AssayScope {
    match kind % 5 {
        0 => AssayScope::FullGenome,
        1 => AssayScope::Empty,
        2 => AssayScope::Intervals(vec![(CHR1, 4_990, 65_535), (CHRX, 4_990, 65_535)]),
        3 => AssayScope::Intervals(vec![(CHR1, 65_530, 131_080), (CHRX, 65_530, 70_020)]),
        _ => AssayScope::Intervals(vec![
            (CHR1, 4_995, 5_005),
            (CHR1, 65_538, 65_545),
            (CHRY, 65_525, 70_020),
        ]),
    }
}

fn build_qc_state(window: WindowId, toggle: &QcToggleGen, universe: &Universe) -> ModalityQcState {
    let mut qc = ModalityQcState::default();
    let win_loci: Vec<u32> = universe
        .loci
        .iter()
        .filter(|l| WindowId::from_linear_pos(l.contig, l.pos_0based).0 == window)
        .map(|l| l.pos_0based)
        .collect();
    for (bit, &pos) in win_loci.iter().enumerate() {
        let mask = 1_u8 << (bit % 8);
        if (toggle.mappability_fail_mask & mask) != 0 {
            qc.mappability_fail.push((pos, pos + 1));
        }
        if (toggle.site_fail_mask & mask) != 0 {
            qc.site_fail.insert(pos);
        }
        if (toggle.resolution_pass_mask & mask) != 0 {
            qc.resolution_pass.insert(pos);
        }
    }
    qc
}
