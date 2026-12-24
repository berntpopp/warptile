//! Zero-clone callset delta derivation matching [`warptile_capsule::CapsuleDiffer::diff_insert`]
//! algebra identically while avoiding intermediate `CapsuleVariantRecord` clones and canonical
//! byte-key heap allocations.

use std::collections::{BTreeSet, HashMap};

use warptile_capsule::{GRAPH_CONTIG, linear_spanning_deletion};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CapsuleVariantRecord, ContigId,
    CoreError, LocusAnchor, PartitionKind, SpanningDeletionInterval, SubthresholdWitness,
    WINDOW_SIZE_BP, WindowId,
};

use crate::facts::{
    BandFact, CallFact, Fact, PloidyFact, SlotKind, StarFact, WindowFact, WitnessFact,
    allele_linear_locus, explicit_star_origin, record_locus, split_by_window,
};
use crate::model::{CallsetSubmission, PloidyInterval};

/// Derives the window-clipped fact set of `sub` with exact parity to
/// [`warptile_capsule::CapsuleDiffer::diff_insert`] (plus window-clipped explicit
/// `PloidyException`s) and zero intermediate record cloning.
///
/// # Errors
/// Returns [`CoreError::InvalidInterval`] for empty/inverted intervals or
/// [`CoreError::InvalidAllele`] if a linear record's `AlleleUid` disagrees with its anchor.
#[expect(
    clippy::too_many_lines,
    reason = "cohesive zero-clone fact derivation over records, ref_blocks, spans, witnesses, ploidy"
)]
pub fn derive_callset_facts(
    sub: &CallsetSubmission,
    min_dp: u32,
) -> Result<BTreeSet<WindowFact>, CoreError> {
    let slot = SlotKind::of(sub.partition);
    let germline = slot == SlotKind::Germline;
    let mut facts: BTreeSet<WindowFact> = BTreeSet::new();
    let mut records_by_uid: HashMap<AlleleUid, &CapsuleVariantRecord> =
        if germline && !sub.spanning_deletions.is_empty() {
            HashMap::with_capacity(sub.records.len())
        } else {
            HashMap::new()
        };
    let mut ploidy_intervals: Vec<PloidyInterval> = if germline {
        sub.ploidy_exceptions.clone()
    } else {
        Vec::new()
    };

    for rec in &sub.records {
        let is_star = rec.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR);
        if !sub.spanning_deletions.is_empty() && germline {
            records_by_uid.entry(rec.allele_uid).or_insert(rec);
        }
        let alt = rec.source_alt_index.max(1);
        let dosage = rec.gt.alt_dosage_for(alt);
        if let Some((contig, pos, span)) = record_locus(rec) {
            if allele_linear_locus(&rec.allele_uid) != Some((contig, pos, span)) {
                return Err(CoreError::InvalidAllele(format!(
                    "AlleleUid does not encode record anchor {}:{pos}+{span}",
                    contig.0
                )));
            }
            let fully_called = usize::from(rec.gt.called_ploidy()) == rec.gt.alleles.len();
            if germline && dosage == 0 && fully_called && rec.gt.is_hom_ref() {
                let end = pos.checked_add(1).ok_or(CoreError::InvalidInterval {
                    start: pos,
                    end: pos,
                })?;
                let band = CallabilityBand::from_gq_dp(rec.gq, rec.dp, min_dp);
                for (w, s, e) in split_by_window(contig, pos, end)? {
                    facts.insert((
                        w,
                        Fact::Band(BandFact {
                            subject: sub.subject,
                            modality: sub.modality,
                            start_0based: s,
                            end_0based_excl: e,
                            band,
                        }),
                    ));
                }
                if !is_star && let Some(w) = synthesize_record_witness(rec, contig, pos) {
                    insert_witness_fact(&mut facts, sub, w);
                }
            }
            if germline && let Some(exception) = rec.ploidy_override {
                let end = pos.saturating_add(span.max(1)).max(pos.saturating_add(1));
                ploidy_intervals.push(PloidyInterval {
                    contig,
                    start_0based: pos,
                    end_0based_excl: end,
                    exception,
                });
            }
        }

        if is_star {
            if germline {
                insert_explicit_star(&mut facts, sub, rec);
            }
            continue;
        }
        let has_fractional_signal = rec.somatic_vaf.is_some() || rec.heteroplasmy.is_some();
        if dosage > 0 || has_fractional_signal {
            let partition = if germline {
                rec.partition
            } else {
                PartitionKind::SomaticDisjoint
            };
            let is_hom = dosage > 0 && rec.gt.is_hom_alt(alt);
            let phased = rec.gt.phased || rec.phase.phased;
            let pass = record_passes_filter(&rec.filter);
            let window = anchor_window(&rec.anchor);
            facts.insert((
                window,
                Fact::Call(CallFact {
                    allele_uid: rec.allele_uid,
                    subject: sub.subject,
                    modality: sub.modality,
                    slot,
                    dosage,
                    hom: is_hom,
                    phased,
                    pass,
                    gq: rec.gq,
                    somatic: partition == PartitionKind::SomaticDisjoint,
                    somatic_vaf: rec.somatic_vaf,
                    heteroplasmy: rec.heteroplasmy,
                }),
            ));
        }
    }

    if germline {
        for block in &sub.ref_blocks {
            for (w, s, e) in
                split_by_window(block.contig, block.start_0based, block.end_0based_excl)?
            {
                facts.insert((
                    w,
                    Fact::Band(BandFact {
                        subject: sub.subject,
                        modality: sub.modality,
                        start_0based: s,
                        end_0based_excl: e,
                        band: block.band,
                    }),
                ));
            }
        }
        for &raw_del in &sub.spanning_deletions {
            if raw_del.start_0based >= raw_del.end_0based_excl {
                return Err(CoreError::InvalidInterval {
                    start: raw_del.start_0based,
                    end: raw_del.end_0based_excl,
                });
            }
            let del = normalize_stored_span(raw_del, &records_by_uid);
            for (w, s, e) in split_by_window(del.contig, del.start_0based, del.end_0based_excl)? {
                facts.insert((
                    w,
                    Fact::Star(StarFact {
                        subject: sub.subject,
                        modality: sub.modality,
                        start_0based: s,
                        end_0based_excl: e,
                        is_hom: del.is_hom,
                        origin_allele: del.origin_allele,
                    }),
                ));
            }
        }
        for &wit in &sub.witnesses {
            if SubthresholdWitness::qualifies(wit.ad_alt, wit.vaf_bps) {
                insert_witness_fact(&mut facts, sub, wit);
            }
        }
        for p in &ploidy_intervals {
            for (w, s, e) in split_by_window(p.contig, p.start_0based, p.end_0based_excl)? {
                facts.insert((
                    w,
                    Fact::Ploidy(PloidyFact {
                        subject: sub.subject,
                        modality: sub.modality,
                        start_0based: s,
                        end_0based_excl: e,
                        copies: p.exception.copy_count(),
                    }),
                ));
            }
        }
    }
    Ok(facts)
}

/// Records the `*` copies written in a genotype. They are observed alleles, so they are kept apart
/// from the `*` inferred from an upstream deletion.
fn insert_explicit_star(
    facts: &mut BTreeSet<WindowFact>,
    sub: &CallsetSubmission,
    rec: &CapsuleVariantRecord,
) {
    let alt = rec.source_alt_index.max(1);
    let dosage = rec.gt.alt_dosage_for(alt);
    let Some((contig, pos, _)) = record_locus(rec) else {
        return;
    };
    if dosage == 0 {
        return;
    }
    facts.insert((
        WindowId::from_linear_pos(contig, pos).0,
        Fact::Star(StarFact {
            subject: sub.subject,
            modality: sub.modality,
            start_0based: pos,
            end_0based_excl: pos.saturating_add(1),
            is_hom: dosage >= 2,
            origin_allele: explicit_star_origin(contig, pos),
        }),
    ));
}

fn insert_witness_fact(
    facts: &mut BTreeSet<WindowFact>,
    sub: &CallsetSubmission,
    w: SubthresholdWitness,
) {
    let win = WindowId::from_linear_pos(w.contig, w.pos_0based).0;
    facts.insert((
        win,
        Fact::Witness(WitnessFact {
            subject: sub.subject,
            modality: sub.modality,
            allele_uid: w.allele_uid,
            contig: w.contig,
            pos_0based: w.pos_0based,
            ad_alt: w.ad_alt,
            dp: w.dp,
            vaf_bps: w.vaf_bps,
        }),
    ));
}

fn record_passes_filter(filter: &[String]) -> bool {
    filter.is_empty() || filter.iter().all(|f| f == "PASS")
}

fn anchor_window(anchor: &LocusAnchor) -> WindowId {
    match anchor {
        LocusAnchor::Linear {
            contig, pos_0based, ..
        } => WindowId::from_linear_pos(*contig, *pos_0based).0,
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            ..
        } => WindowId::from_linear_pos(*contig, *start_0based).0,
        LocusAnchor::GraphSnarl { start_node_id, .. } => WindowId {
            contig: GRAPH_CONTIG,
            window_idx: u32::try_from(start_node_id / u64::from(WINDOW_SIZE_BP))
                .unwrap_or(u32::MAX),
        },
    }
}

fn normalize_stored_span(
    span: SpanningDeletionInterval,
    records_by_uid: &HashMap<AlleleUid, &CapsuleVariantRecord>,
) -> SpanningDeletionInterval {
    let Some(rec) = records_by_uid.get(&span.origin_allele).copied() else {
        return span;
    };
    let (
        LocusAnchor::Linear {
            contig, pos_0based, ..
        },
        AllelePayload::LinearAlt {
            ref_bases,
            alt_bases,
        },
    ) = (&rec.anchor, &rec.payload)
    else {
        return span;
    };
    if *contig != span.contig || alt_bases.first() == Some(&b'<') || alt_bases == b"*" {
        return span;
    }
    let raw_ref_u32 = u32::try_from(ref_bases.len()).unwrap_or(u32::MAX);
    let was_naive_untrimmed = span.start_0based == pos_0based.saturating_add(1)
        && span.end_0based_excl == pos_0based.saturating_add(raw_ref_u32);
    if !was_naive_untrimmed {
        return span;
    }
    linear_spanning_deletion(
        span.contig,
        *pos_0based,
        ref_bases,
        alt_bases,
        span.is_hom,
        span.origin_allele,
    )
    .unwrap_or(span)
}

fn synthesize_record_witness(
    rec: &CapsuleVariantRecord,
    contig: ContigId,
    pos: u32,
) -> Option<SubthresholdWitness> {
    let alt = rec.alt_depth?;
    let vaf = if rec.dp == 0 {
        0
    } else {
        (u64::from(alt).saturating_mul(10_000) / u64::from(rec.dp)).min(u64::from(u16::MAX))
    };
    let ad_alt = u16::try_from(alt).unwrap_or(u16::MAX);
    let vaf_bps = u16::try_from(vaf).unwrap_or(u16::MAX);
    SubthresholdWitness::qualifies(ad_alt, vaf_bps).then(|| SubthresholdWitness {
        allele_uid: rec.allele_uid,
        contig,
        pos_0based: pos,
        ad_alt,
        dp: u16::try_from(rec.dp).unwrap_or(u16::MAX),
        vaf_bps,
    })
}
