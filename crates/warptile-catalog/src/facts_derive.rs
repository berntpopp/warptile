//! Derivation of window-clipped facts from [`CallsetSubmission`]s and coordinate helpers.
//!
//! Derivation rules (exact, relied upon by the differential oracle):
//!
//! - Records anchored on a graph snarl are capsule-only (no locus-indexed fact).
//! - Records flagged `IS_SPANNING_DEL_STAR` are skipped (`*` is carried by spanning intervals).
//! - With `idx = max(source_alt_index, 1)`, `dosage = gt.alt_dosage_for(idx)`. A record with
//!   `dosage > 0` yields a [`CallFact`] in the window of its anchor start.
//! - A fully called `0/0` record yields a 1-bp [`BandFact`] with
//!   `CallabilityBand::from_gq_dp(gq, dp, min_dp)`, plus a [`WitnessFact`] when `alt_depth`
//!   qualifies (`AD_alt >= 2` or `VAF >= 3%`).
//! - Somatic callsets contribute **only** call facts (never callability, `*`, witnesses, ploidy).
//! - Intervals are split at `64 kb` window boundaries (boundary-crossing deletions/bands).

use std::collections::BTreeSet;

use warptile_core::{
    AlleleFlags, AlleleUid, CallabilityBand, CapsuleVariantRecord, ContigId, CoreError,
    GlobalSubjectId, LocusAnchor, ModalitySlot, PartitionKind, PloidyException,
    SubthresholdWitness, WINDOW_SIZE_BP, WindowId,
};

use crate::facts::{
    BandFact, CallFact, Fact, PloidyFact, SlotKind, StarFact, WindowFact, WitnessFact,
};
use crate::model::CallsetSubmission;

/// Window size in base pairs (re-exported for interval arithmetic callers).
pub const WINDOW_BP: u32 = WINDOW_SIZE_BP;

/// Returns `true` if half-open `[start, end)` contains `pos`.
#[must_use]
pub const fn covers(start: u32, end: u32, pos: u32) -> bool {
    start <= pos && pos < end
}

/// Splits half-open `[start, end)` on `contig` at `64 kb` window boundaries.
///
/// # Errors
/// Returns [`CoreError::InvalidInterval`] if `start >= end`.
pub fn split_by_window(
    contig: ContigId,
    start: u32,
    end: u32,
) -> Result<Vec<(WindowId, u32, u32)>, CoreError> {
    if start >= end {
        return Err(CoreError::InvalidInterval { start, end });
    }
    let mut out = Vec::new();
    let mut cursor = start;
    while cursor < end {
        let (window, _) = WindowId::from_linear_pos(contig, cursor);
        let win_end = window.end_pos_0based().min(u64::from(end));
        let piece_end = u32::try_from(win_end).unwrap_or(end);
        out.push((window, cursor, piece_end));
        if piece_end <= cursor {
            break;
        }
        cursor = piece_end;
    }
    Ok(out)
}

/// Decodes the linear `(contig, start, span)` locus embedded in an [`AlleleUid`] sort key.
///
/// Returns `None` for graph-snarl alleles.
#[must_use]
pub fn allele_linear_locus(uid: &AlleleUid) -> Option<(ContigId, u32, u32)> {
    let key = &uid.anchor_sort_key;
    let be_u16 = |r: std::ops::Range<usize>| -> Option<u16> {
        Some(u16::from_be_bytes(key.get(r)?.try_into().ok()?))
    };
    let be_u32 = |r: std::ops::Range<usize>| -> Option<u32> {
        Some(u32::from_be_bytes(key.get(r)?.try_into().ok()?))
    };
    match key.first()? {
        1 => Some((ContigId(be_u16(1..3)?), be_u32(4..8)?, be_u32(8..12)?)),
        3 => {
            let start = be_u32(3..7)?;
            let end = be_u32(7..11)?;
            Some((ContigId(be_u16(1..3)?), start, end.checked_sub(start)?))
        }
        _ => None,
    }
}

/// Linear `(contig, start, span)` of a record anchor (`None` for graph snarls).
#[must_use]
pub const fn record_locus(record: &CapsuleVariantRecord) -> Option<(ContigId, u32, u32)> {
    match record.anchor {
        LocusAnchor::Linear {
            contig,
            pos_0based,
            ref_len,
        } => Some((contig, pos_0based, ref_len)),
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            end_0based,
            ..
        } => Some((
            contig,
            start_0based,
            end_0based.saturating_sub(start_0based),
        )),
        LocusAnchor::GraphSnarl { .. } => None,
    }
}

/// Derives the window-clipped fact set of a callset submission (see module docs).
///
/// # Errors
/// Returns [`CoreError::InvalidInterval`] for empty intervals or [`CoreError::InvalidAllele`] if a
/// record's `AlleleUid` does not encode its anchor locus.
pub fn derive_callset_facts(
    sub: &CallsetSubmission,
    min_dp: u32,
) -> Result<BTreeSet<WindowFact>, CoreError> {
    let slot = SlotKind::of(sub.partition);
    let germline = slot == SlotKind::Germline;
    let mut facts = BTreeSet::new();
    for record in &sub.records {
        derive_record(sub, record, min_dp, &mut facts)?;
    }
    if !germline {
        return Ok(facts);
    }
    let (subject, modality) = (sub.subject, sub.modality);
    for block in &sub.ref_blocks {
        for (w, s, e) in split_by_window(block.contig, block.start_0based, block.end_0based_excl)? {
            let fact = BandFact {
                subject,
                modality,
                start_0based: s,
                end_0based_excl: e,
                band: block.band,
            };
            facts.insert((w, Fact::Band(fact)));
        }
    }
    for del in &sub.spanning_deletions {
        for (w, s, e) in split_by_window(del.contig, del.start_0based, del.end_0based_excl)? {
            let fact = StarFact {
                subject,
                modality,
                start_0based: s,
                end_0based_excl: e,
                is_hom: del.is_hom,
                origin_allele: del.origin_allele,
            };
            facts.insert((w, Fact::Star(fact)));
        }
    }
    for wit in &sub.witnesses {
        if SubthresholdWitness::qualifies(wit.ad_alt, wit.vaf_bps) {
            let (w, _) = WindowId::from_linear_pos(wit.contig, wit.pos_0based);
            facts.insert((w, Fact::Witness(witness_fact(subject, modality, wit))));
        }
    }
    for p in &sub.ploidy_exceptions {
        insert_ploidy(
            &mut facts,
            sub,
            p.contig,
            p.start_0based,
            p.end_0based_excl,
            p.exception,
        )?;
    }
    Ok(facts)
}

const fn witness_fact(
    subject: GlobalSubjectId,
    modality: ModalitySlot,
    w: &SubthresholdWitness,
) -> WitnessFact {
    WitnessFact {
        subject,
        modality,
        allele_uid: w.allele_uid,
        contig: w.contig,
        pos_0based: w.pos_0based,
        ad_alt: w.ad_alt,
        dp: w.dp,
        vaf_bps: w.vaf_bps,
    }
}

fn insert_ploidy(
    facts: &mut BTreeSet<WindowFact>,
    sub: &CallsetSubmission,
    contig: ContigId,
    start: u32,
    end: u32,
    exception: PloidyException,
) -> Result<(), CoreError> {
    for (w, s, e) in split_by_window(contig, start, end)? {
        let fact = PloidyFact {
            subject: sub.subject,
            modality: sub.modality,
            start_0based: s,
            end_0based_excl: e,
            copies: exception.copy_count(),
        };
        facts.insert((w, Fact::Ploidy(fact)));
    }
    Ok(())
}

fn derive_record(
    sub: &CallsetSubmission,
    rec: &CapsuleVariantRecord,
    min_dp: u32,
    facts: &mut BTreeSet<WindowFact>,
) -> Result<(), CoreError> {
    let Some((contig, pos, span)) = record_locus(rec) else {
        return Ok(());
    };
    if rec.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR) {
        return Ok(());
    }
    if allele_linear_locus(&rec.allele_uid) != Some((contig, pos, span)) {
        return Err(CoreError::InvalidAllele(format!(
            "AlleleUid does not encode record anchor {}:{pos}+{span}",
            contig.0
        )));
    }
    let slot = SlotKind::of(sub.partition);
    let (window, _) = WindowId::from_linear_pos(contig, pos);
    let idx = rec.source_alt_index.max(1);
    let dosage = rec.gt.alt_dosage_for(idx);
    if dosage > 0 {
        let fact = CallFact {
            allele_uid: rec.allele_uid,
            subject: sub.subject,
            modality: sub.modality,
            slot,
            dosage,
            hom: rec.gt.is_hom_alt(idx),
            phased: rec.gt.phased || rec.phase.phased,
            pass: rec.filter.iter().all(|f| f == "PASS"),
            gq: rec.gq,
            somatic: slot == SlotKind::Somatic || rec.partition == PartitionKind::SomaticDisjoint,
            somatic_vaf: rec.somatic_vaf,
            heteroplasmy: rec.heteroplasmy,
        };
        facts.insert((window, Fact::Call(fact)));
    }
    if slot == SlotKind::Somatic {
        return Ok(());
    }
    let fully_called = usize::from(rec.gt.called_ploidy()) == rec.gt.alleles.len();
    if dosage == 0 && fully_called && rec.gt.is_hom_ref() {
        let band = CallabilityBand::from_gq_dp(rec.gq, rec.dp, min_dp);
        let end = pos.checked_add(1).ok_or(CoreError::InvalidInterval {
            start: pos,
            end: pos,
        })?;
        let fact = BandFact {
            subject: sub.subject,
            modality: sub.modality,
            start_0based: pos,
            end_0based_excl: end,
            band,
        };
        facts.insert((window, Fact::Band(fact)));
        if let Some(w) = record_witness(rec, contig, pos) {
            facts.insert((
                window,
                Fact::Witness(witness_fact(sub.subject, sub.modality, &w)),
            ));
        }
    }
    if let Some(exception) = rec.ploidy_override {
        let end = pos.saturating_add(span.max(1)).max(pos.saturating_add(1));
        insert_ploidy(facts, sub, contig, pos, end, exception)?;
    }
    Ok(())
}

fn record_witness(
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
