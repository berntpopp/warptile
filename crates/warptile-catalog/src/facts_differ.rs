//! `CapsuleDiffer`-backed callset delta derivation unifying `.warp` capsule diffing with MVCC
//! catalog ingestion and replacement.

use std::collections::BTreeSet;

use warptile_capsule::{CapsuleDiffer, CapsuleMode, WarpCapsuleData};
use warptile_core::{
    AlleleFlags, CallabilityBand, CapsuleVariantRecord, ContigId, CoreError, PartitionKind,
    ReferenceBlockInterval, SubthresholdWitness,
};

use crate::facts::{
    Fact, PloidyFact, SlotKind, WindowFact, allele_linear_locus, from_event, record_locus,
    split_by_window,
};
use crate::model::{CallsetSubmission, PloidyInterval};

/// Derives the window-clipped fact set of `sub` by normalizing `CallsetSubmission` into a
/// [`WarpCapsuleData`] and running [`CapsuleDiffer::diff_insert`] (plus window-clipped explicit
/// `PloidyException`s).
///
/// # Errors
/// Returns [`CoreError::InvalidInterval`] for empty/inverted intervals or
/// [`CoreError::InvalidAllele`] if a linear record's `AlleleUid` disagrees with its anchor.
pub fn derive_callset_facts(
    sub: &CallsetSubmission,
    min_dp: u32,
) -> Result<BTreeSet<WindowFact>, CoreError> {
    let slot = SlotKind::of(sub.partition);
    let germline = slot == SlotKind::Germline;
    let (cap, ploidy_intervals) = submission_to_capsule(sub, min_dp, germline)?;

    let events = CapsuleDiffer::diff_insert(&cap)?;
    let mut facts = BTreeSet::new();
    for ev in &events {
        let (window, fact, _) = from_event(slot, 1, ev);
        facts.insert((window, fact));
    }
    if germline {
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

fn submission_to_capsule(
    sub: &CallsetSubmission,
    min_dp: u32,
    germline: bool,
) -> Result<(WarpCapsuleData, Vec<PloidyInterval>), CoreError> {
    let mut cap = WarpCapsuleData::new(
        sub.callset_id,
        sub.subject,
        sub.modality,
        CapsuleMode::LosslessClinical,
    );
    cap.partition = sub.partition;
    if let Some(sha) = sub.header_template_sha256 {
        cap.header_template_sha256 = sha;
    }
    let mut ploidy_intervals: Vec<PloidyInterval> = if germline {
        sub.ploidy_exceptions.clone()
    } else {
        Vec::new()
    };

    for rec in &sub.records {
        if rec.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR) {
            continue;
        }
        if let Some((contig, pos, span)) = record_locus(rec) {
            if allele_linear_locus(&rec.allele_uid) != Some((contig, pos, span)) {
                return Err(CoreError::InvalidAllele(format!(
                    "AlleleUid does not encode record anchor {}:{pos}+{span}",
                    contig.0
                )));
            }
            let alt = rec.source_alt_index.max(1);
            let dosage = rec.gt.alt_dosage_for(alt);
            let fully_called = usize::from(rec.gt.called_ploidy()) == rec.gt.alleles.len();
            if germline && dosage == 0 && fully_called && rec.gt.is_hom_ref() {
                let end = pos.checked_add(1).ok_or(CoreError::InvalidInterval {
                    start: pos,
                    end: pos,
                })?;
                let band = CallabilityBand::from_gq_dp(rec.gq, rec.dp, min_dp);
                cap.ref_blocks.push(ReferenceBlockInterval {
                    contig,
                    start_0based: pos,
                    end_0based_excl: end,
                    band,
                    min_dp: rec.dp,
                    min_gq: rec.gq,
                });
                if let Some(w) = synthesize_record_witness(rec, contig, pos) {
                    cap.witnesses.push(w);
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
        let mut norm_rec = rec.clone();
        norm_rec.gt.phased = norm_rec.gt.phased || norm_rec.phase.phased;
        if !germline {
            norm_rec.partition = PartitionKind::SomaticDisjoint;
        }
        if norm_rec.filter.len() > 1 && norm_rec.filter.iter().all(|f| f == "PASS") {
            norm_rec.filter.truncate(1);
        }
        cap.records.push(norm_rec);
    }

    if germline {
        for block in &sub.ref_blocks {
            if block.start_0based >= block.end_0based_excl {
                return Err(CoreError::InvalidInterval {
                    start: block.start_0based,
                    end: block.end_0based_excl,
                });
            }
            cap.ref_blocks.push(*block);
        }
        for del in &sub.spanning_deletions {
            if del.start_0based >= del.end_0based_excl {
                return Err(CoreError::InvalidInterval {
                    start: del.start_0based,
                    end: del.end_0based_excl,
                });
            }
            cap.spanning_deletions.push(*del);
        }
        for wit in &sub.witnesses {
            if SubthresholdWitness::qualifies(wit.ad_alt, wit.vaf_bps) {
                cap.witnesses.push(*wit);
            }
        }
    }
    Ok((cap, ploidy_intervals))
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
