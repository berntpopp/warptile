//! Capsule-level call & reference-block filtering (`--pass-only`, `--min-dp`, `--min-gq`) for
//! `warptile stats`, resolving each locus once per subject by modality precedence across both
//! variant records and reference blocks.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use warptile_analytics::RejectedRefIntervals;
use warptile_capsule::WarpCapsuleReader;
use warptile_catalog::WarptileEngine;
use warptile_core::{
    AlleleUid, CallabilityBand, CallsetId, ContigId, CoreError, EnvelopeCryptor, GlobalSubjectId,
    LocusAnchor, MissingQuality, ModalitySlot, PartitionKind, PrecedenceOrder, VariantClass,
};

/// Result of capsule-level call and reference-block filtering (`--pass-only`, `--min-dp`, `--min-gq`).
pub(crate) struct CapsuleRejections {
    pub(crate) calls: BTreeMap<AlleleUid, Vec<u32>>,
    pub(crate) ref_intervals: RejectedRefIntervals,
    pub(crate) sites: BTreeSet<AlleleUid>,
}

/// Lazily reads capsules for `subjects` ONLY when `--pass-only`, `--min-dp`, or `--min-gq`
/// requires call-level `FILTER`/`DP`/`GQ` inspection on both variant records and reference blocks.
///
/// Resolves each locus once per subject across both variant records and callable reference blocks
/// in germline modality-precedence order so a lower-precedence failing callset (e.g. WES) never
/// masks a higher-precedence passing call or hom-ref block (e.g. WGS), and any position-level
/// DP/GQ failure rejects all alleles at that position for that subject.
#[expect(
    clippy::too_many_lines,
    reason = "precedence-ordered germline capsule record + ref-block DP/GQ/FILTER inspection"
)]
pub(crate) async fn collect_capsule_call_rejections(
    engine: &WarptileEngine,
    cryptor: Option<&dyn EnvelopeCryptor>,
    subjects: &[GlobalSubjectId],
    modality: Option<ModalitySlot>,
    pass_only: bool,
    min_dp: Option<u32>,
    min_gq: Option<u8>,
) -> Result<CapsuleRejections, CoreError> {
    if engine.storage_profile().is_locus_only() {
        return Err(CoreError::Codec(format!(
            "--pass-only / --min-dp / exact --min-gq require Axis-1 capsules (store profile is {})",
            engine.storage_profile().as_str()
        )));
    }
    let precedence = PrecedenceOrder::default_for_class(VariantClass::Snv);
    let mod_rank = |m: ModalitySlot| -> usize {
        precedence
            .0
            .iter()
            .position(|&slot| slot == m)
            .unwrap_or(precedence.0.len())
    };
    let mut rejected_calls: BTreeMap<AlleleUid, Vec<u32>> = BTreeMap::new();
    let mut rejected_ref_intervals: RejectedRefIntervals = BTreeMap::new();
    let mut site_has_pass: BTreeMap<AlleleUid, bool> = BTreeMap::new();

    for (sidx, &subject) in subjects.iter().enumerate() {
        let sidx_u32 = u32::try_from(sidx).unwrap_or(u32::MAX);
        let mut callsets: Vec<(usize, CallsetId)> = engine
            .callsets_for_subject(subject)
            .into_iter()
            .filter_map(|cid| {
                let meta_cs = engine.callset(cid)?;
                if meta_cs.status != warptile_catalog::CallsetStatus::Active
                    || meta_cs.partition != PartitionKind::GermlineDiploid
                    || modality.is_some_and(|m| meta_cs.modality != m)
                {
                    return None;
                }
                Some((mod_rank(meta_cs.modality), cid))
            })
            .collect();
        callsets.sort_by_key(|&(rank, cid)| (rank, std::cmp::Reverse(cid.0)));

        // Unified locus-level precedence map covering BOTH variant records AND callable reference
        // blocks from higher-precedence callsets (H-3).
        let mut covered_loci: BTreeMap<ContigId, Vec<(u32, u32)>> = BTreeMap::new();
        let mut decided_non_linear: HashSet<AlleleUid> = HashSet::new();

        for (_, cid) in callsets {
            let bytes = engine.read_callset_capsule(cid).await?;
            let capsule = WarpCapsuleReader::open(&bytes, cryptor)?.read_all()?;
            let mut cs_loci: BTreeMap<ContigId, Vec<(u32, u32)>> = BTreeMap::new();

            for rec in &capsule.records {
                if rec.gt.called_ploidy() == 0 {
                    continue;
                }
                let linear_pos = match rec.anchor {
                    LocusAnchor::Linear {
                        contig, pos_0based, ..
                    } => Some((contig, pos_0based)),
                    _ => None,
                };
                if let Some((contig, pos_0based)) = linear_pos {
                    if covered_loci
                        .get(&contig)
                        .is_some_and(|spans| spans_contain(spans, pos_0based))
                    {
                        continue;
                    }
                    cs_loci
                        .entry(contig)
                        .or_default()
                        .push((pos_0based, pos_0based.saturating_add(1)));
                } else if !decided_non_linear.insert(rec.allele_uid) {
                    continue;
                }
                let filter_pass =
                    rec.filter.is_empty() || rec.filter.iter().any(|f| f == "PASS" || f == ".");
                if pass_only {
                    let entry = site_has_pass.entry(rec.allele_uid).or_insert(false);
                    if filter_pass {
                        *entry = true;
                    }
                }
                let dp_ok =
                    min_dp.is_none_or(|d| !rec.missing.contains(MissingQuality::DP) && rec.dp >= d);
                let gq_ok =
                    min_gq.is_none_or(|g| !rec.missing.contains(MissingQuality::GQ) && rec.gq >= g);
                let pass_ok = !pass_only || filter_pass;
                if !(dp_ok && gq_ok && pass_ok) {
                    rejected_calls
                        .entry(rec.allele_uid)
                        .or_default()
                        .push(sidx_u32);
                }
                // M-1: Position-level DP/GQ failure rejects EVERY allele at this position.
                if (!dp_ok || !gq_ok)
                    && let Some((contig, pos_0based)) = linear_pos
                {
                    rejected_ref_intervals
                        .entry((sidx_u32, contig))
                        .or_default()
                        .push((pos_0based, pos_0based.saturating_add(1)));
                }
            }

            for spans in cs_loci.values_mut() {
                merge_sorted_intervals(spans);
            }
            for block in &capsule.ref_blocks {
                if block.band == CallabilityBand::Band0Uncallable
                    || block.start_0based >= block.end_0based_excl
                {
                    continue;
                }
                let higher = covered_loci
                    .get(&block.contig)
                    .map_or(&[][..], Vec::as_slice);
                let after_higher =
                    subtract_covered(block.start_0based, block.end_0based_excl, higher);
                if after_higher.is_empty() {
                    continue;
                }
                let dp_ok = min_dp.is_none_or(|d| block.min_dp >= d);
                let gq_ok = min_gq.is_none_or(|g| block.min_gq >= g);
                let mut net_rejected: Vec<(u32, u32)> = Vec::new();
                if (min_dp.is_some() || min_gq.is_some()) && (!dp_ok || !gq_ok) {
                    let same_cs = cs_loci.get(&block.contig).map_or(&[][..], Vec::as_slice);
                    for &(us, ue) in &after_higher {
                        net_rejected.extend(subtract_covered(us, ue, same_cs));
                    }
                }
                if !net_rejected.is_empty() {
                    rejected_ref_intervals
                        .entry((sidx_u32, block.contig))
                        .or_default()
                        .extend(net_rejected);
                }
                let cs_spans = cs_loci.entry(block.contig).or_default();
                cs_spans.extend(after_higher);
                merge_sorted_intervals(cs_spans);
            }
            for (contig, spans) in cs_loci {
                let dst = covered_loci.entry(contig).or_default();
                dst.extend(spans);
                merge_sorted_intervals(dst);
            }
        }
    }
    for list in rejected_calls.values_mut() {
        list.sort_unstable();
        list.dedup();
    }
    for spans in rejected_ref_intervals.values_mut() {
        merge_sorted_intervals(spans);
    }
    let rejected_sites: BTreeSet<AlleleUid> = if pass_only {
        site_has_pass
            .into_iter()
            .filter_map(|(uid, any_pass)| (!any_pass).then_some(uid))
            .collect()
    } else {
        BTreeSet::new()
    };
    Ok(CapsuleRejections {
        calls: rejected_calls,
        ref_intervals: rejected_ref_intervals,
        sites: rejected_sites,
    })
}

fn spans_contain(sorted: &[(u32, u32)], pos: u32) -> bool {
    let idx = sorted.partition_point(|&(s, _)| s <= pos);
    idx > 0 && sorted.get(idx - 1).is_some_and(|&(_, e)| pos < e)
}

fn subtract_covered(start: u32, end: u32, covered: &[(u32, u32)]) -> Vec<(u32, u32)> {
    let mut out = Vec::new();
    let mut cur = start;
    for &(cs, ce) in covered {
        if ce <= cur {
            continue;
        }
        if cs >= end {
            break;
        }
        if cs > cur {
            out.push((cur, cs));
        }
        cur = cur.max(ce);
        if cur >= end {
            break;
        }
    }
    if cur < end {
        out.push((cur, end));
    }
    out
}

fn merge_sorted_intervals(spans: &mut Vec<(u32, u32)>) {
    if spans.len() <= 1 {
        return;
    }
    spans.sort_unstable();
    let mut write = 0_usize;
    for read in 1..spans.len() {
        let Some(&(s, e)) = spans.get(read) else {
            continue;
        };
        if let Some(last) = spans.get_mut(write) {
            if s <= last.1 {
                last.1 = last.1.max(e);
            } else {
                write += 1;
                if let Some(slot) = spans.get_mut(write) {
                    *slot = (s, e);
                }
            }
        }
    }
    spans.truncate(write + 1);
}
