//! Direct diploid ALT emission, witness emission, ploidy reconciliation, and file-order
//! duplicate-call merging helpers for [`super::LocusDirectState`] (#69).

use std::collections::BTreeMap;

use warptile_catalog::{
    CallFact, Fact, PloidyInterval, SlotKind, StarFact, explicit_star_origin, settle_ploidy,
};
use warptile_core::{AlleleFlags, AlleleUidHashMap, CoreError, LocusAnchor, WindowId};

use super::LocusSampleState;
use crate::vcf_ingest::VcfIngestOptions;
use crate::vcf_ingest::bulk::ParsedLine;
use crate::vcf_ingest::bulk_runs::RefEvidence;
use crate::vcf_ingest::cells::Cell;
use crate::vcf_ingest::record::ploidy_override;
use crate::vcf_ingest::site::PrecomputedAlt;
use crate::vcf_ingest::sv::{build_witness, compute_spanning_deletion};

#[allow(clippy::too_many_arguments)]
pub(super) fn emit_plain_diploid_alt(
    line: &ParsedLine<'_>,
    sample: usize,
    cell: Cell,
    (first, second, phased): (u8, u8, bool),
    options: &VcfIngestOptions,
    state: &mut LocusSampleState,
) -> Result<(), CoreError> {
    let site = &line.site;
    let gq_opt = if options.storage_profile.is_gt_only() {
        None
    } else {
        cell.gq_opt()
    };
    let ploidy = ploidy_override(site, 2)?;
    let evidence = RefEvidence::new(gq_opt, cell.depth_opt(), ploidy, options).with_phased(phased);
    let carries_alt = |pos: u32| {
        site.precomputed_alts.iter().any(|a| {
            a.pos_0based == pos
                && !a.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR)
                && (u16::from(first) == a.alt_idx_1based || u16::from(second) == a.alt_idx_1based)
        })
    };
    let has_star_record = site.precomputed_alts.iter().any(|a| {
        a.pos_0based == site.pos_0based
            && a.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR)
            && (u16::from(first) == a.alt_idx_1based || u16::from(second) == a.alt_idx_1based)
    });
    if has_star_record {
        state.run.stop();
    }
    state
        .run
        .push_call_blocks(site, evidence, &mut state.ref_blocks, carries_alt);
    if has_star_record {
        state.run.stop();
    }

    let pass = site.filter.iter().all(|f| f == "PASS");
    let gq = gq_opt.unwrap_or(0);
    let zero_gq = gq_opt == Some(0);
    let mut any_lacked_alt = false;

    for alt in &site.precomputed_alts {
        let a_idx = alt.alt_idx_1based;
        let has_first = u16::from(first) == a_idx;
        let has_second = u16::from(second) == a_idx;
        let dosage = u8::from(has_first) + u8::from(has_second);
        if dosage == 0 {
            any_lacked_alt = true;
            continue;
        }
        state.record_count = state.record_count.saturating_add(1);
        let hom = has_first && has_second;
        if let Some(span) = compute_spanning_deletion(site, alt, hom, 2) {
            state.run.note_deletion(span.contig, span.end_0based_excl);
            state.spanning_deletions.push(span);
        }
        let window = alt_window(alt);
        if let Some(p) = ploidy {
            state.ploidy_exceptions.push(PloidyInterval {
                contig: site.contig,
                start_0based: alt.pos_0based,
                end_0based_excl: alt.pos_0based.saturating_add(1),
                exception: p,
            });
        }
        if alt.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR) {
            state.extra_facts.push((
                window,
                Fact::Star(StarFact {
                    subject: state.subject,
                    modality: state.modality,
                    start_0based: alt.pos_0based,
                    end_0based_excl: alt.pos_0based.saturating_add(1),
                    is_hom: hom,
                    origin_allele: explicit_star_origin(site.contig, alt.pos_0based),
                    written_first: has_first && !has_second,
                    called_ploidy: None,
                }),
            ));
            continue;
        }
        state.calls.push((
            line.number,
            window,
            CallFact {
                allele_uid: alt.allele_uid,
                subject: state.subject,
                modality: state.modality,
                slot: SlotKind::Germline,
                dosage,
                hom,
                phased,
                written_first: has_first && !has_second,
                pass,
                gq,
                zero_gq,
                somatic: false,
                somatic_vaf: None,
                heteroplasmy: None,
            },
        ));
    }

    if any_lacked_alt && cell.has_alt_reads() && !options.storage_profile.is_gt_only() {
        emit_direct_witnesses(line, sample, options, Some((first, second)), state)?;
    }
    Ok(())
}

fn alt_window(alt: &PrecomputedAlt) -> WindowId {
    match alt.anchor {
        LocusAnchor::Linear {
            contig, pos_0based, ..
        } => WindowId::from_linear_pos(contig, pos_0based).0,
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            ..
        } => WindowId::from_linear_pos(contig, start_0based).0,
        LocusAnchor::GraphSnarl { start_node_id, .. } => {
            warptile_catalog::graph_snarl_window_pos(start_node_id).0
        }
    }
}

pub(super) fn emit_direct_witnesses(
    line: &ParsedLine<'_>,
    sample: usize,
    options: &VcfIngestOptions,
    carried: Option<(u8, u8)>,
    state: &mut LocusSampleState,
) -> Result<(), CoreError> {
    if options.storage_profile.is_gt_only() {
        return Ok(());
    }
    let mut fields = line.samples.fields(sample, &line.format, &options.notes)?;
    if line.format.dp.is_none() {
        fields.dp = line.site.info_dp;
    }
    let depth = fields.dp.unwrap_or(0);
    let min_ad = options.effective_min_witness_ad();
    for alt in &line.site.precomputed_alts {
        if alt.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR) {
            continue;
        }
        if let Some((a, b)) = carried
            && (u16::from(a) == alt.alt_idx_1based || u16::from(b) == alt.alt_idx_1based)
        {
            continue;
        }
        if let Some(ad_alt) = fields.alt_depth(alt.alt_idx_1based)
            && let Some(w) = build_witness(
                alt.allele_uid,
                line.site.contig,
                alt.pos_0based,
                ad_alt,
                depth,
                min_ad,
            )
        {
            state.witnesses.push(w);
        }
    }
    Ok(())
}

pub(super) fn reconcile_window_ploidy(
    left: &mut Vec<(WindowId, Fact)>,
    right: &mut Vec<(WindowId, Fact)>,
) {
    let group = |src: &mut Vec<(WindowId, Fact)>| {
        let mut map: BTreeMap<WindowId, Vec<Fact>> = BTreeMap::new();
        for (w, f) in src.drain(..) {
            map.entry(w).or_default().push(f);
        }
        map
    };
    let (left_by_win, mut right_by_win) = (group(left), group(right));
    for (w, mut lf) in left_by_win {
        if let Some(rf) = right_by_win.get_mut(&w) {
            settle_ploidy(&mut lf, rf);
        }
        left.extend(lf.into_iter().map(|f| (w, f)));
    }
    for (w, rf) in right_by_win {
        right.extend(rf.into_iter().map(|f| (w, f)));
    }
}

/// Combines germline calls that share the same normalized [`warptile_core::AlleleUid`] strictly
/// in ascending source VCF file order (`line_num`), matching `facts_differ::MergedCall::add` (H4).
pub(super) fn merge_germline_calls_in_order(
    mut calls: Vec<(u64, WindowId, CallFact)>,
) -> Vec<(WindowId, CallFact)> {
    if calls.len() <= 1 {
        return calls.into_iter().map(|(_, w, c)| (w, c)).collect();
    }
    calls.sort_by_key(|&(ord, _, _)| ord);
    let mut seen: AlleleUidHashMap<usize> = AlleleUidHashMap::default();
    let mut out: Vec<(WindowId, CallFact, u8)> = Vec::with_capacity(calls.len());
    for (_, w, next) in calls {
        let h_next: u8 = if next.dosage >= 2 {
            0b11
        } else if next.written_first {
            0b01
        } else {
            0b10
        };
        if let Some(&idx) = seen.get(&next.allele_uid)
            && let Some((_, cur, h_cur)) = out.get_mut(idx)
        {
            let first_h = *h_cur;
            if next.dosage > cur.dosage {
                *cur = next;
            }
            if cur.phased && next.phased {
                let both = first_h | h_next;
                let copies = u8::try_from(both.count_ones()).unwrap_or(2);
                cur.dosage = copies;
                cur.hom = copies >= 2;
                cur.written_first = copies == 1 && (both & 0b01) != 0;
                *h_cur = both;
            }
        } else {
            seen.insert(next.allele_uid, out.len());
            out.push((w, next, h_next));
        }
    }
    out.into_iter().map(|(w, c, _)| (w, c)).collect()
}
