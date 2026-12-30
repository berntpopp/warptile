//! Confidence-interval-aware tandem-repeat trio de novo expansion calling.
//!
//! Reuses [`TrioPlan::sources`] to determine transmitting parents across autosomes, `chrX`
//! (PAR / non-PAR), `chrY`, and `chrM`, requiring `PASS` + `GQ` threshold + non-overlapping
//! `REPCI` separation (`child.ci_lo >= parent.ci_hi + min_jump`).

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};
use warptile_core::{ContigId, ContigPloidyKind, GlobalSubjectId};

use crate::analytics_trios::{Sources, TrioPlan};

use super::{TrCallFlags, TrCatalog, TrLocusRecord, TrSampleCall};

/// Options controlling CI-separated tandem-repeat trio de novo expansion detection.
#[derive(Debug, Clone, Default)]
pub struct TrTrioOptions {
    /// Optional exact `TRID` filter.
    pub trid: Option<String>,
    /// Optional canonical contig ID filter.
    pub contig_id: Option<ContigId>,
    /// Optional 0-based inclusive start bound.
    pub start_0based: Option<u32>,
    /// Optional 0-based exclusive end bound.
    pub end_0based_excl: Option<u32>,
    /// Minimum CI-separated repeat-unit jump: `child.ci_lo >= parent.ci_hi + min_jump`.
    pub min_jump: u32,
    /// Minimum genotype quality (`FORMAT/GQ`) required on child and transmitting parent(s).
    pub min_gq: u16,
    /// Minimum spanning read support (`FORMAT/SD` / `FORMAT/ADSP`).
    pub min_span_reads: u16,
    /// Optional live-subject filter (GDPR erasure safety).
    pub live_subjects: Option<BTreeSet<GlobalSubjectId>>,
}

/// One CI-separated tandem-repeat de novo expansion call in a trio.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrTrioHit {
    pub trid: String,
    pub contig: String,
    pub start_0based: u32,
    pub end_0based_excl: u32,
    pub motif: String,
    pub child_id: GlobalSubjectId,
    pub father_id: GlobalSubjectId,
    pub mother_id: GlobalSubjectId,
    pub child_name: String,
    pub father_name: String,
    pub mother_name: String,
    pub child_units: u32,
    pub child_ci_lo: u32,
    pub child_ci_hi: u32,
    pub child_gq: Option<u16>,
    pub father_max_ci_hi: Option<u32>,
    pub mother_max_ci_hi: Option<u32>,
    pub parent_max_ci_hi: u32,
    pub jump_units: u32,
    pub sources: Sources,
}

impl TrCatalog {
    /// Scans all loci in `self` for CI-separated de novo repeat expansions across `plan`.
    ///
    /// For each `(locus, trio)`:
    /// 1. Queries [`TrioPlan::sources`] for transmitting parents (`[father, mother]`).
    /// 2. Requires `PASS` (`TrCallFlags::PASS`), `GQ >= min_gq`, and `min_span_reads` on the child
    ///    and every transmitting parent, and rejects transmitting parents flagged
    ///    `SECOND_COPY_UNSEEN` (where an expanded parental copy could be unobserved).
    /// 3. Requires `REPCI` bounds (`ci_lo`, `ci_hi`) on both the child allele and transmitting
    ///    parent alleles, emitting a hit iff `child.ci_lo >= parent_max_ci_hi + min_jump`.
    #[must_use]
    #[expect(
        clippy::too_many_lines,
        reason = "trio source routing + PASS/GQ/SECOND_COPY_UNSEEN/REPCI expansion check"
    )]
    pub fn find_trio_expansions(
        &self,
        plan: &TrioPlan,
        opts: &TrTrioOptions,
        contig_kind: impl Fn(ContigId) -> ContigPloidyKind,
        is_in_par: impl Fn(ContigId, u32, u32) -> bool,
    ) -> Vec<TrTrioHit> {
        let mut hits = Vec::new();
        let trios = plan.trios();
        for locus in self.loci.values() {
            if !locus_matches_trio_opts(locus, opts) {
                continue;
            }
            let kind = contig_kind(locus.contig_id);
            let in_par = is_in_par(locus.contig_id, locus.start_0based, locus.end_0based_excl);
            let motif_idx = locus.target_motif_idx();
            for (idx, trio) in trios.iter().enumerate() {
                let Ok(nth) = u32::try_from(idx) else {
                    continue;
                };
                if opts.live_subjects.as_ref().is_some_and(|live| {
                    !live.contains(&trio.child)
                        || !live.contains(&trio.father)
                        || !live.contains(&trio.mother)
                }) {
                    continue;
                }
                let Some(sources) = plan.sources(nth, kind, in_par) else {
                    continue;
                };
                let [from_father, from_mother] = sources;
                if !from_father && !from_mother {
                    continue;
                }
                let Some(child_call) = find_call(locus, trio.child) else {
                    continue;
                };
                if !passes_quality(child_call, opts) {
                    continue;
                }
                let father_call = find_call(locus, trio.father);
                let mother_call = find_call(locus, trio.mother);

                let father_max = if from_father {
                    let Some(fc) = father_call else { continue };
                    if !passes_parent_quality(fc, opts) {
                        continue;
                    }
                    let Some(hi) = max_ci_hi(fc) else { continue };
                    Some(hi)
                } else {
                    father_call.and_then(max_ci_hi)
                };
                let mother_max = if from_mother {
                    let Some(mc) = mother_call else { continue };
                    if !passes_parent_quality(mc, opts) {
                        continue;
                    }
                    let Some(hi) = max_ci_hi(mc) else { continue };
                    Some(hi)
                } else {
                    mother_call.and_then(max_ci_hi)
                };

                let parent_max_ci_hi = match (
                    from_father.then_some(father_max).flatten(),
                    from_mother.then_some(mother_max).flatten(),
                ) {
                    (Some(f), Some(m)) => f.max(m),
                    (Some(f), None) => f,
                    (None, Some(m)) => m,
                    (None, None) => continue,
                };

                let best_child = child_call
                    .called_alleles()
                    .filter_map(|a| {
                        let (lo, hi) = (a.ci_lo?, a.ci_hi?);
                        let units = a.repcn.or_else(|| a.units_for(motif_idx)).unwrap_or(lo);
                        Some((units, lo, hi))
                    })
                    .max_by_key(|&(_, lo, _)| lo);
                let Some((child_units, child_ci_lo, child_ci_hi)) = best_child else {
                    continue;
                };
                if child_ci_lo < parent_max_ci_hi.saturating_add(opts.min_jump) {
                    continue;
                }
                hits.push(TrTrioHit {
                    trid: locus.trid.clone(),
                    contig: locus.contig.clone(),
                    start_0based: locus.start_0based,
                    end_0based_excl: locus.end_0based_excl,
                    motif: locus.primary_motif().to_owned(),
                    child_id: trio.child,
                    father_id: trio.father,
                    mother_id: trio.mother,
                    child_name: child_call.sample_name.clone(),
                    father_name: father_call.map_or_else(String::new, |c| c.sample_name.clone()),
                    mother_name: mother_call.map_or_else(String::new, |c| c.sample_name.clone()),
                    child_units,
                    child_ci_lo,
                    child_ci_hi,
                    child_gq: child_call.gq,
                    father_max_ci_hi: father_max,
                    mother_max_ci_hi: mother_max,
                    parent_max_ci_hi,
                    jump_units: child_ci_lo.saturating_sub(parent_max_ci_hi),
                    sources,
                });
            }
        }
        hits.sort_by(|a, b| {
            b.jump_units
                .cmp(&a.jump_units)
                .then_with(|| a.trid.cmp(&b.trid))
                .then_with(|| a.child_id.cmp(&b.child_id))
        });
        hits
    }
}

fn locus_matches_trio_opts(locus: &TrLocusRecord, opts: &TrTrioOptions) -> bool {
    !(opts.trid.as_deref().is_some_and(|t| t != locus.trid)
        || opts.contig_id.is_some_and(|cid| cid != locus.contig_id)
        || opts
            .start_0based
            .is_some_and(|s| locus.end_0based_excl <= s)
        || opts
            .end_0based_excl
            .is_some_and(|e| locus.start_0based >= e))
}

fn find_call(locus: &TrLocusRecord, sid: GlobalSubjectId) -> Option<&TrSampleCall> {
    locus
        .calls
        .binary_search_by_key(&sid, |c| c.subject_id)
        .ok()
        .and_then(|idx| locus.calls.get(idx))
}

fn passes_quality(call: &TrSampleCall, opts: &TrTrioOptions) -> bool {
    if !call.flags.contains(TrCallFlags::PASS) {
        return false;
    }
    if opts.min_gq > 0 && call.gq.is_none_or(|gq| gq < opts.min_gq) {
        return false;
    }
    call.meets_span_reads(opts.min_span_reads)
}

fn passes_parent_quality(call: &TrSampleCall, opts: &TrTrioOptions) -> bool {
    passes_quality(call, opts) && !call.flags.contains(TrCallFlags::SECOND_COPY_UNSEEN)
}

fn max_ci_hi(call: &TrSampleCall) -> Option<u32> {
    let mut best: Option<u32> = None;
    let mut any_allele = false;
    for a in call.called_alleles() {
        any_allele = true;
        let hi = a.ci_hi?;
        best = Some(best.map_or(hi, |prev| prev.max(hi)));
    }
    if any_allele { best } else { None }
}
