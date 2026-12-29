//! Record-merging, witness synthesis, and span normalization helpers for callset fact derivation.

use warptile_capsule::{GRAPH_CONTIG, linear_spanning_deletion};
use warptile_core::{
    AllelePayload, AlleleUidHashMap, CapsuleVariantRecord, ContigId, LocusAnchor,
    SpanningDeletionInterval, SubthresholdWitness, WINDOW_SIZE_BP, WindowId,
};

use crate::facts::{CallFact, Fact, WindowFact, WitnessFact};
use crate::model::{CallsetSubmission, PloidyInterval};

/// The call of one allele, combined over the records that name it.
pub(super) struct MergedCall<'a> {
    pub(super) call: CallFact,
    /// Record the call's quality comes from.
    pub(super) rec: &'a CapsuleVariantRecord,
    /// Which haplotypes carry the allele, once several phased records were combined.
    pub(super) haplotypes: Option<Vec<bool>>,
}

impl<'a> MergedCall<'a> {
    /// Phased records add up haplotype by haplotype. Without phase the copies may be the same
    /// ones, so the larger count wins.
    pub(super) fn add(&mut self, call: CallFact, rec: &'a CapsuleVariantRecord) {
        let first = self
            .haplotypes
            .take()
            .unwrap_or_else(|| carrier_haplotypes(self.rec));
        let second = carrier_haplotypes(rec);
        if call.dosage > self.call.dosage {
            self.call = call;
            self.rec = rec;
        }
        if self.call.phased && call.phased && first.len() == second.len() {
            let both: Vec<bool> = first.iter().zip(&second).map(|(a, b)| *a || *b).collect();
            let copies = both.iter().filter(|c| **c).count();
            self.call.dosage = u8::try_from(copies).unwrap_or(u8::MAX);
            self.call.hom = copies > 0 && copies == both.len();
            self.call.written_first =
                !self.call.somatic && both.len() > 1 && copies == 1 && both.first() == Some(&true);
            self.haplotypes = Some(both);
        }
    }
}

fn carrier_haplotypes(rec: &CapsuleVariantRecord) -> Vec<bool> {
    let alt = rec.source_alt_index.max(1);
    rec.gt.alleles.iter().map(|a| *a == Some(alt)).collect()
}

/// Joins touching or overlapping intervals of equal copy number.
pub(super) fn merge_touching(mut intervals: Vec<PloidyInterval>) -> Vec<PloidyInterval> {
    intervals.sort_unstable_by_key(|p| {
        let copies = p.exception.copy_count();
        (p.contig, copies, p.start_0based, p.end_0based_excl)
    });
    let mut out: Vec<PloidyInterval> = Vec::with_capacity(intervals.len());
    for next in intervals {
        match out.last_mut() {
            Some(prev)
                if prev.contig == next.contig
                    && prev.exception == next.exception
                    && next.start_0based <= prev.end_0based_excl
                    && next.start_0based < next.end_0based_excl =>
            {
                prev.end_0based_excl = prev.end_0based_excl.max(next.end_0based_excl);
            }
            _ => out.push(next),
        }
    }
    out
}

pub(super) fn insert_witness_fact(
    facts: &mut Vec<WindowFact>,
    sub: &CallsetSubmission,
    w: SubthresholdWitness,
) {
    let win = WindowId::from_linear_pos(w.contig, w.pos_0based).0;
    facts.push((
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

pub(super) fn record_passes_filter(filter: &[String]) -> bool {
    filter.is_empty() || filter.iter().all(|f| f == "PASS")
}

pub(super) fn anchor_window(anchor: &LocusAnchor) -> WindowId {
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

pub(super) fn normalize_stored_span(
    span: SpanningDeletionInterval,
    records_by_uid: &AlleleUidHashMap<&CapsuleVariantRecord>,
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
    .map_or(span, |trimmed| SpanningDeletionInterval {
        called_ploidy: span.called_ploidy,
        ..trimmed
    })
}

pub(super) fn synthesize_record_witness(
    rec: &CapsuleVariantRecord,
    contig: ContigId,
    pos: u32,
    min_witness_ad: u16,
) -> Option<SubthresholdWitness> {
    let alt = rec.alt_depth?;
    let vaf = if rec.dp == 0 {
        0
    } else {
        (u64::from(alt).saturating_mul(10_000) / u64::from(rec.dp)).min(u64::from(u16::MAX))
    };
    let ad_alt = u16::try_from(alt).unwrap_or(u16::MAX);
    let vaf_bps = u16::try_from(vaf).unwrap_or(u16::MAX);
    SubthresholdWitness::qualifies_with_min_ad(ad_alt, vaf_bps, min_witness_ad).then(|| {
        SubthresholdWitness {
            allele_uid: rec.allele_uid,
            contig,
            pos_0based: pos,
            ad_alt,
            dp: u16::try_from(rec.dp).unwrap_or(u16::MAX),
            vaf_bps,
        }
    })
}
