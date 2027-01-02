//! Site planes from the single calls of an allele.

use warptile_codec::bitmap_from_u16s;
use warptile_core::{AlleleUid, CoreError, LocalSubjectId, ModalitySlot};
use warptile_stripe::{HeteroplasmyEntry, SitePlane, dequantize_gq, quantize_gq};

use crate::facts::CallFact;
use crate::tile_aux::TileAuxData;

/// What a tile stores about the calls of one allele.
pub(crate) struct AlleleCalls {
    pub(crate) plane: SitePlane,
    /// Carriers whose single copy is the first allele of the genotype.
    pub(crate) first: Vec<u16>,
    pub(crate) het: Vec<HeteroplasmyEntry>,
    uid: Option<AlleleUid>,
    exact: Vec<(u16, u8, bool)>,
    zero_gq: Vec<u16>,
}

impl AlleleCalls {
    /// Reads the germline calls of one allele, at least one copy each. Of several calls of a
    /// subject, the last one with the most copies counts.
    pub(crate) fn new(
        allele_idx: u32,
        mut calls: Vec<&CallFact>,
        skip_aux: bool,
    ) -> Result<Self, CoreError> {
        let local = |c: &CallFact| c.subject.local_id().0;
        calls.sort_by_key(|c| (local(c), c.dosage));
        // `dedup` keeps the first of equal ones.
        calls.reverse();
        calls.dedup_by_key(|c| local(c));
        calls.reverse();
        let is_common = calls.len() >= 512;
        let set = |keep: fn(&CallFact) -> bool| {
            let ids: Vec<u16> = calls.iter().filter(|c| keep(c)).map(|c| local(c)).collect();
            bitmap_from_u16s(&ids)
        };
        // Two copies are stored whatever the total ploidy, so `0/1/1` keeps its count.
        let stored_hom = |c: &CallFact| c.dosage >= 2;
        let gq_bins = calls.iter().map(|c| quantize_gq(c.gq)).collect();
        let plane = SitePlane::new(
            allele_idx,
            set(|_| true),
            set(stored_hom),
            set(|c| c.phased),
            set(|c| c.pass),
            gq_bins,
        )?;
        let first = calls.iter().filter(|c| c.written_first && !stored_hom(c));
        let het = calls.iter().filter_map(|c| {
            Some(HeteroplasmyEntry {
                allele_idx,
                local: LocalSubjectId(local(c)),
                level: c.heteroplasmy?,
            })
        });
        let (mut exact, mut zero_gq) = (Vec::new(), Vec::new());
        for c in calls.iter().filter(|_| !skip_aux) {
            let inexact = dequantize_gq(quantize_gq(c.gq)) != c.gq || c.hom != stored_hom(c);
            // The plane of a common allele has no `GQ`, which reads as 0, none.
            if inexact || (is_common && c.gq != 0) {
                exact.push((local(c), c.gq, c.hom));
            }
            if c.zero_gq {
                zero_gq.push(local(c));
            }
        }
        Ok(Self {
            plane,
            first: first.map(|c| local(c)).collect(),
            het: het.collect(),
            uid: calls.first().map(|c| c.allele_uid),
            exact,
            zero_gq,
        })
    }

    /// Hands over what the plane does not hold.
    pub(crate) fn move_attrs_to(&mut self, aux: &mut TileAuxData, modality: ModalitySlot) {
        let Some(uid) = self.uid else {
            return;
        };
        let (exact, zero_gq) = (&mut self.exact, &mut self.zero_gq);
        if !exact.is_empty() {
            let to = aux.exact_call_attrs.entry((modality, uid)).or_default();
            to.append(exact);
        }
        if !zero_gq.is_empty() {
            aux.zero_gq
                .entry((modality, uid))
                .or_default()
                .append(zero_gq);
        }
    }
}
