//! Exact locus query algebra routing cold `.wtl` [`warptile_stripe::SuperTileView<Bytes>`] tiles
//! and hot `ShardedMemWal` deltas through [`warptile_stripe::evaluate_stripe_cascade_bitsets`].
//!
//! Per-stripe cold `.wtl` and hot `MemWAL` cascade helpers live in `query_cascade` and `query_memwal`.

use std::collections::{BTreeMap, BTreeSet};

use bytes::Bytes;
use warptile_capsule::GRAPH_CONTIG;
use warptile_core::{
    AlleleUid, CallabilityBand, ConsequenceClass, ConsequenceSet, ContigId, ContigPloidyKind,
    CoreError, GlobalSubjectId, LocusAnSummary, ModalitySlot, PrecedenceOrder, SubjectStripeId,
    WindowId,
};
use warptile_stripe::{CascadeConfig, KaryotypeMasks, StripeBitset, SuperTile, SuperTileView};

use crate::deletion_vectors::StripeMvccVector;
use crate::facts::{
    CallFact, Fact, allele_graph_snarl_node, allele_linear_locus, fold_counts, live_facts,
};
use crate::manifest::ManifestSnapshot;
use crate::memwal::MemWalView;
use crate::model::{
    CarrierCall, LocusQuery, LocusQueryResult, PairwiseConcordance, SomaticHit, WitnessHit,
};
use crate::partitions::CatalogPartitions;
use crate::tile_cache::LruSuperTileCache;
use crate::tile_codec::{TileAuxData, extract_facts_from_tile_view};

/// Borrowed engine state evaluated by the query algebra.
#[derive(Debug, Clone, Copy)]
pub struct QueryContext<'a> {
    /// Compact root manifest (staged, read-your-writes).
    pub manifest: &'a ManifestSnapshot,
    /// Partitioned catalog metadata (`cs/`, `subj/`, `pack/`, `tile/`, `vec/`, `ann/`).
    pub partitions: &'a CatalogPartitions,
    /// Stripe MVCC vectors.
    pub vectors: &'a BTreeMap<SubjectStripeId, StripeMvccVector>,
    /// Bounded lazy LRU cache for `.wtl` Super-Tiles and `.wtl.ann` annotation tables.
    pub tile_cache: &'a LruSuperTileCache,
    /// Staged (unflushed) per-window annotation overrides.
    pub staged_annotations: &'a BTreeMap<WindowId, BTreeMap<AlleleUid, ConsequenceSet>>,
    /// Snapshot-isolated `MemWAL` view.
    pub wal: MemWalView<'a>,
}

/// Subject resolved by the cascade.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ResolvedSubject {
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Resolving modality.
    pub modality: ModalitySlot,
    /// Effective ploidy (`> 0`).
    pub ploidy: u8,
    /// Star dosage.
    pub star: u8,
    /// Clamped allele call, if any.
    pub call: Option<(CallFact, u8)>,
}

/// Full locus resolution.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct LocusResolution {
    /// Resolved subjects with non-zero ploidy (ascending subject).
    pub resolved: Vec<ResolvedSubject>,
    /// Resolved subjects excluded by zero ploidy.
    pub zero_ploidy: u64,
    /// Somatic hits.
    pub somatic: Vec<SomaticHit>,
    /// Concordance.
    pub concordance: PairwiseConcordance,
}

#[derive(Clone, Copy)]
pub(crate) struct Locus {
    pub(crate) contig: ContigId,
    pub(crate) pos: u32,
    pub(crate) window: WindowId,
    pub(crate) allele: Option<AlleleUid>,
}

impl QueryContext<'_> {
    pub(crate) fn stripes_in_window(&self, window: WindowId) -> BTreeSet<SubjectStripeId> {
        let mut stripes = self.wal.stripes_in_window(window);
        stripes.extend(self.partitions.compacted_stripes_in_window(window));
        stripes
    }

    pub(crate) fn build_cascade_config(
        &self,
        locus: Locus,
        stripe: SubjectStripeId,
        order: PrecedenceOrder,
    ) -> Box<CascadeConfig> {
        let kind = self.manifest.contig_kind(locus.contig);
        let karyotypes = match kind {
            ContigPloidyKind::Autosome | ContigPloidyKind::Mitochondrial => {
                KaryotypeMasks::default()
            }
            ContigPloidyKind::ChrX | ContigPloidyKind::ChrY => self
                .partitions
                .stripe_karyotypes(stripe)
                .map_or_else(KaryotypeMasks::default, |map| {
                    KaryotypeMasks::from_karyotypes(map.iter().map(|(&l, &k)| (l, k)))
                }),
        };
        Box::new(CascadeConfig {
            cohort_mask: StripeBitset::full(),
            precedence: order,
            contig_ploidy_kind: kind,
            pos_0based: locus.pos,
            par: self.manifest.par.clone(),
            karyotypes,
        })
    }

    /// Resolves a locus query using lazy `.wtl` `SuperTileView<Bytes>` planes, hot `MemWAL`
    /// shard deltas, and [`warptile_stripe::evaluate_stripe_cascade_bitsets`].
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidAllele`] if the allele is not anchored at the queried locus,
    /// or `.wtl` storage/codec errors.
    pub fn resolve(&self, query: &LocusQuery) -> Result<LocusResolution, CoreError> {
        self.resolve_inner(query, true)
    }

    fn resolve_inner(
        &self,
        query: &LocusQuery,
        need_aux: bool,
    ) -> Result<LocusResolution, CoreError> {
        if let Some(allele) = &query.allele {
            let anchored = allele_linear_locus(allele)
                .is_some_and(|(c, p, _)| c == query.contig && p == query.pos_0based);
            if !anchored {
                return Err(CoreError::InvalidAllele(format!(
                    "allele is not anchored at {}:{}",
                    query.contig.0, query.pos_0based
                )));
            }
        }
        let (window, _) = WindowId::from_linear_pos(query.contig, query.pos_0based);
        let locus = Locus {
            contig: query.contig,
            pos: query.pos_0based,
            window,
            allele: query.allele,
        };
        let mut out = LocusResolution::default();
        let mut discordant = BTreeSet::new();
        let mut scratch: Option<crate::query_cascade::CascadeScratch> = None;
        let is_band0 = self.manifest.policy.min_ref_band == CallabilityBand::Band0Uncallable;
        for stripe in self.stripes_in_window(window) {
            let has_wal = self.wal.has_entries(window, stripe);
            let tile_ref = self.partitions.tile_stripe_ref(window, stripe);
            if !has_wal && let Some(sref) = tile_ref {
                let sc = scratch.get_or_insert_with(crate::query_cascade::CascadeScratch::new);
                let load_aux = need_aux || is_band0 || sref.needs_aux_for_an();
                if load_aux {
                    let cached = self.tile_cache.get_or_load_tile(sref)?;
                    self.resolve_cold_tile_stripe(
                        locus,
                        query.order(),
                        stripe,
                        &cached.view,
                        cached.aux.as_deref(),
                        sc,
                        &mut out,
                        &mut discordant,
                    )?;
                } else if !self.try_resolve_cold_tile_stripe_partial(
                    locus,
                    query.order(),
                    stripe,
                    sref,
                    sc,
                    &mut out,
                    &mut discordant,
                )? {
                    let view = self.tile_cache.get_or_load_view(sref)?;
                    self.resolve_cold_tile_stripe(
                        locus,
                        query.order(),
                        stripe,
                        &view,
                        None,
                        sc,
                        &mut out,
                        &mut discordant,
                    )?;
                }
            } else {
                let base_counts = if let Some(sref) = tile_ref {
                    let cached = self.tile_cache.get_or_load_tile(sref)?;
                    Some(extract_facts_from_tile_view(
                        stripe,
                        &cached.view,
                        cached.aux.as_deref(),
                    )?)
                } else {
                    None
                };
                let counts = fold_counts(
                    base_counts.as_ref(),
                    window,
                    self.wal.entries(window, stripe),
                );
                let facts = live_facts(&counts, self.vectors.get(&stripe));
                self.resolve_facts_stripe(
                    locus,
                    query.order(),
                    stripe,
                    &facts,
                    &mut scratch,
                    &mut out,
                    &mut discordant,
                )?;
            }
        }
        out.resolved.sort_by_key(|r| r.subject);
        out.somatic.sort_by_key(|h| (h.subject, h.modality));
        out.concordance.discordant_subjects = discordant.into_iter().collect();
        Ok(out)
    }

    /// Aggregates a locus resolution into an exact `AC`/`AN` result.
    ///
    /// # Errors
    /// Same as [`QueryContext::resolve`].
    pub fn locus_an(&self, query: &LocusQuery) -> Result<LocusQueryResult, CoreError> {
        let res = self.resolve_inner(query, false)?;
        let mut an = LocusAnSummary::default();
        let mut result = LocusQueryResult {
            contig: query.contig,
            pos_0based: query.pos_0based,
            allele: query.allele,
            an,
            ac: 0,
            ac_pass: 0,
            hom_alt_subjects: 0,
            carrier_subjects: 0,
            zero_ploidy_subjects: res.zero_ploidy,
            resolved_by_modality: [0; 8],
            somatic: res.somatic,
            concordance: res.concordance,
        };
        for r in &res.resolved {
            an.an_non_star = an
                .an_non_star
                .saturating_add(u64::from(r.ploidy.saturating_sub(r.star)));
            an.star_ac = an.star_ac.saturating_add(u64::from(r.star));
            an.an_total_with_star = an.an_total_with_star.saturating_add(u64::from(r.ploidy));
            an.callable_subjects = an.callable_subjects.saturating_add(1);
            if let Some(slot) = result
                .resolved_by_modality
                .get_mut(usize::from(r.modality.as_u8()))
            {
                *slot = slot.saturating_add(1);
            }
            if let Some((call, dosage)) = r.call {
                result.ac = result.ac.saturating_add(u64::from(dosage));
                if call.pass {
                    result.ac_pass = result.ac_pass.saturating_add(u64::from(dosage));
                }
                if dosage > 0 {
                    result.carrier_subjects = result.carrier_subjects.saturating_add(1);
                    if call.hom && dosage >= 2 {
                        result.hom_alt_subjects = result.hom_alt_subjects.saturating_add(1);
                    }
                }
            }
        }
        result.an = an;
        Ok(result)
    }

    /// Germline carriers resolved by the cascade (dosage `> 0`), ascending by subject.
    ///
    /// # Errors
    /// Same as [`QueryContext::resolve`].
    pub fn carriers(&self, query: &LocusQuery) -> Result<Vec<CarrierCall>, CoreError> {
        let res = self.resolve_inner(query, true)?;
        Ok(res
            .resolved
            .iter()
            .filter_map(|r| {
                let (call, dosage) = r.call?;
                (dosage > 0).then_some(CarrierCall {
                    subject: r.subject,
                    modality: r.modality,
                    dosage,
                    hom: call.hom && dosage >= 2,
                    phased: call.phased,
                    pass: call.pass,
                    gq: call.gq,
                    ploidy: r.ploidy,
                    star_dosage: r.star,
                })
            })
            .collect())
    }

    /// Live qualifying sub-threshold witnesses at `(contig, pos)`, enforcing `AssayScope` and
    /// `TechMappabilityAndSitePass` (`site_passes`).
    #[must_use]
    pub fn witnesses(
        &self,
        contig: ContigId,
        pos: u32,
        allele: Option<AlleleUid>,
    ) -> Vec<WitnessHit> {
        let (window, _) = WindowId::from_linear_pos(contig, pos);
        let mod_passes = |m: ModalitySlot| {
            self.manifest.assay_scope(m).contains_locus(contig, pos)
                && self.manifest.site_passes(window, m, pos)
        };
        let mut hits = Vec::new();
        for stripe in self.stripes_in_window(window) {
            let Some(vector) = self.vectors.get(&stripe) else {
                continue;
            };
            let has_wal = self.wal.has_entries(window, stripe);
            let tile_ref = self.partitions.tile_stripe_ref(window, stripe);
            if !has_wal
                && let Some(sref) = tile_ref
                && let Ok(view) = self.tile_cache.get_or_load_view(sref)
                && let Ok(dir) = view.section_directory()
            {
                for entry in dir {
                    if entry.stripe != stripe || !mod_passes(entry.modality) {
                        continue;
                    }
                    if let Ok(Some(sec)) = view.decode_section(stripe, entry.modality) {
                        for w in &sec.witnesses {
                            if vector.is_active(w.local, entry.modality)
                                && w.witness.contig == contig
                                && w.witness.pos_0based == pos
                                && allele.is_none_or(|a| a == w.witness.allele_uid)
                            {
                                hits.push(WitnessHit {
                                    subject: GlobalSubjectId::from_stripe_and_local(
                                        stripe, w.local,
                                    ),
                                    modality: entry.modality,
                                    witness: w.witness,
                                });
                            }
                        }
                    }
                }
                continue;
            }
            let base = tile_ref.and_then(|sref| {
                let cached = self.tile_cache.get_or_load_tile(sref).ok()?;
                extract_facts_from_tile_view(stripe, &cached.view, cached.aux.as_deref()).ok()
            });
            let counts = fold_counts(base.as_ref(), window, self.wal.entries(window, stripe));
            for fact in live_facts(&counts, Some(vector)) {
                if let Fact::Witness(w) = fact
                    && mod_passes(w.modality)
                    && w.contig == contig
                    && w.pos_0based == pos
                    && allele.is_none_or(|a| a == w.allele_uid)
                {
                    hits.push(WitnessHit {
                        subject: w.subject,
                        modality: w.modality,
                        witness: w.witness(),
                    });
                }
            }
        }
        hits.sort_by_key(|h| (h.subject, h.modality, h.witness.allele_uid));
        hits
    }

    /// Queries alleles annotated with `consequence` in `[start_0based, end_0based_excl)` on
    /// `contig` using `.wtl.ann` [`warptile_stripe::AlleleAnnotationTable`] Roaring bitmaps while
    /// preserving pangenome `GraphSnarl` alleles.
    #[must_use]
    pub fn alleles_by_consequence(
        &self,
        contig: ContigId,
        start_0based: u32,
        end_0based_excl: u32,
        consequence: ConsequenceClass,
    ) -> Vec<AlleleUid> {
        if start_0based >= end_0based_excl {
            return Vec::new();
        }
        let mut windows: BTreeSet<WindowId> = self
            .partitions
            .annotations
            .keys()
            .chain(self.staged_annotations.keys())
            .copied()
            .filter(|w| {
                w.contig == contig
                    && w.start_pos_0based() < u64::from(end_0based_excl)
                    && w.end_pos_0based() > u64::from(start_0based)
            })
            .collect();

        let matches_range = |uid: &AlleleUid| -> bool {
            if let Some((c, p, _)) = allele_linear_locus(uid) {
                c == contig && p >= start_0based && p < end_0based_excl
            } else if let Some(node_id) = allele_graph_snarl_node(uid) {
                if contig == GRAPH_CONTIG {
                    node_id >= u64::from(start_0based) && node_id < u64::from(end_0based_excl)
                } else {
                    true
                }
            } else {
                true
            }
        };

        let mut matched: BTreeSet<AlleleUid> = BTreeSet::new();
        for window in std::mem::take(&mut windows) {
            if let Some(ann_ref) = self.partitions.annotations.get(&window)
                && let Ok(table) = self.tile_cache.get_or_load_annotation(ann_ref)
            {
                for uid in table.query_by_consequence(consequence) {
                    if matches_range(&uid) {
                        matched.insert(uid);
                    }
                }
            }
            if let Some(staged_win) = self.staged_annotations.get(&window) {
                for (&uid, &set) in staged_win {
                    if set.contains(consequence) && matches_range(&uid) {
                        matched.insert(uid);
                    } else {
                        matched.remove(&uid);
                    }
                }
            }
        }
        matched.into_iter().collect()
    }
}

pub(crate) fn collect_cold_somatic(
    stripe: SubjectStripeId,
    target_uid: AlleleUid,
    view: &SuperTileView<Bytes>,
    aux: Option<&TileAuxData>,
    vector: &StripeMvccVector,
    out: &mut Vec<SomaticHit>,
) -> Result<(), CoreError> {
    if view.header().flags & warptile_stripe::FLAG_SOMATIC != 0
        && view.allele_index(&target_uid).is_some()
    {
        let tile = SuperTile::decode_wire(view.as_bytes())?;
        for plane in tile.somatic_for(stripe, &target_uid) {
            for &(local, vaf) in plane.entries() {
                if !vector.is_tombstoned(local) {
                    out.push(SomaticHit {
                        subject: GlobalSubjectId::from_stripe_and_local(stripe, local),
                        modality: plane.modality(),
                        vaf: Some(vaf),
                    });
                }
            }
        }
    }
    if let Some(a) = aux {
        for c in &a.extra_somatic {
            if c.allele_uid == target_uid && !vector.is_tombstoned(c.subject.local_id()) {
                out.push(SomaticHit {
                    subject: c.subject,
                    modality: c.modality,
                    vaf: c.somatic_vaf,
                });
            }
        }
    }
    Ok(())
}
