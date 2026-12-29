//! Exact locus query algebra over cold `.wtl` tiles and hot `ShardedMemWal` deltas.
//!
//! Per-stripe resolution lives in `query_resolve`; the genotype rules live in `query_eval`.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;
use warptile_capsule::GRAPH_CONTIG;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    AlleleUid, ConsequenceClass, ConsequenceSet, ContigId, ContigPloidyKind, CoreError,
    GlobalSubjectId, LocusAnSummary, ModalitySlot, SexKaryotype, SubjectStripeId, WindowId,
    expected_ploidy,
};
use warptile_stripe::TileView;

use crate::call_filter::CallFilter;
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::facts::{CallFact, Fact, allele_graph_snarl_node, allele_linear_locus};
use crate::manifest::{ManifestSnapshot, QueryPolicy, StripeStateRef};
use crate::memwal::MemWalView;
use crate::model::{
    CarrierCall, LocusQuery, LocusQueryResult, PairwiseConcordance, SomaticHit, WitnessHit,
};
use crate::partitions::CatalogPartitions;
use crate::query_eval::AssumeHomRef;
use crate::query_resolve::LocusCollector;
use crate::query_stripe::load_live_facts;
use crate::tile_cache::LruSuperTileCache;
use crate::tile_codec::TileAuxData;

/// Stripes of a locus that one task evaluates one after the other.
pub(crate) const STRIPES_AT_ONCE: usize = 8;

/// Subjects of a window by stripe, as stripe-local identifiers.
pub(crate) type StripeSubjectSets = BTreeMap<SubjectStripeId, Bitmap>;

/// The subjects that window scans evaluate.
#[derive(Debug, Clone, Copy)]
pub(crate) enum ScanSubjects<'a> {
    All,
    /// These subjects, none of whom has data in the tiles.
    OnlyUncompacted(&'a StripeSubjectSets),
    /// These subjects, who came with the last import: their data is in the newest tile of each window
    /// and stripe. Others are not opened.
    LastImported(&'a StripeSubjectSets),
    /// These subjects, wherever their data is.
    Only(&'a StripeSubjectSets),
    /// Everybody else.
    Except(&'a StripeSubjectSets),
}

impl ScanSubjects<'_> {
    /// Whether any subject of `stripe` can be among them.
    pub(crate) fn has_stripe(&self, stripe: SubjectStripeId) -> bool {
        match self {
            Self::All | Self::Except(_) => true,
            Self::OnlyUncompacted(sets) | Self::LastImported(sets) | Self::Only(sets) => {
                sets.contains_key(&stripe)
            }
        }
    }

    /// The part of a stored tile that has their data, if any has.
    pub(crate) fn tile_of<'t>(&self, tile: &'t StripeStateRef) -> Option<Cow<'t, StripeStateRef>> {
        match self {
            Self::OnlyUncompacted(_) => None,
            Self::LastImported(_) => Some(tile.newest()),
            Self::All | Self::Only(_) | Self::Except(_) => Some(Cow::Borrowed(tile)),
        }
    }

    /// Drops the subjects of `stripe` that are not to be evaluated from `subjects`.
    pub(crate) fn restrict(&self, stripe: SubjectStripeId, subjects: &mut Bitmap) {
        match self {
            Self::All => {}
            Self::OnlyUncompacted(sets) | Self::LastImported(sets) | Self::Only(sets) => {
                match sets.get(&stripe) {
                    Some(set) => subjects.and_inplace(set),
                    None => subjects.clear(),
                }
            }
            Self::Except(sets) => {
                if let Some(set) = sets.get(&stripe) {
                    subjects.andnot_inplace(set);
                }
            }
        }
    }
}

/// Borrowed engine state evaluated by the query algebra.
#[derive(Debug, Clone, Copy)]
pub struct QueryContext<'a> {
    /// Compact root manifest (staged, read-your-writes).
    pub manifest: &'a ManifestSnapshot,
    /// Effective query policy (the store's own, or a per-query override).
    pub policy: QueryPolicy,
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
    /// Restricts the window scans, which are all that respects it.
    pub(crate) scanned: ScanSubjects<'a>,
    /// Genotypes that count as missing in them.
    pub(crate) call_filter: Option<&'a CallFilter>,
    /// Optional opt-in policy treating `Band0Uncallable` as hom-ref (`0/0`) (`#70`).
    pub(crate) assume_hom_ref: Option<&'a AssumeHomRef>,
    /// True when the engine was opened with `lazy_directory: true` and has not hydrated partitions.
    pub(crate) lazy_readonly: bool,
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
        if self.assume_hom_ref.is_some() {
            stripes.extend(self.vectors.keys().copied());
        }
        stripes
    }

    /// Returns `true` when `--assume-hom-ref` applies at `(contig, pos)`.
    pub(crate) fn assume_hom_ref_at(&self, contig: ContigId, pos: u32) -> bool {
        self.assume_hom_ref_span(contig, pos, 1)
    }

    /// Returns `true` when `--assume-hom-ref` applies to the half-open span `[pos, pos + len)`.
    pub(crate) fn assume_hom_ref_span(&self, contig: ContigId, pos: u32, len: u32) -> bool {
        self.assume_hom_ref
            .is_some_and(|mode| mode.covers_span(contig, pos, len))
    }

    /// Returns `true` when `--assume-hom-ref` applies to the queried allele's REF span (symbolic
    /// alleles and `None` use a 1-base span at `pos`, independent of stripe contents, `#70` M1).
    pub(crate) fn assume_hom_ref_for_uid(
        &self,
        contig: ContigId,
        pos: u32,
        uid: Option<AlleleUid>,
    ) -> bool {
        let len = uid
            .filter(|u| u.anchor_sort_key.first() != Some(&3))
            .and_then(|u| allele_linear_locus(&u))
            .map_or(1, |(_, _, bases)| bases);
        self.assume_hom_ref_span(contig, pos, len)
    }

    /// `true` when `modality` may contribute at `(contig, pos)`: inside its assay scope and not
    /// excluded by site QC.
    pub(crate) fn locus_in_scope(
        &self,
        modality: ModalitySlot,
        contig: ContigId,
        pos: u32,
    ) -> bool {
        let (window, _) = WindowId::from_linear_pos(contig, pos);
        self.manifest
            .assay_scope(modality)
            .contains_locus(contig, pos)
            && self.manifest.site_passes(window, modality, pos)
    }

    /// `true` when `(contig, pos)` lies in a pseudoautosomal region.
    #[must_use]
    pub fn in_par(&self, contig: ContigId, pos: u32) -> bool {
        match self.manifest.contig_kind(contig) {
            ContigPloidyKind::ChrX => self.manifest.par.is_x_par(pos),
            ContigPloidyKind::ChrY => self.manifest.par.is_y_par(pos),
            ContigPloidyKind::Autosome | ContigPloidyKind::Mitochondrial => false,
        }
    }

    /// Resolves a locus query into one genotype per subject from compacted planes and
    /// uncompacted `MemWAL` deltas.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidAllele`] if the allele is not anchored at the queried locus,
    /// or `.wtl` storage/codec errors.
    pub fn resolve(&self, query: &LocusQuery) -> Result<LocusResolution, CoreError> {
        Ok(self.resolve_inner(query, true)?.1)
    }

    /// Fails closed when the engine was opened with `lazy_directory: true` so genotype/locus
    /// queries never silently return empty (`AC=0, AN=0`) results from unhydrated partitions.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] when partitions have not been hydrated.
    pub fn ensure_hydrated(&self) -> Result<(), CoreError> {
        if self.lazy_readonly {
            return Err(CoreError::Storage(
                "genotype/locus queries require a hydrated WarptileEngine (reopen with lazy_directory: false)".to_owned(),
            ));
        }
        Ok(())
    }

    /// Fails if a karyotype metadata page failed to load during this query.
    ///
    /// # Errors
    /// Returns the first deferred karyotype storage/codec error, if any.
    pub fn ensure_karyotypes_read(&self) -> Result<(), CoreError> {
        self.partitions.karyotypes.ensure_read()
    }

    fn resolve_inner(
        &self,
        query: &LocusQuery,
        materialize: bool,
    ) -> Result<(LocusQueryResult, LocusResolution), CoreError> {
        self.ensure_hydrated()?;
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
        let empty = || LocusCollector {
            totals: LocusQueryResult {
                contig: query.contig,
                pos_0based: query.pos_0based,
                allele: query.allele,
                an: LocusAnSummary::default(),
                ac: 0,
                ac_pass: 0,
                hom_alt_subjects: 0,
                carrier_subjects: 0,
                zero_ploidy_subjects: 0,
                resolved_by_modality: [0; 8],
                somatic: Vec::new(),
                concordance: PairwiseConcordance::default(),
            },
            resolution: LocusResolution::default(),
            discordant: BTreeSet::new(),
            materialize,
        };
        // A tile of its own for each stripe, of which a large cohort has thousands.
        let stripes = Vec::from_iter(self.stripes_in_window(window));
        let parts = stripes.par_chunks(STRIPES_AT_ONCE).map(|stripes| {
            let mut out = empty();
            for &stripe in stripes {
                self.collect_stripe(locus, query.order(), stripe, &mut out)?;
            }
            Ok(out)
        });
        let parts: Vec<LocusCollector> = parts.collect::<Result<_, CoreError>>()?;
        let mut out = empty();
        for part in parts {
            out.append(part);
        }
        Ok(out.finish())
    }

    /// Aggregates a locus resolution into an exact `AC`/`AN` result.
    ///
    /// # Errors
    /// Same as [`QueryContext::resolve`].
    pub fn locus_an(&self, query: &LocusQuery) -> Result<LocusQueryResult, CoreError> {
        let (mut totals, resolution) = self.resolve_inner(query, false)?;
        totals.somatic = resolution.somatic;
        totals.concordance = resolution.concordance;
        Ok(totals)
    }

    /// Germline carriers resolved by the cascade (dosage `> 0`), ascending by subject.
    ///
    /// # Errors
    /// Same as [`QueryContext::resolve`].
    pub fn carriers(&self, query: &LocusQuery) -> Result<Vec<CarrierCall>, CoreError> {
        let res = self.resolve(query)?;
        Ok(res
            .resolved
            .iter()
            .filter_map(|r| {
                let (call, dosage) = r.call?;
                (dosage > 0).then_some(CarrierCall {
                    subject: r.subject,
                    modality: r.modality,
                    dosage,
                    hom: dosage >= 2,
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
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn witnesses(
        &self,
        contig: ContigId,
        pos: u32,
        allele: Option<AlleleUid>,
    ) -> Result<Vec<WitnessHit>, CoreError> {
        self.ensure_hydrated()?;
        let (window, _) = WindowId::from_linear_pos(contig, pos);
        let mod_passes = |m: ModalitySlot| self.locus_in_scope(m, contig, pos);
        let mut hits = Vec::new();
        for stripe in self.stripes_in_window(window) {
            let Some(vector) = self.vectors.get(&stripe) else {
                continue;
            };
            let has_wal = self.wal.has_entries(window, stripe);
            let tile_ref = self.partitions.tile_stripe_ref(window, stripe);
            if !has_wal && let Some(sref) = tile_ref {
                let view = self.tile_cache.get_or_load_view(sref)?;
                for entry in view.section_directory()? {
                    if entry.stripe != stripe || !mod_passes(entry.modality) {
                        continue;
                    }
                    if let Some(sec) = view.decode_section(stripe, entry.modality)? {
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
            for fact in load_live_facts(*self, window, stripe)? {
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
        Ok(hits)
    }

    /// Queries alleles annotated with `consequence` in `[start_0based, end_0based_excl)` on
    /// `contig` using `.wtl.ann` [`warptile_stripe::AlleleAnnotationTable`] Roaring bitmaps while
    /// preserving pangenome `GraphSnarl` alleles.
    ///
    /// # Errors
    /// Returns annotation table storage or decoding errors.
    pub fn alleles_by_consequence(
        &self,
        contig: ContigId,
        start_0based: u32,
        end_0based_excl: u32,
        consequence: ConsequenceClass,
    ) -> Result<Vec<AlleleUid>, CoreError> {
        self.ensure_hydrated()?;
        if start_0based >= end_0based_excl {
            return Ok(Vec::new());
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
            if let Some(ann_ref) = self.partitions.annotations.get(&window) {
                let table = self.tile_cache.get_or_load_annotation(ann_ref)?;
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
        Ok(matched.into_iter().collect())
    }
}

pub(crate) fn collect_cold_somatic(
    stripe: SubjectStripeId,
    target_uid: AlleleUid,
    view: &TileView,
    aux: Option<&TileAuxData>,
    vector: &StripeMvccVector,
    out: &mut Vec<SomaticHit>,
) -> Result<(), CoreError> {
    if view.has_somatic() && view.allele_index(&target_uid).is_some() {
        let tile = view.decode_without_phase()?;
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

impl WarptileEngine {
    /// Uses `policy` for all following queries of this handle instead of the stored policy.
    /// Nothing is persisted; `None` returns to the stored policy.
    pub const fn set_query_override(&mut self, policy: Option<QueryPolicy>) {
        self.query_override = policy;
    }

    /// Policy applied by queries on this handle.
    #[must_use]
    pub fn effective_query_policy(&self) -> QueryPolicy {
        self.query_override.unwrap_or(self.staged.policy)
    }
}

/// Copies of the locus expected for each subject, used to impute missing genotypes. They can be
/// wrong if a page of karyotypes cannot be read; callers should check
/// [`QueryContext::ensure_karyotypes_read`].
#[doc(hidden)]
#[must_use]
pub fn expected_copies(
    ctx: QueryContext<'_>,
    window: WindowId,
    pos: u32,
    subject: GlobalSubjectId,
) -> u8 {
    match ctx.manifest.contig_kind(window.contig) {
        ContigPloidyKind::Autosome => 2,
        kind => expected_ploidy(
            ctx.partitions
                .karyotype(subject)
                .unwrap_or(SexKaryotype::Unknown),
            kind,
            pos,
            &ctx.manifest.par,
        ),
    }
}
