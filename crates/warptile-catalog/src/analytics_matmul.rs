//! Compressive linear algebra analytics over `.wtl` Super-Tiles:
//! multi-trait batch Polygenic Risk Scoring (`X · W`) via [`warptile_stripe::score_batch_xw_wire`]
//! and multi-trait GWAS sufficient statistics (`X^T · Y`) via [`warptile_stripe::gwas_xty_wire`].

use std::collections::{BTreeMap, BTreeSet};

use croaring::Bitmap;
use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, ContigId, CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot, PrecedenceOrder,
    SubjectStripeId, VariantClass, WindowId,
};
use warptile_stripe::{TraitWeights, gwas_xty_wire, score_batch_xw_wire};

use crate::engine::WarptileEngine;
use crate::facts::{allele_graph_snarl_node, allele_linear_locus, graph_snarl_window_pos};
use crate::manifest::StripeStateRef;

/// Named per-trait allele effect-size specification for [`WarptileEngine::score_prs_batch`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BatchPrsTraitSpec {
    /// Human-readable trait name.
    pub name: String,
    /// `(allele_uid, weight)` pairs accumulated in `f64`.
    pub weights: Vec<(AlleleUid, f64)>,
}

/// Multi-trait batch PRS result returned by [`WarptileEngine::score_prs_batch`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BatchPrsOutput {
    /// Trait names in the same order as the input `traits` slice.
    pub trait_names: Vec<String>,
    /// Live scored subjects ordered ascending by [`GlobalSubjectId`].
    pub subjects: Vec<GlobalSubjectId>,
    /// Per-subject multi-trait score matrix indexed as `scores[subject_idx][trait_idx]`.
    pub scores: Vec<Vec<f64>>,
    /// Distinct weighted alleles matched in at least one `.wtl` Super-Tile per trait.
    pub matched_alleles_per_trait: Vec<u64>,
}

/// Per-site multi-trait `X^T · Y` GWAS dot-product vector returned by [`WarptileEngine::gwas_xty`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GwasSiteScore {
    /// Contig anchoring the variant site.
    pub contig: ContigId,
    /// Zero-based genomic start coordinate.
    pub pos_0based: u32,
    /// Canonical [`AlleleUid`].
    pub allele_uid: AlleleUid,
    /// Dot product `sum_i x_{i,site} * y_{i,t}` for each trait `t` in `0..phenotypes.len()`.
    pub xty: Vec<f64>,
}

struct StripeSubjectIndex {
    subject_count: usize,
    /// `(local_id, global_subject_idx)` sorted ascending by `local_id`.
    members: Vec<(LocalSubjectId, usize)>,
}

struct CohortLayout {
    subjects: Vec<GlobalSubjectId>,
    by_stripe: BTreeMap<SubjectStripeId, StripeSubjectIndex>,
}

fn collect_live_cohort_layout(
    engine: &WarptileEngine,
    modality: Option<ModalitySlot>,
) -> CohortLayout {
    let mut subject_set = BTreeSet::new();
    for (&stripe, vector) in &engine.vectors {
        let active = if let Some(m) = modality {
            vector.effective_active(m)
        } else {
            let mut merged = Bitmap::new();
            for plane in &vector.active_by_modality {
                merged.or_inplace(plane);
            }
            merged.andnot_inplace(&vector.tombstoned_subjects);
            merged
        };
        for raw_local in active.iter() {
            if let Ok(local) = u16::try_from(raw_local) {
                let sid = GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(local));
                if !engine.staged.shredded_subjects.contains(&sid) {
                    subject_set.insert(sid);
                }
            }
        }
    }

    let subjects: Vec<GlobalSubjectId> = subject_set.into_iter().collect();
    let mut by_stripe: BTreeMap<SubjectStripeId, StripeSubjectIndex> = BTreeMap::new();
    for (global_idx, &sid) in subjects.iter().enumerate() {
        let Ok(stripe) = sid.stripe_id() else {
            continue;
        };
        let local = sid.local_id();
        let entry = by_stripe
            .entry(stripe)
            .or_insert_with(|| StripeSubjectIndex {
                subject_count: 0,
                members: Vec::new(),
            });
        let needed = usize::from(local.0).saturating_add(1);
        if needed > entry.subject_count {
            entry.subject_count = needed;
        }
        entry.members.push((local, global_idx));
    }
    CohortLayout {
        subjects,
        by_stripe,
    }
}

fn allele_target_window(uid: &AlleleUid) -> Option<WindowId> {
    if let Some((contig, pos, _)) = allele_linear_locus(uid) {
        return Some(WindowId::from_linear_pos(contig, pos).0);
    }
    if let Some(node_id) = allele_graph_snarl_node(uid) {
        return Some(graph_snarl_window_pos(node_id).0);
    }
    None
}

fn resolve_winning_modality(
    engine: &WarptileEngine,
    stripe: SubjectStripeId,
    local: LocalSubjectId,
    modality: Option<ModalitySlot>,
    order: PrecedenceOrder,
) -> Option<ModalitySlot> {
    let vector = engine.vectors.get(&stripe)?;
    if let Some(m) = modality {
        return vector.is_active(local, m).then_some(m);
    }
    order.0.into_iter().find(|&m| vector.is_active(local, m))
}

struct PartitionedTraitWeights {
    by_window: BTreeMap<WindowId, BTreeMap<AlleleUid, Vec<f64>>>,
    fallback: BTreeMap<AlleleUid, Vec<f64>>,
    allele_traits: BTreeMap<AlleleUid, Vec<usize>>,
}

fn partition_trait_weights(
    traits: &[BatchPrsTraitSpec],
) -> Result<PartitionedTraitWeights, CoreError> {
    let n_traits = traits.len();
    let mut by_window: BTreeMap<WindowId, BTreeMap<AlleleUid, Vec<f64>>> = BTreeMap::new();
    let mut fallback: BTreeMap<AlleleUid, Vec<f64>> = BTreeMap::new();
    let mut allele_traits: BTreeMap<AlleleUid, Vec<usize>> = BTreeMap::new();

    for (t_idx, spec) in traits.iter().enumerate() {
        for &(uid, w) in &spec.weights {
            if !w.is_finite() {
                return Err(CoreError::Codec(format!(
                    "non-finite batch PRS weight {w} for trait '{}'",
                    spec.name
                )));
            }
            let trait_list = allele_traits.entry(uid).or_default();
            if trait_list.last() != Some(&t_idx) {
                trait_list.push(t_idx);
            }
            let slot = match allele_target_window(&uid) {
                Some(win) => by_window
                    .entry(win)
                    .or_default()
                    .entry(uid)
                    .or_insert_with(|| vec![0.0_f64; n_traits]),
                None => fallback
                    .entry(uid)
                    .or_insert_with(|| vec![0.0_f64; n_traits]),
            };
            if let Some(dst) = slot.get_mut(t_idx) {
                *dst += w;
            }
        }
    }
    Ok(PartitionedTraitWeights {
        by_window,
        fallback,
        allele_traits,
    })
}

type StripeModMembers =
    BTreeMap<SubjectStripeId, BTreeMap<ModalitySlot, Vec<(LocalSubjectId, usize)>>>;

fn build_stripe_mod_members(
    engine: &WarptileEngine,
    layout: &CohortLayout,
    modality: Option<ModalitySlot>,
    order: PrecedenceOrder,
) -> StripeModMembers {
    let mut out: StripeModMembers = BTreeMap::new();
    for (&stripe, s_idx) in &layout.by_stripe {
        let mod_map = out.entry(stripe).or_default();
        for &(local, g_idx) in &s_idx.members {
            if let Some(m) = resolve_winning_modality(engine, stripe, local, modality, order) {
                mod_map.entry(m).or_default().push((local, g_idx));
            }
        }
    }
    out
}

impl WarptileEngine {
    /// Computes exact compressive multi-trait batch Polygenic Risk Scores (`X · W`) directly over
    /// `.wtl` Super-Tile wire bytes via [`warptile_stripe::score_batch_xw_wire`], scoring all
    /// traits in a single pass per touched `.wtl` tile without dense genotype materialization.
    ///
    /// * When `modality` is `Some(m)`, only germline section `m` and its live subjects are scored.
    /// * When `modality` is `None`, every live subject is scored using its highest-precedence
    ///   active modality (`PrecedenceOrder::default_for_class(VariantClass::Snv)`) with zero
    ///   double-counting across overlapping modalities.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if any trait weight is non-finite, or storage/wire errors
    /// while reading compacted `.wtl` tiles.
    pub fn score_prs_batch(
        &self,
        traits: &[BatchPrsTraitSpec],
        modality: Option<ModalitySlot>,
    ) -> Result<BatchPrsOutput, CoreError> {
        let n_traits = traits.len();
        let trait_names: Vec<String> = traits.iter().map(|t| t.name.clone()).collect();
        let layout = collect_live_cohort_layout(self, modality);
        let n_subjects = layout.subjects.len();
        let partitioned = partition_trait_weights(traits)?;

        let mut scores: Vec<Vec<f64>> = vec![vec![0.0_f64; n_traits]; n_subjects];
        let mut matched_sets: Vec<BTreeSet<AlleleUid>> = vec![BTreeSet::new(); n_traits];
        if n_traits == 0
            || n_subjects == 0
            || (partitioned.by_window.is_empty() && partitioned.fallback.is_empty())
        {
            return Ok(BatchPrsOutput {
                trait_names,
                subjects: layout.subjects,
                scores,
                matched_alleles_per_trait: vec![0; n_traits],
            });
        }

        let order = PrecedenceOrder::default_for_class(VariantClass::Snv);
        let target_windows: BTreeSet<WindowId> = if partitioned.fallback.is_empty() {
            partitioned.by_window.keys().copied().collect()
        } else {
            self.partitions
                .super_tiles
                .keys()
                .map(|id| id.window)
                .collect()
        };
        let stripe_mod_members = build_stripe_mod_members(self, &layout, modality, order);

        let work = collect_prs_work(self, &target_windows, &layout, &stripe_mod_members);

        let eval_prs_tile = |(window, stripe, sref): &(
            WindowId,
            SubjectStripeId,
            &StripeStateRef,
        )|
         -> Result<Option<TilePrsPartial>, CoreError> {
            let (Some(s_idx), Some(mod_map)) =
                (layout.by_stripe.get(stripe), stripe_mod_members.get(stripe))
            else {
                return Ok(None);
            };
            let view = self.tile_cache.get_or_load_view(sref)?;
            let win_map = partitioned.by_window.get(window);
            let (tile_weights, matched_uids) =
                collect_tile_weights(&view, win_map, &partitioned.fallback);
            if tile_weights.is_empty() {
                return Ok(None);
            }
            let partial_scores = score_tile_modalities(
                &view,
                *stripe,
                s_idx.subject_count,
                n_traits,
                &tile_weights,
                mod_map,
            )?;
            Ok(Some(TilePrsPartial {
                matched_uids,
                subject_scores: partial_scores,
            }))
        };

        let partials: Vec<Option<TilePrsPartial>> = if work.len() <= 1 {
            work.iter()
                .map(eval_prs_tile)
                .collect::<Result<Vec<_>, _>>()?
        } else {
            use rayon::prelude::*;
            work.par_iter()
                .map(eval_prs_tile)
                .collect::<Result<Vec<_>, _>>()?
        };

        for partial in partials.into_iter().flatten() {
            for uid in &partial.matched_uids {
                record_matched_allele(uid, &partitioned.allele_traits, &mut matched_sets);
            }
            for (g_idx, delta) in partial.subject_scores {
                if let Some(dst) = scores.get_mut(g_idx) {
                    for (d, &s) in dst.iter_mut().zip(delta.iter()) {
                        *d += s;
                    }
                }
            }
        }

        let matched_alleles_per_trait = matched_sets
            .iter()
            .map(|s| u64::try_from(s.len()).unwrap_or(u64::MAX))
            .collect();
        Ok(BatchPrsOutput {
            trait_names,
            subjects: layout.subjects,
            scores,
            matched_alleles_per_trait,
        })
    }

    /// Computes exact compressive multi-trait GWAS sufficient statistics (`X^T · Y`) directly
    /// over `.wtl` Super-Tile wire bytes via [`warptile_stripe::gwas_xty_wire`].
    ///
    /// * `phenotypes` is a slice of trait phenotype vectors `phenotypes[trait_idx][subject_idx]`,
    ///   where each inner vector has length equal to the number of live cohort subjects ordered
    ///   ascending by [`GlobalSubjectId`] (matching [`BatchPrsOutput::subjects`]).
    /// * Optional `(contig, start_0based, end_0based_excl)` restrict evaluation to matching windows
    ///   and site coordinates `[start_0based, end_0based_excl)`.
    /// * Optional `modality` restricts evaluation to a single modality section; when `None`, each
    ///   subject contributes through its highest-precedence active modality without double counting.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on phenotype dimension mismatches or non-finite values, or
    /// storage/wire errors while reading compacted `.wtl` tiles.
    pub fn gwas_xty(
        &self,
        phenotypes: &[Vec<f64>],
        contig: Option<ContigId>,
        start_0based: Option<u32>,
        end_0based_excl: Option<u32>,
        modality: Option<ModalitySlot>,
    ) -> Result<Vec<GwasSiteScore>, CoreError> {
        let n_traits = phenotypes.len();
        if n_traits == 0 {
            return Ok(Vec::new());
        }
        if let (Some(s), Some(e)) = (start_0based, end_0based_excl)
            && s >= e
        {
            return Ok(Vec::new());
        }

        let layout = collect_live_cohort_layout(self, modality);
        let n_subjects = layout.subjects.len();
        for (t_idx, pheno) in phenotypes.iter().enumerate() {
            if pheno.len() != n_subjects {
                return Err(CoreError::Codec(format!(
                    "phenotype trait {t_idx} length {} does not match live subject count {n_subjects}",
                    pheno.len()
                )));
            }
            for &y in pheno {
                if !y.is_finite() {
                    return Err(CoreError::Codec(format!(
                        "non-finite phenotype value {y} in trait {t_idx}"
                    )));
                }
            }
        }
        if n_subjects == 0 {
            return Ok(Vec::new());
        }

        let order = PrecedenceOrder::default_for_class(VariantClass::Snv);
        let stripe_phenos =
            build_stripe_phenotype_buffers(self, &layout, phenotypes, modality, order)?;

        let tiles = collect_filtered_tile_refs(self, contig, start_0based, end_0based_excl);
        let eval_gwas_tile = |&(window, stripe, sref): &(
            WindowId,
            SubjectStripeId,
            &StripeStateRef,
        )|
         -> Result<Vec<GwasSiteScore>, CoreError> {
            let Some((subject_count, mod_bufs)) = stripe_phenos.get(&stripe) else {
                return Ok(Vec::new());
            };
            let view = self.tile_cache.get_or_load_view(sref)?;
            let mut local_sites: Vec<GwasSiteScore> = Vec::new();
            for (&m, pheno_buf) in mod_bufs {
                if view.section_entry(stripe, m).is_none() {
                    continue;
                }
                let raw_dots =
                    gwas_xty_wire(&view, stripe, m, pheno_buf, n_traits, *subject_count)?;
                local_sites.reserve(raw_dots.len());
                for (allele_idx, dots) in raw_dots {
                    let Some(allele) = view.allele(allele_idx)? else {
                        continue;
                    };
                    if start_0based.is_some_and(|s| allele.pos_0based < s)
                        || end_0based_excl.is_some_and(|e| allele.pos_0based >= e)
                    {
                        continue;
                    }
                    local_sites.push(GwasSiteScore {
                        contig: window.contig,
                        pos_0based: allele.pos_0based,
                        allele_uid: allele.uid,
                        xty: dots,
                    });
                }
            }
            Ok(local_sites)
        };

        let per_tile: Vec<Vec<GwasSiteScore>> = if tiles.len() <= 1 {
            tiles
                .iter()
                .map(eval_gwas_tile)
                .collect::<Result<Vec<_>, _>>()?
        } else {
            use rayon::prelude::*;
            tiles
                .par_iter()
                .map(eval_gwas_tile)
                .collect::<Result<Vec<_>, _>>()?
        };

        Ok(merge_gwas_site_scores(per_tile))
    }
}

struct TilePrsPartial {
    matched_uids: Vec<AlleleUid>,
    subject_scores: Vec<(usize, Vec<f64>)>,
}

fn collect_prs_work<'a>(
    engine: &'a WarptileEngine,
    target_windows: &BTreeSet<WindowId>,
    layout: &CohortLayout,
    stripe_mod_members: &StripeModMembers,
) -> Vec<(WindowId, SubjectStripeId, &'a StripeStateRef)> {
    let mut work = Vec::new();
    for &window in target_windows {
        for stripe in engine.partitions.compacted_stripes_in_window(window) {
            if let Some(sref) = engine.partitions.tile_stripe_ref(window, stripe)
                && layout.by_stripe.contains_key(&stripe)
                && stripe_mod_members
                    .get(&stripe)
                    .is_some_and(|m| !m.is_empty())
            {
                work.push((window, stripe, sref));
            }
        }
    }
    work
}

fn merge_gwas_site_scores(per_tile: Vec<Vec<GwasSiteScore>>) -> Vec<GwasSiteScore> {
    let total: usize = per_tile.iter().map(Vec::len).sum();
    if total == 0 {
        return Vec::new();
    }
    let mut flat = Vec::with_capacity(total);
    for chunk in per_tile {
        flat.extend(chunk);
    }
    // Stable sort preserves deterministic (window, stripe, modality) addition order across duplicates.
    flat.sort_by_key(|s| (s.contig, s.pos_0based, s.allele_uid));
    let mut merged: Vec<GwasSiteScore> = Vec::with_capacity(flat.len());
    for site in flat {
        if let Some(last) = merged.last_mut()
            && last.contig == site.contig
            && last.pos_0based == site.pos_0based
            && last.allele_uid == site.allele_uid
        {
            for (dst, &val) in last.xty.iter_mut().zip(site.xty.iter()) {
                *dst += val;
            }
        } else {
            merged.push(site);
        }
    }
    merged
}

fn collect_tile_weights<'a>(
    view: &warptile_stripe::SuperTileView<bytes::Bytes>,
    win_map: Option<&'a BTreeMap<AlleleUid, Vec<f64>>>,
    fallback: &'a BTreeMap<AlleleUid, Vec<f64>>,
) -> (Vec<TraitWeights<'a>>, Vec<AlleleUid>) {
    let mut tile_weights = Vec::new();
    let mut matched = Vec::new();
    if let Some(wm) = win_map {
        for (uid, w_vec) in wm {
            if let Some(a_idx) = view.allele_index(uid) {
                tile_weights.push(TraitWeights {
                    allele_idx: a_idx,
                    weights: w_vec.as_slice(),
                });
                matched.push(*uid);
            }
        }
    }
    for (uid, w_vec) in fallback {
        if let Some(a_idx) = view.allele_index(uid) {
            tile_weights.push(TraitWeights {
                allele_idx: a_idx,
                weights: w_vec.as_slice(),
            });
            matched.push(*uid);
        }
    }
    (tile_weights, matched)
}

fn score_tile_modalities(
    view: &warptile_stripe::SuperTileView<bytes::Bytes>,
    stripe: SubjectStripeId,
    subject_count: usize,
    n_traits: usize,
    tile_weights: &[TraitWeights<'_>],
    mod_map: &BTreeMap<ModalitySlot, Vec<(LocalSubjectId, usize)>>,
) -> Result<Vec<(usize, Vec<f64>)>, CoreError> {
    let buf_len = subject_count
        .checked_mul(n_traits)
        .ok_or(CoreError::IntegerOverflow {
            context: "batch PRS stripe score buffer",
        })?;
    let mut stripe_buf = vec![0.0_f64; buf_len];
    let total_members: usize = mod_map.values().map(Vec::len).sum();
    let mut out: Vec<(usize, Vec<f64>)> = Vec::with_capacity(total_members);

    for (&m, members) in mod_map {
        if view.section_entry(stripe, m).is_none() {
            continue;
        }
        stripe_buf.fill(0.0);
        score_batch_xw_wire(
            view,
            stripe,
            m,
            tile_weights,
            n_traits,
            subject_count,
            &mut stripe_buf,
        )?;
        for &(local, g_idx) in members {
            let src_start = usize::from(local.0).saturating_mul(n_traits);
            if let Some(src) = stripe_buf.get(src_start..src_start.saturating_add(n_traits))
                && src.iter().any(|&v| v != 0.0)
            {
                out.push((g_idx, src.to_vec()));
            }
        }
    }
    Ok(out)
}

fn record_matched_allele(
    uid: &AlleleUid,
    allele_traits: &BTreeMap<AlleleUid, Vec<usize>>,
    matched_sets: &mut [BTreeSet<AlleleUid>],
) {
    if let Some(t_list) = allele_traits.get(uid) {
        for &t_idx in t_list {
            if let Some(set) = matched_sets.get_mut(t_idx) {
                set.insert(*uid);
            }
        }
    }
}

type StripePhenoMap = BTreeMap<SubjectStripeId, (usize, BTreeMap<ModalitySlot, Vec<f64>>)>;

fn build_stripe_phenotype_buffers(
    engine: &WarptileEngine,
    layout: &CohortLayout,
    phenotypes: &[Vec<f64>],
    modality: Option<ModalitySlot>,
    order: PrecedenceOrder,
) -> Result<StripePhenoMap, CoreError> {
    let n_traits = phenotypes.len();
    let mut out: StripePhenoMap = BTreeMap::new();
    for (&stripe, s_idx) in &layout.by_stripe {
        let buf_len =
            s_idx
                .subject_count
                .checked_mul(n_traits)
                .ok_or(CoreError::IntegerOverflow {
                    context: "GWAS stripe phenotype buffer",
                })?;
        let mut by_mod: BTreeMap<ModalitySlot, Vec<f64>> = BTreeMap::new();
        for &(local, g_idx) in &s_idx.members {
            let Some(m) = resolve_winning_modality(engine, stripe, local, modality, order) else {
                continue;
            };
            let buf = by_mod.entry(m).or_insert_with(|| vec![0.0_f64; buf_len]);
            let row_start = usize::from(local.0).saturating_mul(n_traits);
            if let Some(row) = buf.get_mut(row_start..row_start.saturating_add(n_traits)) {
                for (dst, pheno) in row.iter_mut().zip(phenotypes.iter()) {
                    if let Some(&y) = pheno.get(g_idx) {
                        *dst = y;
                    }
                }
            }
        }
        if !by_mod.is_empty() {
            out.insert(stripe, (s_idx.subject_count, by_mod));
        }
    }
    Ok(out)
}

fn collect_filtered_tile_refs(
    engine: &WarptileEngine,
    contig: Option<ContigId>,
    start_0based: Option<u32>,
    end_0based_excl: Option<u32>,
) -> Vec<(WindowId, SubjectStripeId, &StripeStateRef)> {
    let mut out = Vec::new();
    for (tile_id, desc) in &engine.partitions.super_tiles {
        let win = tile_id.window;
        if contig.is_some_and(|c| win.contig != c) {
            continue;
        }
        if start_0based.is_some_and(|s| win.end_pos_0based() <= u64::from(s)) {
            continue;
        }
        if end_0based_excl.is_some_and(|e| win.start_pos_0based() >= u64::from(e)) {
            continue;
        }
        for sref in desc.stripes.values() {
            out.push((win, sref.stripe, sref));
        }
    }
    out
}
