//! Batched per-subject genotype scan for matrix exports (`VCF`, `BCF`, `PGEN`, `VCZ`) and the
//! window-batched live-carrier check used to prune orphaned alleles after a deletion.
//!
//! Each touched `(window, stripe)` is loaded once. Loci with one active modality, uniform diploid
//! ploidy and no spanning deletion are read straight from the planes; every other locus goes
//! through the same per-stripe resolvers as [`WarptileEngine::query_locus_an`].

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::sync::Arc;

use bytes::Bytes;
use rayon::prelude::*;
use warptile_core::{
    AlleleUid, CallabilityBand, ContigPloidyKind, CoreError, GlobalSubjectId, LocalSubjectId,
    ModalitySlot, SubjectStripeId, WindowId,
};
use warptile_stripe::{
    CallabilityForwardCursor, ModalitySection, StripeBitset, SuperTileView, dequantize_gq,
};

use crate::engine::WarptileEngine;
use crate::facts::{Fact, allele_linear_locus, covers};
use crate::model::LocusQuery;
use crate::query::{Locus, LocusResolution, QueryContext, collect_cold_somatic};
use crate::query_cascade::CascadeScratch;
use crate::query_region::load_hot_stripe_facts;
use crate::tile_codec::TileAuxData;

/// Loci evaluated per parallel work item (each owns one forward callability cursor per section).
const LOCI_PER_TASK: usize = 64;
const NO_COLUMN: u32 = u32::MAX;

/// Resolved genotype of one subject for one allele. The default value means "not called".
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct GenotypeCell {
    /// Called allele copies including `*` (`0` = missing or zero-ploidy).
    pub ploidy: u8,
    /// Spanning-deletion (`*`) copies.
    pub star: u8,
    /// Copies of the queried allele.
    pub dosage: u8,
    /// Genotype quality of a carrier (`0` when absent, always `0` for non-carriers).
    pub gq: u8,
    /// `FILTER` pass flag of a carrier.
    pub pass: bool,
}

/// Maps subjects onto dense output columns.
#[derive(Debug, Clone, Default)]
pub struct CohortColumns {
    by_stripe: BTreeMap<SubjectStripeId, Vec<u32>>,
    len: usize,
}

impl CohortColumns {
    /// Assigns column `i` to `subjects[i]`.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on an unrepresentable subject or column index.
    pub fn new(subjects: &[GlobalSubjectId]) -> Result<Self, CoreError> {
        let mut by_stripe: BTreeMap<SubjectStripeId, Vec<u32>> = BTreeMap::new();
        for (idx, subject) in subjects.iter().enumerate() {
            let column = u32::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
                context: "cohort column index (u32)",
            })?;
            let local = usize::from(subject.local_id().0);
            let columns = by_stripe.entry(subject.stripe_id()?).or_default();
            if columns.len() <= local {
                columns.resize(local.saturating_add(1), NO_COLUMN);
            }
            if let Some(slot) = columns.get_mut(local) {
                *slot = column;
            }
        }
        Ok(Self {
            by_stripe,
            len: subjects.len(),
        })
    }

    /// Number of output columns.
    #[must_use]
    pub const fn len(&self) -> usize {
        self.len
    }

    /// Returns `true` when no subject is mapped.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.len == 0
    }
}

fn column_of(columns: &[u32], local: LocalSubjectId) -> Option<usize> {
    let &column = columns.get(usize::from(local.0))?;
    (column != NO_COLUMN)
        .then(|| usize::try_from(column).ok())
        .flatten()
}

struct ColdSection {
    modality: ModalitySlot,
    section: ModalitySection,
    active: Box<StripeBitset>,
}

struct ColdStripe<'a> {
    stripe: SubjectStripeId,
    columns: &'a [u32],
    view: SuperTileView<Bytes>,
    aux: Option<Arc<TileAuxData>>,
    sections: Vec<ColdSection>,
}

struct HotStripe<'a> {
    stripe: SubjectStripeId,
    columns: &'a [u32],
    facts: Vec<Fact>,
}

struct WindowState<'a> {
    cold: Vec<ColdStripe<'a>>,
    hot: Vec<HotStripe<'a>>,
}

impl ColdStripe<'_> {
    /// The only active section, when every subject is diploid and no `*` applies at `pos`.
    fn simple_section(&self, ctx: QueryContext<'_>, locus: Locus) -> Option<&ColdSection> {
        let [only] = self.sections.as_slice() else {
            return None;
        };
        let band0_aux = ctx.manifest.policy.min_ref_band == CallabilityBand::Band0Uncallable
            && self.aux.is_some();
        if band0_aux || ctx.manifest.contig_kind(locus.contig) != ContigPloidyKind::Autosome {
            return None;
        }
        let sec = &only.section;
        if sec
            .ploidy
            .iter()
            .any(|p| covers(p.start_0based, p.end_0based_excl, locus.pos))
            || sec.stars.iter().any(|s| s.pos_0based == locus.pos)
        {
            return None;
        }
        if !sec.spanning_deletions.is_empty() {
            let offset = u64::from(locus.pos).saturating_sub(locus.window.start_pos_0based());
            let (het, hom) = sec.spanning_deletions.star_at(u16::try_from(offset).ok()?);
            if !het.is_empty() || !hom.is_empty() {
                return None;
            }
        }
        Some(only)
    }
}

impl WarptileEngine {
    /// Resolves every subject of `columns` at each locus, returning one row of
    /// [`GenotypeCell`]s (indexed by column) per locus. Each locus must name its allele.
    ///
    /// Memory is `loci.len() * columns.len()` cells, so callers batch large regions.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidAllele`] for a locus whose allele is absent or anchored
    /// elsewhere, or `.wtl` storage and decoding errors.
    pub fn scan_genotypes(
        &self,
        loci: &[LocusQuery],
        columns: &CohortColumns,
    ) -> Result<Vec<Vec<GenotypeCell>>, CoreError> {
        let ctx = self.query_context();
        let mut resolved = Vec::with_capacity(loci.len());
        for query in loci {
            let anchored = query
                .allele
                .as_ref()
                .and_then(allele_linear_locus)
                .is_some_and(|(c, p, _)| c == query.contig && p == query.pos_0based);
            if !anchored {
                return Err(CoreError::InvalidAllele(format!(
                    "genotype scan needs an allele anchored at {}:{}",
                    query.contig.0, query.pos_0based
                )));
            }
            resolved.push(Locus {
                contig: query.contig,
                pos: query.pos_0based,
                window: WindowId::from_linear_pos(query.contig, query.pos_0based).0,
                allele: query.allele,
            });
        }
        let pairs: Vec<(Locus, &LocusQuery)> = resolved.into_iter().zip(loci).collect();
        let groups: Vec<&[(Locus, &LocusQuery)]> =
            pairs.chunk_by(|a, b| a.0.window == b.0.window).collect();
        let states: Vec<WindowState<'_>> = groups
            .par_iter()
            .filter_map(|group| group.first())
            .map(|(locus, _)| load_window(ctx, locus.window, columns))
            .collect::<Result<_, _>>()?;
        let tasks: Vec<(&WindowState<'_>, &[(Locus, &LocusQuery)])> = states
            .iter()
            .zip(&groups)
            .flat_map(|(state, group)| group.chunks(LOCI_PER_TASK).map(move |c| (state, c)))
            .collect();
        let rows: Vec<Vec<Vec<GenotypeCell>>> = tasks
            .par_iter()
            .map(|(state, chunk)| scan_chunk(ctx, state, chunk, columns.len()))
            .collect::<Result<_, _>>()?;
        Ok(rows.into_iter().flatten().collect())
    }

    /// Returns the subset of `candidates` that still have a live germline carrier or somatic call,
    /// ignoring calls of `exclude`. Each touched tile is loaded once.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn alleles_with_live_calls(
        &self,
        candidates: &[AlleleUid],
        exclude: Option<GlobalSubjectId>,
    ) -> Result<HashSet<AlleleUid>, CoreError> {
        let ctx = self.query_context();
        let mut by_window: BTreeMap<WindowId, HashSet<AlleleUid>> = BTreeMap::new();
        for uid in candidates {
            if let Some((contig, pos, _)) = allele_linear_locus(uid) {
                by_window
                    .entry(WindowId::from_linear_pos(contig, pos).0)
                    .or_default()
                    .insert(*uid);
            }
        }
        let work: Vec<(WindowId, HashSet<AlleleUid>)> = by_window.into_iter().collect();
        let live: Vec<HashSet<AlleleUid>> = work
            .par_iter()
            .map(|(window, uids)| live_in_window(ctx, *window, uids, exclude))
            .collect::<Result<_, _>>()?;
        Ok(live.into_iter().flatten().collect())
    }
}

fn load_window<'a>(
    ctx: QueryContext<'_>,
    window: WindowId,
    columns: &'a CohortColumns,
) -> Result<WindowState<'a>, CoreError> {
    let mut state = WindowState {
        cold: Vec::new(),
        hot: Vec::new(),
    };
    for stripe in ctx.stripes_in_window(window) {
        let (Some(stripe_columns), Some(vector)) =
            (columns.by_stripe.get(&stripe), ctx.vectors.get(&stripe))
        else {
            continue;
        };
        let tile_ref = ctx.partitions.tile_stripe_ref(window, stripe);
        if !ctx.wal.has_entries(window, stripe)
            && let Some(sref) = tile_ref
        {
            let cached = ctx.tile_cache.get_or_load_tile(sref)?;
            let mut sections = Vec::new();
            for entry in cached.view.section_directory()? {
                if entry.stripe != stripe {
                    continue;
                }
                let active_bitmap = vector.effective_active(entry.modality);
                if active_bitmap.is_empty() {
                    continue;
                }
                if let Some(section) = cached.view.decode_section(stripe, entry.modality)? {
                    let mut active = Box::new(StripeBitset::new());
                    active.fill_from_roaring(&active_bitmap)?;
                    sections.push(ColdSection {
                        modality: entry.modality,
                        section,
                        active,
                    });
                }
            }
            state.cold.push(ColdStripe {
                stripe,
                columns: stripe_columns,
                view: cached.view,
                aux: cached.aux,
                sections,
            });
        } else {
            state.hot.push(HotStripe {
                stripe,
                columns: stripe_columns,
                facts: load_hot_stripe_facts(ctx, window, stripe, tile_ref)?,
            });
        }
    }
    Ok(state)
}

/// Facts of `facts` that can affect each requested position (ascending `positions`).
fn facts_by_position(facts: &[Fact], positions: &[u32]) -> Vec<Vec<Fact>> {
    let mut out: Vec<Vec<Fact>> = positions.iter().map(|_| Vec::new()).collect();
    for fact in facts {
        let (start, end) = match fact {
            Fact::Call(c) => match allele_linear_locus(&c.allele_uid) {
                Some((_, pos, _)) => (pos, pos.saturating_add(1)),
                None => continue,
            },
            Fact::Band(b) => (b.start_0based, b.end_0based_excl),
            Fact::Star(s) => (s.start_0based, s.end_0based_excl),
            Fact::Ploidy(p) => (p.start_0based, p.end_0based_excl),
            Fact::Witness(_) => continue,
        };
        let lo = positions.partition_point(|&p| p < start);
        let hi = positions.partition_point(|&p| p < end);
        for bucket in out.get_mut(lo..hi).into_iter().flatten() {
            bucket.push(*fact);
        }
    }
    out
}

fn scan_chunk(
    ctx: QueryContext<'_>,
    state: &WindowState<'_>,
    chunk: &[(Locus, &LocusQuery)],
    n_columns: usize,
) -> Result<Vec<Vec<GenotypeCell>>, CoreError> {
    let mut positions: Vec<u32> = chunk.iter().map(|(l, _)| l.pos).collect();
    positions.sort_unstable();
    positions.dedup();
    let hot_facts: Vec<Vec<Vec<Fact>>> = state
        .hot
        .iter()
        .map(|h| facts_by_position(&h.facts, &positions))
        .collect();
    let mut cursors: Vec<Option<Box<CallabilityForwardCursor>>> =
        state.cold.iter().map(|_| None).collect();
    let mut mask = Box::new(StripeBitset::new());
    let mut scratch: Option<CascadeScratch> = None;
    let mut discordant = BTreeSet::new();
    let mut rows = Vec::with_capacity(chunk.len());

    for (locus, query) in chunk {
        let mut row = vec![GenotypeCell::default(); n_columns];
        for (cold, cursor) in state.cold.iter().zip(&mut cursors) {
            if let Some(sec) = cold.simple_section(ctx, *locus) {
                scan_simple(ctx, cold, sec, *locus, cursor, &mut mask, &mut row)?;
            } else {
                let mut out = LocusResolution::default();
                ctx.resolve_cold_tile_stripe(
                    *locus,
                    query.order(),
                    cold.stripe,
                    &cold.view,
                    cold.aux.as_deref(),
                    scratch.get_or_insert_with(CascadeScratch::new),
                    &mut out,
                    &mut discordant,
                )?;
                scatter(&out, cold.columns, &mut row);
            }
        }
        let pos_idx = positions.partition_point(|&p| p < locus.pos);
        for (hot, buckets) in state.hot.iter().zip(&hot_facts) {
            let facts = buckets.get(pos_idx).map_or(&[][..], Vec::as_slice);
            if facts.is_empty() {
                continue;
            }
            let mut out = LocusResolution::default();
            ctx.resolve_facts_stripe(
                *locus,
                query.order(),
                hot.stripe,
                facts,
                &mut scratch,
                &mut out,
                &mut discordant,
            )?;
            scatter(&out, hot.columns, &mut row);
        }
        rows.push(row);
    }
    Ok(rows)
}

fn scatter(resolution: &LocusResolution, columns: &[u32], row: &mut [GenotypeCell]) {
    for r in &resolution.resolved {
        if let Some(cell) =
            column_of(columns, r.subject.local_id()).and_then(|column| row.get_mut(column))
        {
            *cell = GenotypeCell {
                ploidy: r.ploidy,
                star: r.star,
                ..GenotypeCell::default()
            };
            if let Some((call, dosage)) = r.call
                && dosage > 0
            {
                cell.dosage = dosage;
                cell.gq = call.gq;
                cell.pass = call.pass;
            }
        }
    }
}

fn scan_simple(
    ctx: QueryContext<'_>,
    cold: &ColdStripe<'_>,
    sec: &ColdSection,
    locus: Locus,
    cursor: &mut Option<Box<CallabilityForwardCursor>>,
    mask: &mut StripeBitset,
    row: &mut [GenotypeCell],
) -> Result<(), CoreError> {
    let Some(uid) = locus.allele else {
        return Ok(());
    };
    if !ctx
        .manifest
        .assay_scope(sec.modality)
        .contains_locus(locus.contig, locus.pos)
        || !ctx
            .manifest
            .site_passes(locus.window, sec.modality, locus.pos)
    {
        return Ok(());
    }
    let min_band = ctx
        .manifest
        .policy
        .min_ref_band
        .max(CallabilityBand::Band1Low);
    let cursor = match cursor {
        Some(c) => c,
        None => cursor.insert(Box::new(sec.section.callability.forward_cursor()?)),
    };
    cursor.advance_and_fill_ref_pass(locus.pos, min_band, mask)?;
    let site_of = |allele_idx: u32| {
        sec.section
            .sites
            .iter()
            .find(|s| s.allele_idx() == allele_idx)
    };
    for (allele_idx, _) in cold.view.alleles_at_pos(locus.pos)? {
        if let Some(site) = site_of(allele_idx) {
            mask.or_from_roaring(site.carriers())?;
        }
    }
    mask.and_inplace(&sec.active);
    for local in mask.iter_ones() {
        if let Some(cell) = column_of(cold.columns, local).and_then(|c| row.get_mut(c)) {
            cell.ploidy = 2;
        }
    }
    let Some(site) = cold.view.allele_index(&uid).and_then(site_of) else {
        return Ok(());
    };
    for (rank, raw) in site.carriers().iter().enumerate() {
        let Ok(local) = u16::try_from(raw).map(LocalSubjectId) else {
            continue;
        };
        if !mask.contains(local) {
            continue;
        }
        if let Some(cell) = column_of(cold.columns, local).and_then(|c| row.get_mut(c)) {
            cell.dosage = if site.hom_alt().contains(raw) { 2 } else { 1 };
            cell.pass = site.pass().contains(raw);
            cell.gq = cold
                .aux
                .as_ref()
                .and_then(|a| a.get_exact_call_attr(sec.modality, &uid, local.0))
                .map_or_else(
                    || site.gq_bins().get(rank).copied().map_or(0, dequantize_gq),
                    |(gq, _)| gq,
                );
        }
    }
    Ok(())
}

fn live_in_window(
    ctx: QueryContext<'_>,
    window: WindowId,
    uids: &HashSet<AlleleUid>,
    exclude: Option<GlobalSubjectId>,
) -> Result<HashSet<AlleleUid>, CoreError> {
    let mut live = HashSet::new();
    for stripe in ctx.stripes_in_window(window) {
        if live.len() == uids.len() {
            break;
        }
        let Some(vector) = ctx.vectors.get(&stripe) else {
            continue;
        };
        let tile_ref = ctx.partitions.tile_stripe_ref(window, stripe);
        if !ctx.wal.has_entries(window, stripe)
            && let Some(sref) = tile_ref
        {
            let cached = ctx.tile_cache.get_or_load_tile(sref)?;
            let excluded_local = exclude
                .filter(|s| s.stripe_id().is_ok_and(|x| x == stripe))
                .map(|s| u32::from(s.local_id().0));
            for entry in cached.view.section_directory()? {
                if entry.stripe != stripe {
                    continue;
                }
                let mut active = vector.effective_active(entry.modality);
                if let Some(local) = excluded_local {
                    active.remove(local);
                }
                let Some(section) = cached.view.decode_section(stripe, entry.modality)? else {
                    continue;
                };
                for site in &section.sites {
                    if site.carriers().intersect(&active)
                        && let Some(allele) = cached.view.allele(site.allele_idx())?
                        && uids.contains(&allele.uid)
                    {
                        live.insert(allele.uid);
                    }
                }
            }
            for uid in uids {
                if live.contains(uid) {
                    continue;
                }
                let mut hits = Vec::new();
                collect_cold_somatic(
                    stripe,
                    *uid,
                    &cached.view,
                    cached.aux.as_deref(),
                    vector,
                    &mut hits,
                )?;
                if hits.iter().any(|h| Some(h.subject) != exclude) {
                    live.insert(*uid);
                }
            }
        } else {
            for fact in load_hot_stripe_facts(ctx, window, stripe, tile_ref)? {
                if let Fact::Call(c) = fact
                    && (c.dosage > 0 || c.somatic)
                    && Some(c.subject) != exclude
                    && uids.contains(&c.allele_uid)
                {
                    live.insert(c.allele_uid);
                }
            }
        }
    }
    Ok(live)
}
