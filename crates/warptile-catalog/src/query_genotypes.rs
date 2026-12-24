//! Batched per-subject genotype scan for matrix exports (`VCF`, `BCF`, `PGEN`, `VCZ`) and the
//! window-batched live-carrier check used to prune orphaned alleles after a deletion.
//!
//! Genotypes come from the same [`StripeScan`] as region summaries, so exports and counts agree.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use rayon::prelude::*;
use warptile_core::{
    AlleleUid, ContigId, CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot, SubjectStripeId,
    WindowId,
};

use crate::engine::WarptileEngine;
use crate::engine_carried::is_carrier_call;
use crate::facts::{Fact, allele_linear_locus, is_explicit_star};
use crate::model::LocusQuery;
use crate::query::{QueryContext, collect_cold_somatic};
use crate::query_phase::CellPhase;
use crate::query_stripe::{ScanRequest, StripeScan, load_live_facts};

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
    /// Genotype quality of a carrier, `None` when missing.
    pub gq: Option<u8>,
    /// `FILTER` pass flag of a carrier.
    pub pass: bool,
    /// Phase and allele order. A missing genotype can be phased, too (`.|.`).
    pub phase: CellPhase,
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

/// Input index and query of the loci answered by one set of stripe scans.
type LocusGroup<'a> = [(usize, &'a LocusQuery)];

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
        }
        // One stripe scan moves forward through one window with one modality precedence.
        let scan_key = |q: &LocusQuery| (window_of(q), q.order().0.map(ModalitySlot::as_u8));
        let mut sorted: Vec<(usize, &LocusQuery)> = loci.iter().enumerate().collect();
        sorted.sort_by_key(|&(_, q)| (scan_key(q), q.pos_0based));
        let groups: Vec<&LocusGroup<'_>> = sorted
            .chunk_by(|a, b| scan_key(a.1) == scan_key(b.1))
            .collect();
        let mut rows: Vec<(usize, Vec<GenotypeCell>)> = groups
            .par_iter()
            .map(|group| scan_group(ctx, group, columns))
            .collect::<Result<Vec<_>, _>>()?
            .into_iter()
            .flatten()
            .collect();
        rows.sort_unstable_by_key(|&(index, _)| index);
        Ok(rows.into_iter().map(|(_, row)| row).collect())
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

    /// Returns those of the `sites` (contig, 0-based position) at which a live callset calls `*`
    /// explicitly.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn sites_with_live_star_calls(
        &self,
        sites: &BTreeSet<(ContigId, u32)>,
    ) -> Result<BTreeSet<(ContigId, u32)>, CoreError> {
        let ctx = self.query_context();
        let mut by_window: BTreeMap<WindowId, BTreeSet<u32>> = BTreeMap::new();
        for &(contig, pos) in sites {
            let window = WindowId::from_linear_pos(contig, pos).0;
            by_window.entry(window).or_default().insert(pos);
        }
        let work: Vec<(WindowId, BTreeSet<u32>)> = by_window.into_iter().collect();
        let live: Vec<Vec<(ContigId, u32)>> = work
            .par_iter()
            .map(|(window, positions)| {
                let mut live = Vec::new();
                for stripe in ctx.stripes_in_window(*window) {
                    for fact in load_live_facts(ctx, *window, stripe)? {
                        if let Fact::Star(star) = fact
                            && is_explicit_star(&star)
                        {
                            let called = positions.range(star.start_0based..star.end_0based_excl);
                            live.extend(called.map(|&pos| (window.contig, pos)));
                        }
                    }
                }
                Ok(live)
            })
            .collect::<Result<_, CoreError>>()?;
        Ok(live.into_iter().flatten().collect())
    }
}

fn window_of(query: &LocusQuery) -> WindowId {
    WindowId::from_linear_pos(query.contig, query.pos_0based).0
}

fn scan_group(
    ctx: QueryContext<'_>,
    group: &LocusGroup<'_>,
    columns: &CohortColumns,
) -> Result<Vec<(usize, Vec<GenotypeCell>)>, CoreError> {
    let (Some((_, first)), Some((_, last))) = (group.first(), group.last()) else {
        return Ok(Vec::new());
    };
    let request = ScanRequest {
        contig: first.contig,
        range: first.pos_0based..last.pos_0based.saturating_add(1),
        order: first.order(),
        only: None,
        phase: true,
    };
    let window = window_of(first);
    let mut rows: Vec<(usize, Vec<GenotypeCell>)> = group
        .iter()
        .map(|&(index, _)| (index, vec![GenotypeCell::default(); columns.len()]))
        .collect();
    for stripe in ctx.stripes_in_window(window) {
        let Some(stripe_columns) = columns.by_stripe.get(&stripe) else {
            continue;
        };
        let Some(mut scan) = StripeScan::load(ctx, window, stripe, &request)? else {
            continue;
        };
        scan.load_exact_quality()?;
        let mut indices: Vec<u32> = Vec::new();
        for ((_, query), (_, row)) in group.iter().zip(&mut rows) {
            let Some(uid) = query.allele else {
                continue;
            };
            indices.clear();
            let mut target = None;
            if let Some(view) = &scan.view {
                for (idx, allele) in view.alleles_at_pos(query.pos_0based)? {
                    indices.push(idx);
                    if allele.uid == uid {
                        target = Some(idx);
                    }
                }
            }
            scan.seek(query.pos_0based, &indices)?;
            scan.load_dose(target, &uid);
            scan.load_order(target, &uid);
            fill_row(&scan, uid, stripe_columns, row);
        }
    }
    Ok(rows)
}

/// Writes the genotypes at the scan's position into the columns of its stripe.
fn fill_row(scan: &StripeScan<'_>, uid: AlleleUid, columns: &[u32], row: &mut [GenotypeCell]) {
    let state = &scan.state;
    let haploid = state
        .has_hap
        .then(|| state.hap.iter())
        .into_iter()
        .flatten();
    let called = state
        .dip
        .iter()
        .map(|l| (l, 2))
        .chain(haploid.map(|l| (l, 1)));
    for (local, ploidy) in called {
        if let Some(cell) = column_of(columns, local).and_then(|c| row.get_mut(c)) {
            cell.ploidy = ploidy;
            cell.star = state.star_of(local.0);
            cell.dosage = scan.dose.dosage_of(local.0);
            if let Some(phase) = &scan.phase {
                cell.phase = phase.cell(local.0, ploidy, cell.dosage > 0);
            }
        }
    }
    let no_calls = scan.phase.iter().flat_map(|p| p.phased_no_calls().iter());
    for local in no_calls {
        if let Some(cell) = column_of(columns, local).and_then(|c| row.get_mut(c)) {
            cell.phase = CellPhase::default().with_phased(true);
        }
    }
    scan.stripe_locus(Some(uid))
        .for_each_call(state, |local, gq, pass| {
            if let Some(cell) = column_of(columns, local).and_then(|c| row.get_mut(c))
                && cell.dosage > 0
            {
                cell.gq = gq;
                cell.pass = pass;
            }
        });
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
            // An erased allele is no longer in the tile.
            let mut named = uids.iter().map(|uid| cached.view.allele_index(uid));
            if cached.aux.is_none() && named.all(|index| index.is_none()) {
                continue;
            }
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
                for fraction in &section.heteroplasmy {
                    if active.contains(u32::from(fraction.local.0))
                        && let Some(allele) = cached.view.allele(fraction.allele_idx)?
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
            for fact in load_live_facts(ctx, window, stripe)? {
                if let Fact::Call(c) = fact
                    && is_carrier_call(&c)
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
