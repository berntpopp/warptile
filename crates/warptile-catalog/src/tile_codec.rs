//! Real binary `.wtl` [`SuperTile`](warptile_stripe::SuperTile) compaction encoder.
//!
//! Translates live `(WindowId, SubjectStripeId)` facts into `.wtl` Super-Tiles using
//! [`warptile_stripe::SuperTileBuilder`] (`CallabilityPlane` `WBSI`, `CommonPlaneBlock` `WCMP`,
//! `RarePlaneCodec` `WRAR`, `SpanningDeletionPlane` `WSDP`, `WitnessPlane` `WWIT`, `BoundaryIndex`
//! `coitrees` surrogates, and `SomaticPlane` `WSOM`), plus an optional single-framed `.wtl.col`
//! [`warptile_stripe::DetachedColumn`] sidecar preserving unquantized `GQ`, explicit `Band0` intervals, `origin_allele`
//! tags, and `vaf: None` somatic hits.

use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;
use warptile_codec::bitmap_from_u16s;
use warptile_core::{
    AlleleUid, AssayScope, CallabilityBand, CoreError, ModalitySlot, SubjectStripeId, SuperTileId,
    WindowId,
};
use warptile_stripe::{
    BoundaryIndex, BoundarySurrogate, HeteroplasmyEntry, ModalitySection, OwnCalls,
    PloidyExceptionEntry, SomaticPlane, StarEntry, SuperTileBuilder, WitnessEntry,
};

use crate::columns::{
    ColumnarWindow, SharedFact, add_column_attrs, alleles_with_own_calls, column_plane, sort_facts,
};
use crate::compactor::aux_needed_for_an;
use crate::facts::{
    CallFact, Fact, SlotKind, allele_graph_snarl_node, allele_linear_locus, copies_to_exception,
    graph_snarl_window_pos, is_explicit_star,
};
use crate::facts_phase::without_overlaps;
use crate::facts_star::{StarFact, star_ploidy_entries};
use crate::model::{AllelePlane, PlaneEntry};
use crate::tile_assembled::AssembledTile;
pub use crate::tile_aux::TileAuxData;
use crate::tile_bucket::{ModalityBucket, callability_plane, deletion_plane};
use crate::tile_calls::AlleleCalls;
pub(crate) use crate::tile_extract::extract_subject_facts;
pub use crate::tile_extract::{extract_facts_from_tile_view, lookup_allele_plane_in_view};
use crate::tile_writer::TileFiles;

/// Encoded `.wtl` Super-Tile artifact produced by single-stripe compaction.
#[derive(Debug, Clone)]
pub struct EncodedStripeTile {
    /// Serialized `.wtl` `SuperTile` wire bytes (`MAGIC_WTL_V1`).
    pub wtl_bytes: Vec<u8>,
    /// Optional `.wtl.col` auxiliary column wire bytes (`MAGIC_COLUMN_V1`).
    pub aux_col_bytes: Option<Vec<u8>>,
    /// Decoded auxiliary struct for immediate in-cache registration.
    pub aux_data: Option<TileAuxData>,
    /// Common (`k_stripe >= 512`) vs. Rare (`< 512`) plane classification per germline allele.
    pub planes: BTreeMap<AlleleUid, PlaneEntry>,
}

impl EncodedStripeTile {
    pub(crate) fn files(&self) -> TileFiles<'_> {
        TileFiles {
            wtl: &self.wtl_bytes,
            sidecar: self.aux_col_bytes.as_deref(),
            aux_needed_for_an: aux_needed_for_an(self),
        }
    }
}

fn allele_window_pos(window: WindowId, uid: &AlleleUid) -> Result<u32, CoreError> {
    if let Some((c, pos, _)) = allele_linear_locus(uid)
        && c == window.contig
    {
        return Ok(pos);
    }
    if let Some(node_id) = allele_graph_snarl_node(uid) {
        let (gw, pos) = graph_snarl_window_pos(node_id);
        if gw == window {
            return Ok(pos);
        }
    }
    u32::try_from(window.start_pos_0based()).map_err(|_| CoreError::IntegerOverflow {
        context: "window start pos",
    })
}

/// Classifies every germline allele in `live` by its distinct carrier count (`k_stripe`).
#[must_use]
pub fn classify_live_planes(live: &[Fact]) -> BTreeMap<AlleleUid, PlaneEntry> {
    let mut carriers: BTreeMap<AlleleUid, BTreeSet<u16>> = BTreeMap::new();
    for fact in live {
        if let Fact::Call(c) = fact
            && !c.somatic
            && c.slot == SlotKind::Germline
            && c.dosage > 0
        {
            carriers
                .entry(c.allele_uid)
                .or_default()
                .insert(c.subject.local_id().0);
        }
    }
    carriers
        .into_iter()
        .map(|(allele, subjects)| {
            let k = u32::try_from(subjects.len()).unwrap_or(u32::MAX);
            (
                allele,
                PlaneEntry {
                    plane: AllelePlane::classify(k),
                    k_stripe: k,
                },
            )
        })
        .collect()
}

/// Internal options controlling `.wtl` Super-Tile compaction work.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct TileBuildOptions {
    /// Compute Common vs. Rare plane classification map (for promotion/demotion reporting).
    pub(crate) compute_planes: bool,
    /// Skip `.wtl.col` auxiliary sidecar construction and serialization (`StorageProfile::LocusGt`).
    pub(crate) skip_aux: bool,
}

impl Default for TileBuildOptions {
    fn default() -> Self {
        Self {
            compute_planes: true,
            skip_aux: false,
        }
    }
}

/// Surrogate of a called allele that reaches beyond the end of its window.
fn call_surrogate(window: WindowId, uid: &AlleleUid) -> Option<BoundarySurrogate> {
    let (contig, start_0based, span) = allele_linear_locus(uid)?;
    let end_0based_excl = start_0based.saturating_add(span);
    let crosses = contig == window.contig
        && span > 1
        && u64::from(end_0based_excl) > window.end_pos_0based()
        && i32::try_from(end_0based_excl.saturating_sub(1)).is_ok();
    crosses.then(|| BoundarySurrogate {
        start_0based,
        end_0based_excl,
        origin_window: WindowId::from_linear_pos(contig, start_0based).0,
        allele_uid: *uid,
        is_spanning_del: false,
    })
}

/// The deletion behind an inferred `*` if it is not within `window`.
fn star_surrogate(window: WindowId, star: &StarFact) -> Option<BoundarySurrogate> {
    let (contig, pos, span) = allele_linear_locus(&star.origin_allele)?;
    let start_0based = pos.min(star.start_0based);
    let end_0based_excl = pos.saturating_add(span).max(star.end_0based_excl);
    let origin_window = WindowId::from_linear_pos(contig, start_0based).0;
    let leaves = origin_window != window || u64::from(end_0based_excl) > window.end_pos_0based();
    let is_valid = contig == window.contig
        && start_0based < end_0based_excl
        && i32::try_from(end_0based_excl.saturating_sub(1)).is_ok();
    (leaves && is_valid).then_some(BoundarySurrogate {
        start_0based,
        end_0based_excl,
        origin_window,
        allele_uid: star.origin_allele,
        is_spanning_del: true,
    })
}

/// Builds a binary `.wtl` [`SuperTile`](warptile_stripe::SuperTile) (and optional `.wtl.col` sidecar) from the live facts of
/// `(window, stripe)`.
///
/// # Errors
/// Returns builder, interval, or wire encoding errors.
pub fn build_wtl_supertile(
    window: WindowId,
    stripe: SubjectStripeId,
    generation: u64,
    live: &[Fact],
) -> Result<EncodedStripeTile, CoreError> {
    build_wtl_supertile_with_options(
        window,
        stripe,
        generation,
        live,
        TileBuildOptions::default(),
    )
}

/// Builds a binary `.wtl` [`SuperTile`](warptile_stripe::SuperTile) in a single pass over `live`, optionally skipping
/// Common/Rare plane map construction (`compute_planes = false`) or `.wtl.col` auxiliary sidecar
/// assembly (`skip_aux = true` for [`warptile_core::StorageProfile::LocusGt`]).
///
/// # Errors
/// Returns builder, interval, or wire encoding errors.
pub(crate) fn build_wtl_supertile_with_options(
    window: WindowId,
    stripe: SubjectStripeId,
    generation: u64,
    live: &[Fact],
    opts: TileBuildOptions,
) -> Result<EncodedStripeTile, CoreError> {
    assemble_tile(window, stripe, None, live, opts)?.encode(generation)
}

/// Tile of a normalized columnar window; same result as for its [`ColumnarWindow::into_facts`].
///
/// # Errors
/// Returns builder or interval errors.
pub(crate) fn assemble_columnar_tile(
    window: WindowId,
    stripe: SubjectStripeId,
    input: &ColumnarWindow,
    skip_aux: bool,
) -> Result<AssembledTile, CoreError> {
    let mut facts = input.facts.clone();
    if !skip_aux {
        // The sidecar lists each `*`.
        facts.extend(input.shared_stars(stripe));
    }
    sort_facts(&mut facts);
    facts.dedup();
    let opts = TileBuildOptions {
        compute_planes: false,
        skip_aux,
    };
    assemble_tile(window, stripe, Some(input), &facts, opts)
}

#[expect(
    clippy::too_many_lines,
    reason = "single-pass SuperTile section assembly"
)]
pub(crate) fn assemble_tile(
    window: WindowId,
    stripe: SubjectStripeId,
    columnar: Option<&ColumnarWindow>,
    live: &[Fact],
    opts: TileBuildOptions,
) -> Result<AssembledTile, CoreError> {
    let tile_id = SuperTileId::from_window_and_stripe(window, stripe);
    let mut builder = SuperTileBuilder::new(tile_id);
    let mut aux = TileAuxData::default();
    let win_start = window.start_pos_0based();
    let win_end = window.end_pos_0based();
    let offset = |pos: u32| u32::try_from(u64::from(pos).saturating_sub(win_start)).unwrap_or(0);

    let mut surrogates = Vec::new();
    let mut buckets: [ModalityBucket<'_>; 8] = std::array::from_fn(|_| ModalityBucket::default());
    let mut som_groups: BTreeMap<(ModalitySlot, u32), BTreeMap<u16, CallFact>> = BTreeMap::new();

    for uid in alleles_with_own_calls(columnar.map_or(&[], |c| &c.columns), live) {
        builder.add_allele(uid, allele_window_pos(window, &uid)?)?;
    }
    if let Some(columnar) = columnar
        && let Some(bucket) = buckets.get_mut(usize::from(columnar.modality.as_u8()))
    {
        for column in &columnar.columns {
            let uid = &column.allele_uid;
            let a_idx = builder.add_allele(*uid, allele_window_pos(window, uid)?)?;
            surrogates.extend(call_surrogate(window, uid));
            bucket.columns.push((a_idx, column));
        }
        for column in &columnar.columns {
            column.carriers.add_to(&mut bucket.active);
        }
        for SharedFact { fact, subjects } in &columnar.shared {
            bucket.active.add_all(subjects);
            match fact {
                Fact::Star(star) if opts.skip_aux && !subjects.is_empty() => {
                    surrogates.extend(star_surrogate(window, star));
                    let (start, end) = (offset(star.start_0based), offset(star.end_0based_excl));
                    let span = (start, end, star.is_hom, subjects);
                    bucket.shared_stars.push(span);
                }
                Fact::Run(run) => bucket.shared_runs.push((*run, subjects)),
                Fact::Phase(p) => {
                    if let Some(kind) = p.kind.stored() {
                        let run = (kind, offset(p.start_0based), offset(p.end_0based_excl));
                        let (_, sets) = bucket.phase.runs.entry(run).or_default();
                        sets.or_inplace(subjects);
                    }
                }
                _ => {}
            }
        }
    }

    // Single pass over `live`: register alleles/surrogates, route germline facts directly into
    // per-modality buckets, and collect somatic calls.
    let mut last_call: Option<(AlleleUid, u32)> = None;
    let mut phases = Vec::new();
    for fact in live {
        match *fact {
            Fact::Call(ref c) => {
                let a_idx = match last_call {
                    Some((uid, a_idx)) if uid == c.allele_uid => a_idx,
                    _ => {
                        let pos = allele_window_pos(window, &c.allele_uid)?;
                        surrogates.extend(call_surrogate(window, &c.allele_uid));
                        builder.add_allele(c.allele_uid, pos)?
                    }
                };
                last_call = Some((c.allele_uid, a_idx));
                if c.somatic {
                    if c.slot == SlotKind::Somatic
                        && c.dosage > 0
                        && let Some(vaf) = c.somatic_vaf
                        && vaf.0 > 0
                    {
                        let group = som_groups.entry((c.modality, a_idx)).or_default();
                        let local_raw = c.subject.local_id().0;
                        if let Some(prev) = group.insert(local_raw, *c)
                            && !opts.skip_aux
                        {
                            aux.extra_somatic.push(prev);
                        }
                    } else if !opts.skip_aux {
                        aux.extra_somatic.push(*c);
                    }
                } else if c.slot == SlotKind::Germline
                    && let Some(bucket) = buckets.get_mut(usize::from(c.modality.as_u8()))
                {
                    let local = c.subject.local_id();
                    bucket.active.add(local.0);
                    if c.dosage == 0 {
                        if !opts.skip_aux {
                            aux.zero_dosage_calls.push(*c);
                        }
                        if let Some(level) = c.heteroplasmy {
                            bucket.het.push(HeteroplasmyEntry {
                                allele_idx: a_idx,
                                local,
                                level,
                            });
                        }
                    } else {
                        bucket.calls.entry(a_idx).or_default().push(c);
                    }
                }
            }
            Fact::Witness(w) => {
                let a_idx = builder.add_allele(w.allele_uid, w.pos_0based)?;
                if let Some(bucket) = buckets.get_mut(usize::from(w.modality.as_u8())) {
                    let local = w.subject.local_id();
                    bucket.active.add(local.0);
                    bucket.witnesses.push((
                        a_idx,
                        WitnessEntry {
                            local,
                            witness: w.witness(),
                        },
                    ));
                }
            }
            Fact::Star(s) if is_explicit_star(&s) => {
                if let Some(bucket) = buckets.get_mut(usize::from(s.modality.as_u8())) {
                    let local = u32::from(s.subject.local_id().0);
                    bucket.active.add(s.subject.local_id().0);
                    let (het, hom) = bucket.explicit_stars.entry(s.start_0based).or_default();
                    if s.is_hom { hom } else { het }.add(local);
                    if s.written_first && !s.is_hom {
                        let set = bucket.phase.star_first.entry(offset(s.start_0based));
                        set.or_default().push(s.subject.local_id().0);
                    }
                }
            }
            Fact::Star(s) => {
                if !opts.skip_aux {
                    aux.star_facts.push(s);
                }
                surrogates.extend(star_surrogate(window, &s));
                if let Some(bucket) = buckets.get_mut(usize::from(s.modality.as_u8())) {
                    let local = s.subject.local_id();
                    bucket.active.add(local.0);
                    let st = u64::from(s.start_0based).max(win_start);
                    let en = u64::from(s.end_0based_excl).min(win_end);
                    if st < en {
                        let s_off = u32::try_from(st - win_start).unwrap_or(0);
                        let e_off = u32::try_from(en - win_start).unwrap_or(0);
                        let span = (local, s_off, e_off, s.called_ploidy);
                        bucket.stars.push((span, s.is_hom));
                    }
                }
            }
            Fact::Band(b) => {
                if let Some(bucket) = buckets.get_mut(usize::from(b.modality.as_u8())) {
                    let local = b.subject.local_id();
                    bucket.active.add(local.0);
                    bucket.bands.push(b);
                }
            }
            Fact::Run(r) => {
                if let Some(bucket) = buckets.get_mut(usize::from(r.modality.as_u8())) {
                    bucket.active.add(r.subject.local_id().0);
                    bucket.runs.push(r);
                }
            }
            Fact::Cover(c) => {
                if let Some(bucket) = buckets.get_mut(usize::from(c.modality.as_u8())) {
                    bucket.covered.add_range(c.start_0based..c.end_0based_excl);
                }
            }
            Fact::Phase(p) => phases.push(p),
            Fact::Own(own) => {
                let pos = allele_window_pos(window, &own.allele_uid)?;
                let a_idx = builder.add_allele(own.allele_uid, pos)?;
                if let Some(bucket) = buckets.get_mut(usize::from(own.modality.as_u8())) {
                    let local = own.subject.local_id().0;
                    bucket.active.add(local);
                    let [missing, single] = bucket.own.entry(a_idx).or_default();
                    if own.copies == 0 { missing } else { single }.push(local);
                }
            }
            Fact::Ploidy(p) => {
                if let Some(bucket) = buckets.get_mut(usize::from(p.modality.as_u8())) {
                    let local = p.subject.local_id();
                    bucket.active.add(local.0);
                    bucket.ploidy.push(PloidyExceptionEntry {
                        local,
                        start_0based: p.start_0based,
                        end_0based_excl: p.end_0based_excl,
                        exception: copies_to_exception(p.copies)?,
                    });
                }
            }
        }
    }

    for p in without_overlaps(phases) {
        if let Some(kind) = p.kind.stored()
            && let Some(bucket) = buckets.get_mut(usize::from(p.modality.as_u8()))
        {
            let local = p.subject.local_id().0;
            bucket.active.add(local);
            let run = (kind, offset(p.start_0based), offset(p.end_0based_excl));
            bucket.phase.runs.entry(run).or_default().0.push(local);
        }
    }

    if !surrogates.is_empty() {
        builder.set_boundary(BoundaryIndex::build(window, surrogates)?)?;
    }

    let planes = if opts.compute_planes {
        classify_live_planes(live)
    } else {
        BTreeMap::new()
    };

    for (modality, mut bucket) in ModalitySlot::ALL.into_iter().zip(buckets) {
        if bucket.active.is_empty() {
            continue;
        }

        bucket.bands.retain(|b| {
            let called = b.band != CallabilityBand::Band0Uncallable;
            if !called && !opts.skip_aux {
                let local = b.subject.local_id().0;
                aux.band0_intervals
                    .push((modality, local, b.start_0based, b.end_0based_excl));
            }
            called
        });
        // These parts read different facts and take about the same time.
        let active = bucket.active.to_bitmap();
        let (bands, runs) = (bucket.bands, bucket.runs.as_slice());
        let runs = (runs, bucket.shared_runs.as_slice(), &bucket.covered);
        let calls: Vec<_> = bucket.calls.into_iter().collect();
        let ((callability, deletions), (planes, calls)) = if rayon::current_thread_index().is_none()
        {
            rayon::join(
                || {
                    rayon::join(
                        || callability_plane(window, active, bands, runs),
                        || deletion_plane(window, &bucket.stars, &bucket.shared_stars),
                    )
                },
                || {
                    let columns = bucket
                        .columns
                        .par_iter()
                        .map(|(a_idx, column)| column_plane(*a_idx, column));
                    let calls = calls
                        .into_par_iter()
                        .map(|(a_idx, calls)| AlleleCalls::new(a_idx, calls, opts.skip_aux));
                    rayon::join(
                        || columns.collect::<Result<Vec<_>, _>>(),
                        || calls.collect::<Result<Vec<_>, _>>(),
                    )
                },
            )
        } else {
            let callability = callability_plane(window, active, bands, runs);
            let deletions = deletion_plane(window, &bucket.stars, &bucket.shared_stars);
            let planes = bucket
                .columns
                .iter()
                .map(|(a_idx, column)| column_plane(*a_idx, column))
                .collect::<Result<Vec<_>, _>>();
            let calls = calls
                .into_iter()
                .map(|(a_idx, calls)| AlleleCalls::new(a_idx, calls, opts.skip_aux))
                .collect::<Result<Vec<_>, _>>();
            ((callability, deletions), (planes, calls))
        };
        let (planes, calls) = (planes?, calls?);
        let mut sites = Vec::with_capacity(planes.len().saturating_add(calls.len()));
        for ((a_idx, column), (plane, first)) in bucket.columns.into_iter().zip(planes) {
            bucket.phase.first.insert(a_idx, first);
            sites.push(plane);
            if !opts.skip_aux {
                add_column_attrs(&mut aux, modality, column);
            }
        }
        for mut calls in calls {
            calls.move_attrs_to(&mut aux, modality);
            bucket.het.append(&mut calls.het);
            if !calls.first.is_empty() {
                bucket
                    .phase
                    .first
                    .insert(calls.plane.allele_idx(), bitmap_from_u16s(&calls.first));
            }
            sites.push(calls.plane);
        }

        bucket.witnesses.sort_by_key(|(a_idx, w)| (*a_idx, w.local));
        let mut section = ModalitySection::new(stripe, modality, callability?)
            .with_spanning_deletions(deletions?);
        section.sites = sites;
        section.stars = bucket
            .explicit_stars
            .into_iter()
            .map(|(pos_0based, (star_het, star_hom))| StarEntry {
                pos_0based,
                star_het,
                star_hom,
            })
            .collect();
        section.ploidy = bucket.ploidy;
        let spans = bucket.stars.into_iter().map(|(span, _)| span).collect();
        section.star_ploidy = star_ploidy_entries(spans, u32::try_from(win_start).unwrap_or(0))?;
        section.witnesses = bucket.witnesses.into_iter().map(|(_, w)| w).collect();
        section.heteroplasmy = bucket.het;
        let own = bucket.own.into_iter();
        section.own_calls = own
            .map(|(allele_idx, [missing, single])| {
                let missing = bitmap_from_u16s(&missing);
                // Callsets may differ. As in queries, a missing call wins.
                let mut single = bitmap_from_u16s(&single);
                single.andnot_inplace(&missing);
                OwnCalls {
                    allele_idx,
                    missing,
                    single,
                }
            })
            .collect();
        let section = section.with_phase(bucket.phase.build());
        builder.add_section(section, &AssayScope::FullGenome)?;
    }

    for ((modality, a_idx), group) in som_groups {
        let entries = group
            .values()
            .filter_map(|c| Some((c.subject.local_id(), c.somatic_vaf?)))
            .collect();
        builder.add_somatic(SomaticPlane::new(stripe, modality, a_idx, entries)?)?;
    }

    Ok(AssembledTile {
        stripe,
        tile: builder.build()?,
        aux: (!opts.skip_aux).then_some(aux),
        planes,
    })
}
