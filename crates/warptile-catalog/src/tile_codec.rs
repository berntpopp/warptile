//! Real binary `.wtl` [`SuperTile`] compaction encoder.
//!
//! Translates live `(WindowId, SubjectStripeId)` facts into `.wtl` Super-Tiles using
//! [`warptile_stripe::SuperTileBuilder`] (`CallabilityPlane` `WBSI`, `CommonPlaneBlock` `WCMP`,
//! `RarePlaneCodec` `WRAR`, `SpanningDeletionPlane` `WSDP`, `WitnessPlane` `WWIT`, `BoundaryIndex`
//! `coitrees` surrogates, and `SomaticPlane` `WSOM`), plus an optional single-framed `.wtl.col`
//! [`warptile_stripe::DetachedColumn`] sidecar preserving unquantized `GQ`, explicit `Band0` intervals, `origin_allele`
//! tags, and `vaf: None` somatic hits.

use std::collections::{BTreeMap, BTreeSet};

use croaring::Bitmap;
use warptile_codec::{PhasePlane, PhaseRun, PhaseRunKind, bitmap_from_u16s};
use warptile_core::{
    AlleleUid, AssayScope, CallabilityBand, CoreError, LocalSubjectId, ModalitySlot,
    SubjectStripeId, SuperTileId, WindowId,
};
use warptile_stripe::{
    BoundaryIndex, BoundarySurrogate, CallabilityPlane, ComplementBsiBuilder, HeteroplasmyEntry,
    ModalitySection, PloidyExceptionEntry, SitePlane, SomaticPlane, SpanningDeletionBuilder,
    StarEntry, SuperTile, SuperTileBuilder, WitnessEntry, dequantize_gq, quantize_gq,
};

use crate::columns::{CallColumn, ColumnarWindow, carrier_set, in_fact_order};
use crate::facts::{
    BandFact, CallFact, Fact, SlotKind, allele_graph_snarl_node, allele_linear_locus,
    copies_to_exception, graph_snarl_window_pos, is_explicit_star,
};
use crate::facts_runs::combine_bands;
use crate::facts_star::{StarSpan, star_ploidy_entries};
use crate::frame::fresh_object_uid;
use crate::model::{AllelePlane, PlaneEntry};
pub use crate::tile_aux::TileAuxData;
pub(crate) use crate::tile_extract::extract_subject_facts;
pub use crate::tile_extract::{extract_facts_from_tile_view, lookup_allele_plane_in_view};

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

/// Generates a collision-free `.wtl` object key for `(window, stripe, generation)`.
///
/// # Errors
/// Returns [`CoreError::Storage`] if CSPRNG generation fails.
pub fn fresh_wtl_object_key(
    prefix: &str,
    window: WindowId,
    stripe: SubjectStripeId,
    generation: u64,
) -> Result<String, CoreError> {
    let uid = fresh_object_uid()?;
    let prefix = prefix.trim_matches('/');
    let tail = format!(
        "tiles/c{:05}_w{:010}_g{:010}/s{:010}_gen{generation:010}_{uid}.wtl",
        window.contig.0,
        window.window_idx,
        stripe.stripe_group(),
        stripe.0
    );
    if prefix.is_empty() {
        Ok(tail)
    } else {
        Ok(format!("{prefix}/{tail}"))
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

#[derive(Default)]
struct ModalityBucket<'a> {
    active: Bitmap,
    /// Calls without quality, by allele index. An allele is either here or in `calls`.
    columns: Vec<(u32, &'a CallColumn)>,
    calls: BTreeMap<u32, Vec<CallFact>>,
    bands: Vec<BandFact>,
    /// Bands that count at `covered` positions only.
    runs: Vec<BandFact>,
    covered: Bitmap,
    /// Inferred `*` pieces.
    stars: Vec<(StarSpan, bool)>,
    /// Explicit `*` genotypes per position: `(*/x, */*)` subjects.
    explicit_stars: BTreeMap<u32, (Bitmap, Bitmap)>,
    witnesses: Vec<(u32, WitnessEntry)>,
    ploidy: Vec<PloidyExceptionEntry>,
    het: Vec<HeteroplasmyEntry>,
    phase: PhaseBuilder,
}

/// Phase of one section under construction.
#[derive(Default)]
struct PhaseBuilder {
    first: BTreeMap<u32, Vec<u16>>,
    star_first: BTreeMap<u32, Vec<u16>>,
    runs: BTreeMap<(PhaseRunKind, u32, u32), Vec<u16>>,
}

impl PhaseBuilder {
    fn build(self) -> PhasePlane {
        let sets = |map: BTreeMap<u32, Vec<u16>>| {
            let sets = map.into_iter().filter(|(_, ids)| !ids.is_empty());
            sets.map(|(key, ids)| (key, bitmap_from_u16s(&ids)))
                .collect()
        };
        let run = |((kind, start, end), ids): (_, Vec<u16>)| PhaseRun {
            kind,
            start,
            end,
            subjects: bitmap_from_u16s(&ids),
        };
        PhasePlane {
            first: sets(self.first),
            star_first: sets(self.star_first),
            runs: self.runs.into_iter().map(run).collect(),
        }
    }
}

/// Builds a binary `.wtl` [`SuperTile`] (and optional `.wtl.col` sidecar) from the live facts of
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

/// Builds a binary `.wtl` [`SuperTile`] in a single pass over `live`, optionally skipping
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
    build_tile(window, stripe, generation, None, live, opts)
}

/// Builds the tile of a fresh columnar window; same result as for its
/// [`ColumnarWindow::into_facts`].
///
/// # Errors
/// Returns builder, interval, or wire encoding errors.
pub(crate) fn build_columnar_supertile(
    window: WindowId,
    stripe: SubjectStripeId,
    generation: u64,
    mut input: ColumnarWindow,
    skip_aux: bool,
) -> Result<EncodedStripeTile, CoreError> {
    input.normalize()?;
    let mut facts = in_fact_order(&input.facts);
    facts.dedup();
    let columns = Some((input.modality, input.columns.as_slice()));
    let opts = TileBuildOptions {
        compute_planes: false,
        skip_aux,
    };
    build_tile(window, stripe, generation, columns, &facts, opts)
}

#[expect(
    clippy::too_many_lines,
    reason = "single-pass SuperTile section assembly"
)]
fn build_tile(
    window: WindowId,
    stripe: SubjectStripeId,
    generation: u64,
    columns: Option<(ModalitySlot, &[CallColumn])>,
    live: &[Fact],
    opts: TileBuildOptions,
) -> Result<EncodedStripeTile, CoreError> {
    let tile_id = SuperTileId::from_window_and_stripe(window, stripe);
    let mut builder = SuperTileBuilder::new(tile_id);
    let mut aux = TileAuxData::default();
    let win_start = window.start_pos_0based();
    let win_end = window.end_pos_0based();
    let offset = |pos: u32| u32::try_from(u64::from(pos).saturating_sub(win_start)).unwrap_or(0);

    let mut surrogates = Vec::new();
    let mut buckets: [ModalityBucket<'_>; 8] = std::array::from_fn(|_| ModalityBucket::default());
    let mut som_groups: BTreeMap<(ModalitySlot, u32), BTreeMap<u16, CallFact>> = BTreeMap::new();

    if let Some((modality, columns)) = columns
        && let Some(bucket) = buckets.get_mut(usize::from(modality.as_u8()))
    {
        for column in columns {
            let uid = &column.allele_uid;
            let a_idx = builder.add_allele(*uid, allele_window_pos(window, uid)?)?;
            surrogates.extend(call_surrogate(window, uid));
            bucket.columns.push((a_idx, column));
        }
        bucket.active = carrier_set(columns);
    }

    // Single pass over `live`: register alleles/surrogates, route germline facts directly into
    // per-modality buckets, and collect somatic calls.
    for fact in live {
        match *fact {
            Fact::Call(c) => {
                let pos = allele_window_pos(window, &c.allele_uid)?;
                let a_idx = builder.add_allele(c.allele_uid, pos)?;
                surrogates.extend(call_surrogate(window, &c.allele_uid));
                if c.somatic {
                    if c.slot == SlotKind::Somatic
                        && c.dosage > 0
                        && let Some(vaf) = c.somatic_vaf
                        && vaf.0 > 0
                    {
                        let group = som_groups.entry((c.modality, a_idx)).or_default();
                        let local_raw = c.subject.local_id().0;
                        if let Some(prev) = group.insert(local_raw, c)
                            && !opts.skip_aux
                        {
                            aux.extra_somatic.push(prev);
                        }
                    } else if !opts.skip_aux {
                        aux.extra_somatic.push(c);
                    }
                } else if c.slot == SlotKind::Germline
                    && let Some(bucket) = buckets.get_mut(usize::from(c.modality.as_u8()))
                {
                    let local = c.subject.local_id();
                    bucket.active.add(u32::from(local.0));
                    if c.dosage == 0 {
                        if !opts.skip_aux {
                            aux.zero_dosage_calls.push(c);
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
                    bucket.active.add(u32::from(local.0));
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
                    bucket.active.add(local);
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
                if let Some((ct, orig_pos, orig_span)) = allele_linear_locus(&s.origin_allele)
                    && ct == window.contig
                {
                    let full_start = orig_pos.min(s.start_0based);
                    let full_end = orig_pos.saturating_add(orig_span).max(s.end_0based_excl);
                    let origin_win = WindowId::from_linear_pos(ct, full_start).0;
                    if (origin_win != window || u64::from(full_end) > win_end)
                        && full_start < full_end
                        && i32::try_from(full_end.saturating_sub(1)).is_ok()
                    {
                        surrogates.push(BoundarySurrogate {
                            start_0based: full_start,
                            end_0based_excl: full_end,
                            origin_window: origin_win,
                            allele_uid: s.origin_allele,
                            is_spanning_del: true,
                        });
                    }
                }
                if let Some(bucket) = buckets.get_mut(usize::from(s.modality.as_u8())) {
                    let local = s.subject.local_id();
                    bucket.active.add(u32::from(local.0));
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
                    bucket.active.add(u32::from(local.0));
                    bucket.bands.push(b);
                }
            }
            Fact::Run(r) => {
                if let Some(bucket) = buckets.get_mut(usize::from(r.modality.as_u8())) {
                    bucket.active.add(u32::from(r.subject.local_id().0));
                    bucket.runs.push(r);
                }
            }
            Fact::Cover(c) => {
                if let Some(bucket) = buckets.get_mut(usize::from(c.modality.as_u8())) {
                    bucket.covered.add_range(c.start_0based..c.end_0based_excl);
                }
            }
            Fact::Phase(p) => {
                if let Some(kind) = p.kind.stored()
                    && let Some(bucket) = buckets.get_mut(usize::from(p.modality.as_u8()))
                {
                    let local = p.subject.local_id().0;
                    bucket.active.add(u32::from(local));
                    let run = (kind, offset(p.start_0based), offset(p.end_0based_excl));
                    bucket.phase.runs.entry(run).or_default().push(local);
                }
            }
            Fact::Ploidy(p) => {
                if let Some(bucket) = buckets.get_mut(usize::from(p.modality.as_u8())) {
                    let local = p.subject.local_id();
                    bucket.active.add(u32::from(local.0));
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

        let mut bsi_builder =
            ComplementBsiBuilder::new(window, &AssayScope::FullGenome, bucket.active)?;
        bucket.bands.retain(|b| {
            let called = b.band != CallabilityBand::Band0Uncallable;
            if !called && !opts.skip_aux {
                let local = b.subject.local_id().0;
                aux.band0_intervals
                    .push((modality, local, b.start_0based, b.end_0based_excl));
            }
            called
        });
        let combined = combine_bands(bucket.bands, &bucket.runs, &bucket.covered);
        if let Some(coverage) = combined.coverage {
            let offset = i64::try_from(win_start).unwrap_or(0);
            bsi_builder = bsi_builder.with_coverage(coverage.add_offset(-offset));
        }
        for b in combined.bands {
            let st = u64::from(b.start_0based).max(win_start);
            let en = u64::from(b.end_0based_excl).min(win_end);
            if st < en {
                let s_off = u32::try_from(st - win_start).unwrap_or(0);
                let e_off = u32::try_from(en - win_start).unwrap_or(0);
                bsi_builder.add_offsets(b.subject.local_id(), s_off, e_off, b.band)?;
            }
        }
        let callability = CallabilityPlane::from_bsi(window, bsi_builder.build()?);

        let mut sdp_builder = SpanningDeletionBuilder::new(window);
        for ((local, s_off, e_off, _), is_hom) in &bucket.stars {
            sdp_builder.add_offsets(*local, *s_off, *e_off, *is_hom)?;
        }

        let mut sites = Vec::with_capacity(bucket.calls.len() + bucket.columns.len());
        for (a_idx, column) in bucket.columns {
            sites.push(column_plane(a_idx, column)?);
            let first = column.carriers.iter().filter(|c| c.is_written_first());
            let first: Vec<u16> = first.map(|c| c.local().0).collect();
            bucket.phase.first.insert(a_idx, first);
            if !opts.skip_aux {
                add_column_attrs(&mut aux, modality, column);
            }
        }
        for (a_idx, mut calls) in bucket.calls {
            calls.sort_by_key(|c| (c.subject.local_id().0, c.dosage));
            let mut by_local: BTreeMap<u16, CallFact> = BTreeMap::new();
            for c in calls {
                by_local.insert(c.subject.local_id().0, c);
            }
            let is_common = by_local.len() >= 512;
            let mut carriers = Bitmap::new();
            let mut hom_alt = Bitmap::new();
            let mut phased = Bitmap::new();
            let mut pass = Bitmap::new();
            let mut gq_bins = Vec::with_capacity(by_local.len());

            for (&local_raw, c) in &by_local {
                carriers.add(u32::from(local_raw));
                // Two copies are stored whatever the total ploidy, so `0/1/1` keeps its count.
                let stored_hom = c.dosage >= 2;
                if stored_hom {
                    hom_alt.add(u32::from(local_raw));
                }
                if c.phased {
                    phased.add(u32::from(local_raw));
                }
                if c.written_first && !stored_hom {
                    let set = bucket.phase.first.entry(a_idx);
                    set.or_default().push(local_raw);
                }
                if c.pass {
                    pass.add(u32::from(local_raw));
                }
                let q_bin = quantize_gq(c.gq);
                gq_bins.push(q_bin);
                if !opts.skip_aux
                    && (is_common || dequantize_gq(q_bin) != c.gq || c.hom != stored_hom)
                {
                    aux.insert_exact_call_attr(modality, c.allele_uid, local_raw, c.gq, c.hom);
                }
                if let Some(level) = c.heteroplasmy {
                    bucket.het.push(HeteroplasmyEntry {
                        allele_idx: a_idx,
                        local: LocalSubjectId(local_raw),
                        level,
                    });
                }
            }
            sites.push(SitePlane::new(
                a_idx, carriers, hom_alt, phased, pass, gq_bins,
            )?);
        }

        bucket.witnesses.sort_by_key(|(a_idx, w)| (*a_idx, w.local));
        let mut section = ModalitySection::new(stripe, modality, callability)
            .with_spanning_deletions(sdp_builder.build()?);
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

    let tile: SuperTile = builder.build()?;
    let wtl_bytes = tile.encode_wire()?;
    let (aux_col_bytes, aux_data) = if opts.skip_aux || aux.is_empty() {
        (None, None)
    } else {
        let col_bytes = aux.encode_as_detached_column(window, stripe, generation)?;
        (Some(col_bytes), Some(aux))
    };

    Ok(EncodedStripeTile {
        wtl_bytes,
        aux_col_bytes,
        aux_data,
        planes,
    })
}

/// Site plane of one column, as built from the equivalent [`CallFact`]s.
fn column_plane(allele_idx: u32, column: &CallColumn) -> Result<SitePlane, CoreError> {
    let count = column.carriers.len();
    let mut ids: Vec<u16> = Vec::with_capacity(count);
    let mut two_copies: Vec<u16> = Vec::new();
    let mut is_phased: Vec<u16> = Vec::with_capacity(count);
    for c in &column.carriers {
        let id = c.local().0;
        ids.push(id);
        if c.two_copies() {
            two_copies.push(id);
        }
        if c.is_phased() {
            is_phased.push(id);
        }
    }
    let carriers = bitmap_from_u16s(&ids);
    let subset = |part: &[u16]| {
        if part.len() == count {
            carriers.clone()
        } else {
            bitmap_from_u16s(part)
        }
    };
    let hom_alt = subset(&two_copies);
    let phased = subset(&is_phased);
    let pass = if column.pass {
        carriers.clone()
    } else {
        Bitmap::new()
    };
    let gq_bins = vec![quantize_gq(0); count];
    SitePlane::new(allele_idx, carriers, hom_alt, phased, pass, gq_bins)
}

/// Keeps what the site plane of `column` does not store, by the same rule as for single calls.
fn add_column_attrs(aux: &mut TileAuxData, modality: ModalitySlot, column: &CallColumn) {
    let is_common = column.carriers.len() >= 512;
    for c in &column.carriers {
        if is_common || c.is_hom() != c.two_copies() {
            aux.insert_exact_call_attr(modality, column.allele_uid, c.local().0, 0, c.is_hom());
        }
    }
}
