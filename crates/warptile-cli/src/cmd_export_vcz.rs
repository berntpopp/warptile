//! Streaming VCF Zarr v2 (`vcz`) cohort exporter (`warptile export --format vcz`) with direct
//! per-window `.wtl` Super-Tile scanning and shared cohort sample resolution for matrix exports.

use std::collections::{BTreeMap, HashMap};

use bytes::Bytes;
use serde_json::json;
use warptile_catalog::{CallsetStatus, CarrierCall, LocusQuery, WarptileEngine};
use warptile_core::{
    ContigId, ContigPloidyKind, CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot,
    SubjectStripeId, WindowId,
};
use warptile_io::{CohortVariantSite, VczExportOptions, VczExportReport, VczStreamingWriter};
use warptile_stripe::{ModalitySection, SitePlane, SuperTileView};

use crate::args::ExportArgs;
use crate::store_meta::{SampleEntry, StoreMeta};

const NO_SAMPLE: u32 = u32::MAX;
const NO_PLANE: u32 = u32::MAX;

type LocalToSampleCache = HashMap<(SubjectStripeId, ModalitySlot), Vec<u32>>;

struct SiteScratch {
    gt_flat: Vec<i8>,
    phased: Vec<bool>,
    dosages: Vec<f32>,
    touched: Vec<usize>,
}

impl SiteScratch {
    fn new(n_samples: usize) -> Result<Self, CoreError> {
        let gt_len = n_samples.checked_mul(2).ok_or(CoreError::IntegerOverflow {
            context: "VCZ diploid flat genotype buffer length",
        })?;
        Ok(Self {
            gt_flat: vec![0_i8; gt_len],
            phased: vec![false; n_samples],
            dosages: vec![0.0_f32; n_samples],
            touched: Vec::new(),
        })
    }

    fn reset(&mut self) {
        for &s in &self.touched {
            let gt_off = s.saturating_mul(2);
            if let Some(pair) = self.gt_flat.get_mut(gt_off..gt_off.saturating_add(2)) {
                pair.copy_from_slice(&[0_i8, 0_i8]);
            }
            if let Some(ph) = self.phased.get_mut(s) {
                *ph = false;
            }
            if let Some(ds) = self.dosages.get_mut(s) {
                *ds = 0.0_f32;
            }
        }
        self.touched.clear();
    }
}

struct FastStripeWindow {
    stripe: SubjectStripeId,
    modality: ModalitySlot,
    view: SuperTileView<Bytes>,
    section: ModalitySection,
    allele_idx_to_plane: Vec<u32>,
}

/// Resolves the ordered `(GlobalSubjectId, SampleEntry)` cohort sample list from `meta`, falling
/// back to active callset subjects in `engine` when `samples.json` is empty.
#[must_use]
pub(crate) fn resolve_export_samples(
    engine: &WarptileEngine,
    meta: &StoreMeta,
) -> Vec<(GlobalSubjectId, SampleEntry)> {
    let mut sample_entries = meta.sorted_samples();
    if sample_entries.is_empty() {
        let mut ids: Vec<GlobalSubjectId> = engine
            .callsets()
            .filter_map(|(_, c)| (c.status == CallsetStatus::Active).then_some(c.subject))
            .collect();
        ids.sort_unstable();
        ids.dedup();
        for sid in ids {
            let karyotype = engine.subject_karyotype(sid);
            sample_entries.push((
                sid,
                SampleEntry {
                    subject_id: sid.0,
                    sample_name: format!("S{}", sid.0),
                    karyotype,
                },
            ));
        }
    }
    sample_entries
}

/// Executes `warptile export --format vcz`, streaming a spec-compliant VCF Zarr v2 directory store
/// under `args.output` with optional IEEE-754 `BitRound` precision reduction on `call_DS`.
///
/// Clean compacted autosome windows decode each `.wtl` Super-Tile once and scatter sparse carriers
/// into reusable flat buffers with $O(k)$ sparse resets; windows with pending `MemWAL` entries,
/// multiple active modalities, spanning deletions (`*`), or non-autosome/custom ploidy fall back
/// cleanly to [`WarptileEngine::query_carriers`] for 100% bit-exact parity.
///
/// # Errors
/// Propagates metadata load, `.wtl` decoding, locus carrier query, integer conversion, or Zarr
/// store write errors.
pub fn run_export_vcz(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    args: &ExportArgs,
) -> Result<serde_json::Value, CoreError> {
    meta.ensure_alleles_loaded()?;
    meta.ensure_samples_loaded()?;

    let sample_entries = resolve_export_samples(engine, meta);
    let mut subject_to_idx: BTreeMap<GlobalSubjectId, usize> = BTreeMap::new();
    let mut sample_ids: Vec<String> = Vec::with_capacity(sample_entries.len());
    for (idx, (sid, entry)) in sample_entries.into_iter().enumerate() {
        subject_to_idx.insert(sid, idx);
        sample_ids.push(entry.sample_name);
    }

    let sites = meta.sorted_sites();
    let mut contig_to_idx: BTreeMap<ContigId, i32> = BTreeMap::new();
    let mut contig_ids: Vec<String> = Vec::new();
    for site in sites {
        if let std::collections::btree_map::Entry::Vacant(entry) = contig_to_idx.entry(site.contig)
        {
            let idx = i32::try_from(contig_ids.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "VCZ contig index (i32)",
            })?;
            entry.insert(idx);
            contig_ids.push(meta.contigs.name_or_fallback(site.contig));
        }
    }

    let options = VczExportOptions {
        dosage_bitround_bits: args.bitround,
        ..VczExportOptions::default()
    };
    let has_dosages = !sites.is_empty();
    let mut writer =
        VczStreamingWriter::create(&args.output, &contig_ids, &sample_ids, has_dosages, options)?;
    let mut scratch = SiteScratch::new(sample_ids.len())?;
    let mut local_map_cache: LocalToSampleCache = HashMap::new();

    let mut start = 0_usize;
    while let Some(first) = sites.get(start) {
        let (window, _) = WindowId::from_linear_pos(first.contig, first.pos_0based);
        let mut end = start.saturating_add(1);
        while let Some(next) = sites.get(end) {
            if WindowId::from_linear_pos(next.contig, next.pos_0based).0 == window {
                end = end.saturating_add(1);
            } else {
                break;
            }
        }
        if let Some(window_sites) = sites.get(start..end) {
            export_window_sites(
                engine,
                window,
                window_sites,
                &contig_to_idx,
                &subject_to_idx,
                &mut local_map_cache,
                &mut scratch,
                &mut writer,
            )?;
        }
        start = end;
    }

    let report = writer.finish()?;
    let chunks_written = count_vcz_chunks(&report, &options);

    Ok(json!({
        "status": "exported",
        "format": "vcz",
        "output": args.output.display().to_string(),
        "variants": report.variant_count,
        "samples": report.sample_count,
        "contigs": report.contig_count,
        "has_dosages": report.has_dosages,
        "dosage_bitround_bits": args.bitround,
        "chunks_written": chunks_written,
        "total_bytes": report.total_chunk_bytes,
    }))
}

#[expect(
    clippy::too_many_arguments,
    reason = "per-window streaming export state passed without heap bundling"
)]
fn export_window_sites(
    engine: &WarptileEngine,
    window: WindowId,
    window_sites: &[CohortVariantSite],
    contig_to_idx: &BTreeMap<ContigId, i32>,
    subject_to_idx: &BTreeMap<GlobalSubjectId, usize>,
    local_map_cache: &mut LocalToSampleCache,
    scratch: &mut SiteScratch,
    writer: &mut VczStreamingWriter,
) -> Result<(), CoreError> {
    if let Some(fast_stripes) = try_prepare_fast_window(engine, window)? {
        let manifest = engine.staged_snapshot();
        for site in window_sites {
            let contig_index = contig_to_idx.get(&site.contig).copied().unwrap_or(0);
            let position_1based =
                i32::try_from(site.pos_0based.saturating_add(1)).map_err(|_| {
                    CoreError::IntegerOverflow {
                        context: "VCZ variant_position (i32)",
                    }
                })?;
            for fsw in &fast_stripes {
                if !manifest
                    .assay_scope(fsw.modality)
                    .contains_locus(site.contig, site.pos_0based)
                    || !manifest.site_passes(window, fsw.modality, site.pos_0based)
                {
                    continue;
                }
                let Some(a_idx) = fsw.view.allele_index(&site.allele_uid) else {
                    continue;
                };
                let Some(plane_idx) = usize::try_from(a_idx)
                    .ok()
                    .and_then(|i| fsw.allele_idx_to_plane.get(i).copied())
                    .filter(|&p| p != NO_PLANE)
                    .and_then(|p| usize::try_from(p).ok())
                else {
                    continue;
                };
                let Some(sp) = fsw.section.sites.get(plane_idx) else {
                    continue;
                };
                let local_map = get_or_build_local_map(
                    engine,
                    fsw.stripe,
                    fsw.modality,
                    subject_to_idx,
                    local_map_cache,
                );
                scatter_site_plane_autosome(sp, local_map, scratch);
            }
            push_site_row(site, contig_index, position_1based, scratch, writer)?;
        }
        return Ok(());
    }

    for site in window_sites {
        let contig_index = contig_to_idx.get(&site.contig).copied().unwrap_or(0);
        let position_1based = i32::try_from(site.pos_0based.saturating_add(1)).map_err(|_| {
            CoreError::IntegerOverflow {
                context: "VCZ variant_position (i32)",
            }
        })?;
        let query = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
            .with_allele(site.allele_uid);
        let carriers = engine.query_carriers(&query)?;
        scatter_carrier_calls(&carriers, subject_to_idx, scratch);
        push_site_row(site, contig_index, position_1based, scratch, writer)?;
    }
    Ok(())
}

fn push_site_row(
    site: &CohortVariantSite,
    contig_index: i32,
    position_1based: i32,
    scratch: &mut SiteScratch,
    writer: &mut VczStreamingWriter,
) -> Result<(), CoreError> {
    let ref_str = String::from_utf8_lossy(&site.ref_bases);
    let alt_str = String::from_utf8_lossy(&site.alt_bases);
    writer.push_flat_variant(
        contig_index,
        position_1based,
        ref_str.as_ref(),
        alt_str.as_ref(),
        &scratch.gt_flat,
        &scratch.phased,
        Some(&scratch.dosages),
    )?;
    scratch.reset();
    Ok(())
}

fn try_prepare_fast_window(
    engine: &WarptileEngine,
    window: WindowId,
) -> Result<Option<Vec<FastStripeWindow>>, CoreError> {
    let manifest = engine.staged_snapshot();
    if manifest.contig_kind(window.contig) != ContigPloidyKind::Autosome {
        return Ok(None);
    }
    if !engine.memwal().view().stripes_in_window(window).is_empty() {
        return Ok(None);
    }
    let stripes = engine.partitions().compacted_stripes_in_window(window);
    let mut decoded = Vec::with_capacity(stripes.len());

    for stripe in stripes {
        let Some(vector) = engine.stripe_vector(stripe) else {
            continue;
        };
        let Some(sref) = engine.partitions().tile_stripe_ref(window, stripe) else {
            return Ok(None);
        };
        let view = engine.tile_cache().get_or_load_view(sref)?;
        let mut active_modality: Option<ModalitySlot> = None;
        for entry in view.section_directory()? {
            if entry.stripe != stripe {
                continue;
            }
            if vector.effective_active(entry.modality).is_empty() {
                continue;
            }
            if active_modality.is_some() {
                return Ok(None);
            }
            active_modality = Some(entry.modality);
        }
        let Some(modality) = active_modality else {
            continue;
        };
        let Some(section) = view.decode_section(stripe, modality)? else {
            continue;
        };
        if !section.ploidy.is_empty()
            || !section.spanning_deletions.is_empty()
            || !section.stars.is_empty()
        {
            return Ok(None);
        }
        let allele_len = usize::try_from(view.allele_count()).unwrap_or(0);
        let mut allele_idx_to_plane = vec![NO_PLANE; allele_len];
        for (plane_idx, sp) in section.sites.iter().enumerate() {
            if let (Ok(a_idx), Ok(p_u32)) =
                (usize::try_from(sp.allele_idx()), u32::try_from(plane_idx))
                && let Some(slot) = allele_idx_to_plane.get_mut(a_idx)
            {
                *slot = p_u32;
            }
        }
        decoded.push(FastStripeWindow {
            stripe,
            modality,
            view,
            section,
            allele_idx_to_plane,
        });
    }
    Ok(Some(decoded))
}

fn get_or_build_local_map<'a>(
    engine: &WarptileEngine,
    stripe: SubjectStripeId,
    modality: ModalitySlot,
    subject_to_idx: &BTreeMap<GlobalSubjectId, usize>,
    cache: &'a mut LocalToSampleCache,
) -> &'a [u32] {
    cache.entry((stripe, modality)).or_insert_with(|| {
        let Some(vector) = engine.stripe_vector(stripe) else {
            return Vec::new();
        };
        let active = vector.effective_active(modality);
        let mut pairs: Vec<(u16, u32)> = Vec::new();
        let mut max_local = 0_usize;
        for raw_local in active.iter() {
            let Ok(local_u16) = u16::try_from(raw_local) else {
                continue;
            };
            let sid = GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(local_u16));
            if let Some(&s_idx) = subject_to_idx.get(&sid)
                && let Ok(s_u32) = u32::try_from(s_idx)
            {
                max_local = max_local.max(usize::from(local_u16).saturating_add(1));
                pairs.push((local_u16, s_u32));
            }
        }
        let mut map = vec![NO_SAMPLE; max_local];
        for (local_u16, s_u32) in pairs {
            if let Some(slot) = map.get_mut(usize::from(local_u16)) {
                *slot = s_u32;
            }
        }
        map
    })
}

fn scatter_site_plane_autosome(sp: &SitePlane, local_to_sample: &[u32], scratch: &mut SiteScratch) {
    for raw_local in sp.carriers().iter() {
        let Some(s) = lookup_sample(local_to_sample, raw_local) else {
            continue;
        };
        let gt_off = s.saturating_mul(2);
        if let Some(pair) = scratch.gt_flat.get_mut(gt_off..gt_off.saturating_add(2)) {
            pair.copy_from_slice(&[0_i8, 1_i8]);
        }
        if let Some(ds) = scratch.dosages.get_mut(s) {
            *ds = 1.0_f32;
        }
        scratch.touched.push(s);
    }
    for raw_local in sp.hom_alt().iter() {
        let Some(s) = lookup_sample(local_to_sample, raw_local) else {
            continue;
        };
        let gt_off = s.saturating_mul(2);
        if let Some(pair) = scratch.gt_flat.get_mut(gt_off..gt_off.saturating_add(2)) {
            pair.copy_from_slice(&[1_i8, 1_i8]);
        }
        if let Some(ds) = scratch.dosages.get_mut(s) {
            *ds = 2.0_f32;
        }
    }
    for raw_local in sp.phased().iter() {
        let Some(s) = lookup_sample(local_to_sample, raw_local) else {
            continue;
        };
        if let Some(ph) = scratch.phased.get_mut(s) {
            *ph = true;
        }
    }
}

fn lookup_sample(local_to_sample: &[u32], raw_local: u32) -> Option<usize> {
    let local_idx = usize::try_from(raw_local).ok()?;
    let &s_u32 = local_to_sample.get(local_idx)?;
    if s_u32 == NO_SAMPLE {
        return None;
    }
    usize::try_from(s_u32).ok()
}

fn scatter_carrier_calls(
    carriers: &[CarrierCall],
    subject_to_idx: &BTreeMap<GlobalSubjectId, usize>,
    scratch: &mut SiteScratch,
) {
    for call in carriers {
        let Some(&idx) = subject_to_idx.get(&call.subject) else {
            continue;
        };
        if let Some(ph) = scratch.phased.get_mut(idx) {
            *ph = call.phased;
        }
        let (gt_pair, ds_val) = if call.ploidy == 0 || call.star_dosage >= call.ploidy {
            ([-1_i8, -1_i8], f32::NAN)
        } else if call.ploidy == 1 {
            if call.dosage >= 1 {
                ([1_i8, -2_i8], 1.0_f32)
            } else {
                ([0_i8, -2_i8], 0.0_f32)
            }
        } else if call.hom || call.dosage >= 2 {
            ([1_i8, 1_i8], f32::from(call.dosage.max(2)))
        } else if call.dosage == 1 {
            ([0_i8, 1_i8], 1.0_f32)
        } else {
            ([0_i8, 0_i8], 0.0_f32)
        };
        let gt_off = idx.saturating_mul(2);
        if let Some(slot) = scratch.gt_flat.get_mut(gt_off..gt_off.saturating_add(2)) {
            slot.copy_from_slice(&gt_pair);
        }
        if let Some(ds) = scratch.dosages.get_mut(idx) {
            *ds = ds_val;
        }
        scratch.touched.push(idx);
    }
}

fn count_vcz_chunks(report: &VczExportReport, options: &VczExportOptions) -> u64 {
    let s_chunks = report.sample_count.div_ceil(options.chunk_samples);
    let v_chunks = report.variant_count.div_ceil(options.chunk_variants);
    let mut total = s_chunks.saturating_add(v_chunks.saturating_mul(2));
    if report.variant_count > 0 && report.max_alleles > 0 {
        total = total.saturating_add(v_chunks);
    }
    if report.variant_count > 0 && report.sample_count > 0 {
        let grid = v_chunks.saturating_mul(s_chunks);
        let call_arrays = if report.has_dosages { 3 } else { 2 };
        total = total.saturating_add(grid.saturating_mul(call_arrays));
    }
    u64::try_from(total).unwrap_or(u64::MAX)
}
