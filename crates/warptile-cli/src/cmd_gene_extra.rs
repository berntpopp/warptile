//! Auxiliary `warptile gene-test` helpers: noncoding BED/enhancer masks (`--mask-bed`),
//! multi-annotation `STAAR-O` weight loading (`--staar-weights`), federated summary export
//! (`--export-summary`), and peak RSS memory reporting.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use warptile_analytics::AnalyticsEngine;

use warptile_analytics::{
    AnnotationScale, GeneAllele, GenePlan, GeneTestOptions, GwasRegion, infer_annotation_scale,
};
use warptile_catalog::{WarptileEngine, allele_linear_locus};
use warptile_core::{AlleleUid, ContigId, CoreError, WINDOW_SIZE_BP, WindowId};
use warptile_io::ContigRegistry;

use crate::annotation_layer::AnnotationLayer;
use crate::cmd_meta::{
    COV_HEADER, COV_SUFFIX, SUMSTATS_HEADER, SUMSTATS_SUFFIX, format_summary_block,
};
use crate::filter::plain_chrom;
use crate::gene_masks::check_mask_name;
use crate::gene_sets::{Pick, Picks};
use crate::output::OutputFile;
use crate::selection::SelectedAlleles;
use crate::store_meta::StoreMeta;

/// Parsed BED interval `(start_0based, end_0based_excl, target_gene, optional_score)`.
type BedInterval = (u32, u32, String, Option<f64>);
/// Per-contig sorted BED intervals.
type ContigIntervals = BTreeMap<ContigId, Vec<BedInterval>>;

/// One parsed `--mask-bed NAME=FILE` specification of noncoding/enhancer intervals linked to genes.
pub struct BedMaskSpec {
    /// Mask name (e.g. `enhancer`, `promoter`).
    pub name: String,
    /// Per contig, sorted `(start_0based, end_0based_excl, target_gene_name, optional_score)`.
    intervals: ContigIntervals,
    /// Longest interval in bases for efficient overlap sweep.
    longest: u32,
    /// Whether any interval carries a 5th-column numeric score (used as a STAAR-O track).
    pub has_scores: bool,
}

impl BedMaskSpec {
    /// Parses `NAME=PATH` and reads the 4- or 5-column BED file (`CHROM\tSTART\tEND\tGENE[\tSCORE]`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on malformed spec/BED lines or negative/non-finite 5th-column
    /// scores, or [`CoreError::Storage`] on I/O error.
    pub fn parse(spec: &str, contigs: &ContigRegistry) -> Result<Self, CoreError> {
        let (name, path_str) = spec
            .split_once('=')
            .filter(|(n, p)| !n.trim().is_empty() && !p.trim().is_empty())
            .ok_or_else(|| {
                CoreError::Codec(format!(
                    "--mask-bed {spec:?}: expected NAME=FILE (4-column BED with gene name in column 4)"
                ))
            })?;
        let name = name.trim();
        check_mask_name(name)?;
        let path = Path::new(path_str.trim());
        let text = crate::store_open::read_open_text(path)?;
        let known: BTreeMap<&str, ContigId> = contigs
            .iter()
            .map(|(id, cname)| (plain_chrom(cname), id))
            .collect();
        let mut intervals: ContigIntervals = BTreeMap::new();
        let mut longest = 0_u32;
        let mut has_scores = false;
        for (idx, line) in text.trim_start_matches('\u{feff}').lines().enumerate() {
            let trimmed = line.trim();
            if trimmed.is_empty()
                || trimmed.starts_with('#')
                || trimmed.starts_with("track ")
                || trimmed.starts_with("browser ")
            {
                continue;
            }
            let cells: Vec<&str> = trimmed.split('\t').map(str::trim).collect();
            let line_no = idx.saturating_add(1);
            let (Some(&chrom), Some(s_str), Some(e_str), Some(&gene)) =
                (cells.first(), cells.get(1), cells.get(2), cells.get(3))
            else {
                return Err(CoreError::Codec(format!(
                    "{}:{line_no}: expected at least 4 tab-separated BED columns (CHROM START END GENE)",
                    path.display()
                )));
            };
            let (Ok(start), Ok(end)) = (s_str.parse::<u32>(), e_str.parse::<u32>()) else {
                return Err(CoreError::Codec(format!(
                    "{}:{line_no}: invalid BED coordinates",
                    path.display()
                )));
            };
            if start >= end || gene.is_empty() {
                return Err(CoreError::Codec(format!(
                    "{}:{line_no}: start must be < end and column 4 must be a gene name",
                    path.display()
                )));
            }
            let score = match cells.get(4).copied().filter(|s| !s.is_empty() && *s != ".") {
                Some(raw) => {
                    let parsed = raw.parse::<f64>().map_err(|_| {
                        CoreError::Codec(format!(
                            "{}:{line_no}: invalid BED 5th-column score {raw:?}",
                            path.display()
                        ))
                    })?;
                    if !parsed.is_finite() || parsed < 0.0 {
                        return Err(CoreError::Codec(format!(
                            "{}:{line_no}: BED score must be finite and >= 0 (got {parsed})",
                            path.display()
                        )));
                    }
                    has_scores = true;
                    Some(parsed)
                }
                None => None,
            };
            let Some(&contig) = known.get(plain_chrom(chrom)) else {
                continue;
            };
            longest = longest.max(end - start);
            intervals
                .entry(contig)
                .or_default()
                .push((start, end, gene.to_owned(), score));
        }
        for list in intervals.values_mut() {
            list.sort_unstable_by_key(|e| (e.0, e.1));
        }
        Ok(Self {
            name: name.to_owned(),
            intervals,
            longest,
            has_scores,
        })
    }

    /// Returns whether `window` can overlap any BED interval in this mask (`#35 Part B M12`).
    fn touches_window(&self, window: WindowId) -> bool {
        let Some(list) = self.intervals.get(&window.contig) else {
            return false;
        };
        let win_start = window.window_idx.saturating_mul(WINDOW_SIZE_BP);
        let win_end = win_start.saturating_add(WINDOW_SIZE_BP);
        let end_idx = list.partition_point(|(s, _, _, _)| *s < win_end);
        list.get(..end_idx)
            .unwrap_or_default()
            .iter()
            .rev()
            .take_while(|(s, _, _, _)| s.saturating_add(self.longest) > win_start)
            .any(|(_, end, _, _)| *end > win_start)
    }

    fn overlapping(
        &self,
        contig: ContigId,
        pos: u32,
        bases: u32,
    ) -> impl Iterator<Item = (&str, Option<f64>)> {
        let list = self.intervals.get(&contig).map_or(&[][..], Vec::as_slice);
        let end_pos = pos.saturating_add(bases.max(1));
        let end_idx = list.partition_point(|(s, _, _, _)| *s < end_pos);
        let longest = self.longest;
        list.get(..end_idx)
            .unwrap_or_default()
            .iter()
            .rev()
            .take_while(move |(s, _, _, _)| s.saturating_add(longest) > pos)
            .filter(move |(_, end, _, _)| *end > pos)
            .map(|(_, _, gene, score)| (gene.as_str(), *score))
    }
}

/// Output of attaching noncoding `--mask-bed` masks and loading `--staar-weights` tracks.
#[derive(Default)]
pub struct ExtraGeneData {
    /// Additional set names (for BED genes not present in the coding annotation layer).
    pub extra_set_names: Vec<(u32, String)>,
    /// Per `(set_id, allele_uid)`, functional annotation scores in the order of `track_names`.
    pub scores: BTreeMap<(u32, AlleleUid), Vec<Option<f64>>>,
    /// Names of loaded STAAR-O annotation tracks.
    pub track_names: Vec<String>,
    /// Global numerical scale (`Phred` or `Prob`) per track in `track_names` (`#35 Part B M2`).
    pub track_scales: Vec<AnnotationScale>,
    /// Whether any `--mask-bed` carried 5th-column scores (auto-enables `STAAR-O`, `#35 Part B M5`).
    pub has_bed_scores: bool,
}

/// Merges noncoding BED/enhancer masks into `picks` and `masks`, skipping windows outside BED
/// intervals, matching `gene_sets.rs` `is_symbolic` span semantics, and taking `max` on overlaps.
///
/// # Errors
/// Returns store metadata read errors or mask-limit errors.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub fn attach_bed_masks(
    specs: &[BedMaskSpec],
    region: GwasRegion,
    wanted_genes: &[String],
    selected: Option<&SelectedAlleles>,
    existing_gene_index: &BTreeMap<String, u32>,
    next_set_id: &mut u32,
    masks: &mut Vec<String>,
    picks: &mut Picks,
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<ExtraGeneData, CoreError> {
    let mut data = ExtraGeneData::default();
    if specs.is_empty() {
        return Ok(data);
    }
    let base_bit = masks.len();
    for spec in specs {
        if masks.len() >= 64 {
            return Err(CoreError::Codec(
                "at most 64 masks are supported".to_owned(),
            ));
        }
        masks.push(spec.name.clone());
    }
    let score_track_slots: Vec<Option<usize>> = specs
        .iter()
        .map(|spec| {
            if spec.has_scores {
                let idx = data.track_names.len();
                data.track_names.push(spec.name.clone());
                data.track_scales.push(AnnotationScale::Phred);
                data.has_bed_scores = true;
                Some(idx)
            } else {
                None
            }
        })
        .collect();
    let n_tracks = data.track_names.len();

    let mut name_to_id = existing_gene_index.clone();
    let mut pick_map: BTreeMap<WindowId, BTreeMap<(u32, AlleleUid), u64>> = BTreeMap::new();
    for (win, list) in picks.drain(..) {
        let entry = pick_map.entry(win).or_default();
        for p in list {
            *entry.entry((p.set, p.uid)).or_default() |= p.masks;
        }
    }

    let wanted_set: BTreeSet<&str> = wanted_genes.iter().map(String::as_str).collect();
    meta.region_sites()?;
    let windows = meta.window_alleles()?;
    for window in engine.gwas_windows(region) {
        if !specs.iter().any(|spec| spec.touches_window(window)) {
            continue;
        }
        let block = windows.labels_of(window)?;
        for site in block.sites()? {
            let uid = site.allele_uid;
            if selected.is_some_and(|sel| !sel.contains(&uid)) {
                continue;
            }
            let Some((contig, pos, raw_bases)) = allele_linear_locus(&uid) else {
                continue;
            };
            // Match `gene_sets.rs` `is_symbolic` rule (`#35 Part B M4`).
            let is_symbolic = uid.anchor_sort_key.first() == Some(&3);
            let bases = if is_symbolic { 1 } else { raw_bases.max(1) };
            for (spec_idx, spec) in specs.iter().enumerate() {
                let bit_shift = u32::try_from(base_bit.saturating_add(spec_idx)).unwrap_or(63);
                let bit = 1_u64 << bit_shift;
                for (gene, score) in spec.overlapping(contig, pos, bases) {
                    if !wanted_set.is_empty() && !wanted_set.contains(gene) {
                        continue;
                    }
                    let set_id = if let Some(&id) = name_to_id.get(gene) {
                        id
                    } else {
                        let id = *next_set_id;
                        *next_set_id = next_set_id.saturating_add(1);
                        name_to_id.insert(gene.to_owned(), id);
                        data.extra_set_names.push((id, gene.to_owned()));
                        id
                    };
                    *pick_map
                        .entry(window)
                        .or_default()
                        .entry((set_id, uid))
                        .or_default() |= bit;
                    if let (Some(slot), Some(val)) =
                        (score_track_slots.get(spec_idx).copied().flatten(), score)
                    {
                        let vec = data
                            .scores
                            .entry((set_id, uid))
                            .or_insert_with(|| vec![None; n_tracks]);
                        if let Some(dst) = vec.get_mut(slot) {
                            // Take max score when multiple intervals overlap the same allele.
                            *dst = Some(dst.map_or(val, |prev| prev.max(val)));
                        }
                    }
                }
            }
        }
    }

    // Globally infer scale per BED score track (all in [0, 1] -> Prob, else Phred).
    for slot in 0..n_tracks {
        let scale = infer_annotation_scale(
            data.scores
                .values()
                .filter_map(|v| v.get(slot).copied().flatten()),
        );
        if let Some(s) = data.track_scales.get_mut(slot) {
            *s = scale;
        }
    }

    *picks = pick_map
        .into_iter()
        .map(|(win, map)| {
            let list = map
                .into_iter()
                .map(|((set, uid), masks)| Pick { set, uid, masks })
                .collect();
            (win, list)
        })
        .collect();
    Ok(data)
}

/// Parses `FIELD`, `FIELD:phred`, or `FIELD:prob` for `--staar-weights`.
fn parse_staar_field_spec(spec: &str) -> Result<(&str, Option<AnnotationScale>), CoreError> {
    if let Some((name, kind)) = spec.rsplit_once(':') {
        let scale = match kind.to_ascii_lowercase().as_str() {
            "phred" => AnnotationScale::Phred,
            "prob" | "probability" => AnnotationScale::Prob,
            _ => {
                return Err(CoreError::Codec(format!(
                    "--staar-weights {spec:?}: expected FIELD, FIELD:phred, or FIELD:prob"
                )));
            }
        };
        Ok((name, Some(scale)))
    } else {
        Ok((spec, None))
    }
}

/// Loads numeric annotation fields named in `--staar-weights` from `AnnotationLayer` for picked
/// `(gene, allele)` pairs, determining each track's global scale and validating score ranges.
///
/// # Errors
/// Returns [`CoreError::Codec`] if a requested field is absent or has out-of-range scores.
#[allow(clippy::too_many_lines)]
pub fn load_staar_weights(
    field_specs: &[String],
    layer: &mut AnnotationLayer,
    picks: &Picks,
    extra: &mut ExtraGeneData,
) -> Result<(), CoreError> {
    if field_specs.is_empty() {
        return Ok(());
    }
    let mut parsed_specs: Vec<(usize, String, Option<AnnotationScale>)> =
        Vec::with_capacity(field_specs.len());
    for raw in field_specs {
        let (name, declared) = parse_staar_field_spec(raw)?;
        let Some(pos) = layer.header.fields.iter().position(|f| f == name) else {
            return Err(CoreError::Codec(format!(
                "--staar-weights: annotation field {name:?} not found (available: {})",
                layer.header.fields.join(", ")
            )));
        };
        parsed_specs.push((pos, name.to_owned(), declared));
    }
    let base_slot = extra.track_names.len();
    for (_, name, declared) in &parsed_specs {
        extra.track_names.push(name.clone());
        extra
            .track_scales
            .push(declared.unwrap_or(AnnotationScale::Phred));
    }
    let total_tracks = extra.track_names.len();
    for vec in extra.scores.values_mut() {
        vec.resize(total_tracks, None);
    }

    let mut wanted_by_uid: BTreeMap<AlleleUid, Vec<u32>> = BTreeMap::new();
    for (_, list) in picks {
        for p in list {
            let sets = wanted_by_uid.entry(p.uid).or_default();
            if !sets.contains(&p.set) {
                sets.push(p.set);
            }
        }
    }
    let wanted_windows: BTreeSet<WindowId> = picks.iter().map(|(w, _)| *w).collect();
    let layer_windows: Vec<WindowId> = layer
        .windows()
        .map(|(id, _)| id)
        .filter(|id| wanted_windows.contains(id))
        .collect();
    for chunk in layer_windows.chunks(64) {
        let chunk_set: BTreeSet<WindowId> = chunk.iter().copied().collect();
        for (_, window) in &layer.load_where(|w| chunk_set.contains(&w))? {
            let labels = window.sites.labels()?;
            for (site_idx, (label, row)) in labels.iter().zip(&window.rows).enumerate() {
                let Ok(mat) = crate::store_meta_v2::materialize_site(label) else {
                    continue;
                };
                let Some(target_sets) = wanted_by_uid.get(&mat.allele_uid) else {
                    continue;
                };
                for &set_id in target_sets {
                    let pos_idx = row
                        .as_ref()
                        .and_then(|e| e.iter().position(|x| x.gene == set_id));
                    let slot_vec = extra
                        .scores
                        .entry((set_id, mat.allele_uid))
                        .or_insert_with(|| vec![None; total_tracks]);
                    for (offset, &(field_idx, _, _)) in parsed_specs.iter().enumerate() {
                        // Use per-gene score when `pos_idx` is `Some(_)`, falling back to the
                        // site-level score ONLY when `pos_idx` is `None` (noncoding `--mask-bed`
                        // variants without gene rows, `#71` M2).
                        let val = f64::from(window.number(field_idx, site_idx, pos_idx));
                        if val.is_finite()
                            && let Some(dst) = slot_vec.get_mut(base_slot.saturating_add(offset))
                        {
                            *dst = Some(val);
                        }
                    }
                }
            }
        }
    }

    // Set global scale per track and validate value bounds (`#35 Part B M2`).
    for (offset, (_, name, declared)) in parsed_specs.iter().enumerate() {
        let slot = base_slot.saturating_add(offset);
        let scale = declared.unwrap_or_else(|| {
            infer_annotation_scale(
                extra
                    .scores
                    .values()
                    .filter_map(|v| v.get(slot).copied().flatten()),
            )
        });
        if let Some(s) = extra.track_scales.get_mut(slot) {
            *s = scale;
        }
        for vec in extra.scores.values() {
            if let Some(val) = vec.get(slot).copied().flatten() {
                if val < 0.0 {
                    return Err(CoreError::Codec(format!(
                        "--staar-weights field {name:?} contains negative score {val} (scores must be >= 0)"
                    )));
                }
                if scale == AnnotationScale::Prob && val > 1.0 {
                    return Err(CoreError::Codec(format!(
                        "--staar-weights field {name:?}:prob contains out-of-range probability {val}"
                    )));
                }
            }
        }
    }
    Ok(())
}

/// Streaming writer for `warptile gene-test --export-summary <PREFIX>`.
pub struct SummaryExporter {
    sum_path: PathBuf,
    cov_path: PathBuf,
    sum_file: OutputFile,
    cov_file: OutputFile,
    track_names: Vec<String>,
    track_scales: Vec<AnnotationScale>,
    export_min_mac: u64,
    wrote_trait_meta: bool,
    pub blocks_written: usize,
}

impl SummaryExporter {
    /// Creates `<prefix>.sumstats.tsv` and `<prefix>.cov.tsv` with headers.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on creation or write error.
    pub fn create(
        prefix: &Path,
        anno_names: &[String],
        anno_scales: &[AnnotationScale],
        export_min_mac: u64,
    ) -> Result<Self, CoreError> {
        let sum_path = PathBuf::from(format!("{}{SUMSTATS_SUFFIX}", prefix.display()));
        let cov_path = PathBuf::from(format!("{}{COV_SUFFIX}", prefix.display()));
        let mut sum_file = OutputFile::create(&sum_path)?;
        let mut cov_file = OutputFile::create(&cov_path)?;
        let mut header = SUMSTATS_HEADER.to_owned();
        for (idx, name) in anno_names.iter().enumerate() {
            let suffix = match anno_scales.get(idx).copied() {
                Some(AnnotationScale::Prob) => ":prob",
                _ => ":phred",
            };
            header.push_str("\tANNO_");
            header.push_str(name);
            header.push_str(suffix);
        }
        header.push('\n');
        sum_file
            .write_all(header.as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", sum_path.display())))?;
        cov_file
            .write_all(COV_HEADER.as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", cov_path.display())))?;
        Ok(Self {
            sum_path,
            cov_path,
            sum_file,
            cov_file,
            track_names: anno_names.to_vec(),
            track_scales: anno_scales.to_vec(),
            export_min_mac,
            wrote_trait_meta: false,
            blocks_written: 0,
        })
    }

    /// Writes contig-scoped, ploidy-aware cohort trait metadata (`#COHORT_TRAIT`) once so cohorts
    /// with 0 variants in a gene still contribute exact `COHORT_AN` without cross-contig inflation
    /// (`#51 B-H3 & #65 H5, M2`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on karyotype or write error.
    pub fn write_trait_metadata(
        &mut self,
        engine: &WarptileEngine,
        plan: &GenePlan,
        trait_names: &[String],
        only_contig: Option<ContigId>,
        registry: &ContigRegistry,
    ) -> Result<(), CoreError> {
        if self.wrote_trait_meta {
            return Ok(());
        }
        self.wrote_trait_meta = true;
        let mut contigs: Vec<(Option<ContigId>, String)> = match only_contig {
            Some(cid) => vec![(Some(cid), registry.name_or_fallback(cid))],
            None => registry
                .iter()
                .map(|(cid, cname)| (Some(cid), cname.to_owned()))
                .collect(),
        };
        if contigs.is_empty() {
            contigs.push((None, "*".to_owned()));
        }
        let mut buf = String::new();
        for (cid, cname) in &contigs {
            for (idx, name) in trait_names.iter().enumerate() {
                if let Some((kind, n, cases, ctrls, an)) =
                    plan.trait_cohort_meta_on_contig(engine, idx, *cid)?
                {
                    let kind_s = match kind {
                        warptile_analytics::TraitKind::Quantitative => "quantitative",
                        warptile_analytics::TraitKind::CaseControl => "case_control",
                    };
                    let _ = std::fmt::Write::write_fmt(
                        &mut buf,
                        format_args!(
                            "#COHORT_TRAIT\t{name}\t{kind_s}\t{n}\t{cases}\t{ctrls}\t{an}\t{cname}\n"
                        ),
                    );
                }
            }
        }
        self.sum_file
            .write_all(buf.as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", self.sum_path.display())))
    }

    /// Exports one `(gene, mask, trait)` set summary block.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on write error.
    #[allow(clippy::too_many_arguments)]
    pub fn write_set(
        &mut self,
        plan: &GenePlan,
        trait_idx: usize,
        alleles: &[&GeneAllele],
        set: &[usize],
        labels: &[(&str, &str, &str)],
        gene_info: (&str, &str, &str, &str),
        is_control: bool,
        tracks: &[Vec<Option<f64>>],
        options: &GeneTestOptions,
    ) -> Result<(), CoreError> {
        let Some(mut summary) = plan.export_set_summary(
            trait_idx,
            alleles,
            set,
            labels,
            gene_info,
            tracks,
            &self.track_names,
            &self.track_scales,
            self.export_min_mac,
            options,
        ) else {
            return Ok(());
        };
        summary.is_control = is_control;
        let (sum_text, cov_text) = format_summary_block(&summary, self.track_names.len());
        self.sum_file
            .write_all(sum_text.as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", self.sum_path.display())))?;
        self.cov_file
            .write_all(cov_text.as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", self.cov_path.display())))?;
        self.blocks_written = self.blocks_written.saturating_add(1);
        Ok(())
    }

    /// Commits both files atomically and returns their paths.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on commit error.
    pub fn commit(self) -> Result<(String, String, usize), CoreError> {
        self.sum_file.commit()?;
        self.cov_file.commit()?;
        Ok((
            self.sum_path.display().to_string(),
            self.cov_path.display().to_string(),
            self.blocks_written,
        ))
    }
}

/// Reads current process peak RSS (`VmHWM`) in MiB from `/proc/self/status` on Linux.
#[must_use]
pub fn peak_rss_mib() -> Option<f64> {
    let text = fs::read_to_string("/proc/self/status").ok()?;
    let line = text.lines().find(|l| l.starts_with("VmHWM:"))?;
    let kb: u64 = line.split_whitespace().nth(1)?.parse().ok()?;
    #[allow(clippy::cast_precision_loss)]
    Some(kb as f64 / 1024.0)
}
