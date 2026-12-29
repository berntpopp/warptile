//! The alleles that `warptile gene-test` tests: those of its masks, for genes or regions.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::json;
use tracing::warn;
use warptile_analytics::GwasRegion;
use warptile_catalog::{WarptileEngine, allele_linear_locus};
use warptile_core::{AlleleUid, CoreError, WindowId};

use crate::annotation_layer::{AnnotationLayer, LayerHeader};
use crate::args_analytics::GeneTestArgs;
use crate::cmd_analytics::set;
use crate::cmd_gene_extra::{BedMaskSpec, ExtraGeneData, attach_bed_masks, load_staar_weights};
use crate::filter::is_name;
use crate::gene_files::{FileSets, GeneFiles};
use crate::gene_masks::{Mask, RareIn, check_mask_name};
use crate::gene_sets::{GeneAlleles, NamedRegions, Picks, Sets};
use crate::selection::{
    DEFAULT_ANNOTATION, ORIGIN, SelectedAlleles, Selection as AlleleFilter, Tested, touches,
};
use crate::store_meta::StoreMeta;

const DEFAULT_MASKS: [&str; 2] = ["high=HIGH", "high_moderate=HIGH,MODERATE"];
/// Name of the only mask if there is just an expression.
const WHERE_MASK: &str = "where";
/// Expression that holds for all alleles.
const EVERYTHING: &str = "pos >= 0";
/// One bit per mask.
const MAX_MASKS: usize = 64;

/// The alleles of all masks.
pub struct TestedAlleles {
    /// Names of the masks, one per bit of a [`Pick`](crate::gene_sets::Pick).
    pub masks: Vec<String>,
    pub picks: Picks,
    /// Additional noncoding BED sets and multi-annotation `STAAR-O` score tracks.
    pub extra: ExtraGeneData,
    /// Those of `--where`.
    selected: Option<SelectedAlleles>,
    layer: Option<(String, AnnotationLayer)>,
    regions: Option<NamedRegions>,
    files: Option<FileSets>,
}

impl TestedAlleles {
    /// Finds the alleles that `args` ask for in `region`. `tested` are the people of the test.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] on unknown genes and annotations, [`CoreError::Codec`] on
    /// malformed masks, expressions and regions, and storage errors.
    pub fn find(
        args: &GeneTestArgs,
        region: GwasRegion,
        tested: &Tested,
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
    ) -> Result<Self, CoreError> {
        let regions = args.regions.as_deref();
        let regions = regions.map(|path| NamedRegions::read(path, &meta.contigs));
        let regions = regions.transpose()?;
        let files = match (&args.set_list, &args.anno_file, &args.mask_def) {
            (Some(sets), Some(annotation), Some(masks)) => {
                Some(GeneFiles::read(sets, annotation, masks)?)
            }
            _ => None,
        };
        let dir = meta.annotations_dir();
        let has_bed_masks = !args.mask_bed.is_empty();
        let bed_specs: Vec<BedMaskSpec> = args
            .mask_bed
            .iter()
            .map(|spec| BedMaskSpec::parse(spec, &meta.contigs))
            .collect::<Result<_, _>>()?;
        let is_by_annotation = regions.is_none() && files.is_none();
        let (mut layer, by_effect, expressions) =
            open_layer_and_masks(args, &dir, is_by_annotation, files.is_some(), has_bed_masks)?;
        let mut masks: Vec<String> = by_effect.iter().map(|m| m.name.clone()).collect();
        masks.extend(expressions.iter().map(|(name, _)| name.clone()));
        let mut select = |origin: &str, text: &str| {
            let header = layer.as_ref().map(|layer| &layer.header);
            let text = (origin, text);
            let filter =
                AlleleFilter::of_text(text, &args.filter, Some(tested), engine, meta, header)?;
            let is_wanted = |window: WindowId, longest_ref| {
                touches(region, window, longest_ref)
                    && regions
                        .as_ref()
                        .is_none_or(|r| r.touches(window, longest_ref))
            };
            SelectedAlleles::of(&filter, layer.as_mut(), is_wanted, engine, meta)
        };
        let selected = args.filter.expression.as_deref();
        let selected = selected.map(|text| select(ORIGIN, text)).transpose()?;
        let by_filter = expressions.iter();
        let by_filter = by_filter.map(|(name, text)| select(&format!("mask {name}"), text));
        let by_filter = by_filter.collect::<Result<Vec<_>, _>>()?;
        let mut files = files
            .map(|files| files.find(&args.genes, selected.as_ref(), meta))
            .transpose()?;
        masks.extend(files.iter().flat_map(|files| files.masks.iter().cloned()));
        check_names(&masks)?;
        let from_files = files.as_mut().map(|files| std::mem::take(&mut files.picks));
        let mut picks = match (from_files, &regions, &mut layer) {
            (Some(mut picks), _, _) => {
                picks.retain(|(id, _)| region.contig.is_none_or(|c| c == id.contig));
                picks
            }
            (None, Some(regions), _) => regions.pick(&by_filter, selected.as_ref()),
            (None, None, Some(layer)) if !by_effect.is_empty() || !by_filter.is_empty() => {
                let rare_in = args.rare_in.iter();
                let rare_in = rare_in.map(|text| RareIn::parse(text, &layer.header));
                let alleles = GeneAlleles {
                    by_effect: &by_effect,
                    by_filter: &by_filter,
                    selected: selected.as_ref(),
                    rare_in: rare_in.collect::<Result<_, _>>()?,
                    genes: selected_genes(layer, &args.genes)?,
                };
                let mut windows: Vec<WindowId> = layer.windows().map(|(id, _)| id).collect();
                windows.retain(|id| region.contig.is_none_or(|c| c == id.contig));
                alleles.pick(layer, &windows)?
            }
            (None, None, _) => Vec::new(),
        };
        let (existing_gene_index, mut next_set_id) =
            build_gene_index(files.as_ref(), regions.as_ref(), layer.as_ref());
        let mut extra = attach_bed_masks(
            &bed_specs,
            region,
            &args.genes,
            selected.as_ref(),
            &existing_gene_index,
            &mut next_set_id,
            &mut masks,
            &mut picks,
            engine,
            meta,
        )?;
        check_names(&masks)?;
        if !args.staar_weights.is_empty() {
            if let Some(layer) = &mut layer {
                load_staar_weights(&args.staar_weights, layer, &picks, &mut extra)?;
            } else {
                return Err(CoreError::NotFound(
                    "--staar-weights requires an annotation layer".to_owned(),
                ));
            }
        }
        Ok(Self {
            masks,
            picks,
            extra,
            selected,
            layer: layer.map(|layer| (args.annotation.clone(), layer)),
            regions,
            files,
        })
    }

    /// The genes or regions.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if there are neither, which [`Self::find`] refuses.
    pub fn sets(&self) -> Result<Sets<'_>, CoreError> {
        let names = self.files.as_ref().map(|files| &files.names);
        let names = names.or(self.regions.as_ref().map(|regions| &regions.names));
        match (names, &self.layer) {
            (Some(names), _) => Ok(Sets::Named(names, &self.extra.extra_set_names)),
            (None, Some((_, layer))) => Ok(Sets::Genes(&layer.header, &self.extra.extra_set_names)),
            (None, None) if !self.extra.extra_set_names.is_empty() => {
                Ok(Sets::Named(&[], &self.extra.extra_set_names))
            }
            (None, None) => Err(CoreError::NotFound("genes".to_owned())),
        }
    }

    /// Adds to the status which alleles of `region` were selected, and by which annotation.
    pub fn describe(&self, status: &mut serde_json::Value, region: GwasRegion) {
        if let Some(selected) = &self.selected {
            let is_here = |uid: &&AlleleUid| {
                let locus = allele_linear_locus(uid);
                region.contig.is_none() || locus.map(|(contig, _, _)| contig) == region.contig
            };
            selected.describe(status, selected.alleles().filter(is_here));
        }
        if let Some(files) = &self.files {
            set(status, "set_files", files.describe());
        }
        if let Some((name, layer)) = &self.layer {
            set(status, "annotation", json!(name));
            set(status, "annotation_origin", layer.header.origin.clone());
        }
    }
}

/// The masks by effect. Without any mask or `--where`, those by impact.
fn effect_masks(args: &GeneTestArgs, header: &LayerHeader) -> Result<Vec<Mask>, CoreError> {
    let is_default = args.masks.is_empty() && args.masks_where.is_empty();
    let masks = if !is_default {
        args.masks.clone()
    } else if args.filter.expression.is_some() {
        return Ok(vec![Mask::everything(WHERE_MASK)]);
    } else {
        DEFAULT_MASKS.map(str::to_owned).to_vec()
    };
    masks.iter().map(|text| Mask::parse(text, header)).collect()
}

/// Names and expressions of the other masks. If there is none at all, one has everything that
/// `--where` selects.
fn expressions(args: &GeneTestArgs, is_only: bool) -> Result<Vec<(String, String)>, CoreError> {
    if is_only && args.masks_where.is_empty() {
        let name = args
            .filter
            .expression
            .as_ref()
            .map_or("all", |_| WHERE_MASK);
        return Ok(vec![(name.to_owned(), EVERYTHING.to_owned())]);
    }
    let split = |text: &String| {
        let (name, condition) = text.split_once('=').unwrap_or_default();
        let name = name.trim();
        if !is_name(name) || condition.trim().is_empty() || condition.starts_with('=') {
            let message = format!("--mask-where {text:?}: a mask is written as NAME=EXPR");
            return Err(CoreError::Codec(message));
        }
        check_mask_name(name)?;
        Ok((name.to_owned(), condition.to_owned()))
    };
    args.masks_where.iter().map(split).collect()
}

fn check_names(names: &[String]) -> Result<(), CoreError> {
    let different: BTreeSet<&String> = names.iter().collect();
    if names.len() > MAX_MASKS || different.len() < names.len() {
        return Err(CoreError::Codec(format!(
            "at most {MAX_MASKS} masks with different names are possible"
        )));
    }
    Ok(())
}

/// Indices of the genes with these symbols or identifiers; `None` for all.
///
/// Missing gene symbols emit a warning and are skipped as long as at least one requested gene
/// exists in the annotation, matching `gene in (...)` in `--where` (`#73`).
fn selected_genes(
    layer: &AnnotationLayer,
    wanted: &[String],
) -> Result<Option<BTreeSet<u32>>, CoreError> {
    if wanted.is_empty() {
        return Ok(None);
    }
    let mut out = BTreeSet::new();
    let mut missing = Vec::new();
    for name in wanted {
        let genes = (0_u32..).zip(&layer.header.genes);
        let same = genes.filter(|(_, g)| g.symbol == *name || g.id == *name);
        let mut same = same.map(|(i, _)| i).peekable();
        if same.peek().is_none() {
            if !missing.contains(&name.as_str()) {
                missing.push(name.as_str());
            }
            continue;
        }
        // It may be known already, by the same or its other name.
        out.extend(same);
    }
    if out.is_empty() {
        return Err(CoreError::NotFound(format!(
            "none of the requested --genes ({}) were found in the annotation",
            missing.join(", ")
        )));
    }
    if !missing.is_empty() {
        warn!(
            "ignoring {} gene(s) not found in the annotation: {}",
            missing.len(),
            missing.join(", ")
        );
    }
    Ok(Some(out))
}

type LayerAndMasks = (Option<AnnotationLayer>, Vec<Mask>, Vec<(String, String)>);

fn open_layer_and_masks(
    args: &GeneTestArgs,
    dir: &std::path::Path,
    is_by_annotation: bool,
    has_files: bool,
    has_bed_masks: bool,
) -> Result<LayerAndMasks, CoreError> {
    let layer = if (is_by_annotation && !has_bed_masks)
        || !args.masks.is_empty()
        || !args.staar_weights.is_empty()
        || args.annotation != DEFAULT_ANNOTATION
    {
        Some(AnnotationLayer::require(dir, &args.annotation)?)
    } else {
        AnnotationLayer::open(dir, DEFAULT_ANNOTATION)?
    };
    let by_effect = match &layer {
        Some(layer)
            if is_by_annotation
                && (!has_bed_masks || !args.masks.is_empty() || !args.masks_where.is_empty()) =>
        {
            effect_masks(args, &layer.header)?
        }
        _ => Vec::new(),
    };
    let exprs = if has_files || (has_bed_masks && args.masks_where.is_empty()) {
        Vec::new()
    } else {
        expressions(args, by_effect.is_empty())?
    };
    Ok((layer, by_effect, exprs))
}

fn build_gene_index(
    files: Option<&FileSets>,
    regions: Option<&NamedRegions>,
    layer: Option<&AnnotationLayer>,
) -> (BTreeMap<String, u32>, u32) {
    let mut existing: BTreeMap<String, u32> = BTreeMap::new();
    let mut next_set_id = 0_u32;
    if let Some(files) = files {
        for (idx, name) in files.names.iter().enumerate() {
            let id = u32::try_from(idx).unwrap_or(u32::MAX);
            existing.insert(name.clone(), id);
            next_set_id = next_set_id.max(id.saturating_add(1));
        }
    } else if let Some(regions) = regions {
        for (idx, name) in regions.names.iter().enumerate() {
            let id = u32::try_from(idx).unwrap_or(u32::MAX);
            existing.insert(name.clone(), id);
            next_set_id = next_set_id.max(id.saturating_add(1));
        }
    } else if let Some(layer) = layer {
        for (idx, gene) in layer.header.genes.iter().enumerate() {
            let id = u32::try_from(idx).unwrap_or(u32::MAX);
            if !gene.symbol.is_empty() {
                existing.insert(gene.symbol.clone(), id);
            }
            if !gene.id.is_empty() {
                existing.insert(gene.id.clone(), id);
            }
            next_set_id = next_set_id.max(id.saturating_add(1));
        }
    }
    (existing, next_set_id)
}
