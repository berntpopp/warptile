//! Selects alleles of a store with an expression of the [filter language](crate::filter).
//!
//! [`Selection::new`] resolves the names in the expression, and [`Selection::select`] evaluates it
//! for one window: with the sites, their annotation and the stored counts first, and with genotypes
//! only for alleles that these leave undecided. If it asks for the reads of calls, most of which
//! are only in the capsules, [`Selection::prepare`] reads them for all windows beforehand.

mod alleles;
mod groups;
mod other_reads;
mod reads;
mod window;

use std::collections::BTreeSet;
use std::path::Path;
use std::sync::OnceLock;

use serde_json::json;
use tracing::warn;
use warptile_catalog::{GroupPlan, GroupTest, WarptileEngine};
use warptile_core::{CoreError, GlobalSubjectId, StorageProfile, WINDOW_SIZE_BP, WindowId};
use warptile_io::ContigRegistry;

pub use self::alleles::SelectedAlleles;
use self::groups::Groups;
pub use self::reads::Scope;
use self::reads::SettledCounts;
pub use self::window::WindowInput;
use crate::annotation_layer::{AnnotationLayer, LayerHeader};
use crate::annotation_source::warn_if_outdated;
use crate::annotation_text::TextField;
use crate::args::technology_name;
use crate::args_filter::FilterArgs;
use crate::filter::{
    AnnotationSchema, Filter, Region, Schema, Source, Sources, StoredReads, parse_definition,
    parse_definitions,
};
use crate::region_set::{RegionSet, set_names};
use crate::site_lists::SiteLists;
use crate::store_meta::StoreMeta;
use crate::subject_table::SEX;

/// Groups of samples and what to count in them.
type Counted = (GroupPlan, Vec<GroupTest>);

/// An expression that is ready to be evaluated on a store.
pub struct Selection {
    filter: Filter,
    /// Those of the annotation.
    text_fields: Vec<TextField>,
    /// Groups and conditions of the expression, in its order.
    plan: Option<Counted>,
    /// Counts of heterozygous and homozygous samples, if the expression has them. The stored counts
    /// do not tell a sample with one copy on X from a heterozygous one.
    zygosity: Option<Counted>,
    regions: Option<Vec<Region>>,
    /// Samples without coverage in the groups whose depth matters.
    without_coverage: Option<usize>,
    /// Tell which genotypes had reads.
    lists: SiteLists,
    /// Counts that took reads.
    settled: OnceLock<SettledCounts>,
}

fn read_file(path: &Path) -> Result<String, String> {
    std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))
}

/// What a store with this profile knows of the reads of its calls.
pub fn stored_reads(profile: StorageProfile) -> StoredReads {
    match profile {
        StorageProfile::ClinicalDual => StoredReads::Exact,
        StorageProfile::BiobankDual => StoredReads::Rounded,
        StorageProfile::LocusBcf => StoredReads::Witnesses("locus-bcf"),
        StorageProfile::LocusGt => StoredReads::Nothing("locus-gt"),
    }
}

/// Annotation that a filter uses if none is named.
const DEFAULT_ANNOTATION: &str = "default";

/// The samples that each of `names` stands for: `everyone`, `cases`, `controls`, a group of `--group`,
/// or one sample by name or `id:NUMBER`.
///
/// # Errors
/// Returns [`CoreError::Codec`] for unknown names and malformed groups.
pub fn named_samples(
    names: &[String],
    args: &FilterArgs,
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<Vec<BTreeSet<GlobalSubjectId>>, CoreError> {
    meta.ensure_samples_loaded()?;
    let mut attributes = meta.attribute_names();
    attributes.insert(SEX);
    let attributes: Vec<String> = attributes.into_iter().map(str::to_owned).collect();
    let groups = Groups::new(engine, meta, &attributes, &args.group)?;
    let members = names.iter().map(|name| groups.named(name));
    members.collect::<Result<_, _>>().map_err(CoreError::Codec)
}

/// Adds what the user should know about the result of a filter to a status.
fn describe(
    status: &mut serde_json::Value,
    selected: u64,
    unknown: u64,
    without_coverage: Option<usize>,
) {
    let Some(map) = status.as_object_mut() else {
        return;
    };
    map.insert("selected".to_owned(), json!(selected));
    map.insert("unknown".to_owned(), json!(unknown));
    if let Some(samples) = without_coverage {
        map.insert("samples_without_coverage".to_owned(), json!(samples));
    }
}

impl Selection {
    /// Reads and checks the expression of `args`, if there is one, with the annotation `name`, or
    /// else `default` if the store has it. Returns the annotation if the expression or `name` asks
    /// for it.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for an unknown annotation, and the errors of [`Self::new`].
    pub fn open(
        args: &FilterArgs,
        name: Option<&str>,
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
    ) -> Result<Option<(Self, Option<AnnotationLayer>)>, CoreError> {
        if args.expression.is_none() {
            return Ok(None);
        }
        let dir = meta.annotations_dir();
        let mut layer = match name {
            Some(name) => Some(AnnotationLayer::require(&dir, name)?),
            None => AnnotationLayer::open(&dir, DEFAULT_ANNOTATION)?,
        };
        let header = layer.as_ref().map(|layer| &layer.header);
        let selection = Self::new(args, engine, meta, header)?;
        Ok(selection.map(|selection| {
            if name.is_none() && !selection.filter.uses_annotation() {
                layer = None;
            }
            if let (None, Some(layer)) = (name, &layer) {
                warn_if_outdated(&dir, DEFAULT_ANNOTATION, &layer.header);
            }
            (selection, layer)
        }))
    }

    /// Reads and checks the expression of `args`, if there is one.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] with the place of a mistake, and errors of reading what the
    /// expression refers to.
    pub fn new(
        args: &FilterArgs,
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
        annotation: Option<&LayerHeader>,
    ) -> Result<Option<Self>, CoreError> {
        let Some(expression) = &args.expression else {
            return Ok(None);
        };
        meta.ensure_samples_loaded()?;
        let meta = &*meta;
        let mut definitions = Vec::new();
        for path in &args.definitions {
            let text = read_file(path).map_err(CoreError::Storage)?;
            definitions.extend(parse_definitions(&text)?);
        }
        for text in &args.define {
            definitions.push(parse_definition(text)?);
        }
        let mut attributes = meta.attribute_names();
        attributes.insert(SEX);
        let attributes: Vec<String> = attributes.into_iter().map(str::to_owned).collect();
        let groups = Groups::new(engine, meta, &attributes, &args.group)?;
        let contigs: Vec<String> = meta.contigs.iter().map(|(_, n)| n.to_owned()).collect();
        let samples = groups.sample_names();
        let technologies: Vec<String> = groups.technologies().map(technology_name).collect();
        let regions_dir = meta.regions_dir();
        let region_sets = set_names(&regions_dir)?;
        let text_fields = annotation.map(|header| header.text_fields.clone());
        let annotation = annotation.map(|header| AnnotationSchema {
            genes: &header.genes,
            effects: &header.effects,
            numbers: &header.fields,
            texts: &header.text_fields,
        });
        let schema = Schema {
            annotation,
            contigs: &contigs,
            samples: &samples,
            attributes: &attributes,
            groups: groups.names(),
            technologies: &technologies,
            region_sets: &region_sets,
            definitions: &definitions,
            reads: stored_reads(engine.storage_profile()),
        };
        let text = |source: Source<'_>| match source {
            Source::File(path) => read_file(Path::new(path)),
            Source::RegionSet(name) => RegionSet::require(&regions_dir, name)
                .map(|set| set.to_bed(&meta.contigs))
                .map_err(|e| e.to_string()),
        };
        let describe = |group: &_, technology: Option<&str>| groups.describe(group, technology);
        let sources = Sources {
            text: &text,
            group: &describe,
        };
        let filter = Filter::compile(expression, &schema, &sources)?;
        if filter.uses_gq() && engine.current_snapshot().storage_profile.is_gt_only() {
            return Err(CoreError::Codec(
                "a store with the profile locus-gt does not keep the genotype quality of every call, \
                 so that a filter cannot use gq"
                    .to_owned(),
            ));
        }
        for warning in filter.warnings() {
            warn!("{warning}");
        }
        let plan = groups.plan(engine, filter.sample_tests())?;
        let without_coverage = groups.without_coverage(filter.sample_tests())?;
        let zygosity = filter.uses_hets_or_homs().then(|| groups.zygosity(engine));
        Ok(Some(Self {
            text_fields: text_fields.unwrap_or_default(),
            regions: filter.regions(),
            filter,
            zygosity: zygosity.transpose()?,
            plan,
            without_coverage,
            lists: meta.site_lists(),
            settled: OnceLock::new(),
        }))
    }

    /// Whether a window can have selected alleles if its longest `REF` has at most `longest_ref`
    /// bases. The expression is false for all alleles of the others.
    pub fn admits(&self, window: WindowId, longest_ref: u64, contigs: &ContigRegistry) -> bool {
        let Some(regions) = &self.regions else {
            return true;
        };
        let chrom = contigs.name_or_fallback(window.contig);
        let first = u64::from(window.window_idx) * u64::from(WINDOW_SIZE_BP) + 1;
        let last = first + u64::from(WINDOW_SIZE_BP) - 1;
        regions
            .iter()
            .any(|region| region.admits(&chrom, first, last, longest_ref))
    }

    /// Adds what the user should know about the result to a status.
    pub fn describe(&self, status: &mut serde_json::Value, selected: u64, unknown: u64) {
        describe(status, selected, unknown, self.without_coverage);
    }

    /// Windows with sites that can have selected alleles.
    pub fn windows(
        &self,
        longest_refs: Vec<(WindowId, u64)>,
        contigs: &ContigRegistry,
    ) -> BTreeSet<WindowId> {
        let all = longest_refs.into_iter();
        let admitted = all.filter(|(window, longest)| self.admits(*window, *longest, contigs));
        admitted.map(|(window, _)| window).collect()
    }
}
