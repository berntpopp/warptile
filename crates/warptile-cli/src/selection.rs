//! Selects alleles of a store with an expression of the [filter language](crate::filter).
//!
//! [`Selection::new`] resolves the names in the expression, and [`Selection::select`] evaluates it
//! for one window: with the sites, their annotation and the stored counts first, and with genotypes
//! only for alleles that these leave undecided. If it asks for the reads of calls, most of which
//! are only in the capsules, [`Selection::prepare`] reads them for all windows beforehand.

mod alleles;
mod calls;
mod chosen_counts;
mod groups;
mod open_calls;
mod other_reads;
mod people;
mod reads;
mod sv_metrics;
mod window;

use std::collections::BTreeSet;
use std::path::Path;
use std::sync::OnceLock;

use serde_json::json;
use tracing::warn;
use warptile_analytics::{GroupPlan, GroupTest};
use warptile_catalog::WarptileEngine;
use warptile_core::{CoreError, StorageProfile, WINDOW_SIZE_BP, WindowId};
use warptile_io::ContigRegistry;

pub use self::alleles::{SelectedAlleles, touches};
pub use self::calls::{CallFilterScope, describe_rejected, reject_genotypes};
pub use self::chosen_counts::ChosenCounts;
pub use self::groups::{Groups, Members};
pub use self::open_calls::{OpenCalls, Question};
pub use self::other_reads::OtherReads;
pub use self::people::{Chosen, LeftOut, Tested, choose};
pub use self::reads::Scope;
use self::reads::SettledCounts;
pub(crate) use self::sv_metrics::{
    SV_FORMAT_FILE, SvMetricStore, erase_sv_metrics, persist_sv_metrics, replace_subject_sv_metrics,
};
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
use crate::store_sites::RegionSites;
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
    /// By sample test, see [`Groups::excluded`].
    excluded: Vec<Option<u64>>,
    /// Counts of heterozygous and homozygous samples, if the expression has them. The stored counts
    /// do not tell a sample with one copy on X from a heterozygous one.
    zygosity: Option<Counted>,
    regions: Option<Vec<Region>>,
    /// Samples without coverage in the groups whose depth matters.
    without_coverage: Option<usize>,
    /// Tell which genotypes had reads.
    lists: SiteLists,
    /// Carrier SV `FORMAT` metrics, loaded only when the expression references them.
    sv_metrics: Option<SvMetricStore>,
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
pub const DEFAULT_ANNOTATION: &str = "default";

/// The names that conditions on samples can use.
pub fn attribute_names(meta: &StoreMeta) -> Vec<String> {
    let mut attributes = meta.samples.attribute_names();
    attributes.insert(SEX);
    attributes.into_iter().map(str::to_owned).collect()
}

/// How errors call the expression of `--where`.
pub const ORIGIN: &str = "filter";

/// What an expression can refer to.
struct Names<'a> {
    schema: Schema<'a>,
    sources: Sources<'a>,
    groups: &'a Groups<'a>,
}

/// Passes the names that expressions can use with the options of `args` to `compile`.
fn with_names<T>(
    args: &FilterArgs,
    tested: Option<&Tested>,
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    annotation: Option<&LayerHeader>,
    compile: impl FnOnce(Names<'_>) -> Result<T, CoreError>,
) -> Result<T, CoreError> {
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
    let attributes = attribute_names(meta);
    let live = engine.live_subjects(None)?;
    let groups = Groups::new(engine, meta, &live, &attributes, &args.group, tested)?;
    let contigs: Vec<String> = meta.contigs.iter().map(|(_, n)| n.to_owned()).collect();
    let technologies: Vec<String> = groups.technologies().map(technology_name).collect();
    let regions_dir = meta.regions_dir();
    let region_sets = set_names(&regions_dir)?;
    let annotation = annotation.map(|header| AnnotationSchema {
        genes: &header.genes,
        effects: &header.effects,
        numbers: &header.fields,
        texts: &header.text_fields,
    });
    let schema = Schema {
        annotation,
        contigs: &contigs,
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
        samples: &groups,
        text: &text,
        group: &describe,
    };
    compile(Names {
        schema,
        sources,
        groups: &groups,
    })
}

/// Refuses conditions on `gq` where it is not stored.
fn check_gq(engine: &WarptileEngine, is_used: bool) -> Result<(), CoreError> {
    if is_used && engine.current_snapshot().storage_profile.is_gt_only() {
        return Err(CoreError::Codec(
            "a store with the profile locus-gt does not keep the genotype quality of every call, so \
             that a filter cannot use gq"
                .to_owned(),
        ));
    }
    Ok(())
}

/// Calls `work` with the groups that the option `--group` and the store have.
///
/// # Errors
/// Returns [`CoreError::Codec`] for malformed groups, and the errors of `work`.
pub fn with_groups<T>(
    given: &[String],
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    work: impl FnOnce(&Groups<'_>) -> Result<T, CoreError>,
) -> Result<T, CoreError> {
    meta.ensure_samples_loaded()?;
    let live = engine.live_subjects(None)?;
    work(&Groups::new(
        engine,
        meta,
        &live,
        &attribute_names(meta),
        given,
        None,
    )?)
}

/// Whom the texts of `--samples` choose, see [`Groups::who`]; `None` without the option.
///
/// # Errors
/// Same as [`with_groups`] and [`Groups::chosen`].
pub fn chosen_samples(
    texts: &[String],
    given: &[String],
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<Option<Members>, CoreError> {
    if texts.is_empty() {
        return Ok(None);
    }
    with_groups(given, engine, meta, |groups| groups.chosen(texts)).map(Some)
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
    /// for it. `tested` are the people of an association test.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for an unknown annotation, and the errors of [`Self::new`].
    pub fn open(
        args: &FilterArgs,
        name: Option<&str>,
        tested: Option<&Tested>,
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
        let selection = Self::new(args, tested, engine, meta, header)?;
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
        tested: Option<&Tested>,
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
        annotation: Option<&LayerHeader>,
    ) -> Result<Option<Self>, CoreError> {
        let expression = args.expression.as_deref();
        let new = |text| Self::of_text((ORIGIN, text), args, tested, engine, meta, annotation);
        expression.map(new).transpose()
    }

    /// Reads and checks an expression with the names of `args`. `origin` is how errors call it.
    ///
    /// # Errors
    /// Same as [`Self::new`].
    pub fn of_text(
        (origin, text): (&str, &str),
        args: &FilterArgs,
        tested: Option<&Tested>,
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
        annotation: Option<&LayerHeader>,
    ) -> Result<Self, CoreError> {
        let text_fields = annotation.map(|header| header.text_fields.clone());
        let lists = meta.site_lists();
        let meta_for_sv = meta.clone();
        with_names(args, tested, engine, meta, annotation, |names| {
            let filter = Filter::compile(origin, text, &names.schema, &names.sources)?;
            check_gq(engine, filter.uses_gq())?;
            for warning in filter.warnings() {
                warn!("{warning}");
            }
            let groups = names.groups;
            let plan = groups.plan(engine, filter.sample_tests())?;
            let excluded = groups.excluded(filter.sample_tests())?;
            let without_coverage = groups.without_coverage(filter.sample_tests())?;
            let zygosity = filter.uses_hets_or_homs().then(|| groups.zygosity(engine));
            let sv_metrics = filter
                .uses_sv_metrics()
                .then(|| {
                    SvMetricStore::load(&meta_for_sv, engine.cryptor().map(std::sync::Arc::as_ref))
                })
                .transpose()?;
            Ok(Self {
                text_fields: text_fields.unwrap_or_default(),
                regions: filter.regions(),
                filter,
                zygosity: zygosity.transpose()?,
                plan,
                excluded,
                without_coverage,
                lists,
                sv_metrics,
                settled: OnceLock::new(),
            })
        })
    }

    /// Whether a window can have selected alleles if none of its alleles spans more than `longest`
    /// bases. The expression is false for all alleles of the others.
    pub fn admits(&self, window: WindowId, longest: u64, contigs: &ContigRegistry) -> bool {
        let Some(regions) = &self.regions else {
            return true;
        };
        let chrom = contigs.name_or_fallback(window.contig);
        let first = u64::from(window.window_idx) * u64::from(WINDOW_SIZE_BP) + 1;
        let last = first + u64::from(WINDOW_SIZE_BP) - 1;
        regions
            .iter()
            .any(|region| region.admits(&chrom, first, last, longest))
    }

    /// Adds what the user should know about the result to a status.
    pub fn describe(&self, status: &mut serde_json::Value, selected: u64, unknown: u64) {
        describe(status, selected, unknown, self.without_coverage);
    }

    /// Whether the expression restricts the place of alleles.
    pub const fn has_regions(&self) -> bool {
        self.regions.is_some()
    }

    /// Windows of `sites` that can have selected alleles.
    ///
    /// # Errors
    /// Same as [`RegionSites::longest_spans`].
    pub fn windows(
        &self,
        sites: &mut RegionSites<'_>,
        contigs: &ContigRegistry,
    ) -> Result<BTreeSet<WindowId>, CoreError> {
        if !self.has_regions() {
            return Ok(sites.all_windows().into_iter().collect());
        }
        let all = sites.longest_spans()?.into_iter();
        let admitted = all.filter(|(window, longest)| self.admits(*window, *longest, contigs));
        Ok(admitted.map(|(window, _)| window).collect())
    }
}
