//! What the sections of `warptile fields` hold. A further kind of section is a function in
//! [`SECTIONS`], a further kind of annotation field a part of [`annotation_fields`].

use std::collections::{BTreeMap, BTreeSet};

use warptile_catalog::{CallsetStatus, WarptileEngine};
use warptile_core::{CoreError, GlobalSubjectId, PartitionKind, StorageProfile};

use crate::annotation_layer::{AnnotationLayer, layer_names};
use crate::annotation_rules::NumberRule;
use crate::annotation_source::{added_since, outdated, refresh_command};
use crate::args::technology_name;
use crate::coverage_layer::Coverage;
use crate::field_catalog::{Field, FieldValue, Presence, Section, counted_values, known_values};
use crate::field_stats::{AnnotationStats, Tally, count_contigs, count_types};
use crate::filter::StoredReads;
use crate::region_set::{RegionSet, set_names};
use crate::sample_table::SampleTable;
use crate::saved_groups::SavedGroup;
use crate::selection::{Groups, Members, attribute_names, stored_reads};
use crate::store_meta::StoreMeta;
use crate::subject_table::SEX;
use crate::tags::count_tags;
use crate::text_table::grouped;
use crate::traits::case_status;

/// Attribute that holds who is a case.
const STATUS: &str = "status";
/// Values shown of a field that can have many.
const SHOWN_VALUES: usize = 8;
/// Impacts and loss-of-function confidences, ascending.
const IMPACTS: [&str; 4] = ["MODIFIER", "LOW", "MODERATE", "HIGH"];
const LOF: [&str; 2] = ["LC", "HC"];

/// Which counts that take a full read are wanted.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Counting<'a> {
    None,
    /// Only those of the fields with this name.
    Field(&'a str),
    All,
}

impl Counting<'_> {
    fn includes(self, field: &str) -> bool {
        match self {
            Self::None => false,
            Self::Field(name) => name.eq_ignore_ascii_case(field),
            Self::All => true,
        }
    }
}

/// What the sections are made from.
pub struct Contents<'a> {
    pub engine: &'a WarptileEngine,
    pub meta: &'a mut StoreMeta,
    pub counting: Counting<'a>,
}

type SectionMaker = fn(&mut Contents<'_>) -> Result<Vec<Section>, CoreError>;

/// All kinds of sections in the order of the output.
const SECTIONS: [SectionMaker; 7] = [
    alleles,
    annotations,
    regions,
    genotypes,
    |contents| groups(contents),
    |contents| Ok(attributes(contents)),
    |contents| Ok(technologies(contents)),
];

/// Makes all sections.
///
/// # Errors
/// Returns read, checksum and decoding errors.
pub fn sections(contents: &mut Contents<'_>) -> Result<Vec<Section>, CoreError> {
    let mut out = Vec::new();
    for make in SECTIONS {
        out.extend(make(contents)?);
    }
    Ok(out)
}

fn length(n: usize) -> u64 {
    u64::try_from(n).unwrap_or(u64::MAX)
}

fn alleles(contents: &mut Contents<'_>) -> Result<Vec<Section>, CoreError> {
    let count_all = contents.counting.includes("type");
    let mut sites = contents.meta.region_sites()?;
    let total = length(sites.count());
    let contigs = count_contigs(&sites);
    let types = count_all.then(|| count_types(&mut sites)).transpose()?;
    let names = contigs.iter();
    let names = names.map(|(id, n)| (contents.meta.contigs.name_or_fallback(*id), *n));
    let mut chrom = Field::new("chrom", "text", "contig");
    // In the order of the genome.
    chrom.values = names
        .map(|(value, count)| FieldValue {
            value,
            count: Some(count),
        })
        .collect();
    chrom.shown = SHOWN_VALUES;
    let mut kind = Field::new("type", "word", "from REF and ALT");
    kind.values = match types {
        Some(types) => counted_values(types),
        None => known_values(["snv", "mnv", "ins", "del", "complex", "symbolic"]),
    };
    let number = |name: &str, meaning: &str| Field::new(name, "number", meaning);
    let fields = vec![
        chrom,
        number("pos", "1-based position of the first base of REF"),
        Field::new("ref", "text", "REF"),
        Field::new("alt", "text", "ALT"),
        kind,
        number("ac", "copies of the allele"),
        number("an", "copies of the locus with a genotype"),
        number("af", "ac / an, missing if an is 0"),
        number("carriers", "samples with the allele"),
        number("hets", "samples with one of two copies"),
        number("homs", "samples with only this allele"),
        number("hwe", "p-value of the Hardy-Weinberg test"),
    ];
    Ok(vec![Section {
        id: "alleles",
        title: format!("Every allele ({} in the store)", grouped(total)),
        unit: "alleles",
        fields,
        ..Section::default()
    }])
}

fn annotations(contents: &mut Contents<'_>) -> Result<Vec<Section>, CoreError> {
    let total = length(contents.meta.region_sites()?.count());
    let dir = contents.meta.annotations_dir();
    let mut out = Vec::new();
    for name in layer_names(&dir)? {
        let named = |e| match e {
            CoreError::Storage(_) => e,
            other => CoreError::Codec(format!("annotation {name}: {other}")),
        };
        let mut layer = AnnotationLayer::require_any(&dir, &name).map_err(named)?;
        let mut fields = annotation_fields(&layer, None, total);
        let wanted = |f: &Field| contents.counting.includes(&f.name);
        if fields.iter().any(wanted) {
            let stats = AnnotationStats::read(&mut layer).map_err(named)?;
            fields = annotation_fields(&layer, Some(&stats), total);
        }
        let files = layer.header.origin.get("files").and_then(|f| f.as_array());
        let files = files.into_iter().flatten();
        let files: Vec<&str> = files.filter_map(|f| f.get("file")?.as_str()).collect();
        let source = match files.as_slice() {
            [] => String::new(),
            [only] => format!(", from {only}"),
            [first, others @ ..] => format!(", from {first} and {} more", others.len()),
        };
        let header = &layer.header;
        let note = outdated(&dir, &name, header).or_else(|| {
            let added = added_since(header, total).filter(|added| *added > 0)?;
            let command = refresh_command(&dir, &name, header);
            Some(format!(
                "{} alleles were added to the store since. `{command}` annotates them.",
                grouped(added)
            ))
        });
        out.push(Section {
            id: "annotation",
            title: format!("Annotation {name}{source} (needs --annotation {name})"),
            name: Some(name),
            unit: "alleles",
            fields,
            note,
        });
    }
    Ok(out)
}

/// Fields of an annotation, with counts if there are `stats`.
fn annotation_fields(
    layer: &AnnotationLayer,
    stats: Option<&AnnotationStats>,
    total: u64,
) -> Vec<Field> {
    let header = &layer.header;
    let mut out = Vec::new();
    // Values that the alleles have, or else all that the annotation names.
    let mut add = |mut field: Field, known: BTreeSet<&str>, tally: Option<&Tally>| {
        if !known.iter().any(|v| !v.is_empty()) {
            return;
        }
        field.values = match tally {
            Some(tally) => counted_values(tally.counts()),
            None => known_values(known.into_iter().filter(|v| !v.is_empty())),
        };
        field.present = tally.map(|t| Presence {
            count: t.present(),
            of: total,
        });
        out.push(field);
    };
    let shown_genes = if stats.is_some() { SHOWN_VALUES } else { 0 };
    let mut gene = Field::new("gene", "text", "symbol");
    gene.shown = shown_genes;
    let symbols = header.genes.iter().map(|g| g.symbol.as_str());
    add(gene, symbols.collect(), stats.map(|s| &s.genes));
    let mut id = Field::new("gene_id", "text", "stable identifier");
    id.shown = shown_genes;
    let ids = header.genes.iter().map(|g| g.id.as_str());
    add(id, ids.collect(), stats.map(|s| &s.gene_ids));
    let impacts = header.effects.iter().map(|e| e.impact.name());
    let impact = Field::new("impact", "ordered", "ascending");
    add(impact, impacts.collect(), stats.map(|s| &s.impacts));
    let lof = header.effects.iter().map(|e| e.lof.name());
    let confidence = Field::new("lof", "ordered", "loss of function by LOFTEE, ascending");
    add(confidence, lof.collect(), stats.map(|s| &s.lof));
    let terms = header.effects.iter().flat_map(|e| e.terms.split('&'));
    let effect = Field::new("effect", "set", "Sequence Ontology terms");
    add(effect, terms.collect(), stats.map(|s| &s.effects));
    for (field, order) in [("impact", &IMPACTS[..]), ("lof", &LOF[..])] {
        if let Some(field) = out.iter_mut().find(|f| f.name == field) {
            let rank = |v: &FieldValue| order.iter().position(|o| *o == v.value);
            field.values.sort_by_key(rank);
        }
    }
    for (i, name) in header.fields.iter().enumerate() {
        let about = match header.rule(i) {
            NumberRule::Largest => "",
            NumberRule::Smallest => "lowest of the transcripts of a gene",
            NumberRule::NearestToZero => "of the transcripts of a gene, the nearest to zero",
        };
        let mut field = Field::new(name.as_str(), "number", about);
        if let Some(stats) = stats.and_then(|s| s.numbers.get(i)) {
            field.present = Some(Presence {
                count: stats.present,
                of: total,
            });
            // The shortest text of an `f32` is not that of the same `f64`.
            let widen = |v: f32| v.to_string().parse().unwrap_or(f64::from(v));
            field.range = stats.range.map(|(min, max)| (widen(min), widen(max)));
        }
        out.push(field);
    }
    for (i, text) in header.text_fields.iter().enumerate() {
        let mut field = Field::new(text.name.as_str(), "text set", "");
        field.shown = SHOWN_VALUES;
        if let Some(stats) = stats.and_then(|s| s.texts.get(i)) {
            field.present = Some(Presence {
                count: stats.present,
                of: total,
            });
            let counts = stats.counts.iter();
            field.values = counted_values(counts.map(|(value, n)| (value.to_string(), *n)));
        } else if let Some(known) = text.known_values() {
            field.values = known_values(known.iter().map(ToString::to_string));
        } else {
            "too many values to know them without a full read".clone_into(&mut field.meaning);
        }
        out.push(field);
    }
    out
}

fn regions(contents: &mut Contents<'_>) -> Result<Vec<Section>, CoreError> {
    let dir = contents.meta.regions_dir();
    let mut fields = Vec::new();
    for name in set_names(&dir)? {
        let Some(set) = RegionSet::open(&dir, &name)? else {
            continue;
        };
        let meaning = format!(
            "{} regions, {} bases, from {}",
            grouped(length(set.intervals())),
            grouped(set.bases()),
            set.origin.file
        );
        fields.push(Field::new(name, "regions", meaning));
    }
    Ok(some_section(Section {
        id: "regions",
        title: "Region sets, for in_bed(NAME) or in_bed(NAME, PADDING)".to_owned(),
        unit: "alleles",
        fields,
        ..Section::default()
    }))
}

fn some_section(section: Section) -> Vec<Section> {
    if section.fields.is_empty() {
        Vec::new()
    } else {
        vec![section]
    }
}

fn genotypes(contents: &mut Contents<'_>) -> Result<Vec<Section>, CoreError> {
    let flag = |name: &str, meaning: &str| Field::new(name, "flag", meaning);
    let mut fields = vec![
        flag("carrier", "at least one copy of the allele"),
        flag("het", "one copy and another allele"),
        flag("hom", "only this allele, also with one copy on X, Y or MT"),
        flag("noncarrier", "has a genotype, without the allele"),
        flag("called", "has a genotype"),
        flag("nocall", "has no genotype"),
        flag("pass", "FILTER of the call, for carriers"),
    ];
    fields.push(if contents.engine.storage_profile().is_gt_only() {
        let mut gq = Field::new(
            "gq",
            "number",
            "not kept by a store with the locus-gt profile",
        );
        gq.present = Some(Presence { count: 0, of: 1 });
        gq
    } else {
        let mut gq = Field::new(
            "gq",
            "number",
            "genotype quality of carriers, >= or < one of",
        );
        gq.values = known_values(["5", "10", "15", "20", "25", "30", "40", "50", "60"]);
        gq
    });
    fields.extend(reads(contents.engine.storage_profile()));
    fields.push(depth(contents)?);
    Ok(vec![Section {
        id: "genotypes",
        title: "Genotypes, in count, frac, any, all and none: count(GROUP, GENOTYPE)".to_owned(),
        unit: "samples",
        fields,
        ..Section::default()
    }])
}

/// The fields that are only in the capsules.
fn reads(profile: StorageProfile) -> [Field; 3] {
    let rounded = |exact: &str, rounded: &str| match stored_reads(profile) {
        StoredReads::Rounded => format!("{exact}, {rounded}"),
        _ => exact.to_owned(),
    };
    let fields = [
        ("dp", rounded("DP of the call", "of carriers at most 255")),
        (
            "ad",
            rounded(
                "AD of this allele; without it, 2 reads or 3 % are certain",
                "of carriers exact for DP below 255",
            ),
        ),
        (
            "ab",
            rounded("ad / dp from 0 to 1", "of carriers rounded for DP from 255"),
        ),
    ];
    fields.map(|(name, meaning)| match stored_reads(profile) {
        StoredReads::Witnesses(profile) => {
            let meaning = "of calls without the allele, if it has 2 reads or 3 %";
            Field::new(
                name,
                "number",
                format!("{meaning}; carriers: not in {profile}"),
            )
        }
        StoredReads::Nothing(profile) => {
            let meaning = format!("not kept by a store with the {profile} profile");
            let mut field = Field::new(name, "number", meaning);
            field.present = Some(Presence { count: 0, of: 1 });
            field
        }
        _ => Field::new(name, "number", meaning),
    })
}

/// The levels of coverage and how many samples have them.
fn depth(contents: &Contents<'_>) -> Result<Field, CoreError> {
    let coverage = Coverage::open(&contents.meta.coverage_dir())?;
    let subjects = coverage.subjects();
    let mut levels: BTreeMap<u32, u64> = BTreeMap::new();
    for level in subjects.values().flat_map(|c| c.levels) {
        let count = levels.entry(*level).or_default();
        *count = count.saturating_add(1);
    }
    let mut meaning = "coverage reaches, as depth >= one of".to_owned();
    match subjects.values().filter(|c| c.track.targets).count() {
        _ if levels.is_empty() => {
            "coverage, which `warptile coverage` adds".clone_into(&mut meaning);
        }
        0 => {}
        n => {
            let n = grouped(length(n));
            meaning = format!("{meaning} (target regions only for {n} samples)");
        }
    }
    let mut field = Field::new("depth", "number", meaning);
    let levels = levels.into_iter().map(|(level, count)| FieldValue {
        value: level.to_string(),
        count: Some(count),
    });
    field.values = levels.collect();
    field.present = Some(Presence {
        count: length(subjects.len()),
        of: length(contents.meta.samples.len()),
    });
    Ok(field)
}

fn groups(contents: &Contents<'_>) -> Result<Vec<Section>, CoreError> {
    let samples = &contents.meta.samples;
    let total = length(samples.len());
    let group = |name: &str, meaning: &str, count: u64| {
        let mut field = Field::new(name, "group", meaning);
        field.present = Some(Presence { count, of: total });
        field
    };
    let mut fields = vec![group("everyone", "", total)];
    let mut note = "Also groups: \"NAME\" of a sample, or a comparison on an attribute.".to_owned();
    let status: Vec<Option<&str>> = samples.values().map(|s| s.attribute(STATUS)).collect();
    if status.iter().any(Option::is_some) {
        match case_status(STATUS, status.clone()) {
            Ok(status) => {
                let count = |case| length(status.iter().filter(|s| **s == Some(case)).count());
                fields.push(group("cases", "by the attribute status", count(true)));
                fields.push(group("controls", "by the attribute status", count(false)));
            }
            Err(e) => note = format!("{note} No cases and controls: {e}."),
        }
    }
    for (tag, count) in count_tags(samples) {
        fields.push(group(tag, "a tag", length(count)));
    }
    let saved = contents.meta.saved_groups().read()?;
    let everybody: Members = samples.keys().map(GlobalSubjectId).collect();
    let attributes = attribute_names(contents.meta);
    let named = Groups::with_saved(
        contents.engine,
        contents.meta,
        &everybody,
        &attributes,
        &saved,
    )?;
    for SavedGroup { name, condition } in &saved {
        match named.named(name) {
            Ok(members) => {
                let meaning = format!("saved: {condition}");
                fields.push(group(name, &meaning, length(members.len())));
            }
            Err(problem) => note = format!("{note} Not {name}: {problem}."),
        }
    }
    Ok(vec![Section {
        id: "groups",
        title: "Groups of samples".to_owned(),
        unit: "samples",
        fields,
        note: Some(note),
        name: None,
    }])
}

fn attributes(contents: &Contents<'_>) -> Vec<Section> {
    let samples = &contents.meta.samples;
    let names = contents.meta.samples.attribute_names();
    let mut fields: Vec<Field> = names.into_iter().map(|n| attribute(n, samples)).collect();
    if samples.values().any(|s| s.attribute(SEX).is_some()) {
        let mut sex = attribute(SEX, samples);
        "1 (or M, male) for XY, 2 (or F, female) for XX".clone_into(&mut sex.meaning);
        fields.push(sex);
    }
    some_section(Section {
        id: "attributes",
        title: "Attributes of samples, as in count(NAME == VALUE, het)".to_owned(),
        unit: "samples",
        fields,
        ..Section::default()
    })
}

/// Numbers get a range, and text and numbers with few values the count of each.
fn attribute(name: &str, samples: &SampleTable) -> Field {
    let mut counts: BTreeMap<&str, u64> = BTreeMap::new();
    for value in samples.values().filter_map(|s| s.attribute(name)) {
        let count = counts.entry(value).or_default();
        *count = count.saturating_add(1);
    }
    let numbers: Option<Vec<f64>> = counts.keys().map(|v| v.parse().ok()).collect();
    let kind = if numbers.is_some() { "number" } else { "text" };
    let mut field = Field::new(name, kind, "");
    field.present = Some(Presence {
        count: counts.values().sum(),
        of: length(samples.len()),
    });
    field.shown = SHOWN_VALUES;
    if let Some(numbers) = numbers {
        let min = numbers.iter().copied().fold(f64::INFINITY, f64::min);
        let max = numbers.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        field.range = Some((min, max));
        if counts.len() > SHOWN_VALUES {
            return field;
        }
        field.values = counted_values(counts);
        let value = |v: &FieldValue| v.value.parse().unwrap_or(f64::NAN);
        field.values.sort_by(|a, b| value(a).total_cmp(&value(b)));
        return field;
    }
    field.values = counted_values(counts);
    field
}

fn technologies(contents: &Contents<'_>) -> Vec<Section> {
    let mut subjects: BTreeMap<String, BTreeSet<GlobalSubjectId>> = BTreeMap::new();
    let mut somatic = 0_u64;
    for (_, callset) in contents.engine.callsets() {
        if callset.status != CallsetStatus::Active {
            continue;
        }
        if callset.partition == PartitionKind::SomaticDisjoint {
            somatic = somatic.saturating_add(1);
            continue;
        }
        let of = subjects.entry(technology_name(callset.modality));
        of.or_default().insert(callset.subject);
    }
    let total = length(contents.meta.samples.len());
    let fields = subjects.into_iter().map(|(name, subjects)| {
        let mut field = Field::new(name, "word", "");
        field.present = Some(Presence {
            count: length(subjects.len()),
            of: total,
        });
        field
    });
    let note = format!("There are also {} somatic callsets.", grouped(somatic));
    some_section(Section {
        id: "technologies",
        title: "Technologies, as in count(GROUP, GENOTYPE, TECHNOLOGY)".to_owned(),
        unit: "samples",
        fields: fields.collect(),
        note: (somatic > 0).then_some(note),
        name: None,
    })
}
