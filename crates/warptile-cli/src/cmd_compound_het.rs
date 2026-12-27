//! `warptile compound-het`: persons with two selected alleles in one gene.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::Path;
use std::sync::Arc;
use std::time::Instant;

use rayon::prelude::*;
use serde_json::{Value, json};
use tracing::warn;
use warptile_catalog::{CarrierRequest, WarptileEngine};
use warptile_core::{AlleleUid, ContigId, CoreError, GlobalSubjectId, SexKaryotype, WindowId};

use crate::annotation_layer::AnnotationLayer;
use crate::args_compound::CompoundHetArgs;
use crate::cmd_analytics::{finish, set};
use crate::cmd_read::apply_min_gq;
use crate::cmd_relatedness::{name_of, read};
use crate::compound_phase::PhaseSource;
use crate::compound_table::{
    Class, Cohort, GeneCarriers, PAIR_HEADER, PERSON_HEADER, Place, Report, Site, Wanted,
};
use crate::count_basis::{state_basis, warn_about_basis};
use crate::gene_identity::representatives;
use crate::output::OutputFile;
use crate::pedigree::Pedigree;
use crate::sample_lookup::SampleLookup;
use crate::selection::{Members, SelectedAlleles, Selection, named_samples};
use crate::store_meta::StoreMeta;
use crate::store_meta_v2::materialize_site;
use crate::store_open::open_store_for_read;
use crate::store_sites::SiteBatch;
use crate::subject_table::is_missing;

/// Columns of the sample table with the parents.
const PARENTS: [&str; 2] = ["father", "mother"];
/// Most windows whose genotypes are read together, per worker thread.
const WINDOWS_PER_THREAD: usize = 16;
/// Genotypes that should be read together at most, which takes 24 bytes each.
const CARRIERS_AT_ONCE: usize = 1 << 21;
/// Lines that are made before they are written.
const LINES_AT_ONCE: usize = 1 << 19;

/// Executes `warptile compound-het`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on a missing or wrong expression, a malformed pedigree and unknown
/// samples, [`CoreError::NotFound`] on an unknown annotation, or propagates query and write errors.
pub async fn run_compound_het(args: &CompoundHetArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    if args.filter.expression.is_none() {
        return Err(CoreError::Codec(
            "--where is needed: it says which alleles count, such as 'impact >= MODERATE and \
             af < 0.01'"
                .to_owned(),
        ));
    }
    let (mut engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    apply_min_gq(&mut engine, args.min_gq.as_deref())?;
    warn_about_basis(&engine, args.min_gq.is_some());
    meta.ensure_samples_loaded()?;
    meta.ensure_headers_loaded()?;
    let mut layer = AnnotationLayer::require(&meta.annotations_dir(), &args.annotation)?;
    let selection = Selection::new(&args.filter, None, &engine, &mut meta, Some(&layer.header))?;
    let Some(selection) = selection else {
        return Err(CoreError::Codec("--where is empty".to_owned()));
    };
    let families = Families::read(args.pedigree.as_deref(), &engine, &meta)?;
    let mut named = |names| named_samples(names, &args.filter, &engine, &mut meta);
    let persons = named(&args.samples)?.into_iter().flatten().collect();
    let groups = named(&args.by)?;
    let selected = SelectedAlleles::of(
        &selection,
        Some(&mut layer),
        |_, _| true,
        &engine,
        &mut meta,
    )?;

    let live = engine.live_subjects(None)?;
    let mut status = families.describe(&live);
    let cohort = Cohort {
        persons: (!args.samples.is_empty()).then_some(persons),
        parents: families.parents,
        names: live.iter().map(|s| (*s, name_of(&meta, *s))).collect(),
    };
    let mut search = Search {
        engine: &engine,
        layer: &layer,
        selected: &selected,
        representatives: representatives(&layer.header.genes),
        phase: PhaseSource::new(&engine, &meta),
        min_gq: args.min_gq.as_ref().map_or(0, |gq| gq.parse().unwrap_or(0)),
        output: Output::create(args, &cohort, groups, &live)?,
        cohort,
        wanted: Wanted {
            cis: args.cis,
            pairs: args.pairs.is_some(),
        },
        totals: Totals::default(),
    };
    search.run(&mut meta)?;
    let Search {
        output,
        phase,
        totals,
        cohort,
        ..
    } = search;
    output.commit()?;
    totals.describe(&mut status);
    let persons = cohort.persons.map_or(live.len(), |p| p.len());
    set(&mut status, "persons", json!(persons));
    set(&mut status, "annotation", json!(args.annotation));
    set(&mut status, "callsets", phase.describe());
    set(&mut status, "capsules_read", json!(phase.capsules_read));
    set(&mut status, "out", json!(args.out.display().to_string()));
    selected.describe(&mut status, selected.alleles());
    state_basis(&engine, &mut status);
    Ok(finish(status, started, engine.range_fetch_stats()))
}

/// Who is whose parent.
struct Families {
    parents: HashMap<GlobalSubjectId, [Option<GlobalSubjectId>; 2]>,
    /// Names that the store does not have.
    unknown: BTreeSet<String>,
}

impl Families {
    fn read(
        pedigree: Option<&Path>,
        engine: &WarptileEngine,
        meta: &StoreMeta,
    ) -> Result<Self, CoreError> {
        let live = engine.live_subjects(None)?;
        let is_live = |s: &GlobalSubjectId| live.binary_search(s).is_ok();
        let lookup = SampleLookup::new(meta, &live);
        let mut out = Self {
            parents: HashMap::new(),
            unknown: BTreeSet::new(),
        };
        let mut add = |child: GlobalSubjectId, names: [Option<&str>; 2]| {
            let mut parents = [None; 2];
            for (slot, name) in parents.iter_mut().zip(names) {
                let Some(name) = name else {
                    continue;
                };
                *slot = lookup.resolve(name).map_err(CoreError::Codec)?;
                *slot = slot.filter(is_live);
                if slot.is_none() {
                    out.unknown.insert(name.to_owned());
                }
            }
            let [father, mother] = parents;
            if parents.contains(&Some(child)) || (father.is_some() && father == mother) {
                return Err(CoreError::Codec(format!(
                    "the father, the mother and {} must be three persons",
                    name_of(meta, child)
                )));
            }
            if parents.iter().any(Option::is_some) {
                out.parents.insert(child, parents);
            }
            Ok(())
        };
        if let Some(path) = pedigree {
            let text = read(path)?;
            for (child, names) in Pedigree::read(&text)?.children() {
                let child = lookup.resolve(child).map_err(CoreError::Codec)?;
                if let Some(child) = child.filter(is_live) {
                    add(child, names)?;
                }
            }
        } else {
            for child in &live {
                let entry = meta.samples.get(child.0);
                let names = PARENTS.map(|column| {
                    let name = entry.and_then(|entry| entry.attribute(column));
                    name.filter(|name| !is_missing(name) && *name != "0")
                });
                add(*child, names)?;
            }
        }
        out.check_sexes(engine);
        if !out.unknown.is_empty() {
            let some: Vec<&str> = out.unknown.iter().take(5).map(String::as_str).collect();
            warn!(
                "{} parents are not in the store, among them {}",
                out.unknown.len(),
                some.join(", ")
            );
        }
        Ok(out)
    }

    fn check_sexes(&self, engine: &WarptileEngine) {
        let wrong = |parent: &Option<GlobalSubjectId>, sex| {
            parent.is_some_and(|p| engine.subject_karyotype(p).is_ok_and(|known| known == sex))
        };
        let swapped = self.parents.values().filter(|[father, mother]| {
            wrong(father, SexKaryotype::XX) || wrong(mother, SexKaryotype::XY)
        });
        let swapped = swapped.count();
        if swapped > 0 {
            warn!(
                "{swapped} persons have a female father or a male mother by the sex in the store"
            );
        }
    }

    fn describe(&self, live: &[GlobalSubjectId]) -> Value {
        let known = |n: usize| {
            let parents = live.iter().map(|s| self.parents.get(s).copied());
            let parents = parents.map(|p| p.unwrap_or_default().iter().flatten().count());
            parents.filter(|count| *count == n).count()
        };
        json!({
            "with_both_parents": known(2),
            "with_one_parent": known(1),
            "parents_not_in_store": self.unknown.len(),
        })
    }
}

#[derive(Default)]
struct Totals {
    genes: usize,
    classes: BTreeMap<Class, u64>,
    alleles_without_gene: u64,
    mitochondrial: u64,
    impossible: u64,
    contradictions: u64,
    lost_phase: u64,
}

impl Totals {
    fn add(&mut self, report: &Report) {
        self.contradictions = self.contradictions.saturating_add(report.contradictions);
        self.lost_phase = self.lost_phase.saturating_add(report.lost_phase);
        for (_, class) in &report.classes {
            let count = self.classes.entry(*class).or_default();
            *count = count.saturating_add(1);
        }
    }

    fn describe(&self, status: &mut Value) {
        let classes = Class::COUNTED.iter().map(|class| {
            let count = self.classes.get(class).copied().unwrap_or_default();
            (class.name(), count)
        });
        let classes: BTreeMap<&str, u64> = classes.collect();
        set(status, "genes", json!(self.genes));
        set(status, "persons_and_genes", json!(classes));
        for (name, count) in [
            ("alleles_without_gene", self.alleles_without_gene),
            ("mitochondrial_alleles_left_out", self.mitochondrial),
            ("heterozygous_on_one_copy", self.impossible),
            (
                "pairs_where_parents_and_phase_disagree",
                self.contradictions,
            ),
        ] {
            set(status, name, json!(count));
        }
        if self.lost_phase > 0 {
            warn!(
                "{} times, a person in the class possible has phased genotypes, but the store did not \
                 keep the phase sets of the file (PS), so they prove nothing. The profiles \
                 clinical-dual and biobank-dual keep them, for files imported with this version",
                self.lost_phase
            );
        }
        set(
            status,
            "possible_for_lack_of_phase_sets",
            json!(self.lost_phase),
        );
    }
}

/// A gene on a contig, as a symbol can name genes on two, such as those of the pseudoautosomal
/// regions.
type GeneKey = (ContigId, u32);

struct Search<'a> {
    engine: &'a WarptileEngine,
    layer: &'a AnnotationLayer,
    selected: &'a SelectedAlleles,
    /// See [`representatives`].
    representatives: Vec<u32>,
    cohort: Cohort,
    min_gq: u8,
    phase: PhaseSource<'a>,
    output: Output,
    wanted: Wanted,
    totals: Totals,
}

impl Search<'_> {
    /// Goes through the store window by window and finishes each gene after its last window, so that
    /// only unfinished genes are held.
    fn run(&mut self, meta: &mut StoreMeta) -> Result<(), CoreError> {
        let contigs = meta.contigs.clone();
        let request = self.request();
        let (windows, last_window) = self.plan(&|contig| contigs.is_mitochondrial(contig));
        let mut sites = meta.region_sites()?;
        let mut unfinished: BTreeMap<GeneKey, Vec<Arc<Site>>> = BTreeMap::new();
        let threads = rayon::current_num_threads().max(1);
        let mut batch = threads.saturating_mul(2);
        for windows_here in windows.chunk_by(|a, b| a.contig == b.contig) {
            let Some(contig) = windows_here.first().map(|w| w.contig) else {
                continue;
            };
            let start = windows.partition_point(|w| w.contig < contig);
            let upcoming = windows.iter().skip(start);
            let upcoming = upcoming.filter_map(|w| Some((w.contig, self.selected.in_window(*w)?)));
            self.phase.enter(contig, upcoming);
            let name = contigs.name_or_fallback(contig);
            let mut left = windows_here;
            while let Some((windows, rest)) = left.split_at_checked(batch.min(left.len()))
                && let Some(now) = windows.last()
            {
                left = rest;
                let labels = sites.read_where(|window| windows.binary_search(&window).is_ok())?;
                let read = windows.par_iter();
                let read = read.map(|window| self.sites_of(*window, &labels, &request));
                let read = read.collect::<Result<Vec<_>, CoreError>>()?;
                let carriers = read
                    .iter()
                    .flatten()
                    .map(|site| site.carried.carriers.len());
                let room = CARRIERS_AT_ONCE.saturating_mul(windows.len());
                let fitting = room / carriers.sum::<usize>().max(1);
                let most = threads.saturating_mul(WINDOWS_PER_THREAD);
                batch = fitting.min(batch.saturating_mul(2)).clamp(threads, most);
                for site in read.into_iter().flatten() {
                    for gene in self.genes_of(&site.carried.allele_uid) {
                        let sites = unfinished.entry((contig, gene)).or_default();
                        sites.push(Arc::clone(&site));
                    }
                }
                let mut complete: Vec<(WindowId, GeneKey)> = last_window
                    .iter()
                    .filter(|(key, last)| {
                        key.0 == contig && *last <= now && *last >= windows.first().unwrap_or(now)
                    })
                    .map(|(key, last)| (*last, *key))
                    .collect();
                // The order must not depend on the size of a batch.
                complete.sort_unstable();
                let complete = complete.into_iter().map(|(_, key)| {
                    let sites = unfinished.remove(&key).unwrap_or_default();
                    (key.1, sites)
                });
                self.finish_genes(complete.collect(), &name)?;
            }
        }
        self.totals.genes = last_window.len();
        Ok(())
    }

    fn request(&self) -> CarrierRequest {
        let is_wanted = |s: &GlobalSubjectId| {
            let persons = self.cohort.persons.as_ref();
            persons.is_none_or(|p| p.contains(s))
        };
        let parents = self.cohort.parents.iter().filter(|(s, _)| is_wanted(s));
        let parents: BTreeSet<_> = parents
            .flat_map(|(_, p)| p.iter().flatten().copied())
            .collect();
        let persons = self.cohort.persons.as_ref();
        CarrierRequest {
            persons: persons.map(|p| p.union(&parents).copied().collect()),
            parents,
            min_gq: self.min_gq,
        }
    }

    /// The genes with a name for which an allele was selected, each once.
    fn genes_of(&self, uid: &AlleleUid) -> BTreeSet<u32> {
        let has_name = |gene: &u32| {
            let gene = self.layer.header.gene(*gene);
            gene.is_some_and(|gene| !gene.symbol.is_empty())
        };
        let genes = self.selected.genes_of(uid).iter().copied();
        let genes = genes.filter(has_name);
        let representative = |gene: u32| {
            let index = usize::try_from(gene).ok();
            index.and_then(|index| self.representatives.get(index).copied())
        };
        genes
            .map(|gene| representative(gene).unwrap_or(gene))
            .collect()
    }

    /// The windows to read, and the last one of each gene.
    fn plan(
        &mut self,
        is_mitochondrial: &impl Fn(ContigId) -> bool,
    ) -> (Vec<WindowId>, HashMap<GeneKey, WindowId>) {
        let (mut windows, mut last_window) = (Vec::new(), HashMap::new());
        let (mut without_gene, mut mitochondrial) = (0_u64, 0_u64);
        for (window, alleles) in self.selected.windows() {
            if is_mitochondrial(window.contig) {
                let count = u64::try_from(alleles.len()).unwrap_or(u64::MAX);
                mitochondrial = mitochondrial.saturating_add(count);
                continue;
            }
            let mut has_gene = false;
            for uid in alleles {
                let mut any = false;
                for gene in self.genes_of(uid) {
                    any = true;
                    last_window.insert((window.contig, gene), window);
                }
                without_gene = without_gene.saturating_add(u64::from(!any));
                has_gene |= any;
            }
            if has_gene {
                windows.push(window);
            }
        }
        self.totals.alleles_without_gene = without_gene;
        self.totals.mitochondrial = mitochondrial;
        (windows, last_window)
    }

    /// The selected alleles of a window that have a gene and a carrier.
    fn sites_of(
        &self,
        window: WindowId,
        labels: &SiteBatch<'_>,
        request: &CarrierRequest,
    ) -> Result<Vec<Arc<Site>>, CoreError> {
        let Some(selected) = self.selected.in_window(window) else {
            return Ok(Vec::new());
        };
        let selected = selected.iter().copied();
        let selected: BTreeSet<AlleleUid> = selected
            .filter(|uid| !self.genes_of(uid).is_empty())
            .collect();
        let carried = self.engine.allele_carriers(window, &selected, request)?;
        let positions = carried.iter().filter_map(|allele| {
            let locus = warptile_catalog::allele_linear_locus(&allele.allele_uid);
            locus.map(|(_, pos, _)| pos)
        });
        let positions: BTreeSet<u32> = positions.collect();
        let mut bases = HashMap::new();
        let block = labels.window(window)?;
        for label in block.labels()? {
            if positions.contains(&label.pos_0based) {
                let uid = materialize_site(&label)?.allele_uid;
                let alleles = (label.ref_bases.to_vec(), label.alt_bases.to_vec());
                bases.insert(uid, (label.pos_0based, alleles));
            }
        }
        let sites = carried.into_iter().filter_map(|carried| {
            let (pos, (ref_bases, alt_bases)) = bases.remove(&carried.allele_uid)?;
            Some(Arc::new(Site {
                pos,
                ref_bases,
                alt_bases,
                carried,
            }))
        });
        Ok(sites.collect())
    }

    fn finish_genes(
        &mut self,
        genes: Vec<(u32, Vec<Arc<Site>>)>,
        contig: &str,
    ) -> Result<(), CoreError> {
        let cohort = &self.cohort;
        let genes: Vec<GeneCarriers> = genes
            .into_par_iter()
            .map(|(gene, sites)| GeneCarriers::new(gene, sites, cohort))
            .collect();
        let parts = genes.iter().filter_map(GeneCarriers::part);
        let part = parts.reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)));
        let part = part.unwrap_or_default();
        let unite = |mut a: BTreeSet<_>, mut b: BTreeSet<_>| {
            a.append(&mut b);
            a
        };
        let missing = genes.par_iter().map(|g| g.missing_phase(&self.phase));
        let missing = missing.reduce(BTreeSet::new, unite);
        self.phase.read(&missing, part)?;
        let missing = genes
            .par_iter()
            .map(|g| g.missing_lines(&self.phase, cohort));
        let missing = missing.reduce(BTreeSet::new, unite);
        self.phase.read(&missing, part)?;
        let header = &self.layer.header;
        let parts = genes.iter().flat_map(|gene| {
            let place = header.gene(gene.gene).map(|gene| Place { gene, contig });
            let parts = gene.parts(self.wanted).into_iter();
            parts.filter_map(move |(persons, lines)| Some((gene, place?, persons, lines)))
        });
        let parts: Vec<_> = parts.collect();
        let mut lines = 0_usize;
        // The text of all is far too much for the memory if most alleles are selected.
        let together = parts.chunk_by(|_, (.., next)| {
            lines = lines.saturating_add(*next);
            let is_one = lines < LINES_AT_ONCE;
            lines = if is_one { lines } else { 0 };
            is_one
        });
        let mut classes = Vec::new();
        let mut written = parts.iter().skip(1).map(|(gene, ..)| gene.gene);
        for parts in together {
            let reports = parts.par_iter().map(|(gene, place, persons, _)| {
                gene.report(persons.clone(), place, &self.phase, cohort, self.wanted)
            });
            let reports: Vec<Report> = reports.collect();
            for ((gene, place, ..), mut report) in parts.iter().zip(reports) {
                self.totals.add(&report);
                self.output.write_persons(&report)?;
                classes.append(&mut report.classes);
                if written.next() != Some(gene.gene) {
                    let impossible = &mut self.totals.impossible;
                    *impossible = impossible.saturating_add(gene.impossible);
                    self.output.write_gene(gene, place, &classes)?;
                    classes.clear();
                }
            }
        }
        Ok(())
    }
}

/// The tables.
struct Output {
    persons: OutputFile,
    pairs: Option<OutputFile>,
    genes: Option<OutputFile>,
    /// Members of the groups that the genes are counted for.
    groups: Vec<Members>,
}

fn put(file: &mut OutputFile, text: &str) -> Result<(), CoreError> {
    file.write_all(text.as_bytes())
        .map_err(|e| CoreError::Storage(format!("write a table: {e}")))
}

impl Output {
    fn create(
        args: &CompoundHetArgs,
        cohort: &Cohort,
        mut groups: Vec<Members>,
        live: &[GlobalSubjectId],
    ) -> Result<Self, CoreError> {
        for group in &mut groups {
            let persons = cohort.persons.as_ref();
            group
                .retain(|s| live.binary_search(s).is_ok() && persons.is_none_or(|p| p.contains(s)));
        }
        let mut persons = OutputFile::create(&args.out)?;
        put(&mut persons, PERSON_HEADER)?;
        let mut pairs = args.pairs.as_deref().map(OutputFile::create).transpose()?;
        if let Some(file) = &mut pairs {
            put(file, PAIR_HEADER)?;
        }
        let mut genes = args.genes.as_deref().map(OutputFile::create).transpose()?;
        if let Some(file) = &mut genes {
            let mut header = "GENE\tGENE_ID\tCHROM\tSTART\tEND\tALLELES".to_owned();
            for name in &args.by {
                let name = name.to_uppercase();
                let _ = write!(header, "\tN_{name}");
                for class in Class::COUNTED {
                    let class = class.name().to_uppercase();
                    let _ = write!(header, "\t{class}_{name}");
                }
            }
            put(file, &(header + "\n"))?;
        }
        Ok(Self {
            persons,
            pairs,
            genes,
            groups,
        })
    }

    fn write_persons(&mut self, report: &Report) -> Result<(), CoreError> {
        put(&mut self.persons, &report.persons)?;
        if let Some(file) = &mut self.pairs {
            put(file, &report.pairs)?;
        }
        Ok(())
    }

    fn write_gene(
        &mut self,
        gene: &GeneCarriers,
        place: &Place<'_>,
        classes: &[(GlobalSubjectId, Class)],
    ) -> Result<(), CoreError> {
        let (Some(file), Some(first), Some(last)) =
            (&mut self.genes, gene.sites.first(), gene.sites.last())
        else {
            return Ok(());
        };
        let end = |site: &Site| u64::from(site.pos).saturating_add(1);
        let mut line = format!(
            "{}\t{}\t{}\t{}",
            place.columns(),
            end(first),
            end(last),
            gene.sites.len()
        );
        for group in &self.groups {
            let _ = write!(line, "\t{}", group.len());
            for class in Class::COUNTED {
                let persons = classes.iter();
                let persons =
                    persons.filter(|(s, c)| *c == class && group.binary_search(s).is_ok());
                let _ = write!(line, "\t{}", persons.count());
            }
        }
        put(file, &(line + "\n"))
    }

    fn commit(self) -> Result<(), CoreError> {
        self.persons.commit()?;
        for file in [self.pairs, self.genes].into_iter().flatten() {
            file.commit()?;
        }
        Ok(())
    }
}
