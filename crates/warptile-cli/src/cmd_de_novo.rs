//! `warptile de-novo`: alleles that children have and their parents do not.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::time::Instant;
use warptile_analytics::AnalyticsEngine;

use rayon::prelude::*;
use serde_json::{Value, json};
use tracing::warn;
use warptile_analytics::{GwasRegion, NewAllele, Trio, TrioPlan};
use warptile_capsule::{CallReads, ReadCount, ReadShare};
use warptile_catalog::{CarriedCopies, WarptileEngine};
use warptile_core::{AlleleUid, CoreError, StorageProfile, WindowId};

use crate::annotation_layer::{AnnotationLayer, LayerHeader};
use crate::args_trios::DeNovoArgs;
use crate::cmd_analytics::{finish, set};
use crate::cmd_coverage::depth_filter;
use crate::cmd_read::apply_min_gq;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::output::OutputFile;
use crate::selection::{SelectedAlleles, Selection};
use crate::store_meta::StoreMeta;
use crate::store_open::open_store_for_read;
use crate::store_sites::{RegionSites, SiteBatch};
use crate::trio_people::Trios;
use crate::trio_reads::{ReadAllele, Reads, TrioReads, count_text};

const HEADER: &str = "CHROM\tPOS\tREF\tALT\tCHILD\tFATHER\tMOTHER\tCLASS\tGENOTYPE\tPARENTS\tGQ\tDP\tAD\t\
                      AB\tFATHER_DP\tFATHER_AD\tMOTHER_DP\tMOTHER_AD\tAC\tAN\tGENES\n";
/// Windows read together, per worker thread.
const WINDOWS_PER_THREAD: usize = 16;
/// Alleles kept before their reads are looked up, which bounds the memory.
const MAX_HELD: usize = 1 << 19;

/// What becomes of an allele of a child that no parent has.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Outcome {
    New,
    PossibleMosaic,
    ReadsUnknown,
    ParentNotCalled,
    ParentLowDepth,
    ChildLowQuality,
    ChildFewReads,
    HetOnOneCopy,
}

impl Outcome {
    const ALL: [Self; 8] = [
        Self::New,
        Self::PossibleMosaic,
        Self::ReadsUnknown,
        Self::ParentNotCalled,
        Self::ParentLowDepth,
        Self::ChildLowQuality,
        Self::ChildFewReads,
        Self::HetOnOneCopy,
    ];

    const fn name(self) -> &'static str {
        match self {
            Self::New => "new",
            Self::PossibleMosaic => "possible_mosaic",
            Self::ReadsUnknown => "reads_unknown",
            Self::ParentNotCalled => "parent_not_called",
            Self::ParentLowDepth => "parent_low_depth",
            Self::ChildLowQuality => "child_low_quality",
            Self::ChildFewReads => "child_few_reads",
            Self::HetOnOneCopy => "heterozygous_on_one_copy",
        }
    }

    const fn is_reported(self) -> bool {
        matches!(self, Self::New | Self::PossibleMosaic | Self::ReadsUnknown)
    }
}

/// Number of alleles with each of [`Outcome::ALL`].
type Counts = [u64; Outcome::ALL.len()];

fn add(counts: &mut [Counts], trio: u32, outcome: Outcome, more: u64) {
    let trio = usize::try_from(trio).ok();
    let counts = trio.and_then(|nth| counts.get_mut(nth));
    let place = Outcome::ALL.iter().position(|other| *other == outcome);
    if let Some(count) = counts.zip(place).and_then(|(c, place)| c.get_mut(place)) {
        *count = count.saturating_add(more);
    }
}

/// Limits of the options.
#[derive(Debug, Clone, Copy)]
struct Limits {
    child_gq: u8,
    child_dp: u32,
    child_ab: f64,
    parent_gq: u8,
    parent_dp: u32,
    parent_reads: u32,
}

fn is_below(count: Option<ReadCount>, limit: u32) -> bool {
    matches!(count, Some(ReadCount::Exact(reads)) if reads < limit)
}

fn share_of(reads: &CallReads) -> Option<f64> {
    reads.share.map(|share| match share {
        ReadShare::Exact(share) => share,
        ReadShare::Rounded(steps) => f64::from(steps) / f64::from(u16::MAX),
    })
}

impl Limits {
    /// Why the genotypes alone rule an allele out.
    fn of_genotypes(&self, allele: &NewAllele, is_mitochondrial: bool) -> Option<Outcome> {
        let [child, parents @ ..] = &allele.calls;
        let mut asked = parents.iter().zip(allele.sources).filter(|(_, is)| *is);
        // Callers write the mitochondrial genome with two alleles, too.
        if child.copies == Some(CarriedCopies::Impossible) && !is_mitochondrial {
            Some(Outcome::HetOnOneCopy)
        } else if child.gq.is_some_and(|gq| gq < self.child_gq) {
            Some(Outcome::ChildLowQuality)
        } else if asked.any(|(call, _)| call.gq.is_some_and(|gq| gq < self.parent_gq)) {
            Some(Outcome::ParentNotCalled)
        } else {
            None
        }
    }

    /// What the reads say.
    fn of_reads(&self, found: &ReadAllele, is_mitochondrial: bool) -> Outcome {
        let [child, parents @ ..] = &found.reads;
        let asked = parents.iter().zip(found.allele.sources);
        let asked = || asked.clone().filter(|(_, is)| *is).map(|(reads, _)| reads);
        let share = match child {
            Reads::Counted(reads) if !is_mitochondrial => share_of(reads),
            _ => None,
        };
        let has_more: Vec<Option<bool>> = asked()
            .map(|reads| reads.has_more_than(self.parent_reads))
            .collect();
        if is_below(child.depth(), self.child_dp) || share.is_some_and(|ab| ab < self.child_ab) {
            Outcome::ChildFewReads
        } else if asked().any(|reads| is_below(reads.depth(), self.parent_dp)) {
            Outcome::ParentLowDepth
        } else if has_more.contains(&Some(true)) {
            Outcome::PossibleMosaic
        } else if has_more.contains(&None) {
            Outcome::ReadsUnknown
        } else {
            Outcome::New
        }
    }
}

/// Tells the user what the profile does not keep, and returns it for the status.
fn describe_profile(profile: StorageProfile) -> &'static str {
    let (known, missing) = match profile {
        StorageProfile::ClinicalDual => return "exact",
        StorageProfile::BiobankDual => return "exact up to 254",
        StorageProfile::LocusBcf => (
            "parents only",
            "the profile locus-bcf does not keep the reads of carriers, so that DP, AD and AB of the \
             child are not known, and --child-dp and --child-ab have no effect",
        ),
        StorageProfile::LocusGt => (
            "none",
            "the profile locus-gt does not keep any reads or qualities. A parent with a possible \
             mosaicism cannot be told from one without: the class of all alleles is reads_unknown",
        ),
    };
    warn!("{missing}");
    known
}

/// Executes `warptile de-novo`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on a wrong expression, a malformed pedigree and a store without trios,
/// [`CoreError::NotFound`] on an unknown annotation or missing coverage, or propagates query and write
/// errors.
pub async fn run_de_novo(args: &DeNovoArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    if !(0.0..=1.0).contains(&args.child_ab) {
        return Err(CoreError::Codec(
            "--child-ab must be between 0 and 1".to_owned(),
        ));
    }
    let (mut engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    let has_quality = !engine.storage_profile().is_gt_only();
    let default_gq = if has_quality { "20" } else { "0" };
    let parent_gq = args.parent_gq.as_deref().unwrap_or(default_gq);
    apply_min_gq(&mut engine, Some(parent_gq))?;
    warn_about_basis(&engine, true);
    meta.ensure_samples_loaded()?;
    let trios = Trios::read(&args.trios, &args.filter, &engine, &mut meta)?;
    let mut plan = TrioPlan::new(&engine, trios.list.clone())?;
    if let Some(depth) = args.min_depth {
        let people = trios.list.iter().flat_map(Trio::persons);
        plan.require_depth(depth_filter(&meta, depth, people)?);
    }
    let name = args.annotation.as_deref();
    let opened = Selection::open(&args.filter, name, None, &engine, &mut meta)?;
    let (selected, layer) = match opened {
        Some((selection, mut layer)) => {
            let layer_of = layer.as_mut();
            let all = SelectedAlleles::of(&selection, layer_of, |_, _| true, &engine, &mut meta)?;
            (Some(all), layer)
        }
        None => (None, None),
    };
    let limits = Limits {
        child_gq: args.child_gq,
        child_dp: args.child_dp,
        child_ab: args.child_ab,
        parent_gq: parent_gq.parse().unwrap_or(0),
        parent_dp: args.parent_dp,
        parent_reads: args.parent_reads,
    };
    let mut out = OutputFile::create(&args.out)?;
    put(&mut out, HEADER)?;
    let mut search = Search {
        engine: &engine,
        plan: &plan,
        names: &trios.names,
        selected: selected.as_ref(),
        header: layer.as_ref().map(|layer: &AnnotationLayer| &layer.header),
        reads: TrioReads::new(&engine, &meta.site_lists())?,
        limits,
        counts: vec![Counts::default(); trios.list.len()],
        on_y_par: 0,
        by_share: 0,
        out,
    };
    search.run(&mut meta)?;
    let Search {
        counts,
        on_y_par,
        by_share,
        out,
        ..
    } = search;
    out.commit()?;
    let mut status = trios.status;
    set(&mut status, "trios", json!(trios.list.len()));
    let total = |nth: usize| {
        let counts = counts.iter().filter_map(|counts| counts.get(nth));
        counts.fold(0_u64, |sum, count| sum.saturating_add(*count))
    };
    let totals = Outcome::ALL.iter().enumerate();
    let totals: BTreeMap<&str, u64> = totals.map(|(nth, o)| (o.name(), total(nth))).collect();
    let unknown = totals.get(Outcome::ReadsUnknown.name()).copied();
    let unknown = unknown.unwrap_or(0);
    let profile = engine.storage_profile();
    set(&mut status, "alleles_of_children", json!(totals));
    set(&mut status, "on_chr_y_par_left_out", json!(on_y_par));
    set(&mut status, "left_out_by_child_ab", json!(by_share));
    let reported = total(0).saturating_add(total(1)).saturating_add(total(2));
    warn_about_shares(by_share, reported);
    set(&mut status, "reads", json!(describe_profile(profile)));
    if unknown > 0 && profile != StorageProfile::LocusGt {
        warn!(
            "for {unknown} alleles the store does not know how many reads of them a parent has, so that \
             they can hide a possible mosaicism (class reads_unknown). Reads of genotypes without the \
             allele are known from files with AD that were imported with --bulk-load, or by default \
             into the profile clinical-dual"
        );
    }
    if let Some(path) = &args.counts {
        let mut file = OutputFile::create(path)?;
        put(&mut file, &counts_table(&trios.names, &counts))?;
        file.commit()?;
    }
    if let Some(selected) = &selected {
        selected.describe(&mut status, selected.alleles());
    }
    set(&mut status, "out", json!(args.out.display().to_string()));
    state_basis(&engine, &mut status);
    Ok(finish(status, started, engine.range_fetch_stats()))
}

/// Tells if `--child-ab` alone leaves out more alleles than are reported.
fn warn_about_shares(by_share: u64, reported: u64) {
    if by_share > reported {
        warn!(
            "--child-ab alone leaves out {by_share} alleles, and {reported} are reported. Errors of the \
             caller have few reads, but AD / DP is also low for true alleles if DP counts reads that AD does \
             not, as in the benchmark files of GIAB: compare both in the files, and lower --child-ab then"
        );
    }
}

fn put(file: &mut OutputFile, text: &str) -> Result<(), CoreError> {
    std::io::Write::write_all(file, text.as_bytes())
        .map_err(|e| CoreError::Storage(format!("write a table: {e}")))
}

fn counts_table(names: &[String], counts: &[Counts]) -> String {
    let columns = Outcome::ALL.map(|outcome| outcome.name().to_uppercase());
    let mut out = format!("CHILD\tFATHER\tMOTHER\t{}\n", columns.join("\t"));
    for (names, counts) in names.iter().zip(counts) {
        let counts = counts.map(|count| count.to_string());
        let _ = writeln!(out, "{names}\t{}", counts.join("\t"));
    }
    out
}

struct Search<'a> {
    engine: &'a WarptileEngine,
    plan: &'a TrioPlan,
    names: &'a [String],
    selected: Option<&'a SelectedAlleles>,
    header: Option<&'a LayerHeader>,
    reads: TrioReads<'a>,
    limits: Limits,
    counts: Vec<Counts>,
    on_y_par: u64,
    /// Alleles that only the share of the reads rules out.
    by_share: u64,
    out: OutputFile,
}

/// What a window has.
#[derive(Default)]
struct Part {
    found: Vec<ReadAllele>,
    left_out: Vec<(u32, Outcome, u64)>,
    on_y_par: u64,
}

impl Search<'_> {
    fn run(&mut self, meta: &mut StoreMeta) -> Result<(), CoreError> {
        let windows = match self.selected {
            Some(selected) => selected.windows().map(|(window, _)| window).collect(),
            None => self.engine.gwas_windows(GwasRegion::default()),
        };
        let contigs = meta.contigs.clone();
        let mut sites = meta.region_sites()?;
        let batch = rayon::current_num_threads().saturating_mul(WINDOWS_PER_THREAD);
        for windows in windows.chunk_by(|a, b| a.contig == b.contig) {
            let Some(contig) = windows.first().map(|window| window.contig) else {
                continue;
            };
            let is_mitochondrial = contigs.is_mitochondrial(contig);
            let mut held: Vec<ReadAllele> = Vec::new();
            let mut batches = windows.chunks(batch.max(1)).peekable();
            while let Some(windows) = batches.next() {
                for part in self.read(windows, &mut sites, is_mitochondrial)? {
                    held.extend(part.found);
                    self.on_y_par = self.on_y_par.saturating_add(part.on_y_par);
                    for (trio, outcome, count) in part.left_out {
                        add(&mut self.counts, trio, outcome, count);
                    }
                }
                if held.len() >= MAX_HELD || batches.peek().is_none() {
                    let trios = self.plan.trios();
                    self.reads.read_capsules(contig, trios, &mut held)?;
                    let name = contigs.name_or_fallback(contig);
                    self.write(&name, &held, is_mitochondrial)?;
                    held.clear();
                }
            }
        }
        Ok(())
    }

    fn read(
        &self,
        windows: &[WindowId],
        sites: &mut RegionSites<'_>,
        is_mitochondrial: bool,
    ) -> Result<Vec<Part>, CoreError> {
        let labels = sites.read_where(|window| windows.binary_search(&window).is_ok())?;
        let parts = windows.par_iter();
        let parts = parts.map(|window| self.read_window(*window, &labels, is_mitochondrial));
        parts.collect()
    }

    fn read_window(
        &self,
        window: WindowId,
        labels: &SiteBatch<'_>,
        is_mitochondrial: bool,
    ) -> Result<Part, CoreError> {
        let selected = self.selected.and_then(|all| all.in_window(window));
        let new = self.engine.new_alleles(self.plan, window, selected)?;
        let mut out = Part {
            on_y_par: new.on_y_par,
            ..Part::default()
        };
        let not_called = (0_u32..).zip(new.parent_not_called);
        let not_called = not_called.filter(|(_, count)| *count > 0);
        out.left_out.extend(
            not_called.map(|(trio, count)| (trio, Outcome::ParentNotCalled, u64::from(count))),
        );
        let mut found = new.found;
        found.retain(|allele| {
            let outcome = self.limits.of_genotypes(allele, is_mitochondrial);
            out.left_out
                .extend(outcome.map(|outcome| (allele.trio, outcome, 1)));
            outcome.is_none()
        });
        if found.is_empty() {
            return Ok(out);
        }
        let positions: BTreeSet<u32> = found.iter().map(|allele| allele.pos_0based).collect();
        let sites = labels.window(window)?.sites_at(&positions)?;
        let sites: BTreeMap<AlleleUid, _> = sites.into_iter().map(|s| (s.allele_uid, s)).collect();
        for allele in found {
            let site = sites.get(&allele.allele_uid).ok_or_else(|| {
                let pos = u64::from(allele.pos_0based).saturating_add(1);
                CoreError::NotFound(format!("bases of an allele at position {pos}"))
            })?;
            out.found.push(ReadAllele {
                allele,
                ref_bases: site.ref_bases.clone(),
                alt_bases: site.alt_bases.clone(),
                reads: [Reads::Unknown; 3],
            });
        }
        let trios = self.plan.trios();
        self.reads.read_tiles(window, trios, &mut out.found)?;
        Ok(out)
    }

    /// Writes the alleles of a contig that the reads do not rule out.
    fn write(
        &mut self,
        contig: &str,
        found: &[ReadAllele],
        is_mitochondrial: bool,
    ) -> Result<(), CoreError> {
        let mut text = String::new();
        for found in found {
            let outcome = self.limits.of_reads(found, is_mitochondrial);
            add(&mut self.counts, found.allele.trio, outcome, 1);
            let [child, ..] = &found.reads;
            if outcome == Outcome::ChildFewReads && !is_below(child.depth(), self.limits.child_dp) {
                self.by_share = self.by_share.saturating_add(1);
            }
            if outcome.is_reported() {
                self.push_line(&mut text, contig, found, outcome);
            }
        }
        put(&mut self.out, &text)
    }

    fn push_line(&self, out: &mut String, contig: &str, found: &ReadAllele, outcome: Outcome) {
        let allele = &found.allele;
        let [child, father, mother] = &found.reads;
        let [call, ..] = &allele.calls;
        let names = usize::try_from(allele.trio).ok();
        let names = names.and_then(|nth| self.names.get(nth));
        let genotype = match call.copies {
            Some(CarriedCopies::Both) => "hom",
            Some(CarriedCopies::Only) => "hemi",
            _ => "het",
        };
        let parents = match allele.sources {
            [true, true] => "both",
            [true, false] => "father",
            _ => "mother",
        };
        let gq = call.gq.map_or_else(|| "NA".to_owned(), |gq| gq.to_string());
        let share = match child {
            Reads::Counted(reads) => share_of(reads),
            _ => None,
        };
        let share = share.map_or_else(|| "NA".to_owned(), |share| format!("{share:.3}"));
        // Formatting into a `String` cannot fail.
        let _ = writeln!(
            out,
            "{contig}\t{}\t{}\t{}\t{}\t{}\t{genotype}\t{parents}\t{gq}\t{}\t{}\t{share}\t{}\t{}\t{}\t{}\
             \t{}\t{}\t{}",
            u64::from(allele.pos_0based).saturating_add(1),
            String::from_utf8_lossy(&found.ref_bases),
            String::from_utf8_lossy(&found.alt_bases),
            names.map_or(".", String::as_str),
            outcome.name(),
            count_text(child.depth()),
            child.allele_text(),
            count_text(father.depth()),
            father.allele_text(),
            count_text(mother.depth()),
            mother.allele_text(),
            allele.ac,
            allele.an,
            self.genes(&allele.allele_uid),
        );
    }

    /// The genes for which `--where` holds.
    fn genes(&self, uid: &AlleleUid) -> String {
        let genes = self
            .selected
            .zip(self.header)
            .map(|(selected, header)| {
                let genes = selected.genes_of(uid).iter();
                let genes = genes.filter_map(|gene| header.gene(*gene));
                let genes = genes.map(|gene| gene.symbol.as_str());
                genes
                    .filter(|symbol| !symbol.is_empty())
                    .collect::<BTreeSet<&str>>()
            })
            .unwrap_or_default();
        if genes.is_empty() {
            return ".".to_owned();
        }
        genes.into_iter().collect::<Vec<_>>().join(",")
    }
}
