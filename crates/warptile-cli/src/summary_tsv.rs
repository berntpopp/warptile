//! Per-allele cohort summary table of `warptile query --mode summary`.

use std::collections::{BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;
use std::io::Write as _;
use std::ops::Range;
use std::path::Path;

use rayon::prelude::*;
use tracing::{debug, warn};
use warptile_catalog::{SiteCounts, WarptileEngine};
use warptile_core::{AlleleUid, ContigId, CoreError, VariantClass, WindowId};
use warptile_io::{CohortVariantSite, ContigRegistry};

use crate::annotation_layer::{AnnotationLayer, LayerHeader, LayerWindow};
use crate::output::OutputFile;
use crate::selection::{ChosenCounts, Scope, Selection, WindowInput};
use crate::store_meta::StoreMeta;
use crate::store_sites::SiteBlock;

/// Column names. `AN` is the VCF allele number, which includes `*` alleles; `AN_NON_STAR` and
/// `STAR_AC` split it.
const HEADER: &str = "CHROM\tPOS\tREF\tALT\tAC\tAN\tAF\tCARRIERS\tHOM_ALT\tHWE_MID_P\tINBREEDING_F\tAN_NON_STAR\tSTAR_AC";

/// Windows evaluated between two writes, per worker thread. Bounds the rows held in memory.
const WINDOWS_PER_THREAD: usize = 4;

/// Sums over the alleles of a region.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct SummaryTotals {
    /// Alleles in the region.
    pub sites: u64,
    /// Allele copies.
    pub ac: u64,
    /// Allele numbers including `*`.
    pub an: u64,
    /// Allele numbers without `*`.
    pub an_non_star: u64,
    /// Carriers.
    pub carriers: u64,
    /// Homozygous carriers.
    pub hom_alt: u64,
    /// Alleles left out of the table because the store holds no `REF`/`ALT` for them.
    pub unresolved: u64,
    /// Those among them with at least one carrier.
    pub unresolved_carried: u64,
    /// Windows whose stored summary is missing or damaged, so that genotypes were evaluated.
    pub unreadable_summaries: u64,
    /// Alleles for which a filter is neither true nor false. `sites` has only those for which it is
    /// true.
    pub unknown: u64,
}

impl SummaryTotals {
    fn add_row(&mut self, row: &SiteCounts) {
        self.add(&Self {
            sites: 1,
            ac: row.ac,
            an: row.an(),
            an_non_star: row.an_non_star,
            carriers: row.carrier_subjects,
            hom_alt: row.hom_alt_subjects,
            ..Self::default()
        });
    }

    fn add(&mut self, other: &Self) {
        for (slot, value) in [
            (&mut self.sites, other.sites),
            (&mut self.ac, other.ac),
            (&mut self.an, other.an),
            (&mut self.an_non_star, other.an_non_star),
            (&mut self.carriers, other.carriers),
            (&mut self.hom_alt, other.hom_alt),
            (&mut self.unresolved, other.unresolved),
            (&mut self.unresolved_carried, other.unresolved_carried),
            (&mut self.unreadable_summaries, other.unreadable_summaries),
            (&mut self.unknown, other.unknown),
        ] {
            *slot = slot.saturating_add(value);
        }
    }
}

/// Region whose alleles are summarized.
#[derive(Debug, Clone)]
pub struct SummaryRegion {
    /// Contig.
    pub contig: ContigId,
    /// 0-based half-open positions.
    pub range: Range<u32>,
    /// Variant class whose modality precedence applies.
    pub class: VariantClass,
}

/// Summarizes every allele of `regions`, whether or not anybody carries it, and writes one row per
/// allele to `out_path`, in the order of the regions and by position.
///
/// Columns of the annotation `layer` follow if there is one. With a `selection`, only the alleles for
/// which it holds are summarized, with only those of their genes for which it does. The counts are those
/// of all samples or of `chosen`; what a filter counts does not depend on `chosen`.
///
/// `HWE_MID_P` and `INBREEDING_F` are `NA` when no subject qualifies for the test.
///
/// # Errors
/// Returns query errors and [`CoreError::Storage`] when the file cannot be written.
pub fn summarize_regions(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    regions: &[SummaryRegion],
    out_path: Option<&Path>,
    mut layer: Option<AnnotationLayer>,
    selection: Option<&Selection>,
    chosen: Option<&ChosenCounts>,
) -> Result<SummaryTotals, CoreError> {
    let mut output = out_path
        .map(|path| Ok::<_, CoreError>((path, OutputFile::create(path)?)))
        .transpose()?;
    let mut write = |text: &str| match &mut output {
        Some((path, writer)) => writer
            .write_all(text.as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", path.display()))),
        None => Ok(()),
    };
    let names = layer.as_ref().map(|l| l.header.column_names());
    write(&format!("{HEADER}{}\n", names.unwrap_or_default()))?;
    let contigs = meta.contigs.clone();
    let mut sites = meta.region_sites()?;
    let admitted = selection.map(|s| s.windows(&mut sites, &contigs));
    let admitted = admitted.transpose()?;
    if let (Some(selection), Some(admitted)) = (selection, &admitted) {
        let scopes = regions.iter().map(|region| {
            let mut windows = sites.windows(region.contig, &region.range);
            windows.retain(|window| admitted.contains(window));
            Scope {
                windows,
                range: region.range.clone(),
                class: region.class,
            }
        });
        let scopes: Vec<Scope> = scopes.collect();
        selection.prepare(engine, &contigs, &mut sites, layer.as_mut(), &scopes)?;
    }
    let batch = rayon::current_num_threads().saturating_mul(WINDOWS_PER_THREAD);
    let mut totals = SummaryTotals::default();
    for region in regions {
        let chrom = contigs.name_or_fallback(region.contig);
        let mut windows: BTreeSet<WindowId> = sites
            .windows(region.contig, &region.range)
            .into_iter()
            .collect();
        if let Some(admitted) = &admitted {
            windows.retain(|window| admitted.contains(window));
        } else {
            windows.extend(engine.region_windows(region.contig, &region.range));
        }
        let windows: Vec<WindowId> = windows.into_iter().collect();
        for windows in windows.chunks(batch.max(1)) {
            let wanted: HashSet<WindowId> = windows.iter().copied().collect();
            let sites = sites.read_where(|window| wanted.contains(&window))?;
            let annotation = match &mut layer {
                Some(layer) => layer.load_where(|window| wanted.contains(&window))?,
                None => Vec::new(),
            };
            let header = layer.as_ref().map(|l| &l.header);
            let parts: Vec<Table> = windows
                .par_iter()
                .map(|&window| {
                    let known = annotation.iter().find(|(id, _)| *id == window);
                    let known = known.map(|(_, w)| w);
                    let mut table = Table::new(out_path.map(|_| chrom.as_str()));
                    table.annotation = header.map(|header| (header, known));
                    let sites = sites.window(window)?;
                    if selection.is_none() && chosen.is_none() {
                        table.add_window(engine, region, window, &sites)?;
                        return Ok(table);
                    }
                    let input = WindowInput {
                        window,
                        class: region.class,
                        range: &region.range,
                        sites: &sites,
                        annotation: known,
                    };
                    table.add_selected(engine, (selection, chosen), &contigs, &input)?;
                    Ok(table)
                })
                .collect::<Result<_, CoreError>>()?;
            for part in &parts {
                write(&part.text)?;
                totals.add(&part.totals);
            }
        }
    }
    if let Some((_, writer)) = output {
        writer.commit()?;
    }
    if totals.unreadable_summaries > 0 {
        warn!(
            "{} stored window summaries are missing or damaged; their counts were computed from the \
             genotypes instead, which is slower. `warptile compact` writes them again",
            totals.unreadable_summaries
        );
    }
    Ok(totals)
}

/// Rows of one window.
struct Table<'a> {
    /// `None` if only the totals are wanted.
    chrom: Option<&'a str>,
    text: String,
    totals: SummaryTotals,
    /// Annotation of the window, if it is wanted and there is any.
    annotation: Option<(&'a LayerHeader, Option<&'a LayerWindow>)>,
}

impl<'a> Table<'a> {
    fn new(chrom: Option<&'a str>) -> Self {
        Self {
            chrom,
            text: String::new(),
            totals: SummaryTotals::default(),
            annotation: None,
        }
    }

    fn add_window(
        &mut self,
        engine: &WarptileEngine,
        region: &SummaryRegion,
        window: WindowId,
        sites: &SiteBlock,
    ) -> Result<(), CoreError> {
        let annotated = match self.annotation {
            Some((_, Some(window))) if self.chrom.is_some() => window.locate(sites)?,
            _ => Vec::new(),
        };
        let annotated = |index: usize| annotated.get(index).copied().flatten();
        // Counts repeat, so each distinct set is formatted once.
        let (digest, alleles) = (sites.digest(), || sites.alleles());
        let stored = engine.window_summary_of(window, region.class, digest, alleles);
        if let Err(e) = &stored {
            self.totals.unreadable_summaries += 1;
            debug!(
                "stored summary of a window at {}: {e}",
                window.start_pos_0based()
            );
        }
        if let Ok(Some(summary)) = stored {
            let distinct = summary.distinct();
            let mut tails: Vec<Option<String>> = vec![None; distinct.len()];
            for (index, (site, &row)) in sites.labels()?.iter().zip(summary.rows()).enumerate() {
                let row = usize::try_from(row).unwrap_or(usize::MAX);
                if region.range.contains(&site.pos_0based)
                    && let (Some(counts), Some(tail)) = (distinct.get(row), tails.get_mut(row))
                {
                    self.totals.add_row(counts);
                    let tail = tail.get_or_insert_with(|| count_columns(counts));
                    let alleles = [site.ref_bases, site.alt_bases];
                    self.push_line(site.pos_0based, alleles, tail, annotated(index), None);
                }
            }
            return Ok(());
        }
        let sites = sites.sites()?;
        let listed: Vec<AlleleUid> = sites.iter().map(|s| s.allele_uid).collect();
        let rows = engine.query_window_summary(window, &region.range, region.class, &listed)?;
        // Both lists are sorted by position and allele.
        let mut sites = sites.iter().enumerate().peekable();
        let mut tails: HashMap<([u64; SiteCounts::FIELDS], u64), String> = HashMap::new();
        for row in &rows {
            let counts = row.site_counts();
            self.totals.add_row(&counts);
            let key = (row.pos_0based, row.allele_uid);
            while sites
                .next_if(|(_, s)| (s.pos_0based, s.allele_uid) < key)
                .is_some()
            {}
            let same = |(_, s): &(usize, &CohortVariantSite)| (s.pos_0based, s.allele_uid) == key;
            let Some((index, site)) = sites.next_if(same) else {
                self.totals.unresolved += 1;
                self.totals.unresolved_carried += u64::from(row.ac > 0);
                continue;
            };
            let tail = tails
                .entry((counts.counts(), counts.hwe_mid_p.to_bits()))
                .or_insert_with(|| count_columns(&counts));
            let alleles = [&site.ref_bases, &site.alt_bases].map(Vec::as_slice);
            self.push_line(row.pos_0based, alleles, tail, annotated(index), None);
        }
        Ok(())
    }

    /// Adds the alleles of a window for which a filter holds, or all of them without one, with the
    /// counts of the chosen samples.
    fn add_selected(
        &mut self,
        engine: &WarptileEngine,
        (selection, chosen): (Option<&Selection>, Option<&ChosenCounts>),
        contigs: &ContigRegistry,
        input: &WindowInput<'_>,
    ) -> Result<(), CoreError> {
        let labels = input.sites.labels()?;
        // Sites with the entries of their annotation to write if not all.
        let mut sites: Vec<(usize, Option<Vec<usize>>)> = Vec::new();
        let mut counts = None;
        if let Some(selection) = selection {
            let found = selection.select(engine, contigs, input)?;
            self.totals.unknown += u64::try_from(found.unknown.len()).unwrap_or(u64::MAX);
            let selected = found.selected.into_iter();
            sites.extend(selected.map(|s| (s.site, Some(s.entries))));
            counts = found.counts;
        } else {
            let here = labels.iter().zip(0..);
            let here = here.filter(|(label, _)| input.range.contains(&label.pos_0based));
            sites.extend(here.map(|(_, index)| (index, None)));
        }
        let unreadable = counts.as_ref().is_some_and(|c| c.unreadable_summary);
        if sites.is_empty() {
            self.totals.unreadable_summaries += u64::from(unreadable);
            return Ok(());
        }
        let counts = match (chosen, counts) {
            (Some(chosen), _) => {
                self.totals.unreadable_summaries += u64::from(unreadable);
                chosen.of_window(engine, input, sites.iter().map(|(index, _)| *index))?
            }
            (None, Some(counts)) => counts,
            (None, None) => input.counts(engine)?,
        };
        self.totals.unreadable_summaries += u64::from(counts.unreadable_summary);
        let annotated = input.annotation.map(|a| a.locate(input.sites));
        let annotated = annotated.transpose()?.unwrap_or_default();
        for (index, entries) in sites {
            let (Some(site), Some(row)) = (labels.get(index), counts.get(index)) else {
                self.totals.unresolved += 1;
                continue;
            };
            self.totals.add_row(row);
            let alleles = [site.ref_bases, site.alt_bases];
            let annotated = annotated.get(index).copied().flatten();
            self.push_line(
                site.pos_0based,
                alleles,
                &count_columns(row),
                annotated,
                entries.as_deref(),
            );
        }
        Ok(())
    }

    /// `annotated` is the index of the allele in the annotation, and `entries` those to write if not
    /// all.
    fn push_line(
        &mut self,
        pos_0based: u32,
        alleles: [&[u8]; 2],
        tail: &str,
        annotated: Option<usize>,
        entries: Option<&[usize]>,
    ) {
        let Some(chrom) = self.chrom else { return };
        self.text.push_str(chrom);
        push_uint(&mut self.text, u64::from(pos_0based) + 1);
        for bases in alleles {
            self.text.push('\t');
            self.text.push_str(&String::from_utf8_lossy(bases));
        }
        self.text.push_str(tail);
        if let Some((header, window)) = self.annotation {
            header.push_columns(&mut self.text, window, annotated, entries);
        }
        self.text.push('\n');
    }
}

/// The columns from `AC` onwards, each preceded by a tab.
fn count_columns(counts: &SiteCounts) -> String {
    let mut out = String::with_capacity(80);
    push_uint(&mut out, counts.ac);
    push_uint(&mut out, counts.an());
    // Formatting into a `String` cannot fail.
    let _ = write!(out, "\t{}", decimal_text(frequency(counts)));
    push_uint(&mut out, counts.carrier_subjects);
    push_uint(&mut out, counts.hom_alt_subjects);
    if counts.hwe == [0; 3] {
        out.push_str("\tNA");
    } else {
        let _ = write!(out, "\t{:.6e}", counts.hwe_mid_p);
    }
    match counts.inbreeding_f() {
        Some(f) => {
            let _ = write!(out, "\t{f:.6}");
        }
        None => out.push_str("\tNA"),
    }
    push_uint(&mut out, counts.an_non_star);
    push_uint(&mut out, counts.star_ac);
    out
}

fn frequency(counts: &SiteCounts) -> f64 {
    if counts.an() == 0 {
        return 0.0;
    }
    count_to_f64(counts.ac) / count_to_f64(counts.an())
}

/// A number with six decimals, or as many more as six significant digits take, so that one copy in a
/// large cohort, or the effect on a trait in small units, is not written as zero.
pub fn decimal_text(value: f64) -> String {
    let mut decimals = 6_usize;
    let mut limit = 0.1;
    while value != 0.0 && value.abs() < limit {
        decimals += 1;
        limit /= 10.0;
    }
    format!("{value:.decimals$}")
}

/// Appends a tab and a result of a test, in scientific notation if it is a p-value.
pub fn push_value(line: &mut String, value: Option<f64>, is_p: bool) {
    let _ = match value {
        Some(p) if is_p => write!(line, "\t{p:.6e}"),
        Some(value) => write!(line, "\t{}", decimal_text(value)),
        None => write!(line, "\tNA"),
    };
}

/// Exact for every count below 2^53.
fn count_to_f64(value: u64) -> f64 {
    let hi = u32::try_from(value >> 32).unwrap_or(u32::MAX);
    let lo = u32::try_from(value & u64::from(u32::MAX)).unwrap_or(u32::MAX);
    f64::from(hi) * 4_294_967_296.0 + f64::from(lo)
}

/// Appends a tab and `value` in decimal.
fn push_uint(line: &mut String, value: u64) {
    line.push('\t');
    let _ = write!(line, "{value}");
}
