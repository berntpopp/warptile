//! Per-allele cohort summary table of `warptile query --mode summary`.

use std::collections::{BTreeSet, HashMap};
use std::fmt::Write as _;
use std::io::Write as _;
use std::ops::Range;
use std::path::Path;

use rayon::prelude::*;
use tracing::{debug, warn};
use warptile_catalog::{SiteCounts, WarptileEngine};
use warptile_core::{AlleleUid, ContigId, CoreError, VariantClass, WindowId};
use warptile_io::CohortVariantSite;

use crate::annotation_layer::{AnnotationLayer, LayerHeader, LayerWindow};
use crate::output::OutputFile;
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

/// Summarizes every allele of `region`, whether or not anybody carries it, and writes one row per
/// allele to `out_path`, sorted by position.
///
/// Columns of the annotation `layer` follow if there is one.
///
/// `HWE_MID_P` and `INBREEDING_F` are `NA` when no subject qualifies for the test.
///
/// # Errors
/// Returns query errors and [`CoreError::Storage`] when the file cannot be written.
pub fn summarize_region(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    region: &SummaryRegion,
    out_path: Option<&Path>,
    mut layer: Option<AnnotationLayer>,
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
    let chrom = meta.contigs.name_or_fallback(region.contig);
    let mut sites = meta.region_sites()?;
    let windows: BTreeSet<WindowId> = engine
        .region_windows(region.contig, &region.range)
        .into_iter()
        .chain(sites.windows(region.contig, &region.range))
        .collect();
    let windows: Vec<WindowId> = windows.into_iter().collect();
    let batch = rayon::current_num_threads().saturating_mul(WINDOWS_PER_THREAD);
    let mut totals = SummaryTotals::default();
    for windows in windows.chunks(batch.max(1)) {
        let (Some(&first), Some(&last)) = (windows.first(), windows.last()) else {
            continue;
        };
        let sites = sites.read(first, last)?;
        let annotation = match &mut layer {
            Some(layer) => layer.load(first, last)?,
            None => Vec::new(),
        };
        let header = layer.as_ref().map(|l| &l.header);
        let parts: Vec<Table> = windows
            .par_iter()
            .map(|&window| {
                let known = annotation.iter().find(|(id, _)| *id == window);
                let mut table = Table::new(out_path.map(|_| chrom.as_str()));
                table.annotation = header.map(|header| (header, known.map(|(_, w)| w)));
                table.add_window(engine, region, window, &sites.window(window)?)?;
                Ok(table)
            })
            .collect::<Result<_, CoreError>>()?;
        for part in &parts {
            write(&part.text)?;
            totals.add(&part.totals);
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
        let stored = engine.window_summary(window, region.class);
        if let Err(e) = &stored {
            self.totals.unreadable_summaries += 1;
            debug!(
                "stored summary of a window at {}: {e}",
                window.start_pos_0based()
            );
        }
        if let Ok(Some(summary)) = stored
            && summary.covers(sites.digest())
        {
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
                    self.push_line(site.pos_0based, alleles, tail, annotated(index));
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
            self.push_line(row.pos_0based, alleles, tail, annotated(index));
        }
        Ok(())
    }

    /// `annotated` is the index of the allele in the annotation.
    fn push_line(
        &mut self,
        pos_0based: u32,
        alleles: [&[u8]; 2],
        tail: &str,
        annotated: Option<usize>,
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
            header.push_columns(&mut self.text, window, annotated);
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
    let _ = write!(out, "\t{:.6}", frequency(counts));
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
