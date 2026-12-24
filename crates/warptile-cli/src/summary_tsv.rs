//! Per-allele cohort summary table of `warptile query --mode summary`.

use std::collections::{BTreeSet, HashMap};
use std::fmt::Write as _;
use std::io::Write as _;
use std::ops::Range;
use std::path::Path;

use rayon::prelude::*;
use warptile_catalog::{RegionSiteSummary, WarptileEngine};
use warptile_core::{AlleleUid, ContigId, CoreError, VariantClass, WindowId};
use warptile_io::CohortVariantSite;

use crate::output::OutputFile;
use crate::store_meta::StoreMeta;

/// Column names. `AN` is the VCF allele number, which includes `*` alleles; `AN_NON_STAR` and
/// `STAR_AC` split it.
const HEADER: &str = "CHROM\tPOS\tREF\tALT\tAC\tAN\tAF\tCARRIERS\tHOM_ALT\tHWE_MID_P\tINBREEDING_F\tAN_NON_STAR\tSTAR_AC\n";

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
}

impl SummaryTotals {
    fn add_row(&mut self, row: &RegionSiteSummary) {
        self.add(&Self {
            sites: 1,
            ac: row.ac,
            an: row.an_total_with_star,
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
/// `HWE_MID_P` and `INBREEDING_F` are `NA` when no subject qualifies for the test.
///
/// # Errors
/// Returns query errors and [`CoreError::Storage`] when the file cannot be written.
pub fn summarize_region(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    region: &SummaryRegion,
    out_path: Option<&Path>,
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
    write(HEADER)?;
    let sites = meta.sites_in(region.contig, &region.range);
    let windows: BTreeSet<WindowId> = engine
        .region_windows(region.contig, &region.range)
        .into_iter()
        .chain(sites.iter().map(window_of))
        .collect();
    let windows: Vec<WindowId> = windows.into_iter().collect();
    let chrom = meta.contigs.name_or_fallback(region.contig);
    let batch = rayon::current_num_threads().saturating_mul(WINDOWS_PER_THREAD);
    let mut totals = SummaryTotals::default();
    for windows in windows.chunks(batch.max(1)) {
        let parts: Vec<(String, SummaryTotals)> = windows
            .par_iter()
            .map(|&window| {
                let lo = sites.partition_point(|s| window_of(s) < window);
                let hi = sites.partition_point(|s| window_of(s) <= window);
                let listed = sites.get(lo..hi).unwrap_or_default();
                let rows = window_rows(engine, region, window, listed)?;
                Ok(format_window(&chrom, listed, &rows, out_path.is_some()))
            })
            .collect::<Result<_, CoreError>>()?;
        for (text, part) in &parts {
            write(text)?;
            totals.add(part);
        }
    }
    if let Some((_, writer)) = output {
        writer.commit()?;
    }
    Ok(totals)
}

fn window_of(site: &CohortVariantSite) -> WindowId {
    WindowId::from_linear_pos(site.contig, site.pos_0based).0
}

/// Rows of the alleles in the data plus those of `listed` that nobody carries, by position.
fn window_rows(
    engine: &WarptileEngine,
    region: &SummaryRegion,
    window: WindowId,
    listed: &[CohortVariantSite],
) -> Result<Vec<RegionSiteSummary>, CoreError> {
    let summary =
        |alleles| engine.query_window_summary(window, &region.range, region.class, alleles);
    let mut rows = summary(None)?;
    // Both lists are sorted by position and allele.
    let mut known = rows.iter().map(|r| (r.pos_0based, r.allele_uid)).peekable();
    let uncarried: BTreeSet<AlleleUid> = listed
        .iter()
        .filter(|site| {
            let key = (site.pos_0based, site.allele_uid);
            while known.next_if(|k| *k < key).is_some() {}
            known.peek() != Some(&key)
        })
        .map(|site| site.allele_uid)
        .collect();
    if !uncarried.is_empty() {
        rows.extend(summary(Some(&uncarried))?);
        rows.sort_unstable_by_key(|r| (r.pos_0based, r.allele_uid));
    }
    Ok(rows)
}

fn format_window(
    chrom: &str,
    mut sites: &[CohortVariantSite],
    rows: &[RegionSiteSummary],
    want_text: bool,
) -> (String, SummaryTotals) {
    let mut totals = SummaryTotals::default();
    let mut text = String::new();
    // Most alleles are rare, so the same counts recur many times.
    let mut tails: HashMap<[u64; 9], String> = HashMap::new();
    for row in rows {
        totals.add_row(row);
        let key = (row.pos_0based, row.allele_uid);
        while let Some((first, rest)) = sites.split_first()
            && (first.pos_0based, first.allele_uid) < key
        {
            sites = rest;
        }
        let Some(site) = sites
            .first()
            .filter(|s| (s.pos_0based, s.allele_uid) == key)
        else {
            totals.unresolved += 1;
            totals.unresolved_carried += u64::from(row.ac > 0);
            continue;
        };
        if !want_text {
            continue;
        }
        text.push_str(chrom);
        push_uint(&mut text, u64::from(row.pos_0based) + 1);
        text.push('\t');
        text.push_str(&String::from_utf8_lossy(&site.ref_bases));
        text.push('\t');
        text.push_str(&String::from_utf8_lossy(&site.alt_bases));
        text.push_str(
            tails
                .entry(count_key(row))
                .or_insert_with(|| count_columns(row)),
        );
        text.push('\n');
    }
    (text, totals)
}

/// Every count of `row`; the statistics are functions of them.
const fn count_key(row: &RegionSiteSummary) -> [u64; 9] {
    [
        row.ac,
        row.an_total_with_star,
        row.carrier_subjects,
        row.hom_alt_subjects,
        row.hwe_hom_ref,
        row.hwe_het,
        row.hwe_hom_alt,
        row.an_non_star,
        row.star_ac,
    ]
}

/// The columns from `AC` onwards, each preceded by a tab.
fn count_columns(row: &RegionSiteSummary) -> String {
    let mut out = String::with_capacity(80);
    push_uint(&mut out, row.ac);
    push_uint(&mut out, row.an_total_with_star);
    // Formatting into a `String` cannot fail.
    let _ = write!(out, "\t{:.6}", frequency(row));
    push_uint(&mut out, row.carrier_subjects);
    push_uint(&mut out, row.hom_alt_subjects);
    if row.hwe_hom_ref + row.hwe_het + row.hwe_hom_alt == 0 {
        out.push_str("\tNA");
    } else {
        let _ = write!(out, "\t{:.6e}", row.hwe_mid_p);
    }
    match row.inbreeding_f {
        Some(f) => {
            let _ = write!(out, "\t{f:.6}");
        }
        None => out.push_str("\tNA"),
    }
    push_uint(&mut out, row.an_non_star);
    push_uint(&mut out, row.star_ac);
    out
}

fn frequency(row: &RegionSiteSummary) -> f64 {
    if row.an_total_with_star == 0 {
        return 0.0;
    }
    count_to_f64(row.ac) / count_to_f64(row.an_total_with_star)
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
