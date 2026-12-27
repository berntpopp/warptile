//! Result table of `warptile gwas`.

use std::fmt::Write as _;
use std::io::Write as _;
use std::path::Path;

use rayon::prelude::*;
use serde_json::json;
use warptile_catalog::{
    CaseControlTest, GroupCounts, GwasPlan, GwasRegion, GwasSite, WarptileEngine,
    allele_list_digest,
};
use warptile_core::{ContigId, CoreError, WindowId};
use warptile_io::encode_uid_hex;

use crate::gwas_summary::TestSummary;
use crate::output::TableFile;
use crate::selection::SelectedAlleles;
use crate::store_meta::StoreMeta;
use crate::store_sites::SiteBlock;

const HEADER: &str =
    "CHROM\tPOS\tREF\tALT\tALLELE_UID\tTRAIT\tN\tAC\tAN\tBETA\tSE\tT_STAT\tP\tXTY\n";

const CASE_CONTROL_HEADER: &str = "CHROM\tPOS\tREF\tALT\tALLELE_UID\tTRAIT\tN\tAC\tAN\tBETA\tSE\tZ\tP\t\
     TEST\tN_CASES\tAC_CASES\tAN_CASES\tMISSING_CASES\tN_CONTROLS\tAC_CONTROLS\tAN_CONTROLS\t\
     MISSING_CONTROLS\tP_MISSING\n";

/// Columns of the GWAS catalog in the order that `GWAS-SSF` prescribes.
const SSF_HEADER: &str = "chromosome\tbase_pair_location\teffect_allele\tother_allele\tbeta\t\
     standard_error\teffect_allele_frequency\tp_value\tn\tref_allele\n";

/// Layout of the result table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Layout {
    /// All results of quantitative traits.
    Quantitative,
    /// All results of case-control traits.
    CaseControl,
    /// `GWAS-SSF`, for one trait: alleles with an effect only.
    Ssf,
}

impl Layout {
    const fn header(self) -> &'static str {
        match self {
            Self::Quantitative => HEADER,
            Self::CaseControl => CASE_CONTROL_HEADER,
            Self::Ssf => SSF_HEADER,
        }
    }
}

/// Where results go, and which.
#[derive(Clone, Copy)]
pub struct Results<'a> {
    pub out_path: Option<&'a Path>,
    pub layout: Layout,
    /// Counts all results and says which lines to leave out.
    pub summary: Option<&'a TestSummary<'a>>,
}

/// Sites returned as JSON when no file is written.
const PREVIEW_LIMIT: usize = 50;

/// Windows evaluated between two writes, per worker thread, at first and at least and most. The
/// threads wait for the last of them, so that there should be many.
const FIRST_WINDOWS_PER_THREAD: usize = 4;
const MIN_WINDOWS_PER_THREAD: usize = 2;
const MAX_WINDOWS_PER_THREAD: usize = 256;
/// Bytes of rows between two writes. They depend on the sites per window and on the traits.
const ROWS_BETWEEN_WRITES: usize = 16 << 20;

/// The plan for each contig.
pub enum Plans<'a> {
    One(&'a GwasPlan),
    /// Makes one that depends on the contig.
    ByContig(&'a mut dyn FnMut(ContigId) -> Result<GwasPlan, CoreError>),
}

/// What [`test_region`] found.
#[derive(Default)]
pub struct GwasOutput {
    /// Tested alleles.
    pub sites: usize,
    /// Lines of the file.
    pub written: usize,
    /// The first alleles, if no file was written.
    pub preview: Vec<serde_json::Value>,
}

/// Tests every allele of `region`, or those `selected`, and writes one line per allele and trait to `results.out_path`,
/// ascending by position, compressed if it is called `.gz`. Undefined statistics are `NA`; `REF` and `ALT` are `.` when the store
/// does not list the allele.
///
/// With [`Layout::Ssf`] the `ALT` allele is the effect allele, and alleles that the format cannot
/// express are left out: those without statistics, symbolic ones, and those outside of the
/// chromosomes 1 to 22, X, Y and MT.
///
/// # Errors
/// Returns query errors and [`CoreError::Storage`] when the file cannot be written.
pub fn test_region(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    plans: &mut Plans<'_>,
    (region, selected): (GwasRegion, Option<&SelectedAlleles>),
    traits: &[String],
    results: Results<'_>,
) -> Result<GwasOutput, CoreError> {
    let Results {
        out_path,
        layout,
        summary,
    } = results;
    let mut file = out_path
        .map(|path| Ok::<_, CoreError>((path, TableFile::create(path)?)))
        .transpose()?;
    let mut write = |parts: &[Part]| match &mut file {
        Some((path, writer)) => parts
            .iter()
            .try_for_each(|part| writer.write_all(part.text.as_bytes()))
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", path.display()))),
        None => Ok(()),
    };
    let contigs = meta.contigs.clone();
    let mut labels = meta.region_sites()?;
    let mut windows = engine.gwas_windows(region);
    if let Some(selected) = selected {
        windows.retain(|window| selected.in_window(*window).is_some());
    }
    let threads = rayon::current_num_threads();
    let [mut size, min, max] = [
        FIRST_WINDOWS_PER_THREAD,
        MIN_WINDOWS_PER_THREAD,
        MAX_WINDOWS_PER_THREAD,
    ]
    .map(|windows| threads.saturating_mul(windows).max(1));
    let mut output = GwasOutput::default();
    let mut unwritten = vec![Part {
        text: layout.header().to_owned(),
        ..Part::default()
    }];
    let format = Format {
        layout,
        to_file: out_path.is_some(),
        summary,
    };
    let by_contig = matches!(plans, Plans::ByContig(_));
    let together = |a: &WindowId, b: &WindowId| !by_contig || a.contig == b.contig;
    for windows in windows.chunk_by(together) {
        let Some(contig) = windows.first().map(|w| w.contig) else {
            continue;
        };
        let of_contig;
        let plan = match plans {
            Plans::One(plan) => *plan,
            Plans::ByContig(make) => {
                of_contig = make(contig)?;
                &of_contig
            }
        };
        let mut left = windows;
        while !left.is_empty() {
            let (windows, later) = left.split_at(size.min(left.len()));
            left = later;
            let (Some(&first), Some(&last)) = (windows.first(), windows.last()) else {
                continue;
            };
            let labels = labels.read(first, last)?;
            let evaluate = |&window: &WindowId| {
                let alleles = selected.and_then(|s| s.in_window(window));
                let sites = engine.gwas_window(plan, region, window, alleles)?;
                let labels = labels.window(window)?;
                let chrom = contigs.name_or_fallback(window.contig);
                Part::new(&chrom, &labels, &sites, traits, format)
            };
            // The rows of one batch are written while the next one is evaluated.
            let (written, parts) = rayon::join(
                || write(&unwritten),
                || {
                    windows
                        .par_iter()
                        .map(evaluate)
                        .collect::<Result<Vec<Part>, CoreError>>()
                },
            );
            written?;
            unwritten = parts?;
            let rows: usize = unwritten.iter().map(|part| part.text.len()).sum();
            if rows > ROWS_BETWEEN_WRITES {
                size = (size / 2).max(min);
            } else if rows < ROWS_BETWEEN_WRITES / 2 {
                size = size.saturating_mul(2).min(max);
            }
            for part in &mut unwritten {
                output.sites = output.sites.saturating_add(part.sites);
                output.written = output.written.saturating_add(part.written);
                output.preview.append(&mut part.preview);
            }
            output.preview.truncate(PREVIEW_LIMIT);
        }
    }
    write(&unwritten)?;
    if let Some((_, writer)) = file {
        writer.commit()?;
    }
    Ok(output)
}

#[derive(Clone, Copy)]
struct Format<'a> {
    layout: Layout,
    to_file: bool,
    summary: Option<&'a TestSummary<'a>>,
}

impl Format<'_> {
    fn is_written(&self, p: Option<f64>) -> bool {
        self.summary.is_none_or(|summary| summary.is_written(p))
    }

    fn has_line(&self, site: &GwasSite) -> bool {
        let mut results = site.traits.iter();
        self.summary.is_none() || results.any(|r| self.is_written(r.p_value))
    }
}

/// Results of one window.
#[derive(Default)]
struct Part {
    sites: usize,
    /// Lines of the file.
    written: usize,
    text: String,
    preview: Vec<serde_json::Value>,
}

impl Part {
    fn new(
        chrom: &str,
        labels: &SiteBlock,
        sites: &[GwasSite],
        traits: &[String],
        format: Format<'_>,
    ) -> Result<Self, CoreError> {
        let mut part = Self {
            sites: sites.len(),
            ..Self::default()
        };
        if let Some(summary) = format.summary {
            summary.add(sites);
            if !sites.iter().any(|site| format.has_line(site)) {
                return Ok(part);
            }
        }
        // Of these, the first are enough to fill the preview.
        let limit = if format.to_file || format.summary.is_some() {
            usize::MAX
        } else {
            PREVIEW_LIMIT
        };
        let shown = sites.get(..limit).unwrap_or(sites);
        for_each_labelled(shown, labels, |site, alleles| {
            if !format.has_line(site) {
                return;
            }
            match format {
                Format {
                    layout: Layout::Ssf,
                    ..
                } => part.push_ssf(chrom, alleles, site),
                Format { to_file: true, .. } => {
                    part.push_lines(chrom, alleles, traits, site, format);
                }
                _ if part.preview.len() < PREVIEW_LIMIT => {
                    part.preview
                        .push(site_json(chrom, alleles, traits, site, format));
                }
                _ => {}
            }
        })?;
        Ok(part)
    }

    fn push_lines(
        &mut self,
        chrom: &str,
        alleles: Alleles,
        traits: &[String],
        site: &GwasSite,
        format: Format<'_>,
    ) {
        let pos = u64::from(site.pos_0based) + 1;
        let [reference, alt] = alleles.map(String::from_utf8_lossy);
        let uid = encode_uid_hex(&site.allele_uid);
        let allele = format!("{chrom}\t{pos}\t{reference}\t{alt}\t{uid}\t");
        for (i, (name, r)) in traits.iter().zip(&site.traits).enumerate() {
            if !format.is_written(r.p_value) {
                continue;
            }
            self.written = self.written.saturating_add(1);
            let groups = site.case_control.get(i);
            self.text.push_str(&allele);
            self.text.push_str(name);
            // Formatting into a `String` cannot fail.
            let _ = write!(self.text, "\t{}\t{}\t{}", r.n, r.ac, r.an);
            let statistics = [r.beta, r.se, r.t_stat, r.p_value];
            let last = groups.is_none().then_some(Some(r.xty));
            for value in statistics.into_iter().chain(last) {
                self.text.push('\t');
                match value {
                    Some(v) => push_float(&mut self.text, v),
                    None => self.text.push_str("NA"),
                }
            }
            if let Some(groups) = groups {
                let _ = write!(self.text, "\t{}", test_name(groups.test));
                for g in [groups.cases, groups.controls] {
                    let _ = write!(self.text, "\t{}\t{}\t{}\t{}", g.n, g.ac, g.an, g.missing);
                }
                self.text.push('\t');
                push_float(&mut self.text, groups.missing_p);
            }
            self.text.push('\n');
        }
    }
}

/// Number of a chromosome in `GWAS-SSF`.
fn ssf_chromosome(name: &str) -> Option<u8> {
    match name.strip_prefix("chr").unwrap_or(name) {
        "X" => Some(23),
        "Y" => Some(24),
        "M" | "MT" => Some(25),
        number => number.parse().ok().filter(|n| (1..=22).contains(n)),
    }
}

impl Part {
    fn push_ssf(&mut self, chrom: &str, [reference, alt]: Alleles, site: &GwasSite) {
        let bases = |t: &[u8]| !t.is_empty() && t.iter().all(|b| b"ACGTacgt".contains(b));
        let Some(r) = site.traits.first() else {
            return;
        };
        let (Some(beta), Some(se), Some(p)) = (r.beta, r.se, r.p_value) else {
            return;
        };
        let Some(chromosome) = ssf_chromosome(chrom) else {
            return;
        };
        if !bases(reference) || !bases(alt) || r.an == 0 {
            return;
        }
        let pos = u64::from(site.pos_0based) + 1;
        let [reference, alt] = [reference, alt].map(String::from_utf8_lossy);
        // Formatting into a `String` cannot fail.
        let _ = write!(self.text, "{chromosome}\t{pos}\t{alt}\t{reference}");
        #[allow(clippy::cast_precision_loss)]
        let frequency = r.ac as f64 / r.an as f64;
        for value in [beta, se, frequency, p] {
            self.text.push('\t');
            push_float(&mut self.text, value);
        }
        // The other allele is that of the reference genome.
        let _ = writeln!(self.text, "\t{}\tOA", r.n);
        self.written = self.written.saturating_add(1);
    }
}

const fn test_name(test: CaseControlTest) -> &'static str {
    match test {
        CaseControlTest::Undefined => "NA",
        CaseControlTest::Score => "SCORE",
        CaseControlTest::Firth => "FIRTH",
        CaseControlTest::ApproximateFirth => "FIRTH_APPROX",
    }
}

/// Appends `value` with the fewest digits that give the same number, without an exponent. This is
/// also what `{value}` prints, but if two such texts are equally close, the last digit can differ.
fn push_float(out: &mut String, value: f64) {
    let mut buffer = zmij::Buffer::new();
    let short = buffer.format(value);
    if value.is_finite() && !short.contains('e') {
        out.push_str(short.strip_suffix(".0").unwrap_or(short));
    } else {
        let _ = write!(out, "{value}");
    }
}

/// `REF` and `ALT` of an allele.
type Alleles<'a> = [&'a [u8]; 2];

/// Calls `visit` for each of `sites`, tested in one window, with its alleles from `labels`.
fn for_each_labelled(
    sites: &[GwasSite],
    labels: &SiteBlock,
    mut visit: impl FnMut(&GwasSite, Alleles),
) -> Result<(), CoreError> {
    if allele_list_digest(sites.iter().map(|s| &s.allele_uid)) == *labels.digest() {
        for (site, label) in sites.iter().zip(&labels.labels()?) {
            visit(site, [label.ref_bases, label.alt_bases]);
        }
        return Ok(());
    }
    // Both lists are sorted by position and allele.
    let labels = labels.sites()?;
    let mut labels = labels.iter().peekable();
    for site in sites {
        let key = (site.pos_0based, site.allele_uid);
        while labels
            .next_if(|l| (l.pos_0based, l.allele_uid) < key)
            .is_some()
        {}
        match labels.next_if(|l| (l.pos_0based, l.allele_uid) == key) {
            Some(label) => visit(site, [&label.ref_bases, &label.alt_bases]),
            None => visit(site, [b".", b"."]),
        }
    }
    Ok(())
}

fn site_json(
    chrom: &str,
    alleles: Alleles,
    traits: &[String],
    site: &GwasSite,
    format: Format<'_>,
) -> serde_json::Value {
    let [reference, alt] = alleles.map(String::from_utf8_lossy);
    let results: Vec<serde_json::Value> = traits
        .iter()
        .zip(&site.traits)
        .enumerate()
        .filter(|(_, (_, r))| format.is_written(r.p_value))
        .map(|(i, (name, r))| {
            let mut out = json!({
                "trait": name, "n": r.n, "ac": r.ac, "an": r.an, "beta": r.beta, "se": r.se,
                "t_stat": r.t_stat, "p_value": r.p_value, "xty": r.xty,
            });
            if let (Some(groups), Some(map)) = (site.case_control.get(i), out.as_object_mut()) {
                let group = |g: GroupCounts| {
                    json!({ "n": g.n, "ac": g.ac, "an": g.an, "missing": g.missing })
                };
                map.insert("test".to_owned(), json!(test_name(groups.test)));
                map.insert("cases".to_owned(), group(groups.cases));
                map.insert("controls".to_owned(), group(groups.controls));
                map.insert("p_missing".to_owned(), json!(groups.missing_p));
            }
            out
        })
        .collect();
    json!({
        "contig": chrom,
        "pos_0based": site.pos_0based,
        "pos_1based": site.pos_0based.saturating_add(1),
        "ref": reference,
        "alt": alt,
        "allele_uid": encode_uid_hex(&site.allele_uid),
        "results": results,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn floats_are_written_exactly_and_as_short_as_display_prints_them() {
        let special = [
            0.0,
            -0.0,
            1.0,
            -1.0,
            0.1,
            1e-5,
            1.5e-5,
            1e-4,
            1e15,
            1e16,
            1e17,
            123_456_789.125,
            f64::MAX,
            f64::MIN_POSITIVE,
            5e-324,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ];
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut random = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        // Any bit pattern, and numbers of the size that statistics have.
        let any: Vec<f64> = (0..50_000).map(|_| f64::from_bits(random())).collect();
        let sizes: Vec<f64> = (0..50_000_u32).map(|i| f64::from(i * 7_919)).collect();
        let usual = sizes.iter().map(|v| v / 1_234_567.0 - 60.0);
        let small = sizes.iter().map(|v| v * 1.7e-12);
        let values = special.into_iter().chain(any.iter().copied());
        for value in values.chain(usual).chain(small) {
            let mut text = String::new();
            push_float(&mut text, value);
            let display = value.to_string();
            if value.is_finite() {
                let read = text.parse::<f64>().map(f64::to_bits);
                assert_eq!(read, Ok(value.to_bits()), "{text}");
                assert_eq!(text.len(), display.len(), "{text} {display}");
            } else {
                assert_eq!(text, display);
            }
        }
    }
}
