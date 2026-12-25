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
use warptile_core::{CoreError, WindowId};
use warptile_io::encode_uid_hex;

use crate::output::OutputFile;
use crate::store_meta::StoreMeta;
use crate::store_sites::SiteBlock;

const HEADER: &str =
    "CHROM\tPOS\tREF\tALT\tALLELE_UID\tTRAIT\tN\tAC\tAN\tBETA\tSE\tT_STAT\tP\tXTY\n";

const CASE_CONTROL_HEADER: &str = "CHROM\tPOS\tREF\tALT\tALLELE_UID\tTRAIT\tN\tAC\tAN\tBETA\tSE\tZ\tP\t\
     TEST\tN_CASES\tAC_CASES\tAN_CASES\tMISSING_CASES\tN_CONTROLS\tAC_CONTROLS\tAN_CONTROLS\t\
     MISSING_CONTROLS\tP_MISSING\n";

/// Sites returned as JSON when no file is written.
const PREVIEW_LIMIT: usize = 50;

/// Windows evaluated between two writes, per worker thread, for one trait and at least. They bound
/// the rows held in memory, which grow with the number of traits.
const WINDOWS_PER_THREAD: usize = 16;
const MIN_WINDOWS_PER_THREAD: usize = 2;

/// What [`test_region`] found.
#[derive(Default)]
pub struct GwasOutput {
    /// Tested alleles.
    pub sites: usize,
    /// The first alleles, if no file was written.
    pub preview: Vec<serde_json::Value>,
}

/// Tests every allele of `region` and writes one line per allele and trait to `out_path`,
/// ascending by position. Undefined statistics are `NA`; `REF` and `ALT` are `.` when the store
/// does not list the allele.
///
/// # Errors
/// Returns query errors and [`CoreError::Storage`] when the file cannot be written.
pub fn test_region(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    plan: &GwasPlan,
    region: GwasRegion,
    traits: &[String],
    out_path: Option<&Path>,
    case_control: bool,
) -> Result<GwasOutput, CoreError> {
    let mut file = out_path
        .map(|path| Ok::<_, CoreError>((path, OutputFile::create(path)?)))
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
    let windows = engine.gwas_windows(region);
    let per_thread = WINDOWS_PER_THREAD
        .div_ceil(traits.len().max(1))
        .max(MIN_WINDOWS_PER_THREAD);
    let batch = rayon::current_num_threads().saturating_mul(per_thread);
    let mut output = GwasOutput::default();
    let mut unwritten = vec![Part {
        text: if case_control {
            CASE_CONTROL_HEADER.to_owned()
        } else {
            HEADER.to_owned()
        },
        ..Part::default()
    }];
    for windows in windows.chunks(batch.max(1)) {
        let (Some(&first), Some(&last)) = (windows.first(), windows.last()) else {
            continue;
        };
        let labels = labels.read(first, last)?;
        let evaluate = |&window: &WindowId| {
            let chrom = contigs.name_or_fallback(window.contig);
            let sites = engine.gwas_window(plan, region, window)?;
            let mut part = Part {
                sites: sites.len(),
                ..Part::default()
            };
            let limit = out_path.map_or(PREVIEW_LIMIT, |_| usize::MAX);
            let shown = sites.get(..limit).unwrap_or(&sites);
            for_each_labelled(shown, &labels.window(window)?, |site, alleles| {
                if out_path.is_some() {
                    part.push_lines(&chrom, alleles, traits, site);
                } else {
                    part.preview.push(site_json(&chrom, alleles, traits, site));
                }
            })?;
            Ok(part)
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
        for part in &mut unwritten {
            output.sites = output.sites.saturating_add(part.sites);
            output.preview.append(&mut part.preview);
        }
        output.preview.truncate(PREVIEW_LIMIT);
    }
    write(&unwritten)?;
    if let Some((_, writer)) = file {
        writer.commit()?;
    }
    Ok(output)
}

/// Results of one window.
#[derive(Default)]
struct Part {
    sites: usize,
    text: String,
    preview: Vec<serde_json::Value>,
}

impl Part {
    fn push_lines(&mut self, chrom: &str, alleles: Alleles, traits: &[String], site: &GwasSite) {
        let pos = u64::from(site.pos_0based) + 1;
        let [reference, alt] = alleles.map(String::from_utf8_lossy);
        let uid = encode_uid_hex(&site.allele_uid);
        let allele = format!("{chrom}\t{pos}\t{reference}\t{alt}\t{uid}\t");
        for (i, (name, r)) in traits.iter().zip(&site.traits).enumerate() {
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

const fn test_name(test: CaseControlTest) -> &'static str {
    match test {
        CaseControlTest::Undefined => "NA",
        CaseControlTest::Score => "SCORE",
        CaseControlTest::Firth => "FIRTH",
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
) -> serde_json::Value {
    let [reference, alt] = alleles.map(String::from_utf8_lossy);
    let results: Vec<serde_json::Value> = traits
        .iter()
        .zip(&site.traits)
        .enumerate()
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
