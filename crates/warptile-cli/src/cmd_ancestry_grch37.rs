//! `GRCh37` (`b37`/`hg19`) coordinate harmonization and `chr`-prefix normalization for
//! `warptile ancestry` reference loading (enabling parity with `somalier` / `peddy` on both
//! `GRCh37` `1..22` and `hg19` `chr1..chr22` exome/array stores).

use std::path::Path;

use warptile_catalog::{PcaLoadings, WarptileEngine};
use warptile_core::CoreError;

use crate::analytics_input::{Found, find_named};
use crate::cmd_relatedness::read;
use crate::pca_loadings::Fitted;
use crate::store_meta::StoreMeta;
use crate::store_open::coord_system_of;

const VERSION: &str = "##warptile-pca-loadings=1";
const COORDINATES: &str = "##coordinates=";
const PEOPLE: &str = "##people=";
const ALLELES: &str = "##alleles=";
const TOTAL: &str = "##sum-of-all-eigenvalues=";
const EIGENVALUES: &str = "##eigenvalues=";

fn bad(path: &Path, what: &str) -> CoreError {
    CoreError::Codec(format!("{}: {what}", path.display()))
}

/// Canonicalizes human genome build aliases so `GRCh37`/`hg19`/`b37` match each other and
/// `GRCh38`/`hg38` match each other, while refusing incompatible coordinate builds.
#[must_use]
pub fn canonical_build(raw: &str) -> &str {
    let trimmed = raw.trim();
    if trimmed.eq_ignore_ascii_case("grch37")
        || trimmed.eq_ignore_ascii_case("hg19")
        || trimmed.eq_ignore_ascii_case("b37")
        || trimmed.to_ascii_lowercase().starts_with("grch37.")
    {
        "GRCh37"
    } else if trimmed.eq_ignore_ascii_case("grch38")
        || trimmed.eq_ignore_ascii_case("hg38")
        || trimmed.to_ascii_lowercase().starts_with("grch38.")
    {
        "GRCh38"
    } else {
        trimmed
    }
}

/// Maps a reference contig name (`chr1` or `1`) to the naming convention used by `meta.contigs`.
fn harmonize_contig(name: &str, meta: &StoreMeta) -> String {
    if meta.contigs.id_of(name).is_some() {
        return name.to_owned();
    }
    if let Some(stripped) = name.strip_prefix("chr")
        && meta.contigs.id_of(stripped).is_some()
    {
        return stripped.to_owned();
    }
    let with_chr = format!("chr{name}");
    if meta.contigs.id_of(&with_chr).is_some() {
        return with_chr;
    }
    name.to_owned()
}

fn header<'a>(text: &'a str, name: &str) -> Option<&'a str> {
    let mut lines = text.lines().take_while(|line| line.starts_with('#'));
    lines.find_map(|line| line.strip_prefix(name))
}

fn rows(text: &str) -> impl Iterator<Item = (usize, Vec<&str>)> {
    let lines = text.lines().enumerate();
    let lines = lines.filter(|(_, line)| !line.starts_with('#') && !line.trim().is_empty());
    let lines = lines.map(|(nth, line)| (nth.saturating_add(1), line.split('\t').collect()));
    lines.filter(|(_, columns): &(usize, Vec<&str>)| columns.first() != Some(&"CHROM"))
}

struct Line {
    chrom: String,
    pos: String,
    ref_b: String,
    alt_b: String,
    frequency: f64,
    values: Vec<f64>,
}

impl Line {
    fn turn(&mut self) {
        self.frequency = 1.0 - self.frequency;
        for v in &mut self.values {
            *v = -*v;
        }
    }
}

/// Reads PCA loadings with GRCh37/GRCh38 build-alias equivalence (`GRCh37`=`hg19`=`b37`,
/// `GRCh38`=`hg38`) and `chr`-prefix harmonization (`1` <-> `chr1`) against `meta.contigs`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on malformed files or incompatible genome builds.
#[expect(
    clippy::too_many_lines,
    reason = "PCA loadings parser with build/contig harmonization"
)]
pub fn read_loadings_harmonized(
    path: &Path,
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<Fitted, CoreError> {
    let text = read(path)?;
    if text.lines().next() != Some(VERSION) {
        return Err(bad(
            path,
            "no loadings of `warptile pca --loadings`, or of a newer version",
        ));
    }
    let hdr = |name: &str| header(&text, name).ok_or_else(|| bad(path, &format!("no line {name}")));
    let (theirs, ours) = (hdr(COORDINATES)?, coord_system_of(engine));
    if canonical_build(theirs) != canonical_build(ours) {
        return Err(bad(
            path,
            &format!("the positions are those of {theirs}, and the store has {ours}"),
        ));
    }
    let number = |text: &str| {
        text.parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .ok_or_else(|| bad(path, &format!("{text:?} is no number")))
    };
    let count = |name: &str| {
        hdr(name)?
            .parse::<usize>()
            .map_err(|_| bad(path, &format!("no number after {name}")))
    };
    let eigenvalues = hdr(EIGENVALUES)?
        .split(',')
        .map(number)
        .collect::<Result<Vec<f64>, _>>()?;
    let mut lines: Vec<Line> = Vec::new();
    for (nth, columns) in rows(&text) {
        let wrong = || bad(path, &format!("line {nth} is malformed"));
        let (allele, values) = columns.split_first_chunk::<4>().ok_or_else(wrong)?;
        let (&[counted, frequency], values) = values.split_first_chunk().ok_or_else(wrong)?;
        let [chrom_raw, pos, reference, alt] = *allele;
        let mut line = Line {
            chrom: harmonize_contig(chrom_raw, meta),
            pos: pos.to_owned(),
            ref_b: reference.to_owned(),
            alt_b: alt.to_owned(),
            frequency: number(frequency)?,
            values: values
                .iter()
                .map(|value| number(value))
                .collect::<Result<_, _>>()?,
        };
        let is_known = counted == alt || counted == reference;
        let varies = line.frequency > 0.0 && line.frequency < 1.0;
        if !is_known || !varies || reference == alt || values.len() != eigenvalues.len() {
            return Err(wrong());
        }
        if counted == reference {
            line.turn();
        }
        lines.push(line);
    }
    if lines.is_empty() || lines.len() != count(ALLELES)? || eigenvalues.iter().any(|v| *v <= 0.0) {
        return Err(bad(
            path,
            "not as many alleles as its header says, or eigenvalues that are not above 0",
        ));
    }
    let mut out = Fitted {
        loadings: PcaLoadings {
            count: lines.len(),
            people: count(PEOPLE)?,
            total: number(hdr(TOTAL)?)?,
            eigenvalues,
            ..PcaLoadings::default()
        },
        listed: 0,
        swapped: 0,
    };
    let as_named: Vec<[&str; 4]> = lines
        .iter()
        .map(|l| {
            [
                l.chrom.as_str(),
                l.pos.as_str(),
                l.ref_b.as_str(),
                l.alt_b.as_str(),
            ]
        })
        .collect();
    let turned: Vec<[&str; 4]> = lines
        .iter()
        .map(|l| {
            [
                l.chrom.as_str(),
                l.pos.as_str(),
                l.alt_b.as_str(),
                l.ref_b.as_str(),
            ]
        })
        .collect();
    let found = find_named(&as_named, meta)?;
    let found: Vec<(Found, Found)> = found.into_iter().zip(find_named(&turned, meta)?).collect();
    let is_swapped = |(here, turned): &(Found, Found)| !here.1 && turned.1;
    out.swapped = found.iter().filter(|f| is_swapped(f)).count();
    for (mut line, pair) in lines.into_iter().zip(found) {
        let ((uid, is_listed), (other, _)) = pair;
        out.listed = out
            .listed
            .saturating_add(usize::from(is_listed || is_swapped(&pair)));
        let uid = if is_swapped(&pair) {
            line.turn();
            other
        } else {
            uid.filter(|_| is_listed || out.swapped == 0)
        };
        if let Some(uid) = uid {
            out.loadings.alleles.push(uid);
            out.loadings.frequencies.push(line.frequency);
            out.loadings.values.extend(line.values);
        }
    }
    Ok(out)
}
