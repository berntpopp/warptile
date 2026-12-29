//! Files of alleles and of what they add to principal components, see `docs/spec/pca-loadings-v1.md`.

use std::collections::HashMap;
use std::fmt::Write as _;
use std::path::Path;

use warptile_analytics::{AllelesByWindow, PcaLoadings, allele_window};
use warptile_catalog::WarptileEngine;
use warptile_core::{AlleleUid, CoreError, assembly_names};

use crate::analytics_input::{Found, find_named};
use crate::cmd_ld::for_each_name;
use crate::cmd_relatedness::{read, write_file};
use crate::store_meta::StoreMeta;
use crate::store_open::coord_system_of;

const VERSION: &str = "##warptile-pca-loadings=1";
const COORDINATES: &str = "##coordinates=";
const PEOPLE: &str = "##people=";
const ALLELES: &str = "##alleles=";
const TOTAL: &str = "##sum-of-all-eigenvalues=";
const EIGENVALUES: &str = "##eigenvalues=";
/// Names of the labels of the reference people, and a line for each with name, labels and scores.
const LABELS: &str = "##reference-labels=";
const REFERENCE: &str = "##reference=";
/// How the alleles were chosen, in the files of `ld` and in loadings.
pub const CHOICE: &str = "##alleles-chosen-by=";

fn bad(path: &Path, what: &str) -> CoreError {
    CoreError::Codec(format!("{}: {what}", path.display()))
}

/// Alleles by the window that has their genotypes.
pub fn by_window<'a>(alleles: impl IntoIterator<Item = &'a AlleleUid>) -> AllelesByWindow {
    let mut out = AllelesByWindow::new();
    for uid in alleles {
        if let Some(window) = allele_window(uid) {
            out.entry(window).or_default().insert(*uid);
        }
    }
    out
}

/// The columns of the lines of a table, without comments and the line with the names of the columns.
fn rows(text: &str) -> impl Iterator<Item = (usize, Vec<&str>)> {
    let lines = text.lines().enumerate();
    let lines = lines.filter(|(_, line)| !line.starts_with('#') && !line.trim().is_empty());
    let lines = lines.map(|(nth, line)| (nth.saturating_add(1), line.split('\t').collect()));
    lines.filter(|(_, columns): &(usize, Vec<&str>)| columns.first() != Some(&"CHROM"))
}

/// The alleles of a table whose first columns are `CHROM`, `POS`, `REF` and `ALT`.
///
/// # Errors
/// Returns read errors, [`CoreError::Codec`] on a malformed file, and [`CoreError::NotFound`] if the store
/// does not have an allele.
pub fn read_alleles(path: &Path, meta: &mut StoreMeta) -> Result<AllelesByWindow, CoreError> {
    let text = read(path)?;
    let mut named: Vec<[&str; 4]> = Vec::new();
    for (line, columns) in rows(&text) {
        let columns = columns.first_chunk::<4>();
        let what = || format!("line {line} does not have CHROM, POS, REF and ALT");
        named.push(*columns.ok_or_else(|| bad(path, &what()))?);
    }
    let found = find_named(&named, meta)?;
    let mut alleles = Vec::with_capacity(found.len());
    for (name, (uid, is_known)) in named.iter().zip(found) {
        let uid = uid.filter(|_| is_known);
        let what = || CoreError::NotFound(format!("allele {}", name.join(":")));
        alleles.push(uid.ok_or_else(what)?);
    }
    if alleles.is_empty() {
        return Err(bad(path, "no alleles"));
    }
    Ok(by_window(&alleles))
}

/// The value of a line of the header.
fn header<'a>(text: &'a str, name: &str) -> Option<&'a str> {
    let mut lines = text.lines().take_while(|line| line.starts_with('#'));
    lines.find_map(|line| line.strip_prefix(name))
}

/// How the alleles in a file were chosen, as far as it says so.
///
/// # Errors
/// Returns read errors.
pub fn choice_of(path: &Path) -> Result<String, CoreError> {
    let text = read(path)?;
    Ok(header(&text, CHOICE)
        .unwrap_or("a list of the user")
        .to_owned())
}

/// People that the components were calculated from, with labels.
#[derive(Debug, Default)]
pub struct Reference {
    /// Names of the labels, from the widest group to the narrowest.
    pub labels: Vec<String>,
    pub people: Vec<ReferencePerson>,
}

#[derive(Debug)]
pub struct ReferencePerson {
    pub name: String,
    /// One for each of [`Reference::labels`].
    pub groups: Vec<String>,
    pub scores: Vec<f64>,
}

impl Reference {
    fn header(&self) -> String {
        if self.people.is_empty() {
            return String::new();
        }
        let mut text = format!("{LABELS}{}\n", self.labels.join("\t"));
        for person in &self.people {
            // Formatting into a `String` cannot fail.
            let _ = write!(
                text,
                "{REFERENCE}{}\t{}",
                person.name,
                person.groups.join("\t")
            );
            for score in &person.scores {
                let _ = write!(text, "\t{score:.7e}");
            }
            text.push('\n');
        }
        text
    }
}

/// The reference people of a file of loadings.
///
/// # Errors
/// Returns read errors, and [`CoreError::Codec`] if there are none or on a malformed line.
pub fn read_reference(path: &Path) -> Result<Reference, CoreError> {
    let text = read(path)?;
    let labels = header(&text, LABELS).ok_or_else(|| {
        bad(
            path,
            "no reference people: write the file with `warptile pca --labels`",
        )
    })?;
    let labels: Vec<String> = labels.split('\t').map(ToOwned::to_owned).collect();
    let width = header(&text, EIGENVALUES).map_or(0, |values| values.split(',').count());
    let lines = text.lines().take_while(|line| line.starts_with('#'));
    let mut people = Vec::new();
    for line in lines.filter_map(|line| line.strip_prefix(REFERENCE)) {
        let mut columns = line.split('\t').map(ToOwned::to_owned);
        let name = columns.next().unwrap_or_default();
        let groups: Vec<String> = columns.by_ref().take(labels.len()).collect();
        let scores = columns.map(|score| score.parse::<f64>().ok().filter(|v| v.is_finite()));
        let scores: Option<Vec<f64>> = scores.collect();
        let scores = scores.filter(|scores| scores.len() == width && groups.len() == labels.len());
        let wrong = || {
            bad(
                path,
                &format!("the line of the reference person {name:?} is malformed"),
            )
        };
        people.push(ReferencePerson {
            scores: scores.ok_or_else(wrong)?,
            name,
            groups,
        });
    }
    Ok(Reference { labels, people })
}

/// Writes loadings. `choice` says how the alleles were chosen.
///
/// # Errors
/// Returns write errors and those of the site index.
pub fn write(
    path: &Path,
    loadings: &PcaLoadings,
    choice: &str,
    reference: &Reference,
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<(), CoreError> {
    let width = loadings.eigenvalues.len();
    let eigenvalues: Vec<String> = loadings.eigenvalues.iter().map(f64::to_string).collect();
    let mut text = format!(
        "{VERSION}\n{COORDINATES}{}\n{PEOPLE}{}\n{ALLELES}{}\n{CHOICE}{choice}\n{TOTAL}{}\n{EIGENVALUES}{}\n{}\
         CHROM\tPOS\tREF\tALT\tCOUNTED\tFREQUENCY",
        coord_system_of(engine),
        loadings.people,
        loadings.count,
        loadings.total,
        eigenvalues.join(","),
        reference.header()
    );
    for nth in 1..=width {
        // Formatting into a `String` cannot fail.
        let _ = write!(text, "\tPC{nth}");
    }
    text.push('\n');
    let rows = loadings.frequencies.iter();
    let rows = rows.zip(loadings.values.chunks_exact(width.max(1)));
    let rows: HashMap<&AlleleUid, _> = loadings.alleles.iter().zip(rows).collect();
    for_each_name(&by_window(&loadings.alleles), meta, |uid, name| {
        let Some((frequency, values)) = rows.get(uid) else {
            return;
        };
        let alt = name.rsplit('\t').next().unwrap_or_default();
        let _ = write!(text, "{name}\t{alt}\t{frequency}");
        for value in *values {
            let _ = write!(text, "\t{value:.7e}");
        }
        text.push('\n');
    })?;
    write_file(path, &text)
}

/// Loadings for the alleles of a store.
pub struct Fitted {
    /// Those of the file that the store can have.
    pub loadings: PcaLoadings,
    /// Alleles that the store lists.
    pub listed: usize,
    /// Those among them that it has with `REF` and `ALT` the other way round.
    pub swapped: usize,
}

/// A line of the table of loadings.
struct Line<'a> {
    chrom: String,
    allele: [&'a str; 4],
    frequency: f64,
    values: Vec<f64>,
}

impl Line<'_> {
    /// Counts the other allele from now on.
    fn turn(&mut self) {
        self.frequency = 1.0 - self.frequency;
        self.values.iter_mut().for_each(|value| *value = -*value);
    }
}

/// Whether two coordinate-system names denote the same human assembly (e.g. `GRCh37`/`hg19`/`b37`
/// or `GRCh38`/`hg38`).
fn same_assembly(a: &str, b: &str) -> bool {
    if a == b {
        return true;
    }
    let names = assembly_names(a);
    !names.is_empty() && names == assembly_names(b)
}

/// Harmonizes `chr1` <-> `1` against `meta.contigs` so `GRCh37` (`1..22`) and `hg19` (`chr1..chr22`)
/// references match stores using either contig prefix convention.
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

/// Reads loadings and finds their alleles in a store, which does not have to list all.
///
/// # Errors
/// Returns read errors, and [`CoreError::Codec`] on a malformed file or one for other coordinates.
pub fn read_loadings(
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
    let header =
        |name: &str| header(&text, name).ok_or_else(|| bad(path, &format!("no line {name}")));
    let (theirs, ours) = (header(COORDINATES)?, coord_system_of(engine));
    if !same_assembly(theirs, ours) {
        return Err(bad(
            path,
            &format!("the positions are those of {theirs}, and the store has {ours}"),
        ));
    }
    let number = |text: &str| {
        let value = text.parse::<f64>().ok().filter(|v| v.is_finite());
        value.ok_or_else(|| bad(path, &format!("{text:?} is no number")))
    };
    let count = |name: &str| {
        let value = header(name)?.parse::<usize>();
        value.map_err(|_| bad(path, &format!("no number after {name}")))
    };
    let eigenvalues = header(EIGENVALUES)?.split(',').map(number);
    let eigenvalues = eigenvalues.collect::<Result<Vec<f64>, _>>()?;
    let mut lines: Vec<Line<'_>> = Vec::new();
    for (nth, columns) in rows(&text) {
        let wrong = || bad(path, &format!("line {nth} is malformed"));
        let (allele, values) = columns.split_first_chunk::<4>().ok_or_else(wrong)?;
        let (&[counted, frequency], values) = values.split_first_chunk().ok_or_else(wrong)?;
        let [chrom_raw, _, reference, alt] = *allele;
        let mut line = Line {
            chrom: harmonize_contig(chrom_raw, meta),
            allele: *allele,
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
    // A file that was cut off must not pass for one with fewer alleles.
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
            total: number(header(TOTAL)?)?,
            eigenvalues,
            ..PcaLoadings::default()
        },
        listed: 0,
        swapped: 0,
    };
    let as_named: Vec<[&str; 4]> = lines
        .iter()
        .map(|l| [l.chrom.as_str(), l.allele[1], l.allele[2], l.allele[3]])
        .collect();
    let turned: Vec<[&str; 4]> = lines
        .iter()
        .map(|l| [l.chrom.as_str(), l.allele[1], l.allele[3], l.allele[2]])
        .collect();
    let found = find_named(&as_named, meta)?;
    let found: Vec<_> = found.into_iter().zip(find_named(&turned, meta)?).collect();
    let is_swapped = |(here, turned): &(Found, Found)| !here.1 && turned.1;
    out.swapped = found.iter().filter(|found| is_swapped(found)).count();
    for (mut line, found) in lines.into_iter().zip(found) {
        let ((uid, is_listed), (other, _)) = found;
        out.listed = out
            .listed
            .saturating_add(usize::from(is_listed || is_swapped(&found)));
        let uid = if is_swapped(&found) {
            line.turn();
            other
        } else {
            // People who were looked at there have two copies of `REF`, also if the store does not list
            // the allele. This needs a `REF` that can be relied on.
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
