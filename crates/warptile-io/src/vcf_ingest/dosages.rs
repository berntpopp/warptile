//! `FORMAT/DS` and `FORMAT/GP` as differences from the whole copies of the genotypes.
//!
//! This is a pass of its own over the file, so that imports without dosages take no time for them.
//! Lines are prepared like those of the other pass, which gives the alleles the same identifiers.

use std::path::Path;

use rayon::prelude::*;
use warptile_core::{AlleleUid, CoreError, PartitionKind, WindowId};

use super::VcfIngestOptions;
use super::bcf_columns::BcfColumns;
use super::bulk_parse::{HeaderInfo, TagType, parse_raw_info};
use super::format_fields::parse_gt_str;
use super::genotype::{Gt, GtKind};
use super::pipeline::for_each_batch;
use super::site::{IngestStreamState, StagedLine, precompute_site_alts, stage_line};
use super::source::{NumberedLine, VariantSource, at_line};
use crate::contig::ContigRegistry;

/// Parts of a copy in which dosages without three decimals are kept. As in `PLINK 2`, a genotype with
/// two alleles uses only every other one.
pub const DOSAGE_UNITS: i32 = 32_768;
/// Distance to a number with three decimals, in thousandths, that 32-bit floats can have.
const ROUNDING: f64 = 2.5e-4;
/// Copies by which values rounded to a few decimals can exceed the range.
const TOLERANCE: f64 = 1e-6;
/// Distance of the sum of probabilities, or of the copies of several alleles, from what they should
/// be. `PLINK 2` divides by the sum too.
const SUM_TOLERANCE: f64 = 0.021;

/// The field that dosages are read from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DosageField {
    /// Dosages of the alternate alleles.
    Ds,
    /// Probabilities of the genotypes.
    Gp,
}

impl DosageField {
    /// Name of the `FORMAT` field.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Ds => "DS",
            Self::Gp => "GP",
        }
    }
}

/// The dosages of one allele.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AlleleDosages {
    pub window: WindowId,
    /// 0-based, where the allele is counted.
    pub pos: u32,
    pub allele: AlleleUid,
    /// The differences are thousandths, which all values of the line are, and otherwise parts of
    /// [`DOSAGE_UNITS`].
    pub is_thousandths: bool,
    /// Column of the sample and dosage minus whole copies, ascending and without zeros.
    pub differences: Vec<(u32, i32)>,
}

/// What was read, and what was not.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct DosageCounts {
    /// Alternate alleles on lines with the field.
    pub alleles: u64,
    /// Those that no genotype has, although a dosage is above 0. A store does not know such an allele
    /// unless another file has it.
    pub only_dosages: u64,
    /// Lines with alternate alleles, but without the field.
    pub lines_without: u64,
    /// Genotypes without a dosage, which keep their whole copies.
    pub without_dosage: u64,
    /// Dosages of missing and half-missing genotypes, which are left out.
    pub without_genotype: u64,
}

impl DosageCounts {
    const fn add(&mut self, other: &Self) {
        self.alleles = self.alleles.saturating_add(other.alleles);
        self.only_dosages = self.only_dosages.saturating_add(other.only_dosages);
        self.lines_without = self.lines_without.saturating_add(other.lines_without);
        self.without_dosage = self.without_dosage.saturating_add(other.without_dosage);
        self.without_genotype = self.without_genotype.saturating_add(other.without_genotype);
    }
}

/// Which field with dosages the header of `path` declares: `DS`, or else `GP`.
///
/// # Errors
/// Returns read errors, and [`CoreError::Codec`] if the field is not declared as `Float`.
pub fn dosage_field(path: &Path) -> Result<Option<DosageField>, CoreError> {
    declared_field(&HeaderInfo::new(&VariantSource::open(path)?.header))
}

fn declared_field(header: &HeaderInfo) -> Result<Option<DosageField>, CoreError> {
    let types = &header.format_types;
    let mut fields = [DosageField::Ds, DosageField::Gp].into_iter();
    let Some((field, declared)) = fields.find_map(|field| Some((field, *types.get(field.name())?)))
    else {
        return Ok(None);
    };
    if declared != TagType::Float {
        return Err(CoreError::Codec(format!(
            "the header does not declare FORMAT/{} as Float",
            field.name()
        )));
    }
    Ok(Some(field))
}

/// Reads the dosages of a file, whose contigs `contigs` has already, and passes those of each batch
/// of lines to `visit`, in the order of the lines.
///
/// # Errors
/// Returns read errors, those of `visit`, and [`CoreError::Codec`], naming the line, for values that
/// do not fit the genotypes.
pub fn read_dosages(
    path: &Path,
    options: &VcfIngestOptions,
    contigs: &mut ContigRegistry,
    mut visit: impl FnMut(Vec<AlleleDosages>) -> Result<(), CoreError>,
) -> Result<(DosageField, DosageCounts), CoreError> {
    let source = VariantSource::open(path)?;
    let header = HeaderInfo::new(&source.header);
    let field = declared_field(&header)?.ok_or_else(|| {
        CoreError::Codec(format!(
            "{} declares neither FORMAT/DS nor FORMAT/GP",
            path.display()
        ))
    })?;
    if options.partition != PartitionKind::GermlineDiploid {
        return Err(refused("dosages are for germline genotypes only"));
    }
    let context = Context {
        options,
        header: &header,
        field,
    };
    let unit = source.unit();
    let mut state = IngestStreamState::default();
    let mut counts = DosageCounts::default();
    for_each_batch(source, options, |lines| {
        let staged = lines.iter().map(|line| {
            let staged = stage_line(&line.text, &mut state, contigs);
            let staged = staged.map_err(|e| at_line(e, unit, line.number))?;
            Ok((line, staged))
        });
        let staged: Vec<_> = staged.collect::<Result<_, CoreError>>()?;
        let read = staged.into_par_iter().map(|(line, staged)| {
            let read = context.read_line(line, staged);
            read.map_err(|e| at_line(e, unit, line.number))
        });
        let read: Vec<_> = read.collect::<Result<_, _>>()?;
        let mut alleles = Vec::new();
        for (of_line, line_counts) in read {
            alleles.extend(of_line);
            counts.add(&line_counts);
        }
        visit(alleles)
    })?;
    Ok((field, counts))
}

fn refused(text: impl Into<String>) -> CoreError {
    CoreError::Codec(text.into())
}

struct Context<'a> {
    options: &'a VcfIngestOptions,
    header: &'a HeaderInfo,
    field: DosageField,
}

/// Differences of an allele in thousandths and in parts of [`DOSAGE_UNITS`].
struct Differences {
    /// Whether a genotype with a dosage has a copy.
    has_copies: bool,
    is_thousandths: bool,
    thousandths: Vec<(u32, i32)>,
    parts: Vec<(u32, i32)>,
}

impl Differences {
    fn push(&mut self, sample: u32, dosage: f64, copies: i32, alleles: u8) {
        self.has_copies |= copies > 0;
        let in_units = |units: i32| rounded(dosage * f64::from(units)) - copies * units;
        if self.is_thousandths {
            let exact = dosage * 1000.0;
            let whole = rounded(exact);
            self.is_thousandths = (exact - f64::from(whole)).abs() <= ROUNDING;
            let difference = whole - copies * 1000;
            if difference != 0 {
                self.thousandths.push((sample, difference));
            }
        }
        let step = i32::from(alleles.max(1));
        let difference = in_units(DOSAGE_UNITS / step) * step;
        if difference != 0 {
            self.parts.push((sample, difference));
        }
    }
}

/// The whole number nearest to `value`, which is between 0 and two copies in some unit. Same as
/// [`f64::round`], which is a call of a function on many processors.
#[allow(clippy::cast_possible_truncation)]
#[inline]
fn rounded(value: f64) -> i32 {
    let below = value as i32;
    below + i32::from(value - f64::from(below) >= 0.5)
}

impl Context<'_> {
    fn read_line(
        &self,
        line: &NumberedLine<'_>,
        staged: StagedLine<'_>,
    ) -> Result<(Vec<AlleleDosages>, DosageCounts), CoreError> {
        let mut counts = DosageCounts::default();
        let mut site = staged.site;
        if site.is_reference_only() {
            return Ok((Vec::new(), counts));
        }
        let name = self.field.name();
        let format = staged.format_str.unwrap_or_default();
        let place = |key: &str| format.split(':').position(|k| k == key);
        let Some(field) = place(name) else {
            counts.lines_without = 1;
            return Ok((Vec::new(), counts));
        };
        let gt = place("GT").ok_or_else(|| {
            refused(format!(
                "FORMAT/{name} without GT; the whole copies are taken from GT"
            ))
        })?;
        parse_raw_info(staged.info_str, true, self.header, &mut site)?;
        if site.info_somatic || site.is_mito || site.gvcf_non_ref.is_some() {
            return Err(refused(format!(
                "FORMAT/{name} of a somatic or mitochondrial variant, or beside <NON_REF> or <*>, \
                 is not supported"
            )));
        }
        precompute_site_alts(&mut site, self.options)?;
        let alleles = site.precomputed_alts.len();
        if alleles > usize::from(u16::MAX) {
            return Err(refused(format!(
                "FORMAT/{name} on a site with {alleles} ALT alleles exceeds u16::MAX"
            )));
        }
        let none = || Differences {
            has_copies: false,
            is_thousandths: true,
            thousandths: Vec::new(),
            parts: Vec::new(),
        };
        let mut differences: Vec<Differences> = (0..alleles).map(|_| none()).collect();
        let mut dosages = Vec::with_capacity(alleles);
        let mut samples = 0_usize;
        let add = |sample: u32, called: Option<(u8, [u16; 2])>, values: &[f64]| {
            samples = samples.saturating_add(1);
            let has_dosage = !values.is_empty() && !values.iter().any(|v| v.is_nan());
            let Some((copies, called)) = called else {
                counts.without_genotype += u64::from(has_dosage);
                return Ok(());
            };
            if !has_dosage {
                counts.without_dosage += 1;
                return Ok(());
            }
            self.dosages(values, copies, alleles, &mut dosages)?;
            for ((of_allele, dosage), number) in differences.iter_mut().zip(&dosages).zip(1_u16..) {
                let has = |allele: &u16| i32::from(*allele == number);
                let whole = called.iter().take(copies.into()).map(has).sum();
                of_allele.push(sample, *dosage, whole, copies);
            }
            Ok(())
        };
        match (&line.columns, staged.sample_tail) {
            (Some(columns), _) => read_record(columns, gt, field, add)?,
            (None, tail) => read_text(tail.unwrap_or_default(), gt, field, add)?,
        }
        if samples != self.header.sample_count {
            return Err(refused(format!("{samples} sample columns")));
        }
        counts.alleles = u64::try_from(alleles).unwrap_or(u64::MAX);
        let read = site.precomputed_alts.iter().zip(differences);
        let read = read.filter(|(allele, _)| allele.alt_str != "*");
        let read = read.map(|(allele, of_allele)| {
            let differences = if of_allele.is_thousandths {
                of_allele.thousandths
            } else {
                of_allele.parts
            };
            if !of_allele.has_copies && !differences.is_empty() {
                counts.only_dosages += 1;
            }
            AlleleDosages {
                window: WindowId::from_linear_pos(site.contig, allele.pos_0based).0,
                pos: allele.pos_0based,
                allele: allele.allele_uid,
                is_thousandths: of_allele.is_thousandths,
                differences,
            }
        });
        let read = read.collect();
        Ok((read, counts))
    }

    /// Fills `out` with the dosage of every alternate allele of a genotype with so many `copies`.
    fn dosages(
        &self,
        values: &[f64],
        copies: u8,
        alleles: usize,
        out: &mut Vec<f64>,
    ) -> Result<(), CoreError> {
        let name = self.field.name();
        let most = f64::from(copies);
        out.clear();
        let expected = match (self.field, copies) {
            (DosageField::Ds, _) => alleles,
            (DosageField::Gp, 1) => alleles.saturating_add(1),
            // Pairs of all alleles.
            (DosageField::Gp, _) => {
                alleles
                    .saturating_add(1)
                    .saturating_mul(alleles.saturating_add(2))
                    / 2
            }
        };
        if values.len() != expected {
            return Err(refused(format!(
                "FORMAT/{name} has {} instead of {expected} values for a genotype with {copies} \
                 alleles and {alleles} ALT",
                values.len()
            )));
        }
        let largest = match self.field {
            DosageField::Ds => most,
            DosageField::Gp => 1.0,
        };
        let is_valid = |v: &f64| (-TOLERANCE..=largest + TOLERANCE).contains(v);
        if let Some(value) = values.iter().find(|v| !is_valid(v)) {
            return Err(refused(format!(
                "FORMAT/{name} {value} is not between 0 and {largest}, as expected for a genotype \
                 with {copies} alleles"
            )));
        }
        let sum: f64 = values.iter().sum();
        if self.field == DosageField::Ds {
            if sum > most + SUM_TOLERANCE {
                return Err(refused(format!(
                    "the values of FORMAT/DS add up to {sum}, more than the {copies} alleles of the \
                     genotype"
                )));
            }
            out.extend(values.iter().map(|v| v.clamp(0.0, most)));
            return Ok(());
        }
        if (sum - 1.0).abs() > SUM_TOLERANCE {
            return Err(refused(format!(
                "the probabilities in FORMAT/GP add up to {sum} instead of 1"
            )));
        }
        // Sums that differ only by the rounding of floats leave the decimals as they are.
        let sum = if (sum - 1.0).abs() < TOLERANCE {
            1.0
        } else {
            sum
        };
        out.resize(alleles, 0.0);
        let mut add = |allele: usize, value: f64| {
            if let Some(of_allele) = allele.checked_sub(1).and_then(|at| out.get_mut(at)) {
                *of_allele += value / sum;
            }
        };
        if copies == 1 {
            for (allele, value) in values.iter().enumerate() {
                add(allele, *value);
            }
        } else {
            let pairs =
                (0..=alleles).flat_map(|second| (0..=second).map(move |first| (first, second)));
            for ((first, second), value) in pairs.zip(values) {
                add(first, *value);
                add(second, *value);
            }
        }
        for dosage in out {
            *dosage = dosage.clamp(0.0, most);
        }
        Ok(())
    }
}

/// Number of copies and alleles of a genotype; `None` if one is missing.
fn called_alleles(gt: Gt) -> Result<Option<(u8, [u16; 2])>, CoreError> {
    match gt.kind() {
        GtKind::Diploid { first, second, .. } => {
            Ok(Some((2, [u16::from(first), u16::from(second)])))
        }
        GtKind::Other if gt.is_long() => Err(refused(
            "dosages of a genotype with more than two alleles are not supported",
        )),
        GtKind::Other if gt.is_haploid() => Ok(Some((1, [u16::from(gt.max_allele()), 0]))),
        GtKind::Missing | GtKind::Other => Ok(None),
    }
}

/// Parses a text genotype, supporting `VCFv4.4+` leading phase (`|0|1`) and allele indices `> 254`.
fn called_alleles_text(genotype: &[u8]) -> Result<Option<(u8, [u16; 2])>, CoreError> {
    let stripped = match genotype {
        [b'|' | b'/', rest @ ..] if !rest.is_empty() => rest,
        other => other,
    };
    let gt = Gt::of_text(stripped);
    if !gt.is_long() {
        return called_alleles(gt);
    }
    let text =
        std::str::from_utf8(genotype).map_err(|_| refused("dosage genotype is not valid UTF-8"))?;
    let call = parse_gt_str(text)?;
    match call.alleles.as_slice() {
        [] => Ok(None),
        [a] => Ok(a.map(|a| (1, [a, 0]))),
        [a, b] => Ok(a.zip(*b).map(|(a, b)| (2, [a, b]))),
        _ => Err(refused(
            "dosages of a genotype with more than two alleles are not supported",
        )),
    }
}

/// A number without sign and exponent, exact to the last bit of [`str::parse`]: 15 digits and the
/// powers of ten up to 22 have exact floats, whose quotient is rounded once. `None` for all others.
#[inline]
fn plain_number(text: &[u8]) -> Option<f64> {
    const TENS: [f64; 16] = [
        1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15,
    ];
    let mut digits = 0_u64;
    let mut point = None;
    for (at, byte) in text.iter().enumerate() {
        match byte {
            b'0'..=b'9' => digits = digits.wrapping_mul(10) + u64::from(byte - b'0'),
            b'.' if point.is_none() => point = Some(at),
            _ => return None,
        }
    }
    let count = text.len() - usize::from(point.is_some());
    if !(1..=15).contains(&count) {
        return None;
    }
    // Below 10^15.
    #[allow(clippy::cast_precision_loss)]
    let whole = digits as f64;
    let decimals = point.map_or(0, |at| text.len() - 1 - at);
    TENS.get(decimals).map(|ten| whole / ten)
}

fn number_of_text(text: &[u8]) -> Result<f64, CoreError> {
    if let Some(value) = plain_number(text) {
        return Ok(value);
    }
    if text == b"." {
        return Ok(f64::NAN);
    }
    let text = String::from_utf8_lossy(text);
    let value = text.parse::<f64>().ok().filter(|v| v.is_finite());
    value.ok_or_else(|| refused(format!("dosage '{text}' is not a number")))
}

/// Passes genotype and values of each cell to `add`. A missing value is no number.
fn read_text(
    tail: &str,
    gt: usize,
    field: usize,
    mut add: impl FnMut(u32, Option<(u8, [u16; 2])>, &[f64]) -> Result<(), CoreError>,
) -> Result<(), CoreError> {
    let mut values = Vec::new();
    for (cell, sample) in tail.as_bytes().split(|b| *b == b'\t').zip(0_u32..) {
        values.clear();
        let mut genotype: &[u8] = b".";
        for (at, text) in cell.split(|b| *b == b':').enumerate() {
            if at == gt {
                genotype = text;
            } else if at == field {
                for value in text.split(|b| *b == b',') {
                    values.push(number_of_text(value)?);
                }
            }
        }
        add(sample, called_alleles_text(genotype)?, &values)?;
    }
    Ok(())
}

/// The same for the columns of a `BCF` record.
fn read_record(
    columns: &BcfColumns,
    gt: usize,
    field: usize,
    mut add: impl FnMut(u32, Option<(u8, [u16; 2])>, &[f64]) -> Result<(), CoreError>,
) -> Result<(), CoreError> {
    let mut values = Vec::new();
    let mut sample = 0_u32;
    while let Some(gt) = columns.gt(usize::try_from(sample).unwrap_or(usize::MAX), gt) {
        columns.floats(
            usize::try_from(sample).unwrap_or(usize::MAX),
            field,
            &mut values,
        );
        if values.iter().any(|v| v.is_infinite()) {
            return Err(refused("a dosage is infinite"));
        }
        add(sample, called_alleles(gt)?, &values)?;
        sample = sample.saturating_add(1);
    }
    Ok(())
}

#[cfg(test)]
#[path = "dosages_tests.rs"]
mod tests;

#[cfg(test)]
mod extra_tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::fmt::Write as _;

    use super::*;

    #[test]
    fn leading_phase_and_high_multiallelic_dosages_are_read() {
        let dir = tempfile::tempdir().unwrap();
        let mut text = String::from(
            "##fileformat=VCFv4.4\n\
             ##contig=<ID=1,length=1000000>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"\">\n\
             ##FORMAT=<ID=DS,Number=A,Type=Float,Description=\"\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
             1\t100\t.\tA\tC\t.\t.\t.\tGT:DS\t|0|1:0.9\t/1/1:1.8\n",
        );
        // 260 distinct ALT alleles (indices 1..=260, crossing the old u8 boundary at 255).
        let alts: Vec<String> = (0..260)
            .map(|i| format!("A{}", "C".repeat(i + 1)))
            .collect();
        let mut ds_s1 = vec!["0"; 260];
        let mut ds_s2 = vec!["0"; 260];
        ds_s1[259] = "0.9";
        ds_s2[259] = "0.2";
        writeln!(
            text,
            "1\t200\t.\tA\t{}\t.\t.\t.\tGT:DS\t0/260:{}\t0/0:{}",
            alts.join(","),
            ds_s1.join(","),
            ds_s2.join(",")
        )
        .unwrap();
        let path = dir.path().join("high.vcf");
        std::fs::write(&path, &text).unwrap();
        let mut alleles = Vec::new();
        let (_, counts) = read_dosages(
            &path,
            &VcfIngestOptions::default(),
            &mut ContigRegistry::new(),
            |batch| {
                alleles.extend(batch);
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(counts.alleles, 261);
        assert_eq!(alleles.len(), 261);
        // Leading-phase site: |0|1 (whole=1, ds=0.9 -> -100), /1/1 (whole=2, ds=1.8 -> -200).
        assert_eq!(alleles[0].differences, vec![(0, -100), (1, -200)]);
        // 260th ALT allele (index 259 in 0-based alt vec -> allele #260):
        // S1 has 0/260 (whole=1, ds=0.9 -> -100), S2 has 0/0 (whole=0, ds=0.2 -> +200).
        assert_eq!(alleles[260].differences, vec![(0, -100), (1, 200)]);
    }
}
