//! Imputed dosages in place of whole copies.
//!
//! A caller stores how far the dosages are from the whole copies of the genotypes. Sites keep their
//! genotypes, with these differences beside them, so that analyses without dosages, and sites where
//! nobody has a difference, take the same path as ever.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use serde::{Deserialize, Serialize};
use warptile_core::bits::numbers;
use warptile_core::{AlleleUid, CoreError, GlobalSubjectId, WindowId};

use crate::analytics::u64_to_f64;
use crate::analytics_gwas::GwasPlan;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex};

/// Parts of a copy to which the dosage of a genotype with two alleles is rounded, as by `PLINK 2`.
/// With one allele there are twice as many.
const UNITS: f64 = 16_384.0;
/// Copies by which rounded sums can exceed the range.
const TOLERANCE: f64 = 1e-9;
/// Marks a subject without a genotype or without a copy of the locus.
const GONE: u8 = 1 << 7;
/// Marks a subject with one copy of the locus.
const HAPLOID: u8 = 1 << 6;

/// The dosages of the alleles in a window.
pub trait DosageWindow {
    /// Appends the number of every column with a difference at `allele`, and the dosage minus the
    /// whole copies.
    ///
    /// # Errors
    /// Returns read or decoding errors.
    fn differences(&self, allele: &AlleleUid, out: &mut Vec<(u32, f64)>) -> Result<(), CoreError>;
}

type Read = dyn Fn(WindowId) -> Result<Box<dyn DosageWindow>, CoreError> + Send + Sync;

/// Dosages of the genotypes of a store.
#[derive(Clone)]
pub struct DosageSource {
    subject_of: BTreeMap<u32, GlobalSubjectId>,
    ambiguous: BTreeSet<GlobalSubjectId>,
    read: Arc<Read>,
}

impl DosageSource {
    /// `subject_of` has the subject of each column. Others have none, or none of the genotypes that
    /// are analysed. The genotypes of the `ambiguous` subjects can come from several callsets, not all
    /// of which have these dosages, so that they cannot be analysed.
    pub fn new(
        subject_of: BTreeMap<u32, GlobalSubjectId>,
        ambiguous: BTreeSet<GlobalSubjectId>,
        read: impl Fn(WindowId) -> Result<Box<dyn DosageWindow>, CoreError> + Send + Sync + 'static,
    ) -> Self {
        Self {
            subject_of,
            ambiguous,
            read: Arc::new(read),
        }
    }
}

impl GwasPlan {
    /// Tests dosages instead of whole copies.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if it is not clear whether the dosages of a subject belong to its
    /// genotypes.
    pub fn use_dosages(&mut self, source: DosageSource) -> Result<(), CoreError> {
        self.index.use_dosages(source)
    }
}

/// Dosage of a subject that is not a whole number, or not that of the genotype.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Difference {
    pub(crate) subject: u32,
    /// Copies of the genotype.
    pub(crate) copies: f64,
    /// Dosage minus copies, which is not 0.
    pub(crate) more: f64,
}

/// What the dosages of an allele say about it, among the subjects of a test.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DosageSummary {
    /// Sum of the dosages by the number of alleles; `None` without any.
    pub frequency: Option<f64>,
    /// Variance of the dosages by that expected of genotypes with this frequency, the `MaCH` R2 of
    /// `plink2`. `None` for a constant dosage and if a subject has one copy of the locus.
    pub r2: Option<f64>,
}

impl DosageSummary {
    /// `x` is the sum of the dosages of `n` subjects with `an` alleles, and `xx` that of their squares.
    pub(crate) fn new(n: u64, an: u64, x: f64, xx: f64) -> Self {
        let subjects = u64_to_f64(n);
        let frequency = (an > 0).then(|| x / u64_to_f64(an));
        let r2 = frequency.filter(|_| an == n.saturating_mul(2));
        let r2 = r2.and_then(|p| {
            let expected = 2.0 * p * (1.0 - p);
            let mean = x / subjects;
            (expected > 0.0).then(|| mean.mul_add(-mean, xx / subjects) / expected)
        });
        Self { frequency, r2 }
    }
}

/// A [`DosageSource`] for a list of subjects.
pub(crate) struct IndexedDosages {
    /// Index of the subject of each column, `u32::MAX` for others.
    index_of: Vec<u32>,
    subjects: usize,
    source: DosageSource,
}

impl IndexedDosages {
    pub(crate) fn new(
        source: DosageSource,
        subjects: &[GlobalSubjectId],
    ) -> Result<Self, CoreError> {
        let is_analysed = |s: &&GlobalSubjectId| subjects.binary_search(s).is_ok();
        if let Some(subject) = source.ambiguous.iter().find(is_analysed) {
            return Err(CoreError::Codec(format!(
                "subject {} has dosages, but also genotypes of another technology, and those of both \
                 are used together. Choose one with --modality, or use the whole copies with \
                 --hard-calls",
                subject.0
            )));
        }
        let mut index_of = Vec::new();
        for (column, subject) in &source.subject_of {
            let column = usize::try_from(*column).unwrap_or(usize::MAX);
            if let Ok(index) = subjects.binary_search(subject) {
                if column >= index_of.len() {
                    index_of.resize(column.saturating_add(1), u32::MAX);
                }
                if let Some(slot) = index_of.get_mut(column) {
                    *slot = u32::try_from(index).unwrap_or(u32::MAX);
                }
            }
        }
        Ok(Self {
            index_of,
            subjects: subjects.len(),
            source,
        })
    }

    pub(crate) fn window(&self, window: WindowId) -> Result<WindowDosages<'_>, CoreError> {
        Ok(WindowDosages {
            of: self,
            alleles: (self.source.read)(window)?,
            columns: Vec::new(),
            genotypes: Vec::new(),
        })
    }
}

/// The dosages in one window.
pub(crate) struct WindowDosages<'a> {
    of: &'a IndexedDosages,
    alleles: Box<dyn DosageWindow>,
    /// Memory for the differences by column.
    columns: Vec<(u32, f64)>,
    /// Memory for copies and marks of all subjects.
    genotypes: Vec<u8>,
}

impl WindowDosages<'_> {
    /// Fills [`SiteGenotypes::differences`], which make an allele known. Subjects without a genotype get none.
    ///
    /// # Errors
    /// Returns read and decoding errors, and [`CoreError::Codec`] for dosages that are impossible
    /// with the genotypes.
    pub(crate) fn apply(&mut self, site: &mut SiteGenotypes) -> Result<(), CoreError> {
        site.has_dosages = true;
        self.columns.clear();
        if let Some(allele) = &site.uid {
            self.alleles.differences(allele, &mut self.columns)?;
        }
        if self.columns.is_empty() {
            return Ok(());
        }
        self.genotypes.clear();
        self.genotypes.resize(self.of.subjects, 0);
        let genotypes = &mut self.genotypes;
        let mut mark = |subject: u32, mark: u8| {
            let subject = usize::try_from(subject).ok();
            if let Some(genotype) = subject.and_then(|s| genotypes.get_mut(s)) {
                *genotype |= mark;
            }
        };
        for (plane, copies) in site.planes.iter().zip([1, 2]) {
            numbers(plane).for_each(|subject| mark(subject, copies));
        }
        for (subject, copies) in &site.carriers {
            mark(*subject, *copies);
        }
        site.haploid.iter().for_each(|s| mark(*s, HAPLOID));
        let gone = site.missing.iter().chain(&site.absent);
        gone.for_each(|s| mark(*s, GONE));
        for &(column, more) in &self.columns {
            let index = usize::try_from(column).ok();
            let subject = index.and_then(|column| self.of.index_of.get(column));
            let Some(&subject) = subject.filter(|s| **s != u32::MAX) else {
                continue;
            };
            let slot = usize::try_from(subject).unwrap_or(usize::MAX);
            let genotype = self.genotypes.get(slot).copied().unwrap_or(GONE);
            if genotype & GONE != 0 {
                continue;
            }
            let copies = f64::from(genotype & !HAPLOID);
            let (most, units) = if genotype & HAPLOID == 0 {
                (2.0, UNITS)
            } else {
                (1.0, 2.0 * UNITS)
            };
            let dosage = copies + more;
            if !(-TOLERANCE..=most + TOLERANCE).contains(&dosage) {
                return Err(CoreError::Codec(format!(
                    "the dosages at position {} do not belong to the stored genotypes: {copies} of \
                     {most} copies and {more} more. Use the whole copies with --hard-calls",
                    u64::from(site.pos).saturating_add(1)
                )));
            }
            let more = (dosage * units).round() / units - copies;
            if more != 0.0 {
                site.differences.push(Difference {
                    subject,
                    copies,
                    more,
                });
            }
        }
        if !site.differences.is_sorted_by_key(|d| d.subject) {
            site.differences.sort_unstable_by_key(|d| d.subject);
        }
        // The tiles do not mention an allele of which nobody has a whole copy.
        site.known |= !site.differences.is_empty();
        Ok(())
    }
}

impl SubjectIndex {
    /// Makes [`for_each_site`](crate::analytics_sites::for_each_site) add the dosages.
    pub(crate) fn use_dosages(&mut self, source: DosageSource) -> Result<(), CoreError> {
        self.dosages = Some(IndexedDosages::new(source, &self.subjects)?);
        Ok(())
    }
}

/// Puts the dosages of `differences`, which ascend, into `others`: subjects with another dosage than
/// `common`, and the difference to that. Returns how many subjects have a dosage of 0 less than
/// before.
pub(crate) fn merge(
    others: &mut Vec<(usize, f64)>,
    differences: impl Iterator<Item = Difference>,
    common: f64,
) -> i64 {
    let mut differences = differences.peekable();
    if differences.peek().is_none() {
        return 0;
    }
    if !others.is_sorted_by_key(|(s, _)| *s) {
        others.sort_unstable_by_key(|(s, _)| *s);
    }
    let mut fewer = 0_i64;
    let mut out = Vec::with_capacity(others.len().max(differences.size_hint().0));
    let mut old = std::mem::take(others).into_iter().peekable();
    for Difference {
        subject,
        copies,
        more,
    } in differences
    {
        let Ok(subject) = usize::try_from(subject) else {
            continue;
        };
        while let Some(before) = old.next_if(|(s, _)| *s < subject) {
            out.push(before);
        }
        let _ = old.next_if(|(s, _)| *s == subject);
        let dosage = copies + more;
        fewer += i64::from(copies == 0.0) - i64::from(dosage == 0.0);
        let beyond = dosage - common;
        if beyond != 0.0 {
            out.push((subject, beyond));
        }
    }
    out.extend(old);
    *others = out;
    fewer
}

#[cfg(test)]
#[path = "analytics_dosages_tests.rs"]
mod tests;
