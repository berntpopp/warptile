//! Counts of `warptile fields` that take a full read of an annotation or of the site list.

use std::collections::BTreeMap;
use std::sync::Arc;

use warptile_core::{ContigId, CoreError};

use crate::annotation_layer::{AnnotationLayer, LayerHeader, LayerWindow};
use crate::annotation_text::TextField;
use crate::store_sites::RegionSites;

/// Windows of an annotation in memory at a time.
const WINDOWS_PER_READ: usize = 256;

/// Counts the alleles per value of something that the genes or effects of an annotation have.
pub struct Tally {
    names: Vec<String>,
    /// For each gene or effect, its values as indices into `names`.
    values_of: Vec<Vec<usize>>,
    counts: Vec<u64>,
    /// Alleles with any value.
    present: u64,
    /// Values of the current allele.
    current: Vec<usize>,
}

impl Tally {
    /// `items` are the genes or effects in the order of their index, each with its values. Empty
    /// values are missing.
    pub fn new<'a, V: IntoIterator<Item = &'a str>>(items: impl IntoIterator<Item = V>) -> Self {
        let mut index: BTreeMap<&str, usize> = BTreeMap::new();
        let mut values_of = Vec::new();
        for values in items {
            let values = values.into_iter().filter(|v| !v.is_empty());
            let values = values.map(|value| {
                let next = index.len();
                *index.entry(value).or_insert(next)
            });
            values_of.push(values.collect());
        }
        let mut names = vec![String::new(); index.len()];
        for (name, i) in index {
            if let Some(slot) = names.get_mut(i) {
                name.clone_into(slot);
            }
        }
        Self {
            counts: vec![0; names.len()],
            names,
            values_of,
            present: 0,
            current: Vec::new(),
        }
    }

    /// Counts one allele, which has these genes or effects. A value counts once per allele.
    pub fn add(&mut self, items: impl Iterator<Item = u32>) {
        self.current.clear();
        for item in items {
            let values = usize::try_from(item)
                .ok()
                .and_then(|i| self.values_of.get(i));
            self.current.extend(values.into_iter().flatten());
        }
        self.current.sort_unstable();
        self.current.dedup();
        self.present = self
            .present
            .saturating_add(u64::from(!self.current.is_empty()));
        for i in &self.current {
            if let Some(count) = self.counts.get_mut(*i) {
                *count = count.saturating_add(1);
            }
        }
    }

    /// Alleles with any value.
    pub const fn present(&self) -> u64 {
        self.present
    }

    /// Alleles per value, for the values that an allele of the store has.
    pub fn counts(&self) -> impl Iterator<Item = (&str, u64)> {
        let counts = self.names.iter().zip(&self.counts);
        let counts = counts.filter(|(_, n)| **n > 0);
        counts.map(|(name, n)| (name.as_str(), *n))
    }
}

/// Numbers of one column.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct NumberStats {
    pub present: u64,
    pub range: Option<(f32, f32)>,
}

impl NumberStats {
    fn add(&mut self, value: f32) {
        if value.is_nan() {
            return;
        }
        self.present = self.present.saturating_add(1);
        let (min, max) = self.range.unwrap_or((value, value));
        self.range = Some((min.min(value), max.max(value)));
    }
}

/// Values of one text field.
#[derive(Debug, Clone, Default)]
pub struct TextStats {
    /// Alleles with any value.
    pub present: u64,
    /// Alleles per value.
    pub counts: BTreeMap<Arc<str>, u64>,
}

impl TextStats {
    /// Counts the alleles of a window. A value counts once per allele, whatever number of genes has
    /// it.
    fn add(&mut self, field: usize, fields: &[TextField], window: &LayerWindow) {
        let dictionary = window.text.dictionary(fields, field);
        let mut counts = vec![0_u64; dictionary.len()];
        let mut current: Vec<u32> = Vec::new();
        for (site, row) in window.rows.iter().enumerate() {
            let Some(row) = row else { continue };
            let genes = (0..row.len()).map(Some);
            current.clear();
            for gene in std::iter::once(None).chain(genes) {
                current.extend(window.text.indices(field, site, gene));
            }
            current.sort_unstable();
            current.dedup();
            self.present = self.present.saturating_add(u64::from(!current.is_empty()));
            for index in &current {
                let index = usize::try_from(*index).ok();
                if let Some(count) = index.and_then(|i| counts.get_mut(i)) {
                    *count = count.saturating_add(1);
                }
            }
        }
        for (value, n) in dictionary.iter().zip(counts).filter(|(_, n)| *n > 0) {
            let count = self.counts.entry(Arc::clone(value)).or_default();
            *count = count.saturating_add(n);
        }
    }
}

/// What the alleles of an annotation have.
pub struct AnnotationStats {
    pub genes: Tally,
    pub gene_ids: Tally,
    pub impacts: Tally,
    pub lof: Tally,
    pub effects: Tally,
    /// In the order of [`LayerHeader::fields`].
    pub numbers: Vec<NumberStats>,
    /// In the order of [`LayerHeader::text_fields`].
    pub texts: Vec<TextStats>,
}

impl AnnotationStats {
    fn new(header: &LayerHeader) -> Self {
        let (genes, effects) = (&header.genes, &header.effects);
        Self {
            genes: Tally::new(genes.iter().map(|g| [g.symbol.as_str()])),
            gene_ids: Tally::new(genes.iter().map(|g| [g.id.as_str()])),
            impacts: Tally::new(effects.iter().map(|e| [e.impact.name()])),
            lof: Tally::new(effects.iter().map(|e| [e.lof.name()])),
            effects: Tally::new(effects.iter().map(|e| e.terms.split('&'))),
            numbers: vec![NumberStats::default(); header.fields.len()],
            texts: vec![TextStats::default(); header.text_fields.len()],
        }
    }

    fn add(&mut self, fields: &[TextField], window: &LayerWindow) {
        for (i, stats) in self.texts.iter_mut().enumerate() {
            stats.add(i, fields, window);
        }
        for row in window.rows.iter().flatten() {
            for tally in [&mut self.genes, &mut self.gene_ids] {
                tally.add(row.iter().map(|e| e.gene));
            }
            for tally in [&mut self.impacts, &mut self.lof, &mut self.effects] {
                tally.add(row.iter().map(|e| e.effect));
            }
        }
        for (stats, column) in self.numbers.iter_mut().zip(&window.values) {
            for value in column {
                stats.add(*value);
            }
        }
    }

    /// Reads all of `layer`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors and checksum or decoding errors.
    pub fn read(layer: &mut AnnotationLayer) -> Result<Self, CoreError> {
        let mut out = Self::new(&layer.header);
        let windows: Vec<_> = layer.windows().map(|(window, _)| window).collect();
        for windows in windows.chunks(WINDOWS_PER_READ) {
            if let (Some(first), Some(last)) = (windows.first(), windows.last()) {
                let loaded = layer.load(*first, *last)?;
                for (_, window) in loaded {
                    out.add(&layer.header.text_fields, &window);
                }
            }
        }
        Ok(out)
    }
}

/// Class of an allele, the field `type` of the filter language. Bases that `REF` and `ALT` share at
/// their ends do not matter, so that `CAA>CA` is a deletion.
pub fn allele_type(ref_bases: &[u8], alt_bases: &[u8]) -> &'static str {
    if alt_bases.is_empty() || !alt_bases.iter().all(u8::is_ascii_alphabetic) {
        return "symbolic";
    }
    let alike = |(a, b): &(&u8, &u8)| a.eq_ignore_ascii_case(b);
    let ends = ref_bases.iter().rev().zip(alt_bases.iter().rev());
    let suffix = ends.take_while(alike).count();
    let shorter = ref_bases.len().min(alt_bases.len());
    let starts = ref_bases.iter().zip(alt_bases);
    let starts = starts.take(shorter.saturating_sub(suffix));
    let shared = starts.take_while(alike).count().saturating_add(suffix);
    let changed = |bases: &[u8]| bases.len().saturating_sub(shared);
    match (changed(ref_bases), changed(alt_bases)) {
        (0, 0) => "complex",
        (1, 1) => "snv",
        (0, _) => "ins",
        (_, 0) => "del",
        (from, to) if from == to => "mnv",
        _ => "complex",
    }
}

/// Alleles of the store per class.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors and checksum or decoding errors.
pub fn count_types(sites: &mut RegionSites<'_>) -> Result<BTreeMap<&'static str, u64>, CoreError> {
    let mut out = BTreeMap::new();
    let windows = sites.all_windows();
    for windows in windows.chunks(WINDOWS_PER_READ) {
        let (Some(first), Some(last)) = (windows.first(), windows.last()) else {
            continue;
        };
        let batch = sites.read(*first, *last)?;
        for window in windows {
            for site in batch.window(*window)?.labels()? {
                let count: &mut u64 = out
                    .entry(allele_type(site.ref_bases, site.alt_bases))
                    .or_default();
                *count = count.saturating_add(1);
            }
        }
    }
    Ok(out)
}

/// Alleles of the store per contig.
pub fn count_contigs(sites: &RegionSites<'_>) -> BTreeMap<ContigId, u64> {
    let mut out: BTreeMap<ContigId, u64> = BTreeMap::new();
    let mut add = |contig, n: usize| {
        let count = out.entry(contig).or_default();
        *count = count.saturating_add(u64::try_from(n).unwrap_or(u64::MAX));
    };
    match sites {
        RegionSites::File(file) => {
            for entry in file.entries() {
                add(entry.window.contig, entry.count());
            }
        }
        RegionSites::Loaded(sites) => sites.iter().for_each(|site| add(site.contig, 1)),
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn alleles_have_one_class() {
        for (ref_bases, alt_bases, class) in [
            ("A", "G", "snv"),
            ("AC", "GT", "mnv"),
            ("A", "AC", "ins"),
            ("ACC", "A", "del"),
            ("A", "CC", "complex"),
            ("ACC", "G", "complex"),
            ("ACC", "GT", "complex"),
            ("ACC", "AG", "complex"),
            ("CAA", "CA", "del"),
            ("CAG", "CAGAG", "ins"),
            ("AAC", "AGC", "snv"),
            ("A", "<DEL>", "symbolic"),
            ("A", "A[chr2:5[", "symbolic"),
        ] {
            let found = allele_type(ref_bases.as_bytes(), alt_bases.as_bytes());
            assert_eq!(found, class, "{ref_bases} {alt_bases}");
        }
    }

    #[test]
    fn a_value_counts_once_per_allele() {
        let effects = ["missense&splice", "missense", ""];
        let mut tally = Tally::new(effects.iter().map(|e| e.split('&')));
        tally.add([0, 1].into_iter());
        tally.add([1].into_iter());
        tally.add([2].into_iter());
        tally.add([].into_iter());
        assert_eq!(tally.present(), 2);
        let counts: Vec<_> = tally.counts().collect();
        assert_eq!(counts, [("missense", 2), ("splice", 1)]);
        let mut stats = NumberStats::default();
        for value in [f32::NAN, 3.0, -1.0] {
            stats.add(value);
        }
        assert_eq!((stats.present, stats.range), (2, Some((-1.0, 3.0))));
    }
}
