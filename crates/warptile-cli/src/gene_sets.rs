//! The genes or named regions that `warptile gene-test` tests, and the alleles of each.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use rayon::prelude::*;
use warptile_catalog::allele_linear_locus;
use warptile_core::{AlleleUid, ContigId, CoreError, WINDOW_SIZE_BP, WindowId};
use warptile_io::ContigRegistry;

use crate::annotation_layer::{AnnotationLayer, LayerHeader, LayerWindow};
use crate::filter::plain_chrom;
use crate::gene_masks::{Mask, RareIn};
use crate::selection::SelectedAlleles;
use crate::store_meta_v2::materialize_site;

/// Windows whose annotation or genotypes are read together, per worker thread.
const WINDOWS_PER_THREAD: usize = 16;

/// An allele that passes a mask.
pub struct Pick {
    /// Index of the gene in the annotation, or of the region.
    pub set: u32,
    pub uid: AlleleUid,
    pub masks: u64,
}

/// Alleles that pass a mask, by window.
pub type Picks = Vec<(WindowId, Vec<Pick>)>;

/// Named parts of the genome, each of one interval or more.
pub struct NamedRegions {
    pub names: Vec<String>,
    /// Start, end and index of the name, by start. 0-based and half-open.
    intervals: BTreeMap<ContigId, Vec<(u32, u32, u32)>>,
    /// Largest exclusive end coordinate per contig (for cross-window symbolic SV overlap).
    max_end: BTreeMap<ContigId, u32>,
    /// Bases of the longest interval.
    longest: u32,
}

/// What the alleles are tested for.
pub enum Sets<'a> {
    Genes(&'a LayerHeader, &'a [(u32, String)]),
    /// Regions or sets of a file, by name.
    Named(&'a [String], &'a [(u32, String)]),
}

impl Sets<'_> {
    /// Name and identifier.
    pub fn name(&self, set: u32) -> Option<(&str, &str)> {
        fn find_extra(extra: &[(u32, String)], set: u32) -> Option<(&str, &str)> {
            extra
                .iter()
                .find(|(id, _)| *id == set)
                .map(|(_, name)| (name.as_str(), "."))
        }
        match self {
            Self::Genes(header, extra) => {
                if let Some(gene) = header.gene(set) {
                    let id = if gene.id.is_empty() { "." } else { &gene.id };
                    return Some((&gene.symbol, id));
                }
                find_extra(extra, set)
            }
            Self::Named(names, extra) => {
                if let Some(name) = usize::try_from(set).ok().and_then(|i| names.get(i)) {
                    return Some((name, "."));
                }
                find_extra(extra, set)
            }
        }
    }
}

pub fn batch_size() -> usize {
    rayon::current_num_threads()
        .saturating_mul(WINDOWS_PER_THREAD)
        .max(1)
}

impl NamedRegions {
    /// Reads a BED file whose fourth column is a name. Lines with the same name are one set.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on an unreadable file, and [`CoreError::Codec`] on malformed
    /// lines and if the store has none of the chromosomes.
    pub fn read(path: &Path, contigs: &ContigRegistry) -> Result<Self, CoreError> {
        let text = crate::store_open::read_open_text(path)?;
        Self::parse(&text, contigs)
            .map_err(|e| CoreError::Codec(format!("{}: {e}", path.display())))
    }

    fn parse(text: &str, contigs: &ContigRegistry) -> Result<Self, String> {
        let known: BTreeMap<&str, ContigId> = contigs
            .iter()
            .map(|(id, name)| (plain_chrom(name), id))
            .collect();
        let mut out = Self {
            names: Vec::new(),
            intervals: BTreeMap::new(),
            max_end: BTreeMap::new(),
            longest: 0,
        };
        let mut indices: BTreeMap<String, u32> = BTreeMap::new();
        for (index, line) in text.trim_start_matches('\u{feff}').lines().enumerate() {
            let line_number = index + 1;
            let mut cells = line.split('\t').map(str::trim);
            let chrom = cells.next().unwrap_or_default();
            let is_comment = chrom.starts_with('#')
                || ["track", "browser"].contains(&chrom.split(' ').next().unwrap_or_default());
            if line.trim().is_empty() || is_comment {
                continue;
            }
            let mut number = || cells.next()?.parse::<u32>().ok();
            let interval = number().zip(number()).filter(|(start, end)| start < end);
            let (start, end) =
                interval.ok_or_else(|| format!("line {line_number} is not a BED interval"))?;
            let name = cells.next().filter(|name| !name.is_empty());
            let name = name.ok_or_else(|| {
                format!("line {line_number} has no name of the region in its fourth column")
            })?;
            let Some(contig) = known.get(plain_chrom(chrom)) else {
                continue;
            };
            let set = if let Some(set) = indices.get(name) {
                *set
            } else {
                let set = u32::try_from(out.names.len()).map_err(|e| e.to_string())?;
                out.names.push(name.to_owned());
                indices.insert(name.to_owned(), set);
                set
            };
            out.longest = out.longest.max(end - start);
            let max_end = out.max_end.entry(*contig).or_insert(0);
            *max_end = (*max_end).max(end);
            let intervals = out.intervals.entry(*contig).or_default();
            intervals.push((start, end, set));
        }
        if out.names.is_empty() {
            return Err("no region is on a chromosome of the store".to_owned());
        }
        out.intervals
            .values_mut()
            .for_each(|all| all.sort_unstable());
        Ok(out)
    }

    /// Whether alleles anchored in `window` can overlap any region (including multi-window
    /// symbolic SVs whose start precedes a target interval on the same contig, `#86.3`).
    pub fn touches(&self, window: WindowId, _longest_ref: u64) -> bool {
        let Some(&contig_end) = self.max_end.get(&window.contig) else {
            return false;
        };
        let start = window.window_idx.saturating_mul(WINDOW_SIZE_BP);
        start < contig_end
    }

    /// Intervals with one of the `bases` from `start` on.
    fn overlapping(&self, contig: ContigId, start: u32, bases: u32) -> impl Iterator<Item = u32> {
        let intervals = self.intervals.get(&contig).map(Vec::as_slice);
        let intervals = intervals.unwrap_or_default();
        let last = intervals.partition_point(|(s, _, _)| *s < start.saturating_add(bases));
        let before = intervals.get(..last).unwrap_or_default().iter().rev();
        let longest = self.longest;
        before
            .take_while(move |(s, _, _)| s.saturating_add(longest) > start)
            .filter(move |(_, end, _)| *end > start)
            .map(|(_, _, set)| *set)
    }

    /// Alleles in regions that `masks` select, and also `selected` if given, by window.
    pub fn pick(&self, masks: &[SelectedAlleles], selected: Option<&SelectedAlleles>) -> Picks {
        let mut found: BTreeMap<WindowId, BTreeMap<AlleleUid, u64>> = BTreeMap::new();
        for (bit, mask) in (0_u32..).zip(masks) {
            for (window, alleles) in mask.windows() {
                let alleles = alleles.iter();
                for uid in alleles.filter(|uid| selected.is_none_or(|s| s.contains(uid))) {
                    *found.entry(window).or_default().entry(*uid).or_default() |= 1 << bit;
                }
            }
        }
        let found = found.into_iter().map(|(window, alleles)| {
            let mut picks = Vec::new();
            for (uid, masks) in alleles {
                let Some((contig, pos, bases)) = allele_linear_locus(&uid) else {
                    continue;
                };
                // Check `[pos, pos + span)` interval overlap using `allele_linear_locus` so
                // symbolic SVs (`<DEL>`, `<DUP>`, `<INV>`, `<CNV>`) match target BED intervals
                // they span, matching `in_bed` (`#86.3`).
                let sets: BTreeSet<u32> = self.overlapping(contig, pos, bases.max(1)).collect();
                picks.extend(sets.into_iter().map(|set| Pick { set, uid, masks }));
            }
            (window, picks)
        });
        found.filter(|(_, picks)| !picks.is_empty()).collect()
    }
}

/// Which alleles of an annotation are tested for their genes.
pub struct GeneAlleles<'a> {
    /// The first masks, by the effect of an allele on a gene.
    pub by_effect: &'a [Mask],
    /// The other masks, by expression.
    pub by_filter: &'a [SelectedAlleles],
    pub selected: Option<&'a SelectedAlleles>,
    pub rare_in: Vec<RareIn>,
    pub genes: Option<BTreeSet<u32>>,
}

impl GeneAlleles<'_> {
    /// Alleles that pass a mask, by window.
    ///
    /// # Errors
    /// Returns storage and decoding errors.
    pub fn pick(
        &self,
        layer: &mut AnnotationLayer,
        windows: &[WindowId],
    ) -> Result<Picks, CoreError> {
        let mut out = Vec::new();
        for ids in windows.chunks(batch_size()) {
            let (Some(&first), Some(&last)) = (ids.first(), ids.last()) else {
                continue;
            };
            let loaded = layer.load(first, last)?;
            let picked = loaded
                .par_iter()
                .map(|(id, window)| Ok((*id, self.pick_in(layer, window)?)))
                .collect::<Result<Vec<_>, CoreError>>()?;
            out.extend(picked.into_iter().filter(|(_, picks)| !picks.is_empty()));
        }
        Ok(out)
    }

    fn pick_in(
        &self,
        layer: &AnnotationLayer,
        window: &LayerWindow,
    ) -> Result<Vec<Pick>, CoreError> {
        let mut out = Vec::new();
        let labels = window.sites.labels()?;
        for (site, (label, row)) in labels.iter().zip(&window.rows).enumerate() {
            let mut uid = None;
            for (position, entry) in row.iter().flatten().enumerate() {
                let wanted = self.genes.as_ref().is_none_or(|g| g.contains(&entry.gene));
                let (Some(gene), Some(effect)) = layer.header.resolve(*entry) else {
                    continue;
                };
                if !wanted || gene.symbol.is_empty() {
                    continue;
                }
                let value = |field| window.number(field, site, Some(position));
                if !self.rare_in.iter().all(|r| r.admits(value)) {
                    continue;
                }
                let bits = |admitted: &mut dyn Iterator<Item = bool>| {
                    let admitted = admitted.zip(0_u32..).filter(|(admits, _)| *admits);
                    admitted.fold(0_u64, |bits, (_, i)| bits | 1_u64 << i)
                };
                let by_effect = self.by_effect.iter();
                let mut masks = bits(&mut by_effect.map(|mask| mask.admits(effect, value)));
                if masks == 0 && self.by_filter.is_empty() {
                    continue;
                }
                let uid = match uid {
                    Some(uid) => uid,
                    None => *uid.insert(materialize_site(label)?.allele_uid),
                };
                let holds = |alleles: &SelectedAlleles| alleles.holds_for(&uid, entry.gene);
                masks |= bits(&mut self.by_filter.iter().map(holds)) << self.by_effect.len();
                if masks == 0 || !self.selected.is_none_or(holds) {
                    continue;
                }
                out.push(Pick {
                    set: entry.gene,
                    uid,
                    masks,
                });
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    #[test]
    fn regions_are_found_by_any_base() {
        let mut contigs = ContigRegistry::new();
        let contig = contigs.register("chr1").unwrap();
        let text = "#names\nchr1\t100\t200\ta\n1\t150\t160\tb\nchr1\t400\t401\ta\nchr9\t1\t2\tc\n";
        let regions = NamedRegions::parse(text, &contigs).unwrap();
        assert_eq!(regions.names, ["a", "b"]);
        let at = |pos, bases| {
            let mut sets: Vec<u32> = regions.overlapping(contig, pos, bases).collect();
            sets.sort_unstable();
            sets
        };
        assert_eq!(at(99, 1), [0_u32; 0]);
        assert_eq!(at(99, 2), [0]);
        assert_eq!(at(155, 1), [0, 1]);
        assert_eq!(at(199, 1), [0]);
        assert_eq!(at(200, 1), [0_u32; 0]);
        assert_eq!(at(199, 300), [0, 0]);
        for bad in [
            "chr1\t5\t5\ta",
            "chr1\t5\t9",
            "chr1\t5\t9\t",
            "chr1 5 9 a",
            "chr8\t5\t9\ta",
        ] {
            assert!(NamedRegions::parse(bad, &contigs).is_err(), "{bad}");
        }
    }
}
