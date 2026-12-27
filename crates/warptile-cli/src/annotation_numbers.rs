//! Numeric fields of an annotation layer: one number per allele, and the genes that differ from it.
//!
//! Most numbers are the same for all genes of an allele. A column therefore holds the one of each allele
//! that counts by the [`NumberRule`] of the field, mostly the largest, and a sorted list of the genes
//! with another number or none.

use std::collections::BTreeMap;

use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use crate::annotation_layer::{GeneEffect, retain};
use crate::annotation_rules::NumberRule;

type Rows = [Option<Vec<GeneEffect>>];

/// One field in one window. `NaN` stands for no number.
#[derive(Debug, Default, Clone)]
pub struct NumberColumn {
    /// Per site, over all its genes.
    best: Vec<f32>,
    /// Site, position of the gene in its row, and the number of that gene if it is not the first.
    /// Ascending.
    exceptions: Vec<(usize, usize, f32)>,
}

impl NumberColumn {
    /// The number of a site and the gene at position `gene` of its row, or the one of all genes that
    /// counts.
    /// `NaN` if there is none.
    pub fn get(&self, site: usize, gene: Option<usize>) -> f32 {
        let best = || self.best.get(site).copied().unwrap_or(f32::NAN);
        let Some(gene) = gene.filter(|_| !self.exceptions.is_empty()) else {
            return best();
        };
        let found = self
            .exceptions
            .binary_search_by_key(&(site, gene), |(s, g, _)| (*s, *g));
        let exception = found.ok().and_then(|i| self.exceptions.get(i));
        exception.map_or_else(best, |(.., value)| *value)
    }

    /// Keeps the sites with a flag in `keep` and numbers them anew.
    pub fn retain(&mut self, keep: &[bool]) {
        retain(&mut self.best, keep);
        let mut kept = 0_usize;
        let new: Vec<Option<usize>> = keep
            .iter()
            .map(|keep| {
                let index = keep.then_some(kept);
                kept = kept.saturating_add(usize::from(*keep));
                index
            })
            .collect();
        self.exceptions.retain_mut(|(site, ..)| {
            let index = new.get(*site).copied().flatten();
            *site = index.unwrap_or(*site);
            index.is_some()
        });
    }

    /// Reads a column of version 1 of the format, or the first part of one of version 2.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] if the data end before.
    pub fn decode_best(cur: &mut WireCursor<'_>, sites: usize) -> Result<Self, CoreError> {
        Ok(Self {
            best: (0..sites)
                .map(|_| cur.read_f32())
                .collect::<Result<_, _>>()?,
            exceptions: Vec::new(),
        })
    }

    /// Writes what [`Self::decode_best`] reads.
    pub fn encode_best(&self, w: &mut WireWriter) {
        for value in &self.best {
            w.write_f32(*value);
        }
    }

    /// Writes the exceptions: their count, the distances between them, counted in genes over all
    /// sites of the window, and the numbers.
    pub fn encode_exceptions(&self, rows: &Rows, w: &mut WireWriter) {
        let count = |n: usize| u64::try_from(n).unwrap_or(u64::MAX);
        w.write_varint_u64(count(self.exceptions.len()));
        let (mut site, mut start, mut next) = (0, 0_usize, 0);
        for (of, gene, _) in &self.exceptions {
            for row in rows.get(site..*of).unwrap_or_default().iter().flatten() {
                start = start.saturating_add(row.len());
            }
            site = *of;
            let index = start.saturating_add(*gene);
            w.write_varint_u64(count(index.saturating_sub(next)));
            next = index.saturating_add(1);
        }
        for (.., value) in &self.exceptions {
            w.write_f32(*value);
        }
    }

    /// Reads what [`Self::encode_exceptions`] wrote.
    ///
    /// # Errors
    /// Returns decoding errors, also for genes that `rows` does not have and for numbers that count
    /// more than that of the allele by `rule`.
    pub fn decode_exceptions(
        &mut self,
        rows: &Rows,
        rule: NumberRule,
        cur: &mut WireCursor<'_>,
    ) -> Result<(), CoreError> {
        let damaged = || CoreError::Codec("annotation layer: number of an unknown gene".to_owned());
        let mut rows = rows.iter().map(|r| r.as_ref().map_or(0, Vec::len));
        let mut rows = rows.by_ref().enumerate();
        // The site, its first gene, and the first gene after it.
        let (mut site, mut start, mut end) = (0, 0_usize, 0_usize);
        let mut next = 0_usize;
        for _ in 0..cur.read_varint_u64()? {
            let distance = usize::try_from(cur.read_varint_u64()?).ok();
            let index = distance.and_then(|d| next.checked_add(d));
            let index = index.ok_or_else(damaged)?;
            while index >= end {
                let (row, genes) = rows.next().ok_or_else(damaged)?;
                (site, start) = (row, end);
                end = end.saturating_add(genes);
            }
            self.exceptions
                .push((site, index.saturating_sub(start), f32::NAN));
            next = index.saturating_add(1);
        }
        for (site, _, value) in &mut self.exceptions {
            *value = cur.read_f32()?;
            let best = self.best.get(*site).copied().unwrap_or(f32::NAN);
            if best.is_nan() || same(*value, best) || !same(rule.pick(*value, best), best) {
                return Err(damaged());
            }
        }
        Ok(())
    }
}

/// The numbers of one site for a table: one if all `genes`, given by their positions, have the same,
/// and otherwise one per gene, separated by semicolons. `NA` stands for no number.
pub fn number_cell(
    column: &NumberColumn,
    site: usize,
    genes: impl IntoIterator<Item = usize>,
) -> String {
    let text = |gene| {
        let value = column.get(site, gene);
        if value.is_nan() {
            "NA".to_owned()
        } else {
            value.to_string()
        }
    };
    join_genes(genes.into_iter().map(|g| text(Some(g))).collect()).unwrap_or_else(|| text(None))
}

/// Joins the cells of genes by semicolons, or gives one of them if all are the same; `None` without
/// any.
pub fn join_genes(mut cells: Vec<String>) -> Option<String> {
    if cells.iter().all(|cell| Some(cell) == cells.first()) {
        return cells.pop();
    }
    Some(cells.join(";"))
}

/// One field in one window while it is collected.
#[derive(Debug, Default)]
pub struct NumberDraft {
    rule: NumberRule,
    /// Per site what is said about the allele as such; empty if nothing is.
    of_allele: Vec<f32>,
    /// Per site the number that counts of its genes; empty if none has any.
    of_genes: Vec<f32>,
    /// The genes with another number, by site and index of the gene in the header.
    exceptions: BTreeMap<(usize, u32), f32>,
}

/// Whether two numbers are equal or both missing.
fn same(a: f32, b: f32) -> bool {
    a.partial_cmp(&b).is_some_and(std::cmp::Ordering::is_eq) || (a.is_nan() && b.is_nan())
}

/// Adds a number to those of a site. A column without any is empty.
fn unite(rule: NumberRule, column: &mut Vec<f32>, [site, sites]: [usize; 2], value: f32) {
    if value.is_nan() {
        return;
    }
    column.resize(sites, f32::NAN);
    if let Some(cell) = column.get_mut(site) {
        *cell = rule.pick(*cell, value);
    }
}

impl NumberDraft {
    /// A field without numbers.
    pub fn new(rule: NumberRule) -> Self {
        Self {
            rule,
            ..Self::default()
        }
    }

    /// Adds what a record says about one of the `sites`: as such, and about each of its genes, also
    /// those without a number. `known` are the genes of earlier records.
    pub fn add(
        &mut self,
        [site, sites]: [usize; 2],
        of_allele: f32,
        of_genes: &[(u32, f32)],
        known: &[GeneEffect],
    ) {
        let rule = self.rule;
        unite(rule, &mut self.of_allele, [site, sites], of_allele);
        let first = of_genes.first().map_or(f32::NAN, |(_, value)| *value);
        if known.is_empty() && of_genes.iter().all(|(_, value)| same(*value, first)) {
            unite(rule, &mut self.of_genes, [site, sites], first);
            return;
        }
        let before = self.of_genes.get(site).copied().unwrap_or(f32::NAN);
        let mut genes: BTreeMap<u32, f32> = BTreeMap::new();
        for GeneEffect { gene, .. } in known {
            let exception = self.exceptions.remove(&(site, *gene));
            genes.insert(*gene, exception.unwrap_or(before));
        }
        for (gene, value) in of_genes {
            let slot = genes.entry(*gene).or_insert(f32::NAN);
            *slot = rule.pick(*slot, *value);
        }
        let best = genes.values().fold(f32::NAN, |a, b| rule.pick(a, *b));
        unite(rule, &mut self.of_genes, [site, sites], best);
        for (gene, value) in genes {
            if !same(value, best) {
                self.exceptions.insert((site, gene), value);
            }
        }
    }

    /// The column, given the final genes of each site. What is said about an allele as such holds for
    /// each of its genes.
    pub fn build(self, rows: &Rows) -> NumberColumn {
        let get = |column: &[f32], site: usize| column.get(site).copied().unwrap_or(f32::NAN);
        let of_allele = |site| get(&self.of_allele, site);
        let best: Vec<f32> = (0..rows.len())
            .map(|site| self.rule.pick(of_allele(site), get(&self.of_genes, site)))
            .collect();
        let exceptions = self.exceptions.iter().filter_map(|((site, gene), value)| {
            let value = self.rule.pick(*value, of_allele(*site));
            let row = rows.get(*site)?.as_ref()?;
            let position = row.iter().position(|e| e.gene == *gene)?;
            (!same(value, get(&best, *site))).then_some((*site, position, value))
        });
        let mut exceptions: Vec<(usize, usize, f32)> = exceptions.collect();
        exceptions.sort_unstable_by_key(|(site, gene, _)| (*site, *gene));
        NumberColumn { best, exceptions }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::unnecessary_wraps)]
    use super::*;

    const NONE: f32 = f32::NAN;

    fn row(genes: &[u32]) -> Option<Vec<GeneEffect>> {
        let row = genes.iter().map(|&gene| GeneEffect { gene, effect: 0 });
        Some(row.collect())
    }

    fn cells(column: &NumberColumn, rows: &Rows) -> Vec<String> {
        let sites = rows.iter().enumerate();
        let genes = |row: &Option<Vec<GeneEffect>>| row.as_ref().map_or(0, Vec::len);
        sites
            .map(|(site, row)| number_cell(column, site, 0..genes(row)))
            .collect()
    }

    fn encoded(column: &NumberColumn, rows: &Rows) -> Vec<u8> {
        let mut w = WireWriter::new();
        column.encode_best(&mut w);
        column.encode_exceptions(rows, &mut w);
        w.into_bytes()
    }

    fn decoded(bytes: &[u8], rows: &Rows) -> Result<NumberColumn, CoreError> {
        let mut cur = WireCursor::new(bytes);
        let mut out = NumberColumn::decode_best(&mut cur, rows.len())?;
        out.decode_exceptions(rows, NumberRule::Largest, &mut cur)?;
        assert!(cur.is_eof());
        Ok(out)
    }

    /// Sites with their genes, and what is said about them in this order.
    fn example() -> (Vec<Option<Vec<GeneEffect>>>, NumberColumn) {
        let rows = vec![row(&[4, 9]), None, row(&[]), row(&[9, 4, 1]), row(&[4])];
        let mut draft = NumberDraft::default();
        let mut add = |site, of_allele, genes: &[(u32, f32)], known: &[u32]| {
            let known = row(known).unwrap();
            draft.add([site, 5], of_allele, genes, &known);
        };
        add(0, NONE, &[(9, 2.0)], &[]);
        add(0, NONE, &[(4, 7.0)], &[9]);
        add(0, NONE, &[(9, 3.0), (4, NONE)], &[4, 9]);
        add(2, 0.0, &[], &[]);
        add(3, NONE, &[(1, -1.0), (4, NONE), (9, 5.0)], &[]);
        add(4, 1.5, &[(4, 1.0)], &[]);
        let column = draft.build(&rows);
        (rows, column)
    }

    #[test]
    fn each_gene_has_its_own_largest_number() {
        let (rows, column) = example();
        let expected = ["7;3", "NA", "0", "5;NA;-1", "1.5"];
        assert_eq!(cells(&column, &rows), expected);
        let largest = |site| column.get(site, None);
        assert_eq!([largest(0), largest(2), largest(3)], [7.0, 0.0, 5.0]);
        assert!(largest(1).is_nan() && largest(9).is_nan());
        assert_eq!(number_cell(&column, 3, [1]), "NA");
        assert_eq!(number_cell(&column, 3, [0, 2]), "5;-1");
        let read = decoded(&encoded(&column, &rows), &rows).unwrap();
        assert_eq!(cells(&read, &rows), expected);
        assert_eq!(read.exceptions.len(), 3);
    }

    #[test]
    fn a_number_that_all_genes_share_is_stored_once() {
        let rows = [row(&[0, 1]), row(&[0, 1])];
        let mut draft = NumberDraft::default();
        draft.add([0, 2], NONE, &[(0, 1.0), (1, 1.0)], &[]);
        // Two records, the second of which makes the genes equal.
        draft.add([1, 2], NONE, &[(0, 1.0), (1, 2.0)], &[]);
        draft.add([1, 2], NONE, &[(0, 2.0)], &row(&[0, 1]).unwrap());
        assert!(draft.exceptions.is_empty());
        let column = draft.build(&rows);
        assert_eq!(encoded(&column, &rows).len(), 2 * 4 + 1);
        assert_eq!(cells(&column, &rows), ["1", "2"]);
    }

    #[test]
    fn a_number_of_the_allele_holds_for_genes_named_later() {
        let mut draft = NumberDraft::default();
        draft.add([0, 1], 3.0, &[], &[]);
        draft.add([0, 1], NONE, &[(0, 4.0), (1, 2.0), (2, NONE)], &[]);
        let rows = [row(&[0, 1, 2])];
        assert_eq!(cells(&draft.build(&rows), &rows), ["4;3;3"]);
    }

    #[test]
    fn removed_sites_take_their_numbers_along() {
        let (mut rows, mut column) = example();
        let keep = [false, true, true, true, false];
        column.retain(&keep);
        retain(&mut rows, &keep);
        assert_eq!(cells(&column, &rows), ["NA", "0", "5;NA;-1"]);
        assert_eq!(column.exceptions.len(), 2);
    }

    #[test]
    fn damaged_exceptions_are_errors() {
        let (rows, column) = example();
        let bytes = encoded(&column, &rows);
        for len in 0..bytes.len() {
            assert!(decoded(bytes.get(..len).unwrap(), &rows).is_err());
        }
        let with = |exceptions: &[u8]| {
            let mut cur = WireCursor::new(exceptions);
            let mut column = column.clone();
            column.exceptions.clear();
            column.decode_exceptions(&rows, NumberRule::Largest, &mut cur)
        };
        let number = |value: f32| value.to_le_bytes();
        let one = |gene: u8, value| [&[1, gene][..], &number(value)].concat();
        assert!(with(&one(5, 1.0)).is_ok());
        assert!(with(&one(6, 1.0)).is_err(), "no such gene");
        assert!(with(&one(0, 7.0)).is_err(), "not below the largest");
        let far = [0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 1];
        assert!(with(&[&[2, 0][..], &far, &number(1.0), &number(1.0)].concat()).is_err());
        assert!(with(&far).is_err());
    }
}
