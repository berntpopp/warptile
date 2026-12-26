//! Intervals of `in_bed`, and names of chromosomes with or without `chr`.

use std::collections::BTreeMap;

/// One name for all ways to write a chromosome: without `chr`, and `MT` for `M`.
pub(super) fn plain_chrom(name: &str) -> &str {
    match name.strip_prefix("chr").unwrap_or(name) {
        "M" => "MT",
        plain => plain,
    }
}

/// Disjoint 0-based half-open intervals per chromosome, in ascending order.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(super) struct Bed {
    chroms: BTreeMap<String, Vec<(u64, u64)>>,
    /// The chromosomes as first written in the file, in its order.
    written: Vec<String>,
}

impl Bed {
    /// Reads the lines of a BED file and widens each interval by `padding` on both sides.
    pub fn parse(text: &str, padding: u64) -> Result<Self, String> {
        let mut bed = Self::default();
        for (index, line) in text.trim_start_matches('\u{feff}').lines().enumerate() {
            let mut cells = line.split_ascii_whitespace();
            let Some(chrom) = cells.next() else {
                continue;
            };
            if chrom.starts_with('#') || matches!(chrom, "track" | "browser") {
                continue;
            }
            let mut number = || cells.next()?.parse::<u32>().ok().map(u64::from);
            let interval = number().zip(number()).filter(|(start, end)| start <= end);
            let (start, end) =
                interval.ok_or_else(|| format!("line {} is not a BED interval", index + 1))?;
            if start == end {
                continue;
            }
            let intervals = bed.chroms.entry(plain_chrom(chrom).to_owned()).or_default();
            if intervals.is_empty() {
                bed.written.push(chrom.to_owned());
            }
            intervals.push((start.saturating_sub(padding), end.saturating_add(padding)));
        }
        for intervals in bed.chroms.values_mut() {
            intervals.sort_unstable();
            let mut merged: Vec<(u64, u64)> = Vec::with_capacity(intervals.len());
            for (start, end) in intervals.drain(..) {
                match merged.last_mut() {
                    Some(last) if start <= last.1 => last.1 = last.1.max(end),
                    _ => merged.push((start, end)),
                }
            }
            *intervals = merged;
        }
        Ok(bed)
    }

    pub fn is_empty(&self) -> bool {
        self.chroms.is_empty()
    }

    /// The chromosomes as the file writes them.
    pub fn chroms(&self) -> &[String] {
        &self.written
    }

    /// Whether an interval has one of the `length` bases from the 1-based position `pos` on.
    pub fn overlaps(&self, chrom: &str, pos: u64, length: u64) -> bool {
        let Some(intervals) = self.chroms.get(plain_chrom(chrom)) else {
            return false;
        };
        let next = intervals.partition_point(|(_, end)| *end < pos);
        let next = intervals.get(next);
        next.is_some_and(|(start, _)| start.saturating_add(1) < pos.saturating_add(length))
    }

    /// Chromosome by its [`plain_chrom`], start and end of each interval.
    pub fn intervals(&self) -> impl Iterator<Item = (&str, u64, u64)> {
        let chroms = self.chroms.iter();
        chroms.flat_map(|(chrom, all)| all.iter().map(move |(s, e)| (chrom.as_str(), *s, *e)))
    }
}
