//! Where selected alleles can be, so that a scan can leave out the rest.
//!
//! Both functions follow the ways in which a tree can have the truth `goal`, and never leave out a
//! place where it can. Whatever says nothing about the place gives `None`.

use super::evaluate::{Leaf, NumberField, NumberTest, Tree};
use super::outcomes::Outcomes;
use super::syntax::Op;

/// Pairs of regions to compare before an intersection is given up for one of its sides.
const MAX_PAIRS: usize = 4_000_000;

/// A set of alleles by the place of their `REF`.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct Region {
    /// Name of the chromosome without `chr`, and `MT` for the mitochondrial one; `None` for all.
    pub chrom: Option<String>,
    /// Smallest and largest 1-based position of the first base of `REF`.
    pub first: u64,
    pub last: u64,
    /// The last base of `REF` is here or behind.
    pub reaches: u64,
}

impl Region {
    const EVERYWHERE: Self = Self {
        chrom: None,
        first: 0,
        last: u64::MAX,
        reaches: 0,
    };

    /// Whether an allele at a position from `first` to `last` of a chromosome, with at most
    /// `longest` bases in `REF`, can be in this region.
    pub fn admits(&self, chrom: &str, first: u64, last: u64, longest: u64) -> bool {
        let chrom = super::bed::plain_chrom(chrom);
        let here = self.chrom.as_deref().is_none_or(|own| own == chrom);
        let first = first.max(self.first);
        let last = last.min(self.last);
        here && first <= last && last.saturating_add(longest) > self.reaches
    }

    fn intersection(&self, other: &Self) -> Option<Self> {
        let chrom = match (&self.chrom, &other.chrom) {
            (Some(a), Some(b)) if a != b => return None,
            (Some(chrom), _) | (None, Some(chrom)) => Some(chrom.clone()),
            (None, None) => None,
        };
        let first = self.first.max(other.first);
        let last = self.last.min(other.last);
        let reaches = self.reaches.max(other.reaches);
        (first <= last).then_some(Self {
            chrom,
            first,
            last,
            reaches,
        })
    }
}

/// Follows the ways in which a tree can become `goal`: all parts have to agree, or any does.
fn follow<T>(
    tree: &Tree,
    goal: bool,
    leaf: &impl Fn(usize, bool) -> Option<T>,
    both: &impl Fn(T, T) -> T,
    either: &impl Fn(Vec<T>) -> T,
) -> Option<T> {
    let (parts, together) = match tree {
        Tree::Leaf(index) => return leaf(*index, goal),
        Tree::Not(part) => return follow(part, !goal, leaf, both, either),
        Tree::And(parts) => (parts, goal),
        Tree::Or(parts) => (parts, !goal),
    };
    let parts = parts.iter().map(|p| follow(p, goal, leaf, both, either));
    if together {
        return parts.flatten().reduce(both);
    }
    parts.collect::<Option<Vec<_>>>().map(either)
}

pub(super) fn regions(tree: &Tree, leaves: &[Leaf], goal: bool) -> Option<Vec<Region>> {
    let leaf = |index: usize, goal| leaves.get(index).and_then(|leaf| leaf_regions(leaf, goal));
    let either = |all: Vec<Vec<Region>>| tidy(all.into_iter().flatten().collect());
    let found = follow(tree, goal, &leaf, &intersect, &either)?;
    let found = tidy(found);
    (!found.contains(&Region::EVERYWHERE)).then_some(found)
}

fn tidy(mut regions: Vec<Region>) -> Vec<Region> {
    regions.sort_unstable();
    regions.dedup();
    regions
}

#[allow(clippy::needless_pass_by_value)] // As `follow` hands them over.
fn intersect(a: Vec<Region>, b: Vec<Region>) -> Vec<Region> {
    if a.len().saturating_mul(b.len()) > MAX_PAIRS {
        // Either side has all that the intersection has.
        return if a.len() < b.len() { a } else { b };
    }
    let pairs = a
        .iter()
        .flat_map(|a| b.iter().filter_map(|b| a.intersection(b)));
    tidy(pairs.collect())
}

fn leaf_regions(leaf: &Leaf, goal: bool) -> Option<Vec<Region>> {
    match (leaf, goal) {
        (Leaf::Chrom(names), true) => {
            let regions = names.iter().map(|name| Region {
                chrom: Some(name.clone()),
                ..Region::EVERYWHERE
            });
            Some(tidy(regions.collect()))
        }
        (Leaf::InBed(bed), true) => {
            let regions = bed.intervals().map(|(chrom, start, end)| Region {
                chrom: Some(chrom.to_owned()),
                first: 0,
                last: end,
                reaches: start.saturating_add(1),
            });
            Some(regions.collect())
        }
        (Leaf::Number(NumberField::Pos, test), _) => match test {
            NumberTest::Compare(op, limit) => {
                let op = if goal { *op } else { op.negated() };
                positions(op, *limit)
            }
            NumberTest::Among(values) if goal => {
                let regions = values.iter().map(|value| positions(Op::Equal, *value));
                Some(regions.collect::<Option<Vec<_>>>()?.concat())
            }
            NumberTest::Among(_) => None,
        },
        _ => None,
    }
}

/// The positions that a comparison leaves, or `None` if it leaves all or the number is too large.
fn positions(op: Op, limit: f64) -> Option<Vec<Region>> {
    let (first, last) = match op {
        Op::Equal => (limit.ceil(), Some(limit.floor())),
        Op::NotEqual => return None,
        Op::AtLeast => (limit.ceil(), None),
        Op::Above => (limit.floor() + 1.0, None),
        Op::AtMost => (0.0, Some(limit.floor())),
        Op::Below => (0.0, Some(limit.ceil() - 1.0)),
    };
    let last = match last {
        // No position is negative or a fraction.
        Some(last) if last < 0.0 || last < first => return Some(Vec::new()),
        Some(last) => whole(last)?,
        None => u64::MAX,
    };
    Some(vec![Region {
        first: whole(first.max(0.0))?,
        last,
        ..Region::EVERYWHERE
    }])
}

/// The number as an integer, if it is one that has an exact `f64`.
pub(super) fn whole(number: f64) -> Option<u64> {
    let exact = number.fract() == 0.0 && (0.0..=9e15).contains(&number);
    exact.then(|| format!("{:.0}", number.abs()).parse().ok())?
}

pub(super) fn genes(tree: &Tree, leaves: &[Leaf]) -> Option<Vec<u32>> {
    let leaf = |index: usize, goal| match leaves.get(index)? {
        // Rows without a gene have this truth, and no index to keep them by.
        Leaf::Gene(_, absent) if absent.contains(Outcomes::of(goal)) => None,
        Leaf::Gene(table, _) => {
            let wanted = Outcomes::of(goal);
            Some(table.iter().map(|truth| *truth == wanted).collect())
        }
        _ => None,
    };
    let both = |a: Vec<bool>, b: Vec<bool>| a.iter().zip(&b).map(|(a, b)| *a && *b).collect();
    let either = |all: Vec<Vec<bool>>| {
        let any = all.into_iter().reduce(|a, b| {
            let pairs = a.iter().zip(&b);
            pairs.map(|(a, b)| *a || *b).collect()
        });
        any.unwrap_or_default()
    };
    let found = follow(tree, true, &leaf, &both, &either)?;
    let indices = (0_u32..).zip(found).filter(|(_, wanted)| *wanted);
    Some(indices.map(|(index, _)| index).collect())
}
