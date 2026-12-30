//! Whether two heterozygous alleles of a person lie on different copies of the chromosome.
//!
//! Three things can prove it, and the first that says anything decides:
//!
//! 1. the **genotype**: a base can only be one of two things on one copy, `1/2` names two alleles of
//!    one line, and `*` says that the other copy is deleted;
//! 2. the **parents**, if only one of them can have passed on each allele;
//! 3. the **phase**, within one phase set.
//!
//! The parents and the phase together also connect alleles of different phase sets: if one allele of a
//! set is from the father, so are all on the same copy.

use std::collections::{BTreeMap, BTreeSet, HashMap};

/// Bases between two alleles up to which they can come from one line of a file.
const ONE_LINE: u64 = 50;

/// What is known of an allele in a parent.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InParent {
    /// There is no such person in the store, or no complete genotype.
    Unknown,
    Lacks,
    /// Has it, and also a copy without it.
    Has,
    /// Has nothing else, so every child gets it.
    Always,
}

/// Where a child has an allele from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Origin {
    Father,
    Mother,
    /// Neither parent has it.
    New,
    /// Both have it.
    Either,
    /// The father lacks it, and nothing is known of the mother.
    NotFather,
    NotMother,
    /// The father has it, and nothing is known of the mother.
    PerhapsFather,
    PerhapsMother,
    Unknown,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Side {
    Father,
    Mother,
}

impl Side {
    const fn other(self) -> Self {
        match self {
            Self::Father => Self::Mother,
            Self::Mother => Self::Father,
        }
    }
}

impl Origin {
    /// Origin of an allele that the child has on one of two copies.
    pub const fn of(father: InParent, mother: InParent) -> Self {
        use InParent::{Always, Has, Lacks, Unknown};
        match (father, mother) {
            (Lacks, Lacks) => Self::New,
            (Has | Always, Lacks) | (Always, Has | Unknown) => Self::Father,
            (Lacks, Has | Always) | (Has | Unknown, Always) => Self::Mother,
            (Has, Has) | (Always, Always) => Self::Either,
            (Lacks, Unknown) => Self::NotFather,
            (Unknown, Lacks) => Self::NotMother,
            (Has, Unknown) => Self::PerhapsFather,
            (Unknown, Has) => Self::PerhapsMother,
            (Unknown, Unknown) => Self::Unknown,
        }
    }

    /// The parent, if it is proven.
    pub const fn side(self) -> Option<Side> {
        match self {
            Self::Father => Some(Side::Father),
            Self::Mother => Some(Side::Mother),
            _ => None,
        }
    }

    pub const fn name(self) -> &'static str {
        match self {
            Self::Father => "father",
            Self::Mother => "mother",
            Self::New => "new",
            Self::Either => "either",
            Self::NotFather => "not_father",
            Self::NotMother => "not_mother",
            Self::PerhapsFather => "perhaps_father",
            Self::PerhapsMother => "perhaps_mother",
            Self::Unknown => "het",
        }
    }
}

/// The line of a file with a genotype of two different `ALT` alleles, as a capsule has it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SourceLine {
    pub pos: u32,
    /// Tells lines at one position apart.
    pub line: Option<i64>,
    /// Number of the allele in `ALT`.
    pub alt: u16,
    /// The genotype.
    pub alleles: [u16; 2],
}

impl SourceLine {
    /// Whether the genotype has these two alleles.
    fn has_both(&self, other: &Self) -> bool {
        if (self.pos, self.line) != (other.pos, other.line) {
            return false;
        }
        let [a, b] = self.alleles;
        if self.alt == other.alt {
            // Rounded capsules of older versions call the own allele of each record 1.
            a != b && [b, a] == other.alleles && (self.alt, a.max(b)) == (1, 2)
        } else {
            self.alleles == other.alleles
                && self.alleles.contains(&self.alt)
                && self.alleles.contains(&other.alt)
        }
    }
}

/// Alleles that are phased with each other have the same set.
pub type PhaseSet = (u8, Option<u32>);

/// An allele on one of two copies.
#[derive(Debug, Clone)]
pub struct Het<'a> {
    pub pos: u32,
    pub ref_bases: &'a [u8],
    pub alt_bases: &'a [u8],
    /// Reference span in base pairs for symbolic alleles (`<DEL>`, `<DUP>`, `<INV>`, ...).
    pub span: Option<u32>,
    pub origin: Origin,
    /// Phase set, and whether the allele is on the copy that is written first.
    pub phase: Option<(PhaseSet, bool)>,
    /// The other copy is `*`.
    pub other_deleted: bool,
    pub line: Option<&'a SourceLine>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Relation {
    /// On different copies.
    Trans,
    /// Nothing tells.
    Possible,
    /// On the same copy.
    Cis,
}

impl Relation {
    pub const fn name(self) -> &'static str {
        match self {
            Self::Trans => "trans",
            Self::Possible => "possible",
            Self::Cis => "cis",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Evidence {
    Genotype,
    Parents,
    Phase,
    /// The parents tell where a phase set comes from.
    PhaseAndParents,
    None,
}

impl Evidence {
    pub const fn name(self) -> &'static str {
        match self {
            Self::Genotype => "genotype",
            Self::Parents => "parents",
            Self::Phase => "phase",
            Self::PhaseAndParents => "phase+parents",
            Self::None => ".",
        }
    }
}

/// Everything but the bases that the relation of two alleles depends on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct Key {
    /// From the genotypes of the parents.
    side: Option<Side>,
    /// Index of the phase set, and whether it is the copy written first.
    phase: Option<(usize, bool)>,
    /// From those of the other alleles in the phase set.
    side_of_set: Option<Side>,
}

/// Numbers of pairs.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Counts {
    by_reason: BTreeMap<(Relation, Evidence), u64>,
    /// Pairs for which the parents and the phase disagree.
    pub contradictions: u64,
}

impl Counts {
    pub fn of(&self, relation: Relation) -> u64 {
        let same = self.by_reason.iter().filter(|((r, _), _)| *r == relation);
        same.map(|(_, count)| count).sum()
    }

    /// What proves the pairs in trans.
    pub fn evidence(&self) -> impl Iterator<Item = Evidence> {
        let trans = self.by_reason.iter();
        let trans = trans.filter(|((r, _), count)| *r == Relation::Trans && **count > 0);
        trans.map(|((_, evidence), _)| *evidence)
    }

    fn add(&mut self, a: &Key, b: &Key, pairs: u64) {
        let count = self.by_reason.entry(relation(a, b)).or_default();
        *count = count.saturating_add(pairs);
        if let (Some(side_a), Some(side_b)) = (a.side, b.side)
            && let (Some((set_a, first_a)), Some((set_b, first_b))) = (a.phase, b.phase)
            && set_a == set_b
            && (side_a == side_b) != (first_a == first_b)
        {
            self.contradictions = self.contradictions.saturating_add(pairs);
        }
    }

    /// Moves a pair to those that the genotype decides.
    fn set_apart(&mut self, a: &Key, b: &Key) {
        if let Some(count) = self.by_reason.get_mut(&relation(a, b)) {
            *count = count.saturating_sub(1);
        }
        let by_genotype = (Relation::Trans, Evidence::Genotype);
        let count = self.by_reason.entry(by_genotype).or_default();
        *count = count.saturating_add(1);
    }
}

/// Relation of two alleles by the parents and the phase.
fn relation(a: &Key, b: &Key) -> (Relation, Evidence) {
    let compare = |same: bool| if same { Relation::Cis } else { Relation::Trans };
    if let (Some(a), Some(b)) = (a.side, b.side) {
        return (compare(a == b), Evidence::Parents);
    }
    if let (Some((set_a, first_a)), Some((set_b, first_b))) = (a.phase, b.phase)
        && set_a == set_b
    {
        return (compare(first_a == first_b), Evidence::Phase);
    }
    let sides = [a, b].map(|key| key.side.or(key.side_of_set));
    match sides {
        [Some(a), Some(b)] => (compare(a == b), Evidence::PhaseAndParents),
        _ => (Relation::Possible, Evidence::None),
    }
}

fn keys(hets: &[Het<'_>]) -> Vec<Key> {
    let mut sets: HashMap<&PhaseSet, usize> = HashMap::new();
    // Parent of the copy written first in each set; `None` if its alleles disagree.
    let mut first_copy: HashMap<usize, Option<Side>> = HashMap::new();
    let mut out = Vec::with_capacity(hets.len());
    for het in hets {
        let phase = het.phase.as_ref().map(|(set, first)| {
            let new = sets.len();
            (*sets.entry(set).or_insert(new), *first)
        });
        let side = het.origin.side();
        if let (Some((set, first)), Some(side)) = (phase, side) {
            let of_first = if first { side } else { side.other() };
            let known = first_copy.entry(set).or_insert(Some(of_first));
            if *known != Some(of_first) {
                *known = None;
            }
        }
        out.push(Key {
            side,
            phase,
            side_of_set: None,
        });
    }
    for key in &mut out {
        if let (None, Some((set, first))) = (key.side, key.phase) {
            let of_first = first_copy.get(&set).copied().flatten();
            key.side_of_set = of_first.map(|side| if first { side } else { side.other() });
        }
    }
    out
}

/// Base symbolic SV type (e.g., `DEL` for `<DEL>` or `<DEL:ME>`), or `None` for non-symbolic
/// alleles.
#[must_use]
pub fn symbolic_sv_kind(alt_bases: &[u8]) -> Option<&[u8]> {
    let inner = alt_bases.strip_prefix(b"<")?.strip_suffix(b">")?;
    let kind = inner.split(|&b| b == b':').next()?;
    (!kind.is_empty()).then_some(kind)
}

/// Returns `true` if `alt_bases` is a symbolic deletion (`<DEL>`, `<DEL:...>`).
#[must_use]
pub fn is_symbolic_del(alt_bases: &[u8]) -> bool {
    symbolic_sv_kind(alt_bases).is_some_and(|k| k.eq_ignore_ascii_case(b"DEL"))
}

/// Deleted 0-based half-open reference interval `(start, end)` for a symbolic `<DEL>` (excluding
/// the 1-bp VCF anchor base at `pos`), or `None` if not a symbolic `<DEL>` with `span > 1`.
#[must_use]
pub fn symbolic_del_interval(pos: u32, alt_bases: &[u8], span: Option<u32>) -> Option<(u64, u64)> {
    let span = span.filter(|&s| s > 1 && is_symbolic_del(alt_bases))?;
    let start = u64::from(pos).saturating_add(1);
    let end = u64::from(pos).saturating_add(u64::from(span));
    (start < end).then_some((start, end))
}

/// Returns `true` if a non-symbolic allele at `pos` lies strictly inside a symbolic `<DEL>`.
#[must_use]
pub fn is_spanned_by_del(
    pos: u32,
    alt_bases: &[u8],
    del_pos: u32,
    del_alt: &[u8],
    del_span: Option<u32>,
) -> bool {
    if symbolic_sv_kind(alt_bases).is_some() {
        return false;
    }
    symbolic_del_interval(del_pos, del_alt, del_span)
        .is_some_and(|(start, end)| (start..end).contains(&u64::from(pos)))
}

/// Returns `true` if two same-type symbolic SVs share `>= 80%` reciprocal overlap.
#[must_use]
pub fn sv_reciprocal_overlap_80(
    a: (u32, &[u8], Option<u32>),
    b: (u32, &[u8], Option<u32>),
) -> bool {
    let (Some(kind_a), Some(kind_b)) = (symbolic_sv_kind(a.1), symbolic_sv_kind(b.1)) else {
        return false;
    };
    if !kind_a.eq_ignore_ascii_case(kind_b) {
        return false;
    }
    let (Some(span_a), Some(span_b)) = (a.2.filter(|&s| s > 1), b.2.filter(|&s| s > 1)) else {
        return false;
    };
    let a_start = u64::from(a.0).saturating_add(1);
    let a_end = u64::from(a.0).saturating_add(u64::from(span_a));
    let b_start = u64::from(b.0).saturating_add(1);
    let b_end = u64::from(b.0).saturating_add(u64::from(span_b));
    let len_a = a_end.saturating_sub(a_start);
    let len_b = b_end.saturating_sub(b_start);
    let overlap = a_end.min(b_end).saturating_sub(a_start.max(b_start));
    overlap > 0
        && overlap.saturating_mul(5) >= len_a.saturating_mul(4)
        && overlap.saturating_mul(5) >= len_b.saturating_mul(4)
}

/// The bases of `REF` that an allele replaces, and by what.
struct Change<'a> {
    start: u64,
    end: u64,
    by: &'a [u8],
}

impl<'a> Change<'a> {
    /// Returns the replaced reference interval for sequence alleles and symbolic `<DEL>` spans;
    /// `None` for other symbolic alleles (`<DUP>`, `<INV>`, etc.) or `<DEL>` without span.
    fn of(het: &Het<'a>) -> Option<Self> {
        if let Some((start, end)) = symbolic_del_interval(het.pos, het.alt_bases, het.span) {
            return Some(Self {
                start,
                end,
                by: b"",
            });
        }
        let is_base = |b: &u8| b.is_ascii_alphabetic();
        if !het.alt_bases.iter().all(is_base) || !het.ref_bases.iter().all(is_base) {
            return None;
        }
        let same = |(a, b): &(&u8, &u8)| a == b;
        let (ref_bases, alt_bases) = (het.ref_bases, het.alt_bases);
        let before = ref_bases.iter().zip(alt_bases).take_while(same).count();
        let (ref_bases, alt_bases) = (ref_bases.get(before..)?, alt_bases.get(before..)?);
        let behind = ref_bases.iter().rev().zip(alt_bases.iter().rev());
        let behind = behind.take_while(same).count();
        let start = u64::from(het.pos).saturating_add(u64::try_from(before).ok()?);
        let replaced = ref_bases.len().saturating_sub(behind);
        Some(Self {
            start,
            end: start.saturating_add(u64::try_from(replaced).ok()?),
            by: alt_bases.get(..alt_bases.len().saturating_sub(behind))?,
        })
    }

    fn removes(&self, pos: u32) -> bool {
        self.by.is_empty() && (self.start..self.end).contains(&pos.into())
    }

    /// The base at `pos` of a copy with the allele, which must replace as many bases as it brings.
    fn base(&self, pos: u64) -> Option<u8> {
        let len = u64::try_from(self.by.len()).ok()?;
        if self.end.saturating_sub(self.start) != len {
            return None;
        }
        let at = usize::try_from(pos.checked_sub(self.start)?).ok()?;
        self.by.get(at).copied()
    }
}

/// Whether one copy cannot have both alleles: they make different bases of the same one, or one is
/// where `*` says that the other copy is deleted.
///
/// A deletion over another allele alone proves nothing: in a repeat, it could as well be written
/// beside it.
fn exclude_each_other(a: &Het<'_>, b: &Het<'_>) -> bool {
    let (Some(change_a), Some(change_b)) = (Change::of(a), Change::of(b)) else {
        return false;
    };
    if (b.other_deleted && change_a.removes(b.pos)) || (a.other_deleted && change_b.removes(a.pos))
    {
        return true;
    }
    let shared = change_a.start.max(change_b.start)..change_a.end.min(change_b.end);
    let mut bases = shared.map(|pos| change_a.base(pos).zip(change_b.base(pos)));
    bases.any(|bases| bases.is_some_and(|(a, b)| a != b))
}

/// The alleles that a person has on one of two copies of a gene.
pub struct Pairs<'a> {
    pub hets: Vec<Het<'a>>,
    /// Original indices of `hets` retained after deduplicating overlapping same-type SVs.
    pub kept: Vec<usize>,
    keys: Vec<Key>,
    /// Pairs, smaller index first, that the genotype shows to be on different copies.
    apart: BTreeSet<(usize, usize)>,
    /// `0/1` heterozygous alleles lying inside a heterozygous symbolic `<DEL>`.
    sv_contradictions: u64,
    /// Whether another pair could be of one line.
    asks_for_lines: bool,
}

impl<'a> Pairs<'a> {
    /// `hets` ascend by position. Duplicate same-type symbolic SVs with `>= 80%` reciprocal
    /// overlap are collapsed to a single hit UNLESS parents or phase prove them in `trans`.
    pub fn new(hets: Vec<Het<'a>>) -> Self {
        let raw_keys = keys(&hets);
        let mut deduped: Vec<Het<'a>> = Vec::with_capacity(hets.len());
        let mut kept: Vec<usize> = Vec::with_capacity(hets.len());
        let mut kept_keys: Vec<Key> = Vec::with_capacity(hets.len());
        for (idx, (het, key)) in hets.into_iter().zip(raw_keys).enumerate() {
            let duplicate = deduped.iter().zip(&kept_keys).any(|(prev, prev_key)| {
                sv_reciprocal_overlap_80(
                    (prev.pos, prev.alt_bases, prev.span),
                    (het.pos, het.alt_bases, het.span),
                ) && relation(prev_key, &key).0 != Relation::Trans
            });
            if !duplicate {
                deduped.push(het);
                kept.push(idx);
                kept_keys.push(key);
            }
        }
        let mut out = Self {
            hets: deduped,
            kept,
            keys: kept_keys,
            apart: BTreeSet::new(),
            sv_contradictions: 0,
            asks_for_lines: false,
        };
        out.compare_neighbours();
        out
    }

    /// Whether the lines of the source files can say more.
    pub const fn asks_for_lines(&self) -> bool {
        self.asks_for_lines
    }

    fn compare_neighbours(&mut self) {
        let end = |het: &Het<'_>| {
            let ref_len = u64::try_from(het.ref_bases.len()).unwrap_or(u64::MAX);
            let len = het.span.map_or(ref_len, |s| u64::from(s).max(ref_len));
            u64::from(het.pos).saturating_add(len)
        };
        for (i, a) in self.hets.iter().enumerate() {
            let reach = end(a).saturating_add(ONE_LINE);
            let later = self.hets.iter().enumerate().skip(i.saturating_add(1));
            for (j, b) in later.take_while(|(_, b)| u64::from(b.pos) <= reach) {
                let one_line = a.line.zip(b.line).is_some_and(|(a, b)| a.has_both(b));
                if (!b.other_deleted
                    && is_spanned_by_del(b.pos, b.alt_bases, a.pos, a.alt_bases, a.span))
                    || (!a.other_deleted
                        && is_spanned_by_del(a.pos, a.alt_bases, b.pos, b.alt_bases, b.span))
                {
                    self.sv_contradictions = self.sv_contradictions.saturating_add(1);
                }
                if one_line || exclude_each_other(a, b) {
                    self.apart.insert((i, j));
                } else if self.relation(i, j).0 != Relation::Trans {
                    self.asks_for_lines = true;
                }
            }
        }
    }

    /// Relation of the alleles `i < j`.
    pub fn relation(&self, i: usize, j: usize) -> (Relation, Evidence) {
        if self.apart.contains(&(i, j)) {
            return (Relation::Trans, Evidence::Genotype);
        }
        match (self.keys.get(i), self.keys.get(j)) {
            (Some(a), Some(b)) => relation(a, b),
            _ => (Relation::Possible, Evidence::None),
        }
    }

    /// Counts the pairs without looking at each, as a gene can have thousands of alleles.
    pub fn counts(&self) -> Counts {
        let mut groups: BTreeMap<Key, u64> = BTreeMap::new();
        for key in &self.keys {
            let count = groups.entry(*key).or_default();
            *count = count.saturating_add(1);
        }
        let mut out = Counts::default();
        for (nth, (a, n)) in groups.iter().enumerate() {
            out.add(a, a, n.saturating_mul(n.saturating_sub(1)) / 2);
            for (b, m) in groups.iter().skip(nth.saturating_add(1)) {
                out.add(a, b, n.saturating_mul(*m));
            }
        }
        for (i, j) in &self.apart {
            if let (Some(a), Some(b)) = (self.keys.get(*i), self.keys.get(*j)) {
                out.set_apart(a, b);
            }
        }
        out.contradictions = out.contradictions.saturating_add(self.sv_contradictions);
        out
    }
}

#[cfg(test)]
#[path = "compound_pairs_tests.rs"]
mod tests;
