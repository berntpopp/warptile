//! A checked expression and its truth for one allele and one gene.

#[path = "evaluate_sv.rs"]
mod evaluate_sv;

use std::collections::BTreeSet;

use super::bed::{Bed, plain_chrom};
use super::check::{KINDS, compile};
use super::error::FilterError;
use super::genotype::GenotypeCondition;
use super::outcomes::Outcomes;
use super::prune::{self, Region};
use super::schema::{Group, Schema, Sources};
use super::syntax::{GroupNumber, Op};
use warptile_analytics::AlleleTally;
use warptile_core::popgen::hwe_mid_p;
use warptile_io::SvFormatMetrics;

/// Counts over all samples of the store.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct StoredCounts {
    pub ac: u64,
    pub an: u64,
    pub carriers: u64,
}

/// Least and largest numbers of alleles that a group can have.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AlleleBounds {
    pub ac: [u64; 2],
    pub an: [u64; 2],
}

impl AlleleBounds {
    /// Those of all samples but `excluded` ones, who have two copies of a locus at most, if all
    /// samples have `ac` of `an` alleles.
    pub fn without(excluded: u64, ac: u64, an: u64) -> Self {
        let missing = excluded.saturating_mul(2);
        Self {
            ac: [ac.saturating_sub(missing), ac],
            an: [an.saturating_sub(missing), an],
        }
    }
}

/// What is known of an allele without its genotypes. Only what the expression asks for is read.
pub trait SiteValues {
    fn chrom(&self) -> &str;
    /// 1-based position of the first base of `REF`.
    fn pos(&self) -> u32;
    fn reference(&self) -> &str;
    fn alternate(&self) -> &str;
    fn counts(&self) -> StoredCounts;
    /// Samples with one of two copies, and samples with only this allele.
    fn hets_and_homs(&self) -> (u64, u64);
    /// Mid-p value of the Hardy-Weinberg test; `NaN` if missing.
    fn hwe(&self) -> f64;
    /// Alleles of a [`SampleTest`] by its index, as far as the counts of all samples tell. Only if
    /// they are stored, as counting genotypes for this would be no gain.
    fn bounds(&self, _test: usize) -> Option<AlleleBounds> {
        None
    }
    /// Value of a numeric field of the annotation by its index; `NaN` if missing.
    fn number(&self, field: usize) -> f32;
    /// Values of a text field of the annotation by its index; empty if missing.
    fn texts(&self, field: usize) -> Vec<&str>;
    /// Reference span in base pairs for symbolic alleles (`<DEL>`, `<DUP>`, `<INV>`, ...), if known.
    fn symbolic_span(&self) -> Option<u32> {
        None
    }
    /// Carrier-level SV `FORMAT` metrics (`CN`, `QS`, `NP`, `PE`/`PR`, `SR`), if stored.
    fn sv_metrics(&self) -> &[SvFormatMetrics] {
        &[]
    }
}

/// Result of a [`SampleTest`] for one allele.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SampleCount {
    /// Samples of the group for which the condition holds.
    pub holds: u32,
    /// Samples of the group with a copy of the locus.
    pub with_locus: u32,
    /// Further samples for which it may hold, depending on their reads.
    pub open: u32,
    /// Alleles of the samples with a genotype, for [`SampleTest::alleles`].
    pub alleles: AlleleTally,
}

/// Samples that an expression counts.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleTest {
    pub group: Group,
    pub condition: GenotypeCondition,
    /// Only callsets of this technology count, if given.
    pub technology: Option<String>,
    /// Whether their alleles are needed, too.
    pub alleles: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum NumberField {
    Pos,
    Ac,
    An,
    Af,
    Carriers,
    Hets,
    Homs,
    Hwe,
    Cn,
    Qs,
    Np,
    Pe,
    Sr,
}

#[derive(Debug, Clone, PartialEq)]
pub(super) enum NumberTest<T> {
    Compare(Op, T),
    Among(Vec<T>),
}

impl<T: PartialOrd + Copy> NumberTest<T> {
    /// Truth for a number, unknown for `NaN`.
    fn outcome(&self, value: T) -> Outcomes {
        if value.partial_cmp(&value).is_none() {
            return Outcomes::UNKNOWN;
        }
        Outcomes::of(match self {
            Self::Compare(op, limit) => op.holds(value, *limit),
            Self::Among(values) => values.contains(&value),
        })
    }
}

impl NumberTest<f64> {
    /// Every truth that the numbers of 0 to `open` further samples have, and maybe others. The
    /// number grows with the samples.
    fn outcomes(&self, open: u32, number: impl Fn(u32) -> f64) -> Outcomes {
        self.between(number(0), number(open))
    }

    /// Every truth that the numbers from `first` to `last` have, and maybe others.
    fn between(&self, first: f64, last: f64) -> Outcomes {
        let outcome = self.outcome(first);
        if first.is_nan() || first.total_cmp(&last).is_eq() {
            return outcome;
        }
        let may_pass = match self {
            // Neither end tells about the numbers between them.
            Self::Compare(Op::Equal | Op::NotEqual, limit) => first <= *limit && *limit <= last,
            Self::Compare(..) => outcome != self.outcome(last),
            Self::Among(_) => true,
        };
        if may_pass {
            Outcomes::TRUE_OR_FALSE
        } else {
            outcome
        }
    }
}

/// A numeric expression evaluated to `f64` for operand-vs-operand or `abs(a - b)` comparisons.
#[derive(Debug, Clone)]
pub(super) enum NumericExpr {
    Field(NumberField),
    Column(usize),
    Count(usize),
    Fraction(usize),
    GroupNumber(usize, GroupNumber),
    AbsDiff(Box<Self>, Box<Self>),
}

impl NumericExpr {
    fn cost(&self) -> u8 {
        match self {
            Self::Field(NumberField::Pos) => 0,
            Self::Column(_) => 1,
            Self::Field(_) => 2,
            Self::Count(_) | Self::Fraction(_) | Self::GroupNumber(..) => 3,
            Self::AbsDiff(a, b) => a.cost().max(b.cost()),
        }
    }

    fn uses_annotation(&self) -> bool {
        match self {
            Self::Column(_) => true,
            Self::AbsDiff(a, b) => a.uses_annotation() || b.uses_annotation(),
            _ => false,
        }
    }

    fn uses_hets_or_homs(&self) -> bool {
        match self {
            Self::Field(NumberField::Hets | NumberField::Homs) => true,
            Self::AbsDiff(a, b) => a.uses_hets_or_homs() || b.uses_hets_or_homs(),
            _ => false,
        }
    }

    fn uses_sv_metrics(&self) -> bool {
        match self {
            Self::Field(f) => f.is_sv_metric(),
            Self::AbsDiff(a, b) => a.uses_sv_metrics() || b.uses_sv_metrics(),
            _ => false,
        }
    }

    /// Evaluates to `None` when genotype counts are not yet available or still open.
    fn eval<S: SiteValues + ?Sized>(&self, row: &Row<'_, S>) -> Option<f64> {
        match self {
            Self::Field(field) => Some(field.value(row.site, row.carrier)),
            Self::Column(field) => Some(f64::from(row.site.number(*field))),
            Self::Count(test) => {
                let c = row.counts?.get(*test)?;
                (c.open == 0).then(|| f64::from(c.holds))
            }
            Self::Fraction(test) => {
                let c = row.counts?.get(*test)?;
                (c.open == 0).then(|| f64::from(c.holds) / f64::from(c.with_locus))
            }
            Self::GroupNumber(test, number) => {
                let c = row.counts?.get(*test)?;
                (c.open == 0).then(|| number.value(&c.alleles))
            }
            Self::AbsDiff(a, b) => Some((a.eval(row)? - b.eval(row)?).abs()),
        }
    }
}

/// A condition without parts. Texts of the annotation are compared once, for tables by index.
#[derive(Debug, Clone)]
pub(super) enum Leaf {
    /// Names as [`plain_chrom`] gives them.
    Chrom(Vec<String>),
    Ref(Vec<String>),
    Alt(Vec<String>),
    /// By index in [`KINDS`].
    Kind([bool; KINDS.len()]),
    Number(NumberField, NumberTest<f64>),
    NumberMissing(NumberField),
    Column(usize, NumberTest<f32>),
    ColumnMissing(usize),
    Text(usize, BTreeSet<String>),
    TextMissing(usize),
    /// Truth by index of the gene, and without a gene.
    Gene(Vec<Outcomes>, Outcomes),
    /// Truth by index of the effect, and without a gene.
    Effect(Vec<Outcomes>, Outcomes),
    InBed(Bed),
    /// By index of the sample test.
    Count(usize, NumberTest<f64>),
    Fraction(usize, NumberTest<f64>),
    /// About the alleles of a sample test.
    GroupNumber(usize, GroupNumber, NumberTest<f64>),
    /// Compound numeric expression compared with a literal (`abs(a - b) <= 0.05`).
    NumericCompare(NumericExpr, NumberTest<f64>),
    /// Comparison between two numeric expressions (`af(cases) > af(controls)`).
    CompareExpr(NumericExpr, Op, NumericExpr),
    Never,
}

#[derive(Debug, Clone)]
pub(super) enum Tree {
    /// By index in [`Filter::leaves`].
    Leaf(usize),
    Not(Box<Self>),
    And(Vec<Self>),
    Or(Vec<Self>),
}

impl Tree {
    /// Puts parts that need less to be read before others, as a part can make the rest needless.
    pub fn cheapest_first(&mut self, leaves: &[Leaf]) -> u8 {
        match self {
            Self::Leaf(index) => leaves.get(*index).map_or(0, Leaf::cost),
            Self::Not(part) => part.cheapest_first(leaves),
            Self::And(parts) | Self::Or(parts) => {
                let mut ranked: Vec<(u8, Self)> = Vec::with_capacity(parts.len());
                for mut part in parts.drain(..) {
                    ranked.push((part.cheapest_first(leaves), part));
                }
                ranked.sort_by_key(|(cost, _)| *cost);
                let most = ranked.last().map_or(0, |(cost, _)| *cost);
                parts.extend(ranked.into_iter().map(|(_, part)| part));
                most
            }
        }
    }

    pub fn negated(self, negated: bool) -> Self {
        if negated {
            Self::Not(Box::new(self))
        } else {
            self
        }
    }
}

/// An expression that is checked and ready to evaluate.
#[derive(Debug, Clone)]
pub struct Filter {
    pub(super) tree: Tree,
    pub(super) leaves: Vec<Leaf>,
    pub(super) tests: Vec<SampleTest>,
    pub(super) warnings: Vec<String>,
}

/// What the leaves of one evaluation refer to.
struct Row<'a, S: ?Sized> {
    site: &'a S,
    gene_effect: Option<(u32, u32)>,
    counts: Option<&'a [SampleCount]>,
    carrier: SvFormatMetrics,
}

impl Filter {
    /// Reads and checks an expression, which errors call `name`.
    ///
    /// # Errors
    /// Returns [`FilterError`] with the place of whatever is malformed, unknown or not exact.
    pub fn compile(
        name: &str,
        text: &str,
        schema: &Schema<'_>,
        sources: &Sources<'_>,
    ) -> Result<Self, FilterError> {
        compile(name, text, schema, sources)
    }

    /// What the user should know although the expression can be used.
    pub fn warnings(&self) -> &[String] {
        &self.warnings
    }

    /// The samples to count for each allele, in the order of the counts of [`Self::evaluate`].
    pub fn sample_tests(&self) -> &[SampleTest] {
        &self.tests
    }

    /// Whether the result depends on genotype qualities.
    pub fn uses_gq(&self) -> bool {
        self.tests.iter().any(|test| test.condition.uses_gq())
    }

    /// Whether the result depends on `dp`, `ad` or `ab`.
    pub fn uses_reads(&self) -> bool {
        self.tests.iter().any(|test| test.condition.uses_reads())
    }

    /// Whether the result depends on them for calls without the allele.
    pub fn uses_reads_of_others(&self) -> bool {
        let mut conditions = self.tests.iter().map(|test| &test.condition);
        conditions.any(GenotypeCondition::uses_reads_of_others)
    }

    /// Whether the expression has fields of the annotation.
    pub fn uses_annotation(&self) -> bool {
        self.leaves.iter().any(|leaf| {
            matches!(
                leaf,
                Leaf::Column(..)
                    | Leaf::ColumnMissing(_)
                    | Leaf::Text(..)
                    | Leaf::TextMissing(_)
                    | Leaf::Gene(..)
                    | Leaf::Effect(..)
            ) || match leaf {
                Leaf::NumericCompare(expr, _) => expr.uses_annotation(),
                Leaf::CompareExpr(a, _, b) => a.uses_annotation() || b.uses_annotation(),
                _ => false,
            }
        })
    }

    /// Whether the expression has `hets` or `homs`.
    pub fn uses_hets_or_homs(&self) -> bool {
        self.leaves.iter().any(|leaf| {
            matches!(
                leaf,
                Leaf::Number(NumberField::Hets | NumberField::Homs, _)
                    | Leaf::NumberMissing(NumberField::Hets | NumberField::Homs)
            ) || match leaf {
                Leaf::NumericCompare(expr, _) => expr.uses_hets_or_homs(),
                Leaf::CompareExpr(a, _, b) => a.uses_hets_or_homs() || b.uses_hets_or_homs(),
                _ => false,
            }
        })
    }

    /// Whether the expression references SV `FORMAT` metrics (`cn`, `qs`, `np`, `pe`, `sr`).
    pub fn uses_sv_metrics(&self) -> bool {
        self.leaves.iter().any(|leaf| match leaf {
            Leaf::Number(f, _) | Leaf::NumberMissing(f) => f.is_sv_metric(),
            Leaf::NumericCompare(expr, _) => expr.uses_sv_metrics(),
            Leaf::CompareExpr(a, _, b) => a.uses_sv_metrics() || b.uses_sv_metrics(),
            _ => false,
        })
    }

    /// Where selected alleles can be, or `None` if anywhere. An allele that no region
    /// [admits](Region::admits) is never selected, and the expression is not unknown for it.
    pub fn regions(&self) -> Option<Vec<Region>> {
        prune::regions(&self.tree, &self.leaves, true)
    }

    /// Truth for an allele and the indices of one of its genes and the effect on it. An allele
    /// without genes is evaluated once, with `None`. Metrics of SV calls are those of one carrier, and
    /// the truth is that for any of them.
    ///
    /// `counts` has the results of [`Self::sample_tests`] in their order. Without them, or if some of
    /// them are still [open](SampleCount::open), the result can have several outcomes, among which is
    /// the final one.
    pub fn evaluate<S: SiteValues + ?Sized>(
        &self,
        site: &S,
        gene_effect: Option<(u32, u32)>,
        counts: Option<&[SampleCount]>,
    ) -> Outcomes {
        let of = |carrier| {
            let row = Row {
                site,
                gene_effect,
                counts,
                carrier,
            };
            self.outcome(&self.tree, &row)
        };
        match site.sv_metrics() {
            [] => of(SvFormatMetrics::default()),
            carriers => Outcomes::any(carriers.iter().map(|carrier| of(*carrier))),
        }
    }

    fn outcome<S: SiteValues + ?Sized>(&self, tree: &Tree, row: &Row<'_, S>) -> Outcomes {
        match tree {
            // All indices come from `compile`; an unknown truth would not select anything.
            Tree::Leaf(index) => {
                let leaf = self.leaves.get(*index);
                leaf.map_or(Outcomes::UNKNOWN, |leaf| leaf.outcome(row))
            }
            Tree::Not(part) => self.outcome(part, row).not(),
            Tree::And(parts) => Outcomes::all(parts.iter().map(|part| self.outcome(part, row))),
            Tree::Or(parts) => Outcomes::any(parts.iter().map(|part| self.outcome(part, row))),
        }
    }
}

fn by_index<T: Copy>(table: &[T], index: u32) -> Option<T> {
    table.get(usize::try_from(index).ok()?).copied()
}

impl Leaf {
    /// Rank by what has to be read: the annotation is there with the sites, then come the stored
    /// counts, and last the genotypes.
    fn cost(&self) -> u8 {
        match self {
            Self::Number(NumberField::Pos, _)
            | Self::NumberMissing(NumberField::Pos)
            | Self::Never
            | Self::Chrom(_) => 0,
            Self::Number(..) | Self::NumberMissing(_) => 2,
            Self::Count(..) | Self::Fraction(..) | Self::GroupNumber(..) => 3,
            Self::NumericCompare(expr, _) => expr.cost(),
            Self::CompareExpr(a, _, b) => a.cost().max(b.cost()),
            _ => 1,
        }
    }

    fn outcome<S: SiteValues + ?Sized>(&self, row: &Row<'_, S>) -> Outcomes {
        let site = row.site;
        let one_of = |all: &[String], text: &str| Outcomes::of(all.iter().any(|t| t == text));
        let count = |test: &usize| row.counts.and_then(|counts| counts.get(*test));
        match self {
            Self::Chrom(names) => one_of(names, plain_chrom(site.chrom())),
            Self::Ref(alleles) => one_of(alleles, site.reference()),
            Self::Alt(alleles) => one_of(alleles, site.alternate()),
            Self::Kind(kinds) => {
                let kind = allele_type(site.reference().as_bytes(), site.alternate().as_bytes());
                let wanted = KINDS
                    .iter()
                    .zip(kinds)
                    .any(|(name, on)| *on && *name == kind);
                Outcomes::of(wanted)
            }
            Self::Number(field, test) => test.outcome(field.value(site, row.carrier)),
            Self::NumberMissing(field) => Outcomes::of(field.value(site, row.carrier).is_nan()),
            Self::Column(field, test) => test.outcome(site.number(*field)),
            Self::ColumnMissing(field) => Outcomes::of(site.number(*field).is_nan()),
            Self::Text(field, wanted) => {
                let values = site.texts(*field);
                if values.is_empty() {
                    return Outcomes::UNKNOWN;
                }
                Outcomes::of(values.iter().any(|value| wanted.contains(*value)))
            }
            Self::TextMissing(field) => Outcomes::of(site.texts(*field).is_empty()),
            Self::Gene(table, absent) => {
                let truth = row.gene_effect.and_then(|(gene, _)| by_index(table, gene));
                truth.unwrap_or(*absent)
            }
            Self::Effect(table, absent) => {
                let truth = row
                    .gene_effect
                    .and_then(|(_, effect)| by_index(table, effect));
                truth.unwrap_or(*absent)
            }
            Self::InBed(bed) => {
                let ref_len = u64::try_from(site.reference().len()).unwrap_or(u64::MAX);
                let length = site
                    .symbolic_span()
                    .map_or(ref_len, |span| u64::from(span).max(ref_len));
                Outcomes::of(bed.overlaps(site.chrom(), site.pos().into(), length))
            }
            Self::Count(test, limit) => count(test).map_or(Outcomes::TRUE_OR_FALSE, |count| {
                limit.outcomes(count.open, |more| count.holds.saturating_add(more).into())
            }),
            Self::Fraction(test, limit) => count(test).map_or(Outcomes::ANY, |count| {
                // Without samples this is 0 / 0, which is NaN and so missing.
                let all = f64::from(count.with_locus);
                let holds = |more| f64::from(count.holds.saturating_add(more));
                limit.outcomes(count.open, |more| holds(more) / all)
            }),
            Self::GroupNumber(test, number, limit) => {
                if let Some(count) = count(test) {
                    return limit.outcome(number.value(&count.alleles));
                }
                let bounds = site.bounds(*test).and_then(|bounds| number.within(bounds));
                bounds.map_or(Outcomes::ANY, |[first, last]| limit.between(first, last))
            }
            Self::NumericCompare(expr, limit) => expr
                .eval(row)
                .map_or(Outcomes::ANY, |val| limit.outcome(val)),
            Self::CompareExpr(left, op, right) => {
                let (Some(l), Some(r)) = (left.eval(row), right.eval(row)) else {
                    return Outcomes::ANY;
                };
                if l.is_nan() || r.is_nan() {
                    Outcomes::UNKNOWN
                } else {
                    Outcomes::of(op.holds(l, r))
                }
            }
            Self::Never => Outcomes::FALSE,
        }
    }
}

impl GroupNumber {
    /// Least and largest value, if the bounds tell. Not if it can be missing.
    fn within(self, bounds: AlleleBounds) -> Option<[f64; 2]> {
        // Exact up to 2^53, far above any count of alleles.
        #[allow(clippy::cast_precision_loss)]
        let [ac, an] = [bounds.ac, bounds.an].map(|both| both.map(|count| count as f64));
        match self {
            Self::Ac => Some(ac),
            Self::An => Some(an),
            Self::Af if bounds.an[0] > 0 => Some([ac[0] / an[1], ac[1] / an[0]]),
            _ => None,
        }
    }

    /// `NaN` if missing.
    fn value(self, alleles: &AlleleTally) -> f64 {
        let AlleleTally { ac, an, hwe, .. } = *alleles;
        match self {
            Self::Ac => ac.into(),
            Self::An => an.into(),
            // 0 / 0 without genotypes.
            Self::Af => f64::from(ac) / f64::from(an),
            Self::Hwe if hwe == [0; 3] => f64::NAN,
            Self::Hwe => {
                let [reference, het, hom] = hwe.map(u64::from);
                rounded(hwe_mid_p(reference, het, hom))
            }
            // Comes from the number of samples.
            Self::CallRate => f64::NAN,
        }
    }
}

impl NumberField {
    /// Value of the field, `NaN` if missing. Metrics of SV calls are those of `carrier`.
    pub(super) fn value<S: SiteValues + ?Sized>(self, site: &S, carrier: SvFormatMetrics) -> f64 {
        // Exact up to 2^53, far above any count of alleles.
        #[allow(clippy::cast_precision_loss)]
        let float = |count: u64| count as f64;
        match self {
            Self::Pos => site.pos().into(),
            Self::Ac => float(site.counts().ac),
            Self::An => float(site.counts().an),
            Self::Af => {
                let counts = site.counts();
                if counts.an == 0 {
                    return f64::NAN;
                }
                float(counts.ac) / float(counts.an)
            }
            Self::Carriers => float(site.counts().carriers),
            Self::Hets => float(site.hets_and_homs().0),
            Self::Homs => float(site.hets_and_homs().1),
            Self::Hwe => rounded(site.hwe()),
            Self::Cn | Self::Qs | Self::Np | Self::Pe | Self::Sr => self.sv_value(carrier),
        }
    }
}

/// The nearest number with 12 digits. The sum that gives a p-value of 1/5 can end just below 0.2, and
/// must not count as smaller.
fn rounded(value: f64) -> f64 {
    format!("{value:.11e}").parse().unwrap_or(value)
}

/// Name of the type of an allele, one of [`KINDS`]. Bases that `REF` and `ALT` share at their ends do
/// not matter, so that `CAA>CA` is a deletion.
pub fn allele_type(reference: &[u8], alternate: &[u8]) -> &'static str {
    if alternate.is_empty() || !alternate.iter().all(u8::is_ascii_alphabetic) {
        return "symbolic";
    }
    let alike = |(a, b): &(&u8, &u8)| a.eq_ignore_ascii_case(b);
    let ends = reference.iter().rev().zip(alternate.iter().rev());
    let suffix = ends.take_while(alike).count();
    let shorter = reference.len().min(alternate.len());
    let starts = reference.iter().zip(alternate.iter());
    let prefix = starts.take(shorter - suffix).take_while(alike).count();
    let changed = |allele: &[u8]| allele.len() - suffix - prefix;
    match (changed(reference), changed(alternate)) {
        (1, 1) => "snv",
        (0, 0) => "complex",
        (0, _) => "ins",
        (_, 0) => "del",
        (from, to) if from == to => "mnv",
        _ => "complex",
    }
}
