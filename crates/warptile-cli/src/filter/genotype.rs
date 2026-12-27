//! Conditions on one genotype, as a table over all states that they can tell apart.

use warptile_capsule::CallReads;

use super::check::compile_calls;
use super::error::FilterError;
use super::outcomes::Outcomes;
use super::reads::{ReadCondition, ReadTest};
use super::schema::{Schema, Sources};

/// The only limits of `gq` that rounding does not move.
pub(super) const GQ_LIMITS: [u8; 9] = [5, 10, 15, 20, 25, 30, 40, 50, 60];

/// Genotype of a sample at the locus of an allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Genotype {
    /// One copy and another allele.
    Het {
        gq: Option<u8>,
        pass: bool,
    },
    /// Only this allele.
    Hom {
        gq: Option<u8>,
        pass: bool,
    },
    /// Another allele or alleles. Nothing is known about reads of this one.
    NonCarrier,
    /// The same, but with fewer than 2 reads of this allele, and if `share` less than 3 %.
    FewReads {
        share: bool,
    },
    NoCall,
    /// The sample has no copy of the locus, such as females on Y.
    NoCopy,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Class {
    Het,
    Hom,
    NonCarrier,
    NoCall,
}

impl Class {
    pub const fn is_carrier(self) -> bool {
        matches!(self, Self::Het | Self::Hom)
    }
}

/// A checked condition on a genotype.
#[derive(Debug, Clone)]
pub(super) enum Condition {
    Class(&'static [Class]),
    Pass,
    GqAtLeast(u8),
    GqMissing,
    DepthAtLeast(u32),
    DepthMissing,
    /// About `dp`, `ad` or `ab`.
    Reads(ReadTest),
    Not(Box<Self>),
    And(Vec<Self>),
    Or(Vec<Self>),
}

/// What the tiles know of a sample; `gq` and `pass` are ignored without a copy of the allele.
#[derive(Clone, Copy)]
struct State {
    class: Class,
    gq: Option<u8>,
    pass: bool,
    depth: Option<u32>,
}

impl Condition {
    /// Truth in a state, as far as it does not depend on the reads. What needs another detail of a
    /// sample without the allele is undecided. The reads of a missing genotype are not known.
    fn outcome(&self, state: State) -> ReadCondition {
        let detail = |known: Outcomes, open: Outcomes| {
            if state.class.is_carrier() {
                known
            } else {
                open
            }
        };
        let known = match self {
            Self::Class(classes) => Outcomes::of(classes.contains(&state.class)),
            Self::Pass => detail(Outcomes::of(state.pass), Outcomes::ANY),
            Self::GqAtLeast(limit) => {
                let known = state.gq.map(|gq| Outcomes::of(gq >= *limit));
                detail(known.unwrap_or(Outcomes::UNKNOWN), Outcomes::ANY)
            }
            Self::GqMissing => detail(Outcomes::of(state.gq.is_none()), Outcomes::ANY),
            Self::DepthAtLeast(limit) => {
                let known = state.depth.map(|depth| Outcomes::of(depth >= *limit));
                known.unwrap_or(Outcomes::UNKNOWN)
            }
            Self::DepthMissing => Outcomes::of(state.depth.is_none()),
            Self::Reads(_) if state.class == Class::NoCall => Outcomes::UNKNOWN,
            Self::Reads(test) => return ReadCondition::Test(*test),
            Self::Not(part) => return part.outcome(state).not(),
            Self::And(parts) => return ReadCondition::all(parts.iter().map(|p| p.outcome(state))),
            Self::Or(parts) => {
                let parts = parts.iter().map(|p| p.outcome(state).not());
                return ReadCondition::all(parts).not();
            }
        };
        ReadCondition::Known(known)
    }

    /// Whether the condition can hold for some allele of a carrier's call, as far as the values of the
    /// whole call tell: `gq`, `dp` and the coverage. Every other part, such as `hom` or `ab`, belongs to
    /// one allele and can turn out either way.
    fn of_call(&self) -> Self {
        self.within(true)
    }

    /// Replaces the parts about one allele by what makes the condition as true as `possible`, or else as
    /// false.
    fn within(&self, possible: bool) -> Self {
        let each = |parts: &[Self]| parts.iter().map(|part| part.within(possible)).collect();
        match self {
            Self::GqAtLeast(_) | Self::GqMissing | Self::DepthAtLeast(_) | Self::DepthMissing => {
                self.clone()
            }
            Self::Reads(test) if test.is_of_call() => self.clone(),
            Self::Class(classes)
                if classes.contains(&Class::Het) == classes.contains(&Class::Hom) =>
            {
                self.clone()
            }
            Self::Not(part) => Self::Not(Box::new(part.within(!possible))),
            Self::And(parts) => Self::And(each(parts)),
            Self::Or(parts) => Self::Or(each(parts)),
            Self::Class(_) | Self::Pass | Self::Reads(_) if possible => Self::And(Vec::new()),
            Self::Class(_) | Self::Pass | Self::Reads(_) => Self::Or(Vec::new()),
        }
    }

    /// Whether any part is one of `depth`.
    pub fn asks_depth(&self) -> bool {
        match self {
            Self::DepthAtLeast(_) | Self::DepthMissing => true,
            Self::Not(part) => part.asks_depth(),
            Self::And(parts) | Self::Or(parts) => parts.iter().any(Self::asks_depth),
            _ => false,
        }
    }

    fn collect_levels(&self, levels: &mut Vec<u32>) {
        match self {
            Self::DepthAtLeast(level) => levels.push(*level),
            Self::Not(part) => part.collect_levels(levels),
            Self::And(parts) | Self::Or(parts) => {
                for part in parts {
                    part.collect_levels(levels);
                }
            }
            _ => {}
        }
    }
}

/// What the tiles tell about a condition for a genotype.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    Fails,
    Holds,
    /// Depends on the reads: index for [`GenotypeCondition::with_reads`].
    Open(u16),
}

/// Number of open cases of a condition, so that a flag fits beside them.
pub const MAX_CASES: u16 = 1 << 15;

/// Kinds of carriers that a [`Row`] tells apart: with and without `pass`, for a missing `gq`, for one
/// below the first limit, and from each limit on.
const DETAILS: usize = 2 * (GQ_LIMITS.len() + 2);

/// Truth at one level of the depth. The verdicts on carriers are ordered as in [`details`]. An open one
/// for `noncarrier` can still be decided by few reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Row {
    het: [Verdict; DETAILS],
    hom: [Verdict; DETAILS],
    noncarrier: Verdict,
    nocall: bool,
}

/// Place of a carrier among [`details`].
fn detail_index(gq: Option<u8>, pass: bool) -> usize {
    let class = gq.map_or(0, |gq| {
        GQ_LIMITS.iter().fold(1, |n, l| n + usize::from(gq >= *l))
    });
    2 * class + usize::from(pass)
}

/// All states that [`detail_index`] tells apart, in its order.
fn details() -> impl Iterator<Item = (Option<u8>, bool)> {
    let known = [0].into_iter().chain(GQ_LIMITS).map(Some);
    let all = [None].into_iter().chain(known);
    all.flat_map(|gq| [(gq, false), (gq, true)])
}

/// A condition on one genotype. Two that are equal hold for the same genotypes.
#[derive(Debug, Clone, PartialEq)]
pub struct GenotypeCondition {
    /// Levels of the depth that matter, ascending.
    levels: Vec<u32>,
    no_depth: Row,
    /// Truth with a depth below all levels, and from each level on.
    rows: Vec<Row>,
    /// What [`Verdict::Open`] leaves to the reads.
    reads: Vec<ReadCondition>,
}

/// A condition that is asked only for alleles that a sample carries, and decides whether its call
/// counts.
#[derive(Debug, Clone)]
pub struct CallCondition {
    /// Whether the call counts for the allele.
    pub own: GenotypeCondition,
    /// Whether it counts for all other alleles of the position. Holds wherever `own` does.
    pub of_call: GenotypeCondition,
}

impl CallCondition {
    pub(super) fn new(condition: &Condition) -> Result<Self, Unusable> {
        Ok(Self {
            own: GenotypeCondition::new(condition)?,
            of_call: GenotypeCondition::new(&condition.of_call())?,
        })
    }

    /// Reads and checks a condition. `name` is how errors call it.
    ///
    /// # Errors
    /// Returns [`FilterError`] with the place of whatever is malformed, unknown or not exact.
    pub fn compile(
        name: &str,
        text: &str,
        schema: &Schema<'_>,
        sources: &Sources<'_>,
    ) -> Result<Self, FilterError> {
        compile_calls(name, text, schema, sources)
    }
}

/// Why a condition cannot be used.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Unusable {
    /// It depends on details of samples without the allele, which have none.
    NotACarrier,
    TooManyCases,
}

impl GenotypeCondition {
    /// Whether there is a genotype.
    pub(super) fn called() -> Self {
        let row = Row {
            het: [Verdict::Holds; DETAILS],
            hom: [Verdict::Holds; DETAILS],
            noncarrier: Verdict::Holds,
            nocall: false,
        };
        Self {
            levels: Vec::new(),
            no_depth: row,
            rows: vec![row],
            reads: Vec::new(),
        }
    }

    pub(super) fn new(condition: &Condition) -> Result<Self, Unusable> {
        let mut all = Vec::new();
        condition.collect_levels(&mut all);
        all.sort_unstable();
        all.dedup();
        let mut reads: Vec<ReadCondition> = Vec::new();
        let mut row = |depth: Option<u32>| {
            let outcome = |class, gq, pass| {
                condition.outcome(State {
                    class,
                    gq,
                    pass,
                    depth,
                })
            };
            let decided = |class| match outcome(class, None, false) {
                condition if condition.needs_more() => Err(Unusable::NotACarrier),
                condition => Ok(condition),
            };
            let mut verdict = |outcome| {
                let open = match outcome {
                    ReadCondition::Known(outcome) if outcome.is_true() => {
                        return Ok(Verdict::Holds);
                    }
                    ReadCondition::Known(_) => return Ok(Verdict::Fails),
                    open => open,
                };
                let known = reads.iter().position(|other| *other == open);
                let index = known.unwrap_or(reads.len());
                if known.is_none() {
                    reads.push(open);
                }
                let index = u16::try_from(index).ok().filter(|index| *index < MAX_CASES);
                index.map(Verdict::Open).ok_or(Unusable::TooManyCases)
            };
            let mut carrier = |class| {
                let mut verdicts = [Verdict::Fails; DETAILS];
                for (slot, (gq, pass)) in verdicts.iter_mut().zip(details()) {
                    *slot = verdict(outcome(class, gq, pass))?;
                }
                Ok(verdicts)
            };
            let (het, hom) = (carrier(Class::Het)?, carrier(Class::Hom)?);
            Ok(Row {
                het,
                hom,
                noncarrier: verdict(decided(Class::NonCarrier)?)?,
                nocall: verdict(decided(Class::NoCall)?)? == Verdict::Holds,
            })
        };
        let no_depth = row(None)?;
        // A depth of 0 reaches no level, as levels are above 0.
        let mut rows = vec![row(Some(0))?];
        let mut levels = Vec::new();
        for level in all {
            let next = row(Some(level))?;
            if rows.last() != Some(&next) {
                levels.push(level);
                rows.push(next);
            }
        }
        Ok(Self {
            levels,
            no_depth,
            rows,
            reads,
        })
    }

    /// Levels of the depth that the condition tells apart, ascending.
    pub fn levels(&self) -> &[u32] {
        &self.levels
    }

    /// Whether the condition depends on the depth, or on whether a sample has coverage data.
    pub fn uses_depth(&self) -> bool {
        self.rows.iter().any(|row| *row != self.no_depth)
    }

    /// Whether the condition depends on `dp`, `ad` or `ab`.
    pub fn uses_reads(&self) -> bool {
        !self.reads.is_empty()
    }

    /// Whether the condition depends on the reads of carriers.
    pub fn uses_reads_of_carriers(&self) -> bool {
        let mut verdicts = self.carriers().flatten();
        verdicts.any(|verdict| matches!(verdict, Verdict::Open(_)))
    }

    /// Whether the condition depends on the reads of calls without the allele.
    pub fn uses_reads_of_others(&self) -> bool {
        let mut rows = self.rows.iter().chain([&self.no_depth]);
        rows.any(|row| matches!(row.noncarrier, Verdict::Open(_)))
    }

    fn carriers(&self) -> impl Iterator<Item = &[Verdict; DETAILS]> {
        let rows = self.rows.iter().chain([&self.no_depth]);
        rows.flat_map(|row| [&row.het, &row.hom])
    }

    pub fn uses_gq(&self) -> bool {
        let differs = |all: &[Verdict; DETAILS]| {
            let first = all.first_chunk::<2>();
            all.as_chunks::<2>()
                .0
                .iter()
                .any(|pair| Some(pair) != first)
        };
        self.carriers().any(differs)
    }

    #[cfg(test)]
    pub fn uses_pass(&self) -> bool {
        let differs =
            |all: &[Verdict; DETAILS]| all.chunks(2).any(|pair| pair.first() != pair.last());
        self.carriers().any(differs)
    }

    /// `depth` is the number of [`Self::levels`] that the sample reaches, or `None` without coverage
    /// data.
    fn row(&self, depth: Option<usize>) -> &Row {
        let row = depth.and_then(|reached| self.rows.get(reached).or(self.rows.last()));
        row.unwrap_or(&self.no_depth)
    }

    /// Whether to count a sample. `depth` is the number of [`Self::levels`] that its coverage
    /// reaches, or `None` without coverage data.
    pub fn verdict(&self, genotype: Genotype, depth: Option<usize>) -> Verdict {
        let row = self.row(depth);
        let of = |all: &[Verdict; DETAILS], gq, pass| {
            let verdict = all.get(detail_index(gq, pass)).copied();
            verdict.unwrap_or(Verdict::Fails)
        };
        let holds = match genotype {
            Genotype::Het { gq, pass } => return of(&row.het, gq, pass),
            Genotype::Hom { gq, pass } => return of(&row.hom, gq, pass),
            Genotype::NonCarrier => return row.noncarrier,
            Genotype::FewReads { share } => {
                let Verdict::Open(case) = row.noncarrier else {
                    return row.noncarrier;
                };
                let condition = self.reads.get(usize::from(case));
                let outcome = condition.map(|c| c.outcome_of_few(share));
                match outcome {
                    Some(Outcomes::TRUE) => true,
                    Some(Outcomes::FALSE) => false,
                    _ => return row.noncarrier,
                }
            }
            Genotype::NoCall => row.nocall,
            Genotype::NoCopy => false,
        };
        if holds {
            Verdict::Holds
        } else {
            Verdict::Fails
        }
    }

    /// Whether the condition holds, if it does not depend on the reads.
    #[cfg(test)]
    pub fn holds(&self, genotype: Genotype, depth: Option<usize>) -> bool {
        let verdict = self.verdict(genotype, depth);
        assert!(!matches!(verdict, Verdict::Open(_)), "depends on the reads");
        verdict == Verdict::Holds
    }

    /// Number of cases of [`Verdict::Open`].
    pub fn open_cases(&self) -> u16 {
        // There are at most `MAX_CASES`.
        u16::try_from(self.reads.len()).unwrap_or(MAX_CASES)
    }

    /// Truth for a genotype with the verdict [`Verdict::Open`].
    pub fn with_reads(&self, open: u16, reads: &CallReads) -> Outcomes {
        let condition = self.reads.get(usize::from(open));
        condition.map_or(Outcomes::UNKNOWN, |condition| condition.outcome(reads))
    }
}
