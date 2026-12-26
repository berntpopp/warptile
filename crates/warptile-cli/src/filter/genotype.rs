//! Conditions on one genotype, as a table over all states that they can tell apart.

use super::outcomes::Outcomes;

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
    NonCarrier,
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
    Not(Box<Self>),
    And(Vec<Self>),
    Or(Vec<Self>),
}

/// What is known of a sample; `gq` and `pass` are ignored without a copy of the allele.
#[derive(Clone, Copy)]
struct State {
    class: Class,
    gq: Option<u8>,
    pass: bool,
    depth: Option<u32>,
}

impl Condition {
    /// Truth in a state. What needs `gq` or `pass` of a sample without the allele is undecided.
    fn outcome(&self, state: State) -> Outcomes {
        let detail = |known: Outcomes, open: Outcomes| {
            if state.class.is_carrier() {
                known
            } else {
                open
            }
        };
        match self {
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
            Self::Not(part) => part.outcome(state).not(),
            Self::And(parts) => Outcomes::all(parts.iter().map(|p| p.outcome(state))),
            Self::Or(parts) => Outcomes::any(parts.iter().map(|p| p.outcome(state))),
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

/// Truth of a condition for each class of genotypes. It is false without a copy of the locus.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[allow(clippy::struct_excessive_bools)] // Independent answers, not states.
pub struct ClassTruth {
    pub het: bool,
    pub hom: bool,
    pub noncarrier: bool,
    pub nocall: bool,
}

/// Truth at one level of the depth. The bits of the carriers are those of [`detail_bit`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Row {
    het: u32,
    hom: u32,
    noncarrier: bool,
    nocall: bool,
}

/// One bit per class of `gq` (missing, below the first limit, from each limit on) and `pass`.
fn detail_bit(gq: Option<u8>, pass: bool) -> u32 {
    let class = gq.map_or(0, |gq| {
        GQ_LIMITS.iter().fold(1, |n, l| n + u32::from(gq >= *l))
    });
    1 << (2 * class + u32::from(pass))
}

/// All states that [`detail_bit`] tells apart.
fn details() -> impl Iterator<Item = (Option<u8>, bool)> {
    let known = [0].into_iter().chain(GQ_LIMITS).map(Some);
    let all = [None].into_iter().chain(known);
    all.flat_map(|gq| [(gq, false), (gq, true)])
}

/// Bits of the states with `pass`.
const PASS_BITS: u32 = 0x2A_AAAA;
/// Bits of all states.
const ALL_BITS: u32 = 0x3F_FFFF;

/// A condition on one genotype. Two that hold for the same genotypes are equal.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GenotypeCondition {
    /// Levels of the depth that matter, ascending.
    levels: Vec<u32>,
    no_depth: Row,
    /// Truth with a depth below all levels, and from each level on.
    rows: Vec<Row>,
}

impl GenotypeCondition {
    /// Gives `None` for a condition that depends on `gq` or `pass` of samples without the allele.
    pub(super) fn new(condition: &Condition) -> Option<Self> {
        let mut all = Vec::new();
        condition.collect_levels(&mut all);
        all.sort_unstable();
        all.dedup();
        let row = |depth: Option<u32>| {
            let truth = |class, gq, pass| {
                let outcome = condition.outcome(State {
                    class,
                    gq,
                    pass,
                    depth,
                });
                (outcome.is_decided() || !outcome.can_be_true()).then_some(outcome.is_true())
            };
            let carrier = |class| {
                details().try_fold(0, |bits, (gq, pass)| {
                    let holds = truth(class, gq, pass)?;
                    Some(if holds {
                        bits | detail_bit(gq, pass)
                    } else {
                        bits
                    })
                })
            };
            Some(Row {
                het: carrier(Class::Het)?,
                hom: carrier(Class::Hom)?,
                noncarrier: truth(Class::NonCarrier, None, false)?,
                nocall: truth(Class::NoCall, None, false)?,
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
        Some(Self {
            levels,
            no_depth,
            rows,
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

    fn carrier_bits(&self) -> impl Iterator<Item = u32> {
        let rows = self.rows.iter().chain([&self.no_depth]);
        rows.flat_map(|row| [row.het, row.hom])
    }

    pub fn uses_gq(&self) -> bool {
        self.carrier_bits().any(|bits| {
            let (with, without) = (bits & PASS_BITS, bits & !PASS_BITS);
            !(with == 0 || with == PASS_BITS) || !(without == 0 || without == ALL_BITS & !PASS_BITS)
        })
    }

    pub fn uses_pass(&self) -> bool {
        self.carrier_bits()
            .any(|bits| (bits & PASS_BITS) >> 1 != bits & !PASS_BITS)
    }

    /// `depth` is the number of [`Self::levels`] that the sample reaches, or `None` without coverage
    /// data.
    fn row(&self, depth: Option<usize>) -> &Row {
        let row = depth.and_then(|reached| self.rows.get(reached).or(self.rows.last()));
        row.unwrap_or(&self.no_depth)
    }

    /// Truth per class of genotypes, or `None` if it depends on `gq` or `pass`. See
    /// [`Self::holds`] for the depth.
    pub fn class_truth(&self, depth: Option<usize>) -> Option<ClassTruth> {
        let row = self.row(depth);
        let whole = |bits: u32| (bits == 0 || bits == ALL_BITS).then_some(bits != 0);
        Some(ClassTruth {
            het: whole(row.het)?,
            hom: whole(row.hom)?,
            noncarrier: row.noncarrier,
            nocall: row.nocall,
        })
    }

    /// Whether to count a sample. `depth` is the number of [`Self::levels`] that its coverage
    /// reaches, or `None` without coverage data.
    pub fn holds(&self, genotype: Genotype, depth: Option<usize>) -> bool {
        let row = self.row(depth);
        match genotype {
            Genotype::Het { gq, pass } => row.het & detail_bit(gq, pass) != 0,
            Genotype::Hom { gq, pass } => row.hom & detail_bit(gq, pass) != 0,
            Genotype::NonCarrier => row.noncarrier,
            Genotype::NoCall => row.nocall,
            Genotype::NoCopy => false,
        }
    }
}
