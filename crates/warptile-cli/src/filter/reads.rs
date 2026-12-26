//! Conditions on the reads of a carrier, which the tiles do not have.

use warptile_capsule::{CallReads, LARGEST_ROUNDED_DEPTH, ReadCount, ReadShare};

use super::outcomes::Outcomes;
use super::syntax::Op;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum ReadField {
    /// `DP`
    Depth,
    /// `AD` of the allele.
    Allele,
    /// Their quotient.
    Balance,
}

impl ReadField {
    pub const ALL: [(&'static str, Self); 3] = [
        ("dp", Self::Depth),
        ("ad", Self::Allele),
        ("ab", Self::Balance),
    ];

    pub fn find(name: &str) -> Option<Self> {
        let mut all = Self::ALL.into_iter();
        all.find(|(known, _)| *known == name)
            .map(|(_, field)| field)
    }
}

/// What a store knows of the reads of its calls.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum StoredReads {
    #[default]
    Exact,
    /// `DP` up to [`LARGEST_ROUNDED_DEPTH`], and `AD` as a fraction of it.
    Rounded,
    /// Nothing, because of the storage profile with this name.
    Nothing(&'static str),
}

/// A test of one field.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum ReadTest {
    Compare(ReadField, Op, f64),
    Missing(ReadField),
}

/// Truth of a comparison with a number of which only a lower bound may be known.
fn compared(count: ReadCount, op: Op, limit: f64) -> Outcomes {
    let least = match count {
        ReadCount::Exact(count) => return Outcomes::of(op.holds(count.into(), limit)),
        ReadCount::AtLeast(least) => f64::from(least),
    };
    let decided = match op {
        Op::AtLeast | Op::Below => least >= limit,
        Op::Above | Op::AtMost | Op::Equal | Op::NotEqual => least > limit,
    };
    let holds = matches!(op, Op::AtLeast | Op::Above | Op::NotEqual);
    if decided {
        Outcomes::of(holds)
    } else {
        Outcomes::TRUE_OR_FALSE
    }
}

/// Whether a comparison of `DP` can be decided although large values are rounded.
pub(super) fn is_exact_when_rounded(op: Op, limit: f64) -> bool {
    let largest = ReadCount::AtLeast(LARGEST_ROUNDED_DEPTH.into());
    compared(largest, op, limit).is_decided()
}

impl ReadTest {
    fn outcome(self, reads: &CallReads) -> Outcomes {
        let count = |field| match field {
            ReadField::Depth => reads.depth,
            ReadField::Allele | ReadField::Balance => reads.allele,
        };
        let known = match self {
            Self::Missing(ReadField::Balance) => return Outcomes::of(reads.share.is_none()),
            Self::Missing(field) => return Outcomes::of(count(field).is_none()),
            Self::Compare(ReadField::Balance, op, limit) => reads.share.map(|share| {
                Outcomes::of(match share {
                    ReadShare::Exact(share) => op.holds(share, limit),
                    // The limit is rounded in the same way.
                    ReadShare::Rounded(share) => {
                        op.holds(share.into(), (limit * f64::from(u16::MAX)).round())
                    }
                })
            }),
            Self::Compare(field, op, limit) => count(field).map(|n| compared(n, op, limit)),
        };
        // What a lower bound leaves open is not known either.
        known
            .filter(|known| known.is_decided())
            .unwrap_or(Outcomes::UNKNOWN)
    }
}

/// What is left of a condition once everything but the reads is known.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum ReadCondition {
    Known(Outcomes),
    Test(ReadTest),
    Not(Box<Self>),
    All(Vec<Self>),
}

impl ReadCondition {
    pub fn not(self) -> Self {
        match self {
            Self::Known(outcome) => Self::Known(outcome.not()),
            Self::Not(part) => *part,
            part => Self::Not(Box::new(part)),
        }
    }

    /// Kleene's `and`, without the parts that do not matter.
    pub fn all(parts: impl IntoIterator<Item = Self>) -> Self {
        let mut known = Outcomes::TRUE;
        let mut open = Vec::new();
        for part in parts {
            match part {
                Self::Known(outcome) => known = known.and(outcome),
                part if open.contains(&part) => {}
                part => open.push(part),
            }
        }
        if open.is_empty() || known == Outcomes::FALSE {
            return Self::Known(known);
        }
        if known != Outcomes::TRUE {
            open.push(Self::Known(known));
        }
        match open.pop() {
            Some(only) if open.is_empty() => only,
            last => {
                open.extend(last);
                Self::All(open)
            }
        }
    }

    pub fn outcome(&self, reads: &CallReads) -> Outcomes {
        match self {
            Self::Known(outcome) => *outcome,
            Self::Test(test) => test.outcome(reads),
            Self::Not(part) => part.outcome(reads).not(),
            Self::All(parts) => Outcomes::all(parts.iter().map(|part| part.outcome(reads))),
        }
    }
}
