//! Conditions on the reads of a call, of which the tiles have only some.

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
    /// Only what witnesses tell of calls without the allele, because of the profile with this name.
    Witnesses(&'static str),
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

/// Reads of a call that does not have this many of an allele.
pub(super) const FEW_READS: u32 = 2;
/// Fraction of all reads that such a call does not reach either.
pub(super) const FEW_SHARE: f64 = 0.03;

impl ReadTest {
    /// Whether the test asks the same of every allele of a call.
    pub const fn is_of_call(self) -> bool {
        matches!(
            self,
            Self::Compare(ReadField::Depth, ..) | Self::Missing(ReadField::Depth)
        )
    }

    /// Truth for a call that is only known to have less than [`FEW_READS`], and if `share`, a `DP`
    /// above 0 and less than [`FEW_SHARE`] of it.
    fn outcome_of_few(self, share: bool) -> Outcomes {
        let is_present = |known| {
            if known {
                Outcomes::FALSE
            } else {
                Outcomes::UNKNOWN
            }
        };
        match self {
            Self::Missing(ReadField::Allele) => Outcomes::FALSE,
            Self::Missing(_) => is_present(share),
            Self::Compare(ReadField::Depth, ..) => Outcomes::UNKNOWN,
            Self::Compare(ReadField::Allele, op, limit) => {
                let mut each = (0..FEW_READS).map(|n| op.holds(n.into(), limit));
                let first = each.next();
                match first.filter(|first| each.all(|next| next == *first)) {
                    Some(holds) => Outcomes::of(holds),
                    None => Outcomes::UNKNOWN,
                }
            }
            Self::Compare(ReadField::Balance, op, limit) => {
                let is_above = limit >= FEW_SHARE;
                // 0 is the smallest fraction, and `FEW_SHARE` itself is not reached.
                let holds = match op {
                    Op::AtLeast | Op::Below if limit <= 0.0 => op == Op::AtLeast,
                    Op::Below | Op::AtMost | Op::NotEqual if is_above => true,
                    Op::AtLeast | Op::Above | Op::Equal if is_above => false,
                    _ => return Outcomes::UNKNOWN,
                };
                if share {
                    Outcomes::of(holds)
                } else {
                    Outcomes::UNKNOWN
                }
            }
        }
    }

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

    /// Whether something else than the reads is open.
    pub fn needs_more(&self) -> bool {
        match self {
            Self::Known(outcome) => !outcome.is_decided() && outcome.can_be_true(),
            Self::Test(_) => false,
            Self::Not(part) => part.needs_more(),
            Self::All(parts) => parts.iter().any(Self::needs_more),
        }
    }

    fn with(&self, truth: &impl Fn(ReadTest) -> Outcomes) -> Outcomes {
        match self {
            Self::Known(outcome) => *outcome,
            Self::Test(test) => truth(*test),
            Self::Not(part) => part.with(truth).not(),
            Self::All(parts) => Outcomes::all(parts.iter().map(|part| part.with(truth))),
        }
    }

    pub fn outcome(&self, reads: &CallReads) -> Outcomes {
        self.with(&|test| test.outcome(reads))
    }

    /// Truth for a call with less than [`FEW_READS`], and if `share`, less than [`FEW_SHARE`].
    pub fn outcome_of_few(&self, share: bool) -> Outcomes {
        self.with(&|test| test.outcome_of_few(share))
    }
}
