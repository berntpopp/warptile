//! What an expression can refer to, as the caller describes it.

use std::fmt;

use super::outcomes::Outcomes;
use super::reads::StoredReads;
use super::syntax::Op;
use crate::annotation_layer::{Effect, Gene};
use crate::annotation_text::TextField;

/// Names and values that the store, the annotation and the sample table have.
#[derive(Debug, Clone, Copy, Default)]
pub struct Schema<'a> {
    /// `None` without `--annotation`.
    pub annotation: Option<AnnotationSchema<'a>>,
    /// Names of the chromosomes of the store.
    pub contigs: &'a [String],
    /// Names of the attributes of the sample table.
    pub attributes: &'a [String],
    /// Names given with `--group`.
    pub groups: &'a [String],
    /// Names of the technologies of the store.
    pub technologies: &'a [String],
    /// Names of the stored region sets.
    pub region_sets: &'a [String],
    /// Names and expressions given with `--define` and `--definitions`.
    pub definitions: &'a [(String, String)],
    /// Whether the store has `dp`, `ad` and `ab` of its calls.
    pub reads: StoredReads,
}

/// The parts of an annotation layer. Rows refer to all of them by index.
#[derive(Debug, Clone, Copy, Default)]
pub struct AnnotationSchema<'a> {
    pub genes: &'a [Gene],
    pub effects: &'a [Effect],
    /// Names of the numeric fields.
    pub numbers: &'a [String],
    pub texts: &'a [TextField],
}

/// Where an expression has text from that is not its own.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Source<'a> {
    /// `@FILE`
    File(&'a str),
    /// A stored region set, to be given as the lines of a BED file.
    RegionSet(&'a str),
}

/// Names that an expression can have for a single sample.
pub trait SampleNames {
    /// Whether exactly one sample has the name.
    fn has(&self, name: &str) -> bool;
    /// All names, to suggest one.
    fn all(&self) -> Vec<String>;
}

impl SampleNames for Vec<String> {
    fn has(&self, name: &str) -> bool {
        self.iter().any(|own| own == name)
    }

    fn all(&self) -> Vec<String> {
        self.clone()
    }
}

/// Describes a group, or its samples with a technology.
pub type DescribeGroup<'a> = dyn Fn(&Group, Option<&str>) -> Result<GroupFacts, String> + 'a;

/// What the caller looks up while an expression is compiled. Errors are shown with the place.
#[derive(Clone, Copy)]
pub struct Sources<'a> {
    pub samples: &'a dyn SampleNames,
    pub text: &'a dyn Fn(Source<'_>) -> Result<String, String>,
    /// Describes the samples of a group: all without a technology, and otherwise those that have a
    /// callset of it. The depth is asked for without a technology, as coverage belongs to the person.
    pub group: &'a DescribeGroup<'a>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GroupFacts {
    /// Number of samples.
    pub samples: usize,
    pub depth: DepthLevels,
}

/// The levels that can be asked of the coverage of a group.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DepthLevels {
    /// No sample has coverage data.
    NoData,
    /// All tracks are target regions, which reach every level.
    Every,
    /// Levels stored for every track that is not one of target regions.
    Stored(Vec<u32>),
}

/// Samples to count.
#[derive(Debug, Clone, PartialEq)]
pub enum Group {
    Everyone,
    /// By the attribute `status`.
    Cases,
    Controls,
    /// Those that an association test uses.
    Tested,
    TestedCases,
    TestedControls,
    /// Given with `--group`.
    Named(String),
    Sample(String),
    Attribute(AttributeTest),
}

impl Group {
    /// The groups that are there without `--group`.
    pub const FIXED: [(&'static str, Self); 6] = [
        ("everyone", Self::Everyone),
        ("cases", Self::Cases),
        ("controls", Self::Controls),
        ("tested", Self::Tested),
        ("tested_cases", Self::TestedCases),
        ("tested_controls", Self::TestedControls),
    ];

    /// Whether these are people of the association test that asks.
    pub const fn is_tested(&self) -> bool {
        matches!(
            self,
            Self::Tested | Self::TestedCases | Self::TestedControls
        )
    }

    pub fn fixed(name: &str) -> Option<Self> {
        let mut fixed = Self::FIXED.into_iter();
        fixed.find(|(own, _)| *own == name).map(|(_, group)| group)
    }
}

impl fmt::Display for Group {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Everyone => f.write_str("everyone"),
            Self::Cases => f.write_str("cases"),
            Self::Controls => f.write_str("controls"),
            Self::Tested => f.write_str("tested"),
            Self::TestedCases => f.write_str("tested_cases"),
            Self::TestedControls => f.write_str("tested_controls"),
            Self::Named(name) => f.write_str(name),
            Self::Sample(name) => write!(f, "{name:?}"),
            Self::Attribute(test) => f.write_str(&test.text),
        }
    }
}

/// A comparison on an attribute of the sample table.
#[derive(Debug, Clone, PartialEq)]
pub struct AttributeTest {
    /// Name of the attribute.
    pub attribute: String,
    /// The comparison as written.
    pub(super) text: String,
    pub(super) kind: AttributeKind,
}

#[derive(Debug, Clone, PartialEq)]
pub(super) enum AttributeKind {
    /// All of these hold; the numbers are finite.
    Order(Vec<(Op, f64)>),
    Among {
        values: Vec<AttributeValue>,
        negated: bool,
    },
}

#[derive(Debug, Clone, PartialEq)]
pub(super) struct AttributeValue {
    pub text: String,
    /// Set for unquoted numbers, which equal every way to write them.
    pub number: Option<f64>,
}

impl AttributeTest {
    /// Whether a sample belongs to the group by its value of the attribute, `None` if missing.
    pub fn admits(&self, value: Option<&str>) -> bool {
        self.outcome(value).is_true()
    }

    pub(super) fn outcome(&self, value: Option<&str>) -> Outcomes {
        let Some(value) = value else {
            return Outcomes::UNKNOWN;
        };
        let number = value.parse::<f64>().ok().filter(|v| v.is_finite());
        match &self.kind {
            // Text has no place in an order of numbers.
            AttributeKind::Order(limits) => number.map_or(Outcomes::UNKNOWN, |number| {
                Outcomes::of(limits.iter().all(|(op, limit)| op.holds(number, *limit)))
            }),
            AttributeKind::Among { values, negated } => {
                let same = |v: &AttributeValue| {
                    v.text == value || v.number.is_some() && v.number == number
                };
                Outcomes::of(values.iter().any(same) != *negated)
            }
        }
    }
}
