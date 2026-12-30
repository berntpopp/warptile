//! Syntax tree of an expression, and how it is written.

use std::fmt;

use super::lexer::{is_file_char, is_number, is_word_char};

/// Words that have a meaning wherever they stand.
pub(super) const RESERVED: [&str; 4] = ["and", "or", "not", "in"];
/// Words that have a meaning before an opening parenthesis.
pub(super) const FUNCTIONS: [&str; 14] = [
    "missing", "rare", "in_bed", "any", "all", "none", "count", "frac", "ac", "an", "af", "hwe",
    "callrate", "abs",
];

/// Numbers about the genotypes of a group, by the name of their function.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum GroupNumber {
    Ac,
    An,
    Af,
    Hwe,
    CallRate,
}

impl GroupNumber {
    const ALL: [(&str, Self); 5] = [
        ("ac", Self::Ac),
        ("an", Self::An),
        ("af", Self::Af),
        ("hwe", Self::Hwe),
        ("callrate", Self::CallRate),
    ];

    pub fn find(name: &str) -> Option<Self> {
        let known = Self::ALL.iter().find(|(known, _)| *known == name);
        known.map(|(_, number)| *number)
    }

    fn name(self) -> &'static str {
        let known = Self::ALL.iter().find(|(_, number)| *number == self);
        known.map_or("", |(name, _)| name)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Op {
    Equal,
    NotEqual,
    Below,
    AtMost,
    Above,
    AtLeast,
}

impl Op {
    /// Whether the comparison holds; none does for `NaN`, except that callers must not ask.
    pub fn holds<T: PartialOrd + Copy>(self, left: T, right: T) -> bool {
        match self {
            Self::Equal => left == right,
            Self::NotEqual => left != right,
            Self::Below => left < right,
            Self::AtMost => left <= right,
            Self::Above => left > right,
            Self::AtLeast => left >= right,
        }
    }

    /// The comparison that holds exactly if this one does not.
    pub const fn negated(self) -> Self {
        match self {
            Self::Equal => Self::NotEqual,
            Self::NotEqual => Self::Equal,
            Self::Below => Self::AtLeast,
            Self::AtMost => Self::Above,
            Self::Above => Self::AtMost,
            Self::AtLeast => Self::Below,
        }
    }

    /// The comparison with both sides exchanged.
    pub const fn mirrored(self) -> Self {
        match self {
            Self::Below => Self::Above,
            Self::AtMost => Self::AtLeast,
            Self::Above => Self::Below,
            Self::AtLeast => Self::AtMost,
            same => same,
        }
    }

    /// Whether two comparisons of a chain go up both or down both.
    pub const fn chains_with(self, other: Self) -> bool {
        matches!(
            (self, other),
            (Self::Below | Self::AtMost, Self::Below | Self::AtMost)
                | (Self::Above | Self::AtLeast, Self::Above | Self::AtLeast)
        )
    }
}

impl fmt::Display for Op {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Equal => "==",
            Self::NotEqual => "!=",
            Self::Below => "<",
            Self::AtMost => "<=",
            Self::Above => ">",
            Self::AtLeast => ">=",
        })
    }
}

/// A name of a field, group, definition or file.
#[derive(Debug, Clone)]
pub(super) struct Name {
    pub at: usize,
    pub text: String,
}

/// A number, word or quoted text, as it was written.
#[derive(Debug, Clone)]
pub(super) struct Value {
    pub at: usize,
    pub text: String,
    pub quoted: bool,
}

#[derive(Debug, Clone)]
pub(super) struct Expr {
    pub at: usize,
    pub node: Node,
}

#[derive(Debug, Clone)]
pub(super) enum Node {
    Or(Vec<Expr>),
    And(Vec<Expr>),
    Not(Box<Expr>),
    /// A genotype field such as `carrier`, or a definition.
    Word(String),
    Compare(Operand, Op, Value),
    /// `left op right` comparing two numeric operands (e.g. `af(cases) > af(controls)`).
    CompareOperands(Operand, Op, Operand),
    /// `low op field op high`
    Between(Value, Op, Name, Op, Value),
    In {
        field: Name,
        negated: bool,
        list: List,
    },
    Missing(Name),
    Rare(Name, Value),
    InBed(RegionSet, Option<Value>),
    Samples(Quantifier, Samples),
}

#[derive(Debug, Clone)]
pub(super) enum Operand {
    Field(Name),
    Count(Samples),
    Fraction(Samples),
    Number(GroupNumber, GroupName, Option<Value>),
    /// `abs(left - right)` absolute difference of two numeric operands.
    AbsDiff(Box<Self>, Box<Self>),
}

#[derive(Debug, Clone)]
pub(super) enum List {
    Values(Vec<Value>),
    File(Name),
}

#[derive(Debug, Clone)]
pub(super) enum RegionSet {
    File(Name),
    Stored(Name),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Quantifier {
    Any,
    All,
    None,
}

#[derive(Debug, Clone)]
pub(super) struct Samples {
    pub group: GroupName,
    pub genotype: Box<Expr>,
    pub technology: Option<Value>,
}

#[derive(Debug, Clone)]
pub(super) enum GroupName {
    Word(Name),
    Sample(Name),
    /// A comparison on an attribute.
    Test(Box<Expr>),
}

fn write_quoted(f: &mut fmt::Formatter<'_>, text: &str) -> fmt::Result {
    // The language has no escapes, so no text has both quotes.
    let quote = if text.contains('"') { '\'' } else { '"' };
    write!(f, "{quote}{text}{quote}")
}

impl fmt::Display for Name {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let text = self.text.as_str();
        let plain = text.chars().all(is_word_char) && !is_number(text) && !RESERVED.contains(&text);
        if plain {
            f.write_str(text)
        } else {
            write!(f, "`{text}`")
        }
    }
}

impl fmt::Display for Value {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.quoted {
            write_quoted(f, &self.text)
        } else {
            f.write_str(&self.text)
        }
    }
}

/// Writes a file name with its `@`.
fn write_file(f: &mut fmt::Formatter<'_>, name: &str) -> fmt::Result {
    f.write_str("@")?;
    if name.chars().all(is_file_char) {
        f.write_str(name)
    } else {
        write_quoted(f, name)
    }
}

impl fmt::Display for GroupName {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Word(name) => write!(f, "{name}"),
            Self::Sample(name) => write_quoted(f, &name.text),
            Self::Test(test) => write!(f, "{test}"),
        }
    }
}

impl fmt::Display for Samples {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "({}, {}", self.group, self.genotype)?;
        if let Some(technology) = &self.technology {
            write!(f, ", {technology}")?;
        }
        f.write_str(")")
    }
}

impl fmt::Display for Operand {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Field(name) => write!(f, "{name}"),
            Self::Count(samples) => write!(f, "count{samples}"),
            Self::Fraction(samples) => write!(f, "frac{samples}"),
            Self::Number(number, group, None) => write!(f, "{}({group})", number.name()),
            Self::Number(number, group, Some(technology)) => {
                write!(f, "{}({group}, {technology})", number.name())
            }
            Self::AbsDiff(left, right) => write!(f, "abs({left} - {right})"),
        }
    }
}

impl fmt::Display for List {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::File(name) => write_file(f, &name.text),
            Self::Values(values) => {
                for (index, value) in values.iter().enumerate() {
                    f.write_str(if index == 0 { "(" } else { ", " })?;
                    write!(f, "{value}")?;
                }
                f.write_str(")")
            }
        }
    }
}

impl Expr {
    /// Writes the parts of an `and` or `or`, or that of a `not`, with the parentheses they need.
    fn write_part(&self, f: &mut fmt::Formatter<'_>, within_or: bool) -> fmt::Result {
        let bare = match self.node {
            Node::Or(_) => false,
            Node::And(_) => within_or,
            _ => true,
        };
        if bare {
            write!(f, "{self}")
        } else {
            write!(f, "({self})")
        }
    }

    fn write_joined(
        f: &mut fmt::Formatter<'_>,
        parts: &[Self],
        word: &str,
        within_or: bool,
    ) -> fmt::Result {
        for (index, part) in parts.iter().enumerate() {
            if index > 0 {
                write!(f, " {word} ")?;
            }
            part.write_part(f, within_or)?;
        }
        Ok(())
    }
}

impl fmt::Display for Expr {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.node {
            Node::Or(parts) => Self::write_joined(f, parts, "or", true),
            Node::And(parts) => Self::write_joined(f, parts, "and", false),
            Node::Not(part) if matches!(part.node, Node::Not(_)) => write!(f, "not ({part})"),
            Node::Not(part) => {
                f.write_str("not ")?;
                part.write_part(f, false)
            }
            Node::Word(text) => {
                let (at, text) = (self.at, text.clone());
                write!(f, "{}", Name { at, text })
            }
            Node::Compare(left, op, right) => write!(f, "{left} {op} {right}"),
            Node::CompareOperands(left, op, right) => write!(f, "{left} {op} {right}"),
            Node::Between(low, first, field, second, high) => {
                write!(f, "{low} {first} {field} {second} {high}")
            }
            Node::In {
                field,
                negated,
                list,
            } => {
                let not = if *negated { "not " } else { "" };
                write!(f, "{field} {not}in {list}")
            }
            Node::Missing(field) => write!(f, "missing({field})"),
            Node::Rare(field, limit) => write!(f, "rare({field}, {limit})"),
            Node::InBed(set, padding) => {
                f.write_str("in_bed(")?;
                match set {
                    RegionSet::File(name) => write_file(f, &name.text)?,
                    RegionSet::Stored(name) => write!(f, "{name}")?,
                }
                if let Some(padding) = padding {
                    write!(f, ", {padding}")?;
                }
                f.write_str(")")
            }
            Node::Samples(quantifier, samples) => {
                f.write_str(match quantifier {
                    Quantifier::Any => "any",
                    Quantifier::All => "all",
                    Quantifier::None => "none",
                })?;
                write!(f, "{samples}")
            }
        }
    }
}
