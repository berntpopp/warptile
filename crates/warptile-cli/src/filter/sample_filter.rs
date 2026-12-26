//! Conditions on the attributes of samples, which name a group with `--group`.

use std::collections::BTreeMap;

use super::check::Checker;
use super::error::{FilterError, Problem};
use super::outcomes::Outcomes;
use super::parser::parse;
use super::schema::{AttributeTest, GroupFacts, Schema, Source, Sources};
use super::syntax::{Expr, Node};

/// Names that a group cannot have.
const FIXED: [&str; 3] = ["everyone", "cases", "controls"];

enum Condition {
    Test(AttributeTest),
    Missing(String),
    Not(Box<Self>),
    And(Vec<Self>),
    Or(Vec<Self>),
}

/// A checked condition on the attributes of a sample.
pub struct SampleFilter(Condition);

impl SampleFilter {
    /// Reads and checks the condition of the group `name`. `file` gives the text of the files of
    /// lists.
    ///
    /// # Errors
    /// Returns [`FilterError`] with the place of whatever is malformed or not about `attributes`.
    pub fn compile(
        name: &str,
        text: &str,
        attributes: &[String],
        file: &dyn Fn(&str) -> Result<String, String>,
    ) -> Result<Self, FilterError> {
        let origin = format!("group {name}");
        if FIXED.contains(&name) {
            let message = format!("--group cannot give {name} another meaning");
            return Err(Problem::new(0, message).within(&origin, text));
        }
        let expr = parse(text).map_err(|problem| problem.within(&origin, text))?;
        let schema = Schema {
            attributes,
            ..Schema::default()
        };
        let sources = Sources {
            text: &|source| match source {
                Source::File(path) => file(path),
                Source::RegionSet(name) => Err(format!("{name} is not a file")),
            },
            group: &|_, _| -> Result<GroupFacts, String> { Err("a group in a group".to_owned()) },
        };
        let definitions = BTreeMap::new();
        let mut checker = Checker::new(&schema, &sources, &definitions, &origin, text);
        condition(&mut checker, &expr).map(Self)
    }

    /// Whether the condition is true of a sample with these values of its attributes.
    pub fn admits<'v>(&self, value: impl Fn(&str) -> Option<&'v str>) -> bool {
        outcome(&self.0, &value).is_true()
    }
}

fn condition(checker: &mut Checker<'_>, expr: &Expr) -> Result<Condition, FilterError> {
    checker.deeper(expr.at, |checker| {
        let all = |checker: &mut Checker<'_>, parts: &[Expr]| {
            let parts = parts.iter().map(|part| condition(checker, part));
            parts.collect::<Result<Vec<_>, _>>()
        };
        match &expr.node {
            Node::Or(parts) => Ok(Condition::Or(all(checker, parts)?)),
            Node::And(parts) => Ok(Condition::And(all(checker, parts)?)),
            Node::Not(part) => Ok(Condition::Not(Box::new(condition(checker, part)?))),
            Node::Missing(name) => Ok(Condition::Missing(checker.attribute(name)?)),
            _ => Ok(Condition::Test(checker.attribute_test(expr)?)),
        }
    })
}

fn outcome<'v>(condition: &Condition, value: &impl Fn(&str) -> Option<&'v str>) -> Outcomes {
    match condition {
        Condition::Test(test) => test.outcome(value(&test.attribute)),
        Condition::Missing(name) => Outcomes::of(value(name).is_none()),
        Condition::Not(part) => outcome(part, value).not(),
        Condition::And(parts) => Outcomes::all(parts.iter().map(|p| outcome(p, value))),
        Condition::Or(parts) => Outcomes::any(parts.iter().map(|p| outcome(p, value))),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn missing_attributes_are_unknown() {
        let attributes = ["batch", "kit"].map(str::to_owned);
        let compile =
            |text: &str| SampleFilter::compile("g", text, &attributes, &|_| Ok("v7\nv8\n".into()));
        let admits = |text: &str, batch: Option<&'static str>, kit: Option<&'static str>| {
            let filter = compile(text).unwrap();
            filter.admits(|name| if name == "batch" { batch } else { kit })
        };
        assert!(admits("batch >= 2 and kit == v6", Some("2"), Some("v6")));
        assert!(!admits("not (kit == v6)", Some("2"), None));
        assert!(admits("kit != v6 or batch == 2", Some("2.0"), None));
        assert!(admits(
            "missing(kit) and not missing(batch)",
            Some("x"),
            None
        ));
        assert!(admits("kit in @kits.txt", None, Some("v8")));
        for bad in ["age > 60", "any(everyone, het)", "carrier", "batch ==", ""] {
            assert!(compile(bad).is_err(), "{bad}");
        }
        assert!(
            SampleFilter::compile("cases", "batch == 1", &attributes, &|_| Ok(String::new()))
                .is_err()
        );
    }
}
