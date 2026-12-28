//! Conditions on the attributes of samples, which name a group with `--group` or choose the people of
//! a test with `--samples`.

use std::collections::BTreeMap;

use super::check::Checker;
use super::error::{FilterError, Problem};
use super::outcomes::Outcomes;
use super::parser::parse;
use super::schema::{AttributeTest, Group, GroupFacts, Schema, Source, Sources};
use super::syntax::{Expr, Name, Node};

enum Condition {
    Test(AttributeTest),
    Missing(String),
    /// Members of another group.
    Group(Group),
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
    /// Returns [`FilterError`] with the place of whatever is malformed or not about `attributes` and
    /// `groups`.
    pub fn of_group(
        name: &str,
        text: &str,
        attributes: &[String],
        groups: &[String],
        file: &dyn Fn(&str) -> Result<String, String>,
    ) -> Result<Self, FilterError> {
        let origin = format!("group {name}");
        if Group::fixed(name).is_some() {
            let message = format!("--group cannot give {name} another meaning");
            return Err(Problem::new(0, message).within(&origin, text));
        }
        Self::compile(&origin, text, attributes, groups, file)
    }

    /// Same as [`Self::of_group`] for a condition that `origin` describes in errors.
    ///
    /// # Errors
    /// Same as [`Self::of_group`].
    pub fn compile(
        origin: &str,
        text: &str,
        attributes: &[String],
        groups: &[String],
        file: &dyn Fn(&str) -> Result<String, String>,
    ) -> Result<Self, FilterError> {
        let expr = parse(text).map_err(|problem| problem.within(origin, text))?;
        let schema = Schema {
            attributes,
            groups,
            ..Schema::default()
        };
        let sources = Sources {
            samples: &Vec::new(),
            text: &|source| match source {
                Source::File(path) => file(path),
                Source::RegionSet(name) => Err(format!("{name} is not a file")),
            },
            group: &|_, _| -> Result<GroupFacts, String> { Err("a group in a group".to_owned()) },
        };
        let definitions = BTreeMap::new();
        let mut checker = Checker::new(&schema, &sources, &definitions, origin, text);
        condition(&mut checker, &expr).map(Self)
    }

    /// Whether a sample is in a group.
    pub const fn of_members(group: Group) -> Self {
        Self(Condition::Group(group))
    }

    /// Truth for a sample with these values of its attributes, and this membership of other groups.
    pub fn outcome<'v>(
        &self,
        value: &dyn Fn(&str) -> Option<&'v str>,
        is_in: &dyn Fn(&Group) -> Outcomes,
    ) -> Outcomes {
        outcome(&self.0, value, is_in)
    }

    /// The attributes and the groups in the condition.
    pub fn names(&self) -> (Vec<&str>, Vec<&Group>) {
        let (mut attributes, mut groups) = (Vec::new(), Vec::new());
        let mut open = vec![&self.0];
        while let Some(condition) = open.pop() {
            match condition {
                Condition::Test(test) => attributes.push(test.attribute.as_str()),
                Condition::Missing(_) => {}
                Condition::Group(group) => groups.push(group),
                Condition::Not(part) => open.push(part),
                Condition::And(parts) | Condition::Or(parts) => open.extend(parts),
            }
        }
        (attributes, groups)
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
            Node::Word(word) => {
                let (at, text) = (expr.at, word.clone());
                match checker.named_group(&Name { at, text })? {
                    group if group.is_tested() => {
                        let message = format!("the people of {word} depend on this condition");
                        checker.fail(Problem::new(expr.at, message))
                    }
                    group => Ok(Condition::Group(group)),
                }
            }
            _ => Ok(Condition::Test(checker.attribute_test(expr)?)),
        }
    })
}

fn outcome<'v>(
    condition: &Condition,
    value: &dyn Fn(&str) -> Option<&'v str>,
    is_in: &dyn Fn(&Group) -> Outcomes,
) -> Outcomes {
    let of = |part| outcome(part, value, is_in);
    match condition {
        Condition::Test(test) => test.outcome(value(&test.attribute)),
        Condition::Missing(name) => Outcomes::of(value(name).is_none()),
        Condition::Group(group) => is_in(group),
        Condition::Not(part) => of(part).not(),
        Condition::And(parts) => Outcomes::all(parts.iter().map(of)),
        Condition::Or(parts) => Outcomes::any(parts.iter().map(of)),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn missing_attributes_are_unknown() {
        let attributes = ["batch", "kit"].map(str::to_owned);
        let compile = |text: &str| {
            SampleFilter::of_group("g", text, &attributes, &["old".to_owned()], &|_| {
                Ok("v7\nv8\n".into())
            })
        };
        let admits = |text: &str, batch: Option<&'static str>, kit: Option<&'static str>| {
            let filter = compile(text).unwrap();
            let value = |name: &str| if name == "batch" { batch } else { kit };
            let is_in = |group: &Group| match group {
                Group::Everyone => Outcomes::TRUE,
                _ => Outcomes::UNKNOWN,
            };
            filter.outcome(&value, &is_in).is_true()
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
        assert!(admits("everyone and batch == 2", Some("2"), None));
        assert!(!admits("old", Some("2"), None) && !admits("not old", Some("2"), None));
        assert!(admits("old or batch == 2", Some("2"), None));
        for bad in [
            "tested",
            "cases",
            "young",
            "age > 60",
            "any(everyone, het)",
            "carrier",
            "batch ==",
            "",
        ] {
            assert!(compile(bad).is_err(), "{bad}");
        }
        assert!(
            SampleFilter::of_group("cases", "batch == 1", &attributes, &[], &|_| Ok(
                String::new()
            ))
            .is_err()
        );
    }
}
