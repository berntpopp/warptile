//! Checks the parts of an expression that count samples.

use super::check::{Checker, genotype_fields, is_genotype_field};
use super::error::{FilterError, Problem};
use super::evaluate::SampleTest;
use super::genotype::{CallCondition, Class, Condition, GQ_LIMITS, GenotypeCondition, Unusable};
use super::prune::whole;
use super::reads::{ReadField, ReadTest, StoredReads, is_exact_when_rounded};
use super::schema::{AttributeKind, AttributeTest, AttributeValue, DepthLevels, Group, GroupFacts};
use super::syntax::{Expr, GroupName, GroupNumber, Name, Node, Op, Operand, Samples, Value};
use crate::subject_table::SEX;

/// The attribute that makes cases and controls.
const STATUS: &str = "status";

impl Checker<'_> {
    /// A group with samples, and its technology.
    fn members(
        &mut self,
        group: &GroupName,
        technology: Option<&Value>,
    ) -> Result<(Group, GroupFacts, Option<String>), FilterError> {
        let (at, group) = self.group(group)?;
        let facts = self.facts(at, &group, None)?;
        if facts.samples == 0 {
            return self.fail(Problem::new(
                at,
                format!("the group {group} has no samples"),
            ));
        }
        let technology = technology.map(|value| self.technology(value, &group));
        Ok((group, facts, technology.transpose()?))
    }

    /// Gives the index of the test that has the genotypes of a group.
    pub(super) fn genotypes_of(
        &mut self,
        group: &GroupName,
        technology: Option<&Value>,
        number: GroupNumber,
    ) -> Result<usize, FilterError> {
        let (group, _, technology) = self.members(group, technology)?;
        Ok(self.add_test(SampleTest {
            group,
            condition: GenotypeCondition::called(),
            technology,
            alleles: number != GroupNumber::CallRate,
        }))
    }

    /// Gives the index of the test, which others with the same meaning share.
    fn add_test(&mut self, test: SampleTest) -> usize {
        let is_same = |known: &SampleTest| {
            let of = |t: &SampleTest| (t.group.clone(), t.technology.clone());
            of(known) == of(&test) && known.condition == test.condition
        };
        if let Some(index) = self.tests.iter().position(is_same) {
            if let Some(known) = self.tests.get_mut(index) {
                known.alleles |= test.alleles;
            }
            return index;
        }
        self.tests.push(test);
        self.tests.len() - 1
    }

    /// Gives the index of the test.
    pub(super) fn samples(&mut self, samples: &Samples) -> Result<usize, FilterError> {
        let technology = samples.technology.as_ref();
        let (group, facts, technology) = self.members(&samples.group, technology)?;
        let expr = &samples.genotype;
        let condition = self.genotype(expr, &group, &facts)?;
        if condition.asks_depth() && facts.depth == DepthLevels::NoData {
            let message = format!("no sample of the group {group} has coverage data");
            return self.fail(Problem::new(expr.at, message).help("warptile coverage adds it"));
        }
        let condition = GenotypeCondition::new(&condition);
        let condition = condition.or_else(|why| self.unusable(expr, why))?;
        self.check_reads(expr, &condition)?;
        Ok(self.add_test(SampleTest {
            group,
            condition,
            technology,
            alleles: false,
        }))
    }

    /// Gives the condition `expr` on the calls of the carriers among all samples.
    pub(super) fn calls(&mut self, expr: &Expr) -> Result<CallCondition, FilterError> {
        let everyone = GroupName::Word(Name {
            at: expr.at,
            text: "everyone".to_owned(),
        });
        let (group, facts, _) = self.members(&everyone, None)?;
        let condition = self.genotype(expr, &group, &facts)?;
        let condition = CallCondition::new(&condition);
        let condition = condition.or_else(|why| self.unusable(expr, why))?;
        self.check_reads(expr, &condition.own)?;
        Ok(condition)
    }

    fn unusable<T>(&self, expr: &Expr, why: Unusable) -> Result<T, FilterError> {
        self.fail(match why {
            Unusable::NotACarrier => {
                let message = "this needs gq or pass of samples without the allele, which \
                               are not known";
                let help = format!("restrict it to carriers: carrier and ({expr})");
                Problem::new(expr.at, message).help(help)
            }
            Unusable::TooManyCases => Problem::new(expr.at, "too many conditions"),
        })
    }

    /// Refuses a condition on reads that the store does not keep.
    fn check_reads(&self, expr: &Expr, condition: &GenotypeCondition) -> Result<(), FilterError> {
        if let StoredReads::Witnesses(profile) = self.schema.reads
            && condition.uses_reads_of_carriers()
        {
            let message = format!(
                "a store with the profile {profile} does not keep dp, ad and ab of carriers"
            );
            let help = "clinical-dual and biobank-dual do; here, only calls without the allele can be \
                        asked, as in none(parents, carrier or ad >= 2)";
            return self.fail(Problem::new(expr.at, message).help(help));
        }
        Ok(())
    }

    fn facts(
        &self,
        at: usize,
        group: &Group,
        technology: Option<&str>,
    ) -> Result<GroupFacts, FilterError> {
        let facts = (self.sources.group)(group, technology);
        facts.or_else(|why| self.fail(Problem::new(at, why)))
    }

    fn technology(&self, value: &Value, group: &Group) -> Result<String, FilterError> {
        let known = self.schema.technologies;
        if !known.contains(&value.text) {
            let message = format!("the store has no technology {:?}", value.text);
            let names = known.iter().map(String::as_str);
            return self.fail(Problem::new(value.at, message).nearest(&value.text, names));
        }
        let facts = self.facts(value.at, group, Some(&value.text))?;
        if facts.samples == 0 {
            let message = format!("no sample of the group {group} has {}", value.text);
            return self.fail(Problem::new(value.at, message));
        }
        Ok(value.text.clone())
    }

    fn group(&mut self, group: &GroupName) -> Result<(usize, Group), FilterError> {
        match group {
            GroupName::Word(name) => Ok((name.at, self.named_group(name)?)),
            GroupName::Sample(name) => {
                if self.sources.samples.has(&name.text) {
                    return Ok((name.at, Group::Sample(name.text.clone())));
                }
                let problem = Problem::new(name.at, format!("no sample {:?}", name.text));
                let is_group =
                    Group::fixed(&name.text).is_some() || self.schema.groups.contains(&name.text);
                self.fail(if is_group {
                    problem.help("the name of a group has no quotes")
                } else {
                    let names = self.sources.samples.all();
                    problem.nearest(&name.text, names.iter().map(String::as_str))
                })
            }
            GroupName::Test(test) => Ok((test.at, Group::Attribute(self.attribute_test(test)?))),
        }
    }

    pub(super) fn named_group(&self, name: &Name) -> Result<Group, FilterError> {
        let given = self.schema.groups.contains(&name.text);
        match Group::fixed(&name.text) {
            Some(_) if given => {
                let message = format!("--group cannot give {name} another meaning");
                self.fail(Problem::new(name.at, message))
            }
            Some(Group::Cases | Group::Controls)
                if !self.schema.attributes.iter().any(|a| a == STATUS) =>
            {
                let message = format!("{name} need the attribute \"{STATUS}\" of the samples");
                self.fail(Problem::new(name.at, message))
            }
            Some(group) => Ok(group),
            None if given => Ok(Group::Named(name.text.clone())),
            None => {
                let problem = Problem::new(name.at, format!("unknown group {:?}", name.text));
                if self.sources.samples.has(&name.text) {
                    return self.fail(problem.help("the name of a sample needs quotes"));
                }
                if self.schema.attributes.contains(&name.text) {
                    let help = format!("compare the attribute, such as {name} == VALUE");
                    return self.fail(problem.help(help));
                }
                let fixed = Group::FIXED.iter().map(|(name, _)| *name);
                let known = self.schema.groups.iter().map(String::as_str).chain(fixed);
                self.fail(problem.nearest(&name.text, known))
            }
        }
    }

    pub(super) fn attribute(&self, name: &Name) -> Result<String, FilterError> {
        if self.schema.attributes.contains(&name.text) {
            return Ok(name.text.clone());
        }
        let message = format!("the sample table has no attribute {:?}", name.text);
        if self.schema.groups.contains(&name.text) {
            let help = format!("{name} is a group, which stands without a comparison");
            return self.fail(Problem::new(name.at, message).help(help));
        }
        let known = self.schema.attributes.iter().map(String::as_str);
        self.fail(Problem::new(name.at, message).nearest(&name.text, known))
    }

    fn attribute_values(&self, attribute: &str, values: &[Value]) -> Vec<AttributeValue> {
        let values = values.iter().map(|value| AttributeValue {
            text: match value.text.to_ascii_lowercase().as_str() {
                "m" | "male" if attribute == SEX => "1".to_owned(),
                "f" | "female" if attribute == SEX => "2".to_owned(),
                _ => value.text.clone(),
            },
            number: self.number(value).ok(),
        });
        values.collect()
    }

    pub(super) fn attribute_test(&mut self, test: &Expr) -> Result<AttributeTest, FilterError> {
        let (attribute, kind) = match &test.node {
            Node::Compare(Operand::Field(name), op, value) => {
                let attribute = self.attribute(name)?;
                let kind = if matches!(op, Op::Equal | Op::NotEqual) {
                    AttributeKind::Among {
                        values: self.attribute_values(&attribute, std::slice::from_ref(value)),
                        negated: *op == Op::NotEqual,
                    }
                } else {
                    AttributeKind::Order(vec![(*op, self.number(value)?)])
                };
                (attribute, kind)
            }
            Node::Between(low, first, name, second, high) => {
                let attribute = self.attribute(name)?;
                let low = (first.mirrored(), self.number(low)?);
                let high = (*second, self.number(high)?);
                (attribute, AttributeKind::Order(vec![low, high]))
            }
            Node::In {
                field,
                negated,
                list,
            } => {
                let attribute = self.attribute(field)?;
                let values = self.list(list)?;
                let kind = AttributeKind::Among {
                    values: self.attribute_values(&attribute, &values),
                    negated: *negated,
                };
                (attribute, kind)
            }
            _ => {
                let message = "a group is a name or a comparison on an attribute";
                return self.fail(Problem::new(test.at, message));
            }
        };
        Ok(AttributeTest {
            attribute,
            text: test.to_string(),
            kind,
        })
    }

    fn genotype(
        &mut self,
        expr: &Expr,
        group: &Group,
        facts: &GroupFacts,
    ) -> Result<Condition, FilterError> {
        self.deeper(expr.at, |checker| {
            let all = |checker: &mut Self, parts: &[Expr]| {
                let parts = parts.iter().map(|p| checker.genotype(p, group, facts));
                parts.collect::<Result<Vec<_>, _>>()
            };
            match &expr.node {
                Node::Or(parts) => Ok(Condition::Or(all(checker, parts)?)),
                Node::And(parts) => Ok(Condition::And(all(checker, parts)?)),
                Node::Not(part) => {
                    let part = checker.genotype(part, group, facts)?;
                    Ok(Condition::Not(Box::new(part)))
                }
                Node::Word(word) => checker.genotype_word(expr.at, word, group, facts),
                Node::Compare(Operand::Field(name), op, value) => {
                    checker.quality(name, *op, value, group, facts)
                }
                Node::Between(low, first, name, second, high) => {
                    let low = checker.quality(name, first.mirrored(), low, group, facts)?;
                    let high = checker.quality(name, *second, high, group, facts)?;
                    Ok(Condition::And(vec![low, high]))
                }
                Node::Rare(name, limit) => {
                    let below = checker.quality(name, Op::Below, limit, group, facts)?;
                    Ok(Condition::Or(vec![below, checker.no_quality(name)?]))
                }
                Node::Missing(name) => checker.no_quality(name),
                Node::In { field, .. } => match field.text.as_str() {
                    "dp" | "ad" | "ab" => checker.fail(not_in_list(field)),
                    "gq" => checker.fail(inexact_gq(field.at)),
                    "depth" => checker.fail(inexact_depth(field.at)),
                    _ => checker.fail(not_compared(field)),
                },
                _ => {
                    let message = "a condition on genotypes cannot count samples or use regions";
                    checker.fail(Problem::new(expr.at, message))
                }
            }
        })
    }

    fn genotype_word(
        &mut self,
        at: usize,
        word: &str,
        group: &Group,
        facts: &GroupFacts,
    ) -> Result<Condition, FilterError> {
        let classes: &'static [Class] = match word {
            "carrier" => &[Class::Het, Class::Hom],
            "het" => &[Class::Het],
            "hom" => &[Class::Hom],
            "noncarrier" => &[Class::NonCarrier],
            "called" => &[Class::Het, Class::Hom, Class::NonCarrier],
            "nocall" => &[Class::NoCall],
            "pass" => return Ok(Condition::Pass),
            "gq" | "depth" | "dp" | "ad" | "ab" => {
                let limit = if word == "ab" { "0.2" } else { "20" };
                let message = format!("{word} needs a comparison such as {word} >= {limit}");
                return self.fail(Problem::new(at, message));
            }
            _ => {
                let Some(definition) = self.definitions.get(word) else {
                    return self.fail(self.unknown_genotype_field(at, word));
                };
                return self.within(definition, |checker, expr| {
                    checker.genotype(expr, group, facts)
                });
            }
        };
        Ok(Condition::Class(classes))
    }

    fn unknown_genotype_field(&self, at: usize, word: &str) -> Problem {
        let message = format!("unknown genotype field or definition {word:?}");
        let defined = self.definitions.keys().map(String::as_str);
        Problem::new(at, message).nearest(word, genotype_fields().chain(defined))
    }

    /// A comparison with a limit at which it is exact.
    fn quality(
        &self,
        name: &Name,
        op: Op,
        value: &Value,
        group: &Group,
        facts: &GroupFacts,
    ) -> Result<Condition, FilterError> {
        if let Some(field) = ReadField::find(&name.text) {
            return self.reads(name, field, op, value);
        }
        match name.text.as_str() {
            "gq" => {
                let limit = self.number(value)?;
                let mut limits = GQ_LIMITS.into_iter();
                let limit = limits.find(|l| f64::from(*l).total_cmp(&limit).is_eq());
                let at_least = limit.map(Condition::GqAtLeast);
                match (op, at_least) {
                    (Op::AtLeast, Some(condition)) => Ok(condition),
                    (Op::Below, Some(condition)) => Ok(Condition::Not(Box::new(condition))),
                    _ => self.fail(inexact_gq(value.at)),
                }
            }
            "depth" => {
                let limit = self.number(value)?;
                if op != Op::AtLeast {
                    return self.fail(inexact_depth(name.at));
                }
                let level = whole(limit).and_then(|limit| u32::try_from(limit).ok());
                let stored = |level: &u32| match &facts.depth {
                    // The caller reports this for the condition as a whole.
                    DepthLevels::NoData | DepthLevels::Every => true,
                    DepthLevels::Stored(levels) => levels.contains(level),
                };
                match level.filter(stored) {
                    Some(level) => Ok(Condition::DepthAtLeast(level)),
                    None => self.fail(no_level(value, group, facts)),
                }
            }
            _ => self.fail(self.not_quality(name)),
        }
    }

    fn reads(
        &self,
        name: &Name,
        field: ReadField,
        op: Op,
        value: &Value,
    ) -> Result<Condition, FilterError> {
        self.reads_are_stored(name)?;
        let limit = self.number(value)?;
        if field == ReadField::Balance && !(0.0..=1.0).contains(&limit) {
            let message = "ab is a fraction from 0 to 1";
            return self.fail(Problem::new(value.at, message));
        }
        if field == ReadField::Depth
            && self.schema.reads == StoredReads::Rounded
            && !is_exact_when_rounded(op, limit)
        {
            let message = "this store keeps a DP above 255 as 255, so that this comparison would not \
                           be exact";
            let help = "exact are dp >= L and dp < L up to 255; a store with the profile \
                        clinical-dual keeps every DP";
            return self.fail(Problem::new(value.at, message).help(help));
        }
        Ok(Condition::Reads(ReadTest::Compare(field, op, limit)))
    }

    fn reads_are_stored(&self, name: &Name) -> Result<(), FilterError> {
        let StoredReads::Nothing(profile) = self.schema.reads else {
            return Ok(());
        };
        let message = format!("a store with the profile {profile} does not keep {name}");
        let help = "stores with the profiles clinical-dual and biobank-dual keep dp, ad and ab";
        self.fail(Problem::new(name.at, message).help(help))
    }

    fn no_quality(&self, name: &Name) -> Result<Condition, FilterError> {
        if let Some(field) = ReadField::find(&name.text) {
            self.reads_are_stored(name)?;
            return Ok(Condition::Reads(ReadTest::Missing(field)));
        }
        match name.text.as_str() {
            "gq" => Ok(Condition::GqMissing),
            "depth" => Ok(Condition::DepthMissing),
            _ => self.fail(self.not_quality(name)),
        }
    }

    fn not_quality(&self, name: &Name) -> Problem {
        if is_genotype_field(&name.text) {
            return not_compared(name);
        }
        self.unknown_genotype_field(name.at, &name.text)
    }
}

fn no_level(value: &Value, group: &Group, facts: &GroupFacts) -> Problem {
    let message = format!("depth {value} is not a level stored for all of the group {group}");
    let problem = Problem::new(value.at, message);
    match &facts.depth {
        DepthLevels::Stored(levels) if !levels.is_empty() => {
            let levels: Vec<String> = levels.iter().map(ToString::to_string).collect();
            problem.help(format!("levels are {}", levels.join(", ")))
        }
        _ => problem,
    }
}

fn not_compared(name: &Name) -> Problem {
    let message = format!("{name} is not compared, but used as a word");
    Problem::new(name.at, message)
}

fn not_in_list(name: &Name) -> Problem {
    let message = format!("{name} cannot be compared with a list");
    Problem::new(name.at, message).help(format!("use {name} == VALUE or two limits"))
}

fn inexact_gq(at: usize) -> Problem {
    let limits: Vec<String> = GQ_LIMITS.iter().map(ToString::to_string).collect();
    let message = "gq is stored rounded, so that this comparison would not be exact";
    let help = format!(
        "exact are gq >= L and gq < L with L in {}",
        limits.join(", ")
    );
    Problem::new(at, message).help(help)
}

fn inexact_depth(at: usize) -> Problem {
    Problem::new(at, "only depth >= LEVEL is known, no other comparison")
        .help("not (depth >= LEVEL) asks for less")
}
