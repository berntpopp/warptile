//! Resolves the names of an expression and turns it into conditions on one row.

use std::collections::BTreeMap;
use std::rc::Rc;

use super::definitions::{Definition, parse_all};
use super::error::{FilterError, Problem};
use super::evaluate::{Filter, Leaf, NumberField, NumberTest, NumericExpr, SampleTest, Tree};
use super::genotype::CallCondition;
use super::lexer::is_number;
use super::outcomes::Outcomes;
use super::parser::{MAX_DEPTH, parse};
use super::reads::ReadField;
use super::schema::{AnnotationSchema, Schema, Sources};
use super::syntax::{Expr, GroupNumber, Name, Node, Op, Operand, Quantifier, Value};
use crate::annotation_layer::{Gene, Impact, LofConfidence};

/// Conditions that an expression can have once its definitions are filled in.
const MAX_CONDITIONS: usize = 10_000;

pub(super) const KINDS: [&str; 6] = ["snv", "mnv", "ins", "del", "complex", "symbolic"];

const GENOTYPE_FIELDS: [&str; 9] = [
    "carrier",
    "het",
    "hom",
    "noncarrier",
    "called",
    "nocall",
    "pass",
    "gq",
    "depth",
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Field {
    Chrom,
    Ref,
    Alt,
    Kind,
    Number(NumberField),
    Gene,
    GeneId,
    Impact,
    Lof,
    Effect,
    /// Index of a numeric field of the annotation.
    Column(usize),
    /// Index of a text field of the annotation.
    Text(usize),
}

const FIELDS: [(&str, Field); 22] = [
    ("chrom", Field::Chrom),
    ("pos", Field::Number(NumberField::Pos)),
    ("ref", Field::Ref),
    ("alt", Field::Alt),
    ("type", Field::Kind),
    ("ac", Field::Number(NumberField::Ac)),
    ("an", Field::Number(NumberField::An)),
    ("af", Field::Number(NumberField::Af)),
    ("carriers", Field::Number(NumberField::Carriers)),
    ("hets", Field::Number(NumberField::Hets)),
    ("homs", Field::Number(NumberField::Homs)),
    ("hwe", Field::Number(NumberField::Hwe)),
    ("cn", Field::Number(NumberField::Cn)),
    ("qs", Field::Number(NumberField::Qs)),
    ("np", Field::Number(NumberField::Np)),
    ("pe", Field::Number(NumberField::Pe)),
    ("sr", Field::Number(NumberField::Sr)),
    ("gene", Field::Gene),
    ("gene_id", Field::GeneId),
    ("impact", Field::Impact),
    ("lof", Field::Lof),
    ("effect", Field::Effect),
];

/// Whether a name is one of the fields of the language, on alleles or on genotypes.
pub(super) fn is_field_name(name: &str) -> bool {
    FIELDS.iter().any(|(field, _)| *field == name) || is_genotype_field(name)
}

pub(super) fn is_genotype_field(name: &str) -> bool {
    genotype_fields().any(|field| field == name)
}

pub(super) fn genotype_fields<'a>() -> impl Iterator<Item = &'a str> {
    let reads = ReadField::ALL.iter().map(|(name, _)| *name);
    GENOTYPE_FIELDS.iter().copied().chain(reads)
}

/// The text that is being checked: the expression, or a definition that it uses.
#[derive(Clone, Copy)]
struct Origin<'a> {
    name: &'a str,
    text: &'a str,
}

pub(super) struct Checker<'a> {
    pub schema: &'a Schema<'a>,
    pub sources: &'a Sources<'a>,
    pub definitions: &'a BTreeMap<String, Definition>,
    origin: Origin<'a>,
    leaves: Vec<Leaf>,
    pub tests: Vec<SampleTest>,
    warnings: Vec<String>,
    /// Conditions by how they are written, so that a repeated one is compiled once.
    known: BTreeMap<String, Tree>,
    pub(super) files: BTreeMap<String, Rc<[Value]>>,
    conditions: usize,
    depth: usize,
}

/// Checks an expression against what it can refer to.
pub(super) fn compile(
    name: &str,
    text: &str,
    schema: &Schema<'_>,
    sources: &Sources<'_>,
) -> Result<Filter, FilterError> {
    let definitions = parse_all(schema.definitions)?;
    let expr = parse(text).map_err(|problem| problem.within(name, text))?;
    let mut checker = Checker::new(schema, sources, &definitions, name, text);
    let mut tree = checker.condition(&expr)?;
    tree.cheapest_first(&checker.leaves);
    Ok(Filter {
        tree,
        leaves: checker.leaves,
        tests: checker.tests,
        warnings: checker.warnings,
    })
}

/// Checks a condition on genotypes that is asked only for alleles that a sample carries.
pub(super) fn compile_calls(
    name: &str,
    text: &str,
    schema: &Schema<'_>,
    sources: &Sources<'_>,
) -> Result<CallCondition, FilterError> {
    let definitions = parse_all(schema.definitions)?;
    let expr = parse(text).map_err(|problem| problem.within(name, text))?;
    let mut checker = Checker::new(schema, sources, &definitions, name, text);
    let at = expr.at;
    let node = Node::Word("carrier".to_owned());
    let node = Node::And(vec![Expr { at, node }, expr]);
    let condition = checker.calls(&Expr { at, node })?;
    if condition.own.uses_depth() || condition.of_call.uses_depth() {
        let problem = Problem::new(at, "depth cannot be used here");
        return checker.fail(problem.help("--min-depth asks it of all genotypes"));
    }
    Ok(condition)
}

impl<'a> Checker<'a> {
    pub(super) fn new(
        schema: &'a Schema<'a>,
        sources: &'a Sources<'a>,
        definitions: &'a BTreeMap<String, Definition>,
        name: &'a str,
        text: &'a str,
    ) -> Self {
        Self {
            schema,
            sources,
            definitions,
            origin: Origin { name, text },
            leaves: Vec::new(),
            tests: Vec::new(),
            warnings: Vec::new(),
            known: BTreeMap::new(),
            files: BTreeMap::new(),
            conditions: 0,
            depth: 0,
        }
    }

    pub(super) fn fail<T>(&self, problem: Problem) -> Result<T, FilterError> {
        Err(problem.within(self.origin.name, self.origin.text))
    }

    pub(super) fn annotation(&self) -> AnnotationSchema<'a> {
        self.schema.annotation.unwrap_or_default()
    }

    /// Runs `inner` for one more condition, one level deeper.
    pub(super) fn deeper<T>(
        &mut self,
        at: usize,
        inner: impl FnOnce(&mut Self) -> Result<T, FilterError>,
    ) -> Result<T, FilterError> {
        self.conditions += 1;
        if self.conditions > MAX_CONDITIONS {
            let message = format!("more than {MAX_CONDITIONS} conditions with all definitions");
            return self.fail(Problem::new(at, message));
        }
        // Each level of parentheses can hold an `or`, an `and` and a `not`.
        if self.depth > 4 * MAX_DEPTH {
            return self.fail(Problem::new(at, "too many definitions within definitions"));
        }
        self.depth += 1;
        let result = inner(self);
        self.depth -= 1;
        result
    }

    /// Runs `inner` on the expression of a definition.
    pub(super) fn within<T>(
        &mut self,
        definition: &'a Definition,
        inner: impl FnOnce(&mut Self, &'a Expr) -> Result<T, FilterError>,
    ) -> Result<T, FilterError> {
        let outer = self.origin;
        self.origin = Origin {
            name: &definition.origin,
            text: &definition.text,
        };
        let result = inner(self, &definition.expr);
        self.origin = outer;
        result
    }

    pub(super) fn leaf(&mut self, leaf: Leaf) -> Tree {
        self.leaves.push(leaf);
        Tree::Leaf(self.leaves.len() - 1)
    }

    fn condition(&mut self, expr: &Expr) -> Result<Tree, FilterError> {
        self.deeper(expr.at, |checker| {
            let all = |checker: &mut Self, parts: &[Expr]| {
                let parts = parts.iter().map(|part| checker.condition(part));
                parts.collect::<Result<Vec<_>, _>>()
            };
            match &expr.node {
                Node::Or(parts) => Ok(Tree::Or(all(checker, parts)?)),
                Node::And(parts) => Ok(Tree::And(all(checker, parts)?)),
                Node::Not(part) => Ok(checker.condition(part)?.negated(true)),
                Node::Word(word) => checker.word(expr.at, word),
                node => {
                    let key = expr.to_string();
                    if let Some(tree) = checker.known.get(&key) {
                        return Ok(tree.clone());
                    }
                    let tree = checker.simple(node)?;
                    checker.known.insert(key, tree.clone());
                    Ok(tree)
                }
            }
        })
    }

    fn word(&mut self, at: usize, word: &str) -> Result<Tree, FilterError> {
        if is_genotype_field(word) {
            let message = format!("{word:?} is a condition on genotypes, which needs samples");
            let help = format!("such as any(everyone, {word})");
            return self.fail(Problem::new(at, message).help(help));
        }
        if self.find(word).is_some() {
            let problem = Problem::new(at, format!("the field {word:?} needs a comparison"));
            return self.fail(if self.definitions.contains_key(word) {
                problem.help("the annotation has this field, which hides the definition")
            } else {
                problem
            });
        }
        match self.definitions.get(word) {
            Some(definition) => self.within(definition, Self::condition),
            None => self.fail(self.unknown(at, word)),
        }
    }

    /// Resolves fields: first those of the language, then those of the annotation.
    fn find(&self, name: &str) -> Option<Field> {
        let fixed = FIELDS.iter().find(|(field, _)| *field == name);
        fixed.map(|(_, field)| *field).or_else(|| {
            let annotation = self.annotation();
            let number = annotation.numbers.iter().position(|n| n == name);
            let text = || annotation.texts.iter().position(|t| t.name == name);
            number
                .map(Field::Column)
                .or_else(|| text().map(Field::Text))
        })
    }

    fn unknown(&self, at: usize, name: &str) -> Problem {
        let annotation = self.annotation();
        let numbers = annotation.numbers.iter().map(String::as_str);
        let texts = annotation.texts.iter().map(|text| text.name.as_str());
        let defined = self.definitions.keys().map(String::as_str);
        let known = FIELDS.iter().map(|(field, _)| *field);
        let known = known.chain(numbers).chain(texts).chain(defined);
        let problem = Problem::new(at, format!("unknown field or definition {name:?}"));
        let problem = problem.nearest(name, known);
        if problem.help.is_none() && self.schema.annotation.is_none() {
            return problem.help(
                "fields of an annotation need one, see --annotation and `warptile annotate`",
            );
        }
        problem
    }

    fn field(&self, name: &Name) -> Result<Field, FilterError> {
        let (at, text) = (name.at, name.text.as_str());
        let Some(field) = self.find(text) else {
            if is_genotype_field(text) {
                let message = format!("{text:?} is a field of genotypes, which needs samples");
                let help = "such as any(everyone, carrier and gq >= 20)";
                return self.fail(Problem::new(at, message).help(help));
            }
            if self.definitions.contains_key(text) {
                let message = format!("{text:?} is a definition, not a field");
                return self.fail(Problem::new(at, message).help("a definition is used as a word"));
            }
            return self.fail(self.unknown(at, text));
        };
        let annotated = matches!(
            field,
            Field::Gene | Field::GeneId | Field::Impact | Field::Lof | Field::Effect
        );
        if annotated && self.schema.annotation.is_none() {
            let message = format!("the field {text:?} needs an annotation, see --annotation");
            return self.fail(Problem::new(at, message));
        }
        Ok(field)
    }

    fn numeric_expr(&mut self, operand: &Operand) -> Result<NumericExpr, FilterError> {
        match operand {
            Operand::Field(name) => match self.field(name)? {
                Field::Number(field) => Ok(NumericExpr::Field(field)),
                Field::Column(col) => Ok(NumericExpr::Column(col)),
                _ => self.fail(Problem::new(
                    name.at,
                    format!("{name} is not a numeric field"),
                )),
            },
            Operand::Count(samples) => Ok(NumericExpr::Count(self.samples(samples)?)),
            Operand::Fraction(samples) => Ok(NumericExpr::Fraction(self.samples(samples)?)),
            Operand::Number(number, group, technology) => {
                let test = self.genotypes_of(group, technology.as_ref(), *number)?;
                Ok(if *number == GroupNumber::CallRate {
                    NumericExpr::Fraction(test)
                } else {
                    NumericExpr::GroupNumber(test, *number)
                })
            }
            Operand::AbsDiff(a, b) => Ok(NumericExpr::AbsDiff(
                Box::new(self.numeric_expr(a)?),
                Box::new(self.numeric_expr(b)?),
            )),
        }
    }

    fn numeric_field_rhs(&self, value: &Value) -> Option<NumericExpr> {
        if value.quoted || is_number(&value.text) {
            return None;
        }
        match self.find(&value.text)? {
            Field::Number(field) => Some(NumericExpr::Field(field)),
            Field::Column(col) => Some(NumericExpr::Column(col)),
            _ => None,
        }
    }

    fn compare_numeric_or_literal(
        &mut self,
        lhs: NumericExpr,
        op: Op,
        value: &Value,
        literal_leaf: impl FnOnce(NumberTest<f64>) -> Leaf,
    ) -> Result<Tree, FilterError> {
        if let Some(rhs) = self.numeric_field_rhs(value) {
            return Ok(self.leaf(Leaf::CompareExpr(lhs, op, rhs)));
        }
        let limit = NumberTest::Compare(op, self.number(value)?);
        Ok(self.leaf(literal_leaf(limit)))
    }

    fn simple(&mut self, node: &Node) -> Result<Tree, FilterError> {
        match node {
            Node::CompareOperands(left, op, right) => {
                let l = self.numeric_expr(left)?;
                let r = self.numeric_expr(right)?;
                Ok(self.leaf(Leaf::CompareExpr(l, *op, r)))
            }
            Node::Compare(Operand::AbsDiff(a, b), op, value) => {
                let expr = self.numeric_expr(&Operand::AbsDiff(a.clone(), b.clone()))?;
                self.compare_numeric_or_literal(expr.clone(), *op, value, |limit| {
                    Leaf::NumericCompare(expr, limit)
                })
            }
            Node::Compare(Operand::Field(name), op, value) => {
                let field = self.field(name)?;
                if let Some(rhs) = self.numeric_field_rhs(value) {
                    let lhs = match field {
                        Field::Number(f) => Some(NumericExpr::Field(f)),
                        Field::Column(c) => Some(NumericExpr::Column(c)),
                        _ => None,
                    };
                    if let Some(lhs) = lhs {
                        return Ok(self.leaf(Leaf::CompareExpr(lhs, *op, rhs)));
                    }
                }
                self.compare(field, name, *op, value)
            }
            Node::Compare(Operand::Count(samples), op, value) => {
                let test = self.samples(samples)?;
                self.compare_numeric_or_literal(NumericExpr::Count(test), *op, value, |l| {
                    Leaf::Count(test, l)
                })
            }
            Node::Compare(Operand::Fraction(samples), op, value) => {
                let test = self.samples(samples)?;
                self.compare_numeric_or_literal(NumericExpr::Fraction(test), *op, value, |l| {
                    Leaf::Fraction(test, l)
                })
            }
            Node::Compare(Operand::Number(number, group, technology), op, value) => {
                let test = self.genotypes_of(group, technology.as_ref(), *number)?;
                let lhs = if *number == GroupNumber::CallRate {
                    NumericExpr::Fraction(test)
                } else {
                    NumericExpr::GroupNumber(test, *number)
                };
                self.compare_numeric_or_literal(lhs, *op, value, |limit| {
                    if *number == GroupNumber::CallRate {
                        Leaf::Fraction(test, limit)
                    } else {
                        Leaf::GroupNumber(test, *number, limit)
                    }
                })
            }
            Node::Between(low, first, name, second, high) => {
                let field = self.field(name)?;
                let low = self.compare(field, name, first.mirrored(), low)?;
                let high = self.compare(field, name, *second, high)?;
                Ok(Tree::And(vec![low, high]))
            }
            Node::In {
                field: name,
                negated,
                list,
            } => {
                let field = self.field(name)?;
                let values = self.list(list)?;
                let tree = self.among(field, name, &values)?;
                Ok(tree.negated(*negated))
            }
            Node::Missing(name) => {
                let field = self.field(name)?;
                Ok(self.missing(field))
            }
            Node::Rare(name, limit) => {
                let field = self.field(name)?;
                if !matches!(field, Field::Number(_) | Field::Column(_)) {
                    let message = format!("rare() needs a numeric field, which {name} is not");
                    return self.fail(Problem::new(name.at, message));
                }
                let below = self.compare(field, name, Op::Below, limit)?;
                Ok(Tree::Or(vec![below, self.missing(field)]))
            }
            Node::InBed(set, padding) => self.in_bed(set, padding.as_ref()),
            Node::Samples(quantifier, samples) => {
                let test = self.samples(samples)?;
                Ok(self.leaf(match quantifier {
                    Quantifier::Any => Leaf::Count(test, NumberTest::Compare(Op::AtLeast, 1.0)),
                    Quantifier::None => Leaf::Count(test, NumberTest::Compare(Op::Equal, 0.0)),
                    Quantifier::All => Leaf::Fraction(test, NumberTest::Compare(Op::Equal, 1.0)),
                }))
            }
            // `condition` has handled the others.
            Node::Or(_) | Node::And(_) | Node::Not(_) | Node::Word(_) => {
                self.fail(Problem::new(0, "not a comparison"))
            }
        }
    }

    pub(super) fn number(&self, value: &Value) -> Result<f64, FilterError> {
        let number = value.text.parse::<f64>().ok();
        match number.filter(|_| !value.quoted && is_number(&value.text)) {
            Some(number) => Ok(number),
            None => self.fail(Problem::new(value.at, format!("{value} is not a number"))),
        }
    }

    /// Reads a number the way the annotation stores them, so that `== 0.1` finds a stored 0.1.
    pub(super) fn stored_number(&self, value: &Value) -> Result<f32, FilterError> {
        self.number(value)?;
        let number = value.text.parse::<f32>().ok();
        number.map_or_else(
            || self.fail(Problem::new(value.at, format!("{value} is not a number"))),
            Ok,
        )
    }

    fn compare(
        &mut self,
        field: Field,
        name: &Name,
        op: Op,
        value: &Value,
    ) -> Result<Tree, FilterError> {
        let leaf = match field {
            Field::Number(field) => {
                Leaf::Number(field, NumberTest::Compare(op, self.number(value)?))
            }
            Field::Column(field) => {
                let limit = self.stored_number(value)?;
                Leaf::Column(field, NumberTest::Compare(op, limit))
            }
            Field::Impact => {
                let limit = self.impact(value)?;
                self.by_effect(|effect| {
                    let known = effect.impact != Impact::Unknown;
                    known.then(|| op.holds(effect.impact, limit))
                })
            }
            Field::Lof => {
                let limit = self.lof(value)?;
                self.by_effect(|effect| {
                    let known = effect.lof != LofConfidence::None;
                    known.then(|| op.holds(effect.lof, limit))
                })
            }
            _ if matches!(op, Op::Equal | Op::NotEqual) => {
                let tree = self.among(field, name, std::slice::from_ref(value))?;
                return Ok(tree.negated(op == Op::NotEqual));
            }
            _ => {
                let message = format!("{name} is text, which has no order for \"{op}\"");
                let help = "use ==, !=, in or not in";
                return self.fail(Problem::new(value.at, message).help(help));
            }
        };
        Ok(self.leaf(leaf))
    }

    pub(super) fn by_effect(
        &self,
        holds: impl Fn(&crate::annotation_layer::Effect) -> Option<bool>,
    ) -> Leaf {
        let effects = self.annotation().effects.iter();
        let table = effects.map(|effect| holds(effect).map_or(Outcomes::UNKNOWN, Outcomes::of));
        Leaf::Effect(table.collect(), Outcomes::UNKNOWN)
    }

    pub(super) fn impact(&self, value: &Value) -> Result<Impact, FilterError> {
        let found = Impact::parse(&value.text).filter(|impact| *impact != Impact::Unknown);
        let names = ["MODIFIER", "LOW", "MODERATE", "HIGH"];
        found.map_or_else(|| self.no_choice(value, "an impact", &names), Ok)
    }

    pub(super) fn lof(&self, value: &Value) -> Result<LofConfidence, FilterError> {
        let confidence = match value.text.as_str() {
            "HC" => LofConfidence::High,
            "LC" => LofConfidence::Low,
            _ => return self.no_choice(value, "a confidence of LOFTEE", &["LC", "HC"]),
        };
        let mut effects = self.annotation().effects.iter();
        if effects.all(|effect| effect.lof == LofConfidence::None) {
            // Without this, the filter would select nothing unnoticed.
            let message = "the annotation has no loss-of-function confidence (LOFTEE)";
            let problem = Problem::new(value.at, message);
            return self.fail(problem.help("use impact == HIGH instead"));
        }
        Ok(confidence)
    }

    pub(super) fn warn(&mut self, warning: impl Into<String>) {
        let warning = warning.into();
        if !self.warnings.contains(&warning) {
            self.warnings.push(warning);
        }
    }

    /// The error for a value that is not one of a few.
    pub(super) fn no_choice<T>(
        &self,
        value: &Value,
        what: &str,
        names: &[&str],
    ) -> Result<T, FilterError> {
        let message = format!("{value} is not {what}: {}", names.join(", "));
        self.fail(Problem::new(value.at, message).nearest(&value.text, names.iter().copied()))
    }

    fn missing(&mut self, field: Field) -> Tree {
        let annotation = self.annotation();
        let by_gene = |absent: fn(&Gene) -> bool| {
            let genes = annotation.genes.iter();
            let table = genes.map(|gene| Outcomes::of(absent(gene)));
            Leaf::Gene(table.collect(), Outcomes::TRUE)
        };
        let by_effect = |absent: fn(&crate::annotation_layer::Effect) -> bool| {
            let effects = annotation.effects.iter();
            let table = effects.map(|effect| Outcomes::of(absent(effect)));
            Leaf::Effect(table.collect(), Outcomes::TRUE)
        };
        let leaf = match field {
            Field::Chrom | Field::Ref | Field::Alt | Field::Kind => Leaf::Never,
            Field::Number(field) => Leaf::NumberMissing(field),
            Field::Column(field) => Leaf::ColumnMissing(field),
            Field::Text(field) => Leaf::TextMissing(field),
            Field::Gene => by_gene(|gene| gene.symbol.is_empty()),
            Field::GeneId => by_gene(|gene| gene.id.is_empty()),
            Field::Impact => by_effect(|effect| effect.impact == Impact::Unknown),
            Field::Lof => by_effect(|effect| effect.lof == LofConfidence::None),
            Field::Effect => by_effect(|effect| effect.terms.is_empty()),
        };
        self.leaf(leaf)
    }
}
