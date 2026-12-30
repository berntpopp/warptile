//! A second evaluator that follows the specification word by word, without tables or stages.

use super::super::parser::parse;
use super::super::syntax::{
    Expr, GroupName, GroupNumber, List, Node, Op, Operand, Quantifier, RegionSet, Samples, Value,
};
use super::*;

/// True, false or unknown.
type Truth = Option<bool>;

/// An allele with the genotypes of all samples.
pub(super) struct Row {
    pub site: Site,
    pub gene_effect: Option<(u32, u32)>,
    pub calls: Vec<Call>,
}

pub(super) struct Call {
    pub resolved: Genotype,
    /// By technology.
    pub single: Vec<(&'static str, Genotype)>,
    pub depth: Option<u32>,
}

impl Call {
    pub fn genotype(&self, technology: Option<&str>) -> Genotype {
        let Some(technology) = technology else {
            return self.resolved;
        };
        let found = self.single.iter().find(|(name, _)| *name == technology);
        match (found, self.resolved) {
            (_, Genotype::NoCopy) => Genotype::NoCopy,
            (Some((_, genotype)), _) => *genotype,
            (None, _) => Genotype::NoCall,
        }
    }
}

enum Content {
    Missing,
    Number(f64),
    /// Of the annotation.
    Stored(f32),
    /// Place in an order of words.
    Rank(usize, &'static [&'static str]),
    Texts(Vec<String>),
}

fn and(a: Truth, b: Truth) -> Truth {
    match (a, b) {
        (Some(false), _) | (_, Some(false)) => Some(false),
        (Some(true), Some(true)) => Some(true),
        _ => None,
    }
}

fn or(a: Truth, b: Truth) -> Truth {
    and(a.map(|a| !a), b.map(|b| !b)).map(|both| !both)
}

fn compared<T: PartialOrd>(a: &T, op: Op, b: &T) -> bool {
    match op {
        Op::Equal => a == b,
        Op::NotEqual => a != b,
        Op::Below => a < b,
        Op::AtMost => a <= b,
        Op::Above => a > b,
        Op::AtLeast => a >= b,
    }
}

fn exchanged(op: Op) -> Op {
    match op {
        Op::Below => Op::Above,
        Op::AtMost => Op::AtLeast,
        Op::Above => Op::Below,
        Op::AtLeast => Op::AtMost,
        op => op,
    }
}

const IMPACTS: &[&str] = &["MODIFIER", "LOW", "MODERATE", "HIGH"];

pub(super) struct Naive<'a> {
    pub store: &'a Store,
    pub row: &'a Row,
}

impl Naive<'_> {
    fn content(&self, field: &str) -> Content {
        let site = &self.row.site;
        let counts = site.counts;
        let number = |n: u64| Content::Number(f64::from(u32::try_from(n).unwrap()));
        let text = |t: &str| Content::Texts(vec![t.to_owned()]);
        let some = |t: &str| {
            if t.is_empty() {
                Content::Missing
            } else {
                text(t)
            }
        };
        let rank = |t: &str, all: &'static [&'static str]| {
            let rank = all.iter().position(|name| *name == t);
            rank.map_or(Content::Missing, |rank| Content::Rank(rank, all))
        };
        let gene = self
            .row
            .gene_effect
            .map(|(g, _)| &self.store.genes[g as usize]);
        let effect = self
            .row
            .gene_effect
            .map(|(_, e)| &self.store.effects[e as usize]);
        match field {
            "chrom" => text(&site.chrom),
            "pos" => Content::Number(site.pos.into()),
            "ref" => text(&site.reference),
            "alt" => text(&site.alternate),
            "type" => text(super::super::allele_type(
                site.reference.as_bytes(),
                site.alternate.as_bytes(),
            )),
            "ac" => number(counts.ac),
            "an" => number(counts.an),
            "af" if counts.an == 0 => Content::Missing,
            "af" => match (number(counts.ac), number(counts.an)) {
                (Content::Number(ac), Content::Number(an)) => Content::Number(ac / an),
                _ => unreachable!(),
            },
            "carriers" => number(counts.carriers),
            "hets" => number(site.hets_and_homs.0),
            "homs" => number(site.hets_and_homs.1),
            "hwe" if site.hwe.is_nan() => Content::Missing,
            "hwe" => Content::Number(site.hwe),
            "gene" => gene.map_or(Content::Missing, |g| some(&g.symbol)),
            "gene_id" => gene.map_or(Content::Missing, |g| some(&g.id)),
            "impact" => effect.map_or(Content::Missing, |e| rank(e.impact.name(), IMPACTS)),
            "lof" => effect.map_or(Content::Missing, |e| rank(e.lof.name(), &["LC", "HC"])),
            "effect" => match effect {
                Some(effect) if !effect.terms.is_empty() => {
                    Content::Texts(effect.terms.split('&').map(str::to_owned).collect())
                }
                _ => Content::Missing,
            },
            "CLIN_SIG" if site.text.is_empty() => Content::Missing,
            "CLIN_SIG" => {
                let values = site.text.iter();
                let values = values.map(|i| CLIN_SIG[*i as usize].to_owned());
                Content::Texts(values.collect())
            }
            other => {
                let index = self.store.numbers.iter().position(|n| n == other);
                match site.numbers[index.unwrap()] {
                    value if value.is_nan() => Content::Missing,
                    value => Content::Stored(value),
                }
            }
        }
    }

    fn compare(&self, field: &str, op: Op, value: &str) -> Truth {
        match self.content(field) {
            Content::Missing => None,
            Content::Number(number) => Some(compared(&number, op, &value.parse().unwrap())),
            Content::Stored(number) => Some(compared(&number, op, &value.parse().unwrap())),
            Content::Rank(rank, all) => {
                let other = all.iter().position(|name| *name == value).unwrap();
                Some(compared(&rank, op, &other))
            }
            Content::Texts(texts) => {
                let same = |text: &String| match field {
                    "chrom" => same_chrom(text, value),
                    _ => text == value,
                };
                let has = texts.iter().any(same);
                Some(has == (op == Op::Equal))
            }
        }
    }

    pub fn site(&self, expr: &Expr) -> Truth {
        match &expr.node {
            Node::Or(parts) => parts.iter().map(|p| self.site(p)).fold(Some(false), or),
            Node::And(parts) => parts.iter().map(|p| self.site(p)).fold(Some(true), and),
            Node::Not(part) => self.site(part).map(|truth| !truth),
            Node::Word(word) => self.site(&self.definition(word)),
            Node::Compare(Operand::Field(field), op, value) => {
                self.compare(&field.text, *op, &value.text)
            }
            Node::Compare(Operand::Count(samples), op, value) => {
                let (holds, _) = self.count(samples);
                Some(compared(&f64::from(holds), *op, &number(value)))
            }
            Node::Compare(Operand::Fraction(samples), op, value) => match self.count(samples) {
                (_, 0) => None,
                (holds, all) => {
                    let fraction = f64::from(holds) / f64::from(all);
                    Some(compared(&fraction, *op, &number(value)))
                }
            },
            Node::Compare(Operand::Number(what, group, technology), op, value) => {
                let found = self.group_number(*what, group, technology.as_ref());
                found.map(|found| compared(&found, *op, &number(value)))
            }
            Node::Compare(Operand::AbsDiff(left, right), op, value) => {
                let l = self.operand_number(left)?;
                let r = self.operand_number(right)?;
                Some(compared(&(l - r).abs(), *op, &number(value)))
            }
            Node::CompareOperands(left, op, right) => {
                let l = self.operand_number(left)?;
                let r = self.operand_number(right)?;
                Some(compared(&l, *op, &r))
            }
            Node::Between(low, first, field, second, high) => and(
                self.compare(&field.text, exchanged(*first), &low.text),
                self.compare(&field.text, *second, &high.text),
            ),
            Node::In {
                field,
                negated,
                list,
            } => {
                let values = match list {
                    List::Values(values) => values.iter().map(|v| v.text.clone()).collect(),
                    List::File(name) => lines(&read(Source::File(&name.text)).unwrap()),
                };
                let equal = values
                    .iter()
                    .map(|v| self.compare(&field.text, Op::Equal, v));
                equal.fold(Some(false), or).map(|truth| truth != *negated)
            }
            Node::Missing(field) => Some(matches!(self.content(&field.text), Content::Missing)),
            Node::Rare(field, limit) => Some(
                matches!(self.content(&field.text), Content::Missing)
                    || self.compare(&field.text, Op::Below, &limit.text) == Some(true),
            ),
            Node::InBed(set, padding) => {
                let text = match set {
                    RegionSet::File(name) => read(Source::File(&name.text)),
                    RegionSet::Stored(name) => read(Source::RegionSet(&name.text)),
                };
                let padding = padding.as_ref().map_or(0, |p| p.text.parse().unwrap());
                Some(self.in_bed(&text.unwrap(), padding))
            }
            Node::Samples(quantifier, samples) => match (quantifier, self.count(samples)) {
                (Quantifier::Any, (holds, _)) => Some(holds >= 1),
                (Quantifier::None, (holds, _)) => Some(holds == 0),
                (Quantifier::All, (_, 0)) => None,
                (Quantifier::All, (holds, all)) => Some(holds == all),
            },
        }
    }

    fn operand_number(&self, operand: &Operand) -> Option<f64> {
        match operand {
            Operand::Field(field) => match self.content(&field.text) {
                Content::Number(v) => Some(v),
                _ => None,
            },
            Operand::Count(samples) => Some(f64::from(self.count(samples).0)),
            Operand::Fraction(samples) => match self.count(samples) {
                (_, 0) => None,
                (holds, all) => Some(f64::from(holds) / f64::from(all)),
            },
            Operand::Number(what, group, technology) => {
                self.group_number(*what, group, technology.as_ref())
            }
            Operand::AbsDiff(a, b) => {
                Some((self.operand_number(a)? - self.operand_number(b)?).abs())
            }
        }
    }

    fn definition(&self, word: &str) -> Expr {
        let mut all = self.store.definitions.iter();
        parse(&all.find(|(name, _)| name == word).unwrap().1).unwrap()
    }

    fn in_bed(&self, text: &str, padding: i64) -> bool {
        let site = &self.row.site;
        let bases = 0..i64::try_from(site.reference.len()).unwrap();
        let mut bases = bases.map(|i| i64::from(site.pos) - 1 + i);
        bases.any(|base| {
            text.lines().any(|line| {
                let cells: Vec<&str> = line.split_whitespace().collect();
                let number = |i: usize| cells.get(i).and_then(|c: &&str| c.parse::<i64>().ok());
                let (Some(start), Some(end)) = (number(1), number(2)) else {
                    return false;
                };
                same_chrom(cells[0], &site.chrom)
                    && start < end
                    && (start - padding..end + padding).contains(&base)
            })
        })
    }

    /// Samples for which the condition holds, and those with a copy of the locus.
    fn count(&self, samples: &Samples) -> (u32, u32) {
        let technology = samples.technology.as_ref().map(|t| t.text.as_str());
        let mut counts = (0, 0);
        for (person, call) in PEOPLE.iter().zip(&self.row.calls) {
            let genotype = call.genotype(technology);
            if belongs(person, &samples.group) && genotype != Genotype::NoCopy {
                counts.1 += 1;
                let truth = self.genotype(&samples.genotype, genotype, call.depth);
                counts.0 += u32::from(truth == Some(true));
            }
        }
        counts
    }

    /// All people have two copies here.
    fn group_number(
        &self,
        number: GroupNumber,
        group: &GroupName,
        technology: Option<&Value>,
    ) -> Option<f64> {
        let (mut with_copy, mut copies) = (0_u32, Vec::new());
        for (person, call) in PEOPLE.iter().zip(&self.row.calls) {
            if !belongs(person, group) {
                continue;
            }
            match call.genotype(technology.map(|t| t.text.as_str())) {
                Genotype::NoCopy => continue,
                Genotype::NoCall => {}
                Genotype::NonCarrier | Genotype::FewReads { .. } => copies.push(0_u32),
                Genotype::Het { .. } => copies.push(1),
                Genotype::Hom { .. } => copies.push(2),
            }
            with_copy += 1;
        }
        let called = u32::try_from(copies.len()).unwrap();
        let ac = f64::from(copies.iter().sum::<u32>());
        match number {
            GroupNumber::Ac => Some(ac),
            GroupNumber::An => Some(f64::from(2 * called)),
            GroupNumber::Af => (called > 0).then(|| ac / f64::from(2 * called)),
            GroupNumber::CallRate => {
                (with_copy > 0).then(|| f64::from(called) / f64::from(with_copy))
            }
            GroupNumber::Hwe => {
                let with = |n: u32| copies.iter().filter(|c| **c == n).count() as u64;
                (called > 0).then(|| hwe_by_enumeration(with(0), with(1), with(2)))
            }
        }
    }

    fn genotype(&self, expr: &Expr, genotype: Genotype, depth: Option<u32>) -> Truth {
        let recurse = |part: &Expr| self.genotype(part, genotype, depth);
        let (gq, pass) = match genotype {
            Genotype::Het { gq, pass } | Genotype::Hom { gq, pass } => (gq, Some(pass)),
            _ => (None, None),
        };
        let compare = |field: &str, op: Op, value: &Value| {
            let content = if field == "gq" {
                gq.map(u32::from)
            } else {
                depth
            };
            content.map(|content| compared(&f64::from(content), op, &number(value)))
        };
        let het = matches!(genotype, Genotype::Het { .. });
        let hom = matches!(genotype, Genotype::Hom { .. });
        match &expr.node {
            Node::Or(parts) => parts.iter().map(recurse).fold(Some(false), or),
            Node::And(parts) => parts.iter().map(recurse).fold(Some(true), and),
            Node::Not(part) => recurse(part).map(|truth| !truth),
            Node::Word(word) => match word.as_str() {
                "carrier" => Some(het || hom),
                "het" => Some(het),
                "hom" => Some(hom),
                "noncarrier" => Some(genotype == Genotype::NonCarrier),
                "called" => Some(genotype != Genotype::NoCall),
                "nocall" => Some(genotype == Genotype::NoCall),
                "pass" => pass,
                word => recurse(&self.definition(word)),
            },
            Node::Compare(Operand::Field(field), op, value) => compare(&field.text, *op, value),
            Node::Between(low, first, field, second, high) => and(
                compare(&field.text, exchanged(*first), low),
                compare(&field.text, *second, high),
            ),
            Node::Missing(field) if field.text == "gq" => Some(gq.is_none()),
            Node::Missing(_) => Some(depth.is_none()),
            _ => panic!("{expr}"),
        }
    }
}

/// Sum over all genotypes with these alleles that are less likely, and half of those as likely.
fn hwe_by_enumeration(none: u64, one: u64, two: u64) -> f64 {
    let factorial = |n: u64| {
        (1..=u32::try_from(n).unwrap())
            .map(f64::from)
            .product::<f64>()
    };
    let (samples, alleles) = (none + one + two, 2 * two + one);
    let weight = |het: u64| {
        let hom = (alleles - het) / 2;
        2_f64.powi(i32::try_from(het).unwrap())
            / (factorial(het) * factorial(hom) * factorial(samples - het - hom))
    };
    let hets = (0..=alleles.min(2 * samples - alleles)).filter(|het| het % 2 == alleles % 2);
    let weights: Vec<f64> = hets.map(weight).collect();
    let own = weight(one);
    let parts = weights.iter().map(|w| match w / own {
        ratio if (ratio - 1.0).abs() < 1e-9 => w / 2.0,
        ratio if ratio < 1.0 => *w,
        _ => 0.0,
    });
    parts.sum::<f64>() / weights.iter().sum::<f64>()
}

fn same_chrom(a: &str, b: &str) -> bool {
    let mitochondrial = |name: &str| ["M", "MT", "chrM", "chrMT"].contains(&name);
    a.trim_start_matches("chr") == b.trim_start_matches("chr")
        || mitochondrial(a) && mitochondrial(b)
}

fn number(value: &Value) -> f64 {
    value.text.parse().unwrap()
}

fn lines(text: &str) -> Vec<String> {
    let lines = text.trim_start_matches('\u{feff}').lines().map(str::trim);
    let lines = lines.filter(|l| !l.is_empty() && !l.starts_with('#'));
    lines.map(str::to_owned).collect()
}

fn belongs(person: &Person, group: &GroupName) -> bool {
    let test = match group {
        GroupName::Sample(name) => return person.name == name.text,
        GroupName::Word(name) => {
            return match name.text.as_str() {
                "everyone" => true,
                "cases" => person.attributes[0] == Some("2"),
                "controls" => person.attributes[0] == Some("1"),
                _ => person.in_family,
            };
        }
        GroupName::Test(test) => test,
    };
    // The random expressions only have these.
    match test.to_string().as_str() {
        "batch == 3" | "35 < age <= 60" => ["P1", "P2", "6"].contains(&person.name),
        "batch not in (3, x)" => person.name == "P3",
        other => panic!("{other}"),
    }
}
