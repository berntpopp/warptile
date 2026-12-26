//! Checks the values of a condition: those of a list, of the annotation and of files.

use std::collections::BTreeSet;
use std::rc::Rc;

use super::bed::{Bed, plain_chrom};
use super::check::{Checker, Field, KINDS};
use super::error::{FilterError, Problem};
use super::evaluate::{Leaf, NumberTest, Tree};
use super::outcomes::Outcomes;
use super::prune::whole;
use super::schema::Source;
use super::syntax::{List, Name, RegionSet, Value};
use crate::annotation_layer::{Gene, Impact, LofConfidence};
use crate::annotation_text::{TextField, find_text};

/// Unknown values of a list that a warning names.
const SHOWN: usize = 10;
/// Unknown chromosomes of a BED file that a warning names.
const SHOWN_CHROMS: usize = 5;

impl<'a> Checker<'a> {
    /// The condition that a field is one of the values, or has one of them.
    pub(super) fn among(
        &mut self,
        field: Field,
        name: &Name,
        values: &[Value],
    ) -> Result<Tree, FilterError> {
        let texts = || values.iter().map(|value| value.text.clone()).collect();
        let leaf = match field {
            Field::Chrom => {
                let plain = values.iter().map(|value| self.chrom(value));
                Leaf::Chrom(plain.collect::<Result<_, _>>()?)
            }
            Field::Ref => Leaf::Ref(texts()),
            Field::Alt => Leaf::Alt(texts()),
            Field::Kind => {
                let mut kinds = [false; KINDS.len()];
                for value in values {
                    let index = KINDS.iter().position(|kind| *kind == value.text);
                    match index.and_then(|index| kinds.get_mut(index)) {
                        Some(kind) => *kind = true,
                        None => return self.no_choice(value, "a type", &KINDS),
                    }
                }
                Leaf::Kind(kinds)
            }
            Field::Number(field) => {
                let numbers = values.iter().map(|value| self.number(value));
                Leaf::Number(field, NumberTest::Among(numbers.collect::<Result<_, _>>()?))
            }
            Field::Column(field) => {
                let numbers = values.iter().map(|value| self.stored_number(value));
                Leaf::Column(field, NumberTest::Among(numbers.collect::<Result<_, _>>()?))
            }
            Field::Impact => {
                let wanted = values.iter().map(|value| self.impact(value));
                let wanted: Vec<_> = wanted.collect::<Result<_, _>>()?;
                self.by_effect(|effect| {
                    let known = effect.impact != Impact::Unknown;
                    known.then(|| wanted.contains(&effect.impact))
                })
            }
            Field::Lof => {
                let wanted = values.iter().map(|value| self.lof(value));
                let wanted: Vec<_> = wanted.collect::<Result<_, _>>()?;
                self.by_effect(|effect| {
                    let known = effect.lof != LofConfidence::None;
                    known.then(|| wanted.contains(&effect.lof))
                })
            }
            Field::Gene => self.genes(values, "a gene", |gene| &gene.symbol, |gene| &gene.id)?,
            Field::GeneId => {
                self.genes(values, "a gene_id", |gene| &gene.id, |gene| &gene.symbol)?
            }
            Field::Effect => {
                let effects = self.annotation().effects.iter();
                let known: BTreeSet<&str> = effects.flat_map(|e| e.terms.split('&')).collect();
                let wanted = self.known_values(
                    values,
                    name,
                    |text| known.contains(text),
                    || known.iter().copied().collect(),
                )?;
                self.by_effect(|effect| {
                    let holds = || effect.terms.split('&').any(|term| wanted.contains(term));
                    (!effect.terms.is_empty()).then(holds)
                })
            }
            Field::Text(index) => {
                let field = self.annotation().texts.get(index);
                // Fields with very many values do not list them before the data.
                if let Some(known) = field.and_then(TextField::known_values) {
                    self.known_values(
                        values,
                        name,
                        |text| find_text(known, text).is_some(),
                        || known.iter().map(|value| &**value).collect(),
                    )?;
                }
                let wanted = values.iter().map(|value| value.text.clone());
                Leaf::Text(index, wanted.collect())
            }
        };
        Ok(self.leaf(leaf))
    }

    fn has_chrom(&self, name: &str) -> bool {
        let mut known = self.schema.contigs.iter();
        known.any(|contig| plain_chrom(contig) == plain_chrom(name))
    }

    fn chrom(&self, value: &Value) -> Result<String, FilterError> {
        if self.has_chrom(&value.text) {
            return Ok(plain_chrom(&value.text).to_owned());
        }
        let contigs = self.schema.contigs.iter().map(String::as_str);
        // The suggestion has `chr` if the name has it.
        let known = contigs.flat_map(|contig| [contig, plain_chrom(contig)]);
        let message = format!("the store has no chromosome {:?}", value.text);
        self.fail(Problem::new(value.at, message).nearest(&value.text, known))
    }

    /// Requires that the annotation has every one of the values.
    fn known_values<'v>(
        &self,
        values: &'v [Value],
        name: &Name,
        is_known: impl Fn(&str) -> bool,
        all: impl Fn() -> Vec<&'a str>,
    ) -> Result<BTreeSet<&'v str>, FilterError> {
        let bad = |value: &&Value| value.text.is_empty() || !is_known(&value.text);
        if let Some(value) = values.iter().find(bad) {
            let known = all();
            let mut message = format!("the annotation has no {value} in {name}");
            if known.len() <= SHOWN {
                message = format!("{message}, but: {}", known.join(", "));
            }
            return self.fail(Problem::new(value.at, message).nearest(&value.text, known));
        }
        Ok(values.iter().map(|value| value.text.as_str()).collect())
    }

    /// The condition on the gene by `key`, its symbol or identifier; `other` is the one not used.
    fn genes(
        &mut self,
        values: &[Value],
        what: &str,
        key: fn(&Gene) -> &String,
        other: fn(&Gene) -> &String,
    ) -> Result<Leaf, FilterError> {
        let genes = self.annotation().genes;
        let known: BTreeSet<&str> = genes.iter().map(|gene| key(gene).as_str()).collect();
        let is_known = |text: &str| !text.is_empty() && known.contains(text);
        let unknown: Vec<&Value> = values.iter().filter(|v| !is_known(&v.text)).collect();
        if let Some(first) = unknown.first() {
            if unknown.len() == values.len() {
                let message = match values {
                    [_] => format!("{first} is not {what} of the annotation"),
                    _ => format!("no value of the list is {what} of the annotation"),
                };
                let problem = Problem::new(first.at, message);
                let swapped = genes.iter().any(|gene| *other(gene) == first.text);
                return self.fail(match (swapped, what) {
                    (true, "a gene") => problem.help("it is an identifier; use gene_id"),
                    (true, _) => problem.help("it is a symbol; use gene"),
                    (false, _) => problem.nearest(&first.text, known.iter().copied()),
                });
            }
            let shown: Vec<_> = unknown
                .iter()
                .take(SHOWN)
                .map(|v| v.text.as_str())
                .collect();
            let more = if unknown.len() > SHOWN { ", ..." } else { "" };
            let (count, all) = (unknown.len(), values.len());
            let shown = shown.join(", ");
            self.warn(format!(
                "{count} of {all} values of a list are not {what} of the annotation: {shown}{more}"
            ));
        }
        let wanted: BTreeSet<&str> = values.iter().map(|value| value.text.as_str()).collect();
        let table = genes.iter().map(|gene| match key(gene).as_str() {
            "" => Outcomes::UNKNOWN,
            text => Outcomes::of(wanted.contains(text)),
        });
        Ok(Leaf::Gene(table.collect(), Outcomes::UNKNOWN))
    }

    /// The values of a list. Those of a file have the position of its name.
    pub(super) fn list(&mut self, list: &List) -> Result<Rc<[Value]>, FilterError> {
        let file = match list {
            List::Values(values) => return Ok(values.as_slice().into()),
            List::File(file) => file,
        };
        let at = file.at;
        let values: Rc<[Value]> = if let Some(values) = self.files.get(&file.text) {
            // Another use of the file, with its own position for errors.
            let values = values.iter().cloned();
            values.map(|value| Value { at, ..value }).collect()
        } else {
            let text = self.read(at, Source::File(&file.text))?;
            let lines = text.trim_start_matches('\u{feff}').lines().map(str::trim);
            let lines = lines.filter(|line| !line.is_empty() && !line.starts_with('#'));
            let values = lines.map(|line| Value {
                at,
                text: line.to_owned(),
                quoted: false,
            });
            let values: Rc<[Value]> = values.collect();
            self.files.insert(file.text.clone(), Rc::clone(&values));
            values
        };
        if values.is_empty() {
            return self.fail(Problem::new(at, format!("@{} has no values", file.text)));
        }
        Ok(values)
    }

    fn read(&self, at: usize, source: Source<'_>) -> Result<String, FilterError> {
        (self.sources.text)(source).or_else(|why| {
            let name = match source {
                Source::File(name) => format!("@{name}"),
                Source::RegionSet(name) => format!("region set {name}"),
            };
            self.fail(Problem::new(at, format!("cannot read {name}: {why}")))
        })
    }

    pub(super) fn in_bed(
        &mut self,
        set: &RegionSet,
        padding: Option<&Value>,
    ) -> Result<Tree, FilterError> {
        let bases = match padding {
            None => 0,
            Some(value) => {
                let bases = whole(self.number(value)?);
                let message = "intervals are widened by a whole number of bases";
                let refused = || self.fail(Problem::new(value.at, message));
                bases.map_or_else(refused, Ok)?
            }
        };
        let (name, source) = match set {
            RegionSet::File(name) => (name, Source::File(&name.text)),
            RegionSet::Stored(name) => {
                let sets = self.schema.region_sets;
                if !sets.contains(&name.text) {
                    let message = format!("the store has no region set {:?}", name.text);
                    let problem = Problem::new(name.at, message);
                    let problem = problem.nearest(&name.text, sets.iter().map(String::as_str));
                    return self.fail(if problem.help.is_none() {
                        problem.help(format!("a file is written as @{}", name.text))
                    } else {
                        problem
                    });
                }
                (name, Source::RegionSet(&name.text))
            }
        };
        let text = self.read(name.at, source)?;
        let bed = Bed::parse(&text, bases)
            .or_else(|why| self.fail(Problem::new(name.at, format!("{}: {why}", name.text))))?;
        if bed.is_empty() {
            return self.fail(Problem::new(
                name.at,
                format!("{} has no intervals", name.text),
            ));
        }
        let chroms = bed.chroms();
        let unknown = chroms.iter().filter(|chrom| !self.has_chrom(chrom));
        let unknown: Vec<&str> = unknown.map(String::as_str).collect();
        if !unknown.is_empty() {
            let shown: Vec<&str> = unknown.iter().copied().take(SHOWN_CHROMS).collect();
            let more = if unknown.len() > SHOWN_CHROMS {
                ", ..."
            } else {
                ""
            };
            let shown = format!("{}{more}", shown.join(", "));
            if unknown.len() == chroms.len() {
                let message = format!("the store has no chromosome of {}: {shown}", name.text);
                return self.fail(Problem::new(name.at, message));
            }
            self.warn(format!(
                "{} of {} chromosomes of {} are not in the store: {shown}",
                unknown.len(),
                chroms.len(),
                name.text
            ));
        }
        Ok(self.leaf(Leaf::InBed(bed)))
    }
}
