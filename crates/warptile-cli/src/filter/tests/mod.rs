//! Tests of the filter language on a small store that exists in memory only.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

mod errors;
mod evaluation;
mod grammar;
mod naive;
mod random;
mod samples;

use super::error::FilterError;
use super::evaluate::{Leaf, NumberField};
use super::*;
use crate::annotation_layer::{Effect, Gene, Impact, LofConfidence};
use crate::annotation_text::TextField;

/// Values of `CLIN_SIG`.
const CLIN_SIG: [&str; 3] = ["Pathogenic", "Benign", "Likely pathogenic"];

fn strings(all: &[&str]) -> Vec<String> {
    all.iter().map(ToString::to_string).collect()
}

/// A sample of the store.
struct Person {
    name: &'static str,
    /// Status, batch and age.
    attributes: [Option<&'static str>; 3],
    in_family: bool,
    technologies: &'static [&'static str],
    has_depth: bool,
}

const ATTRIBUTES: [&str; 3] = ["status", "batch", "age"];
const LEVELS: [u32; 3] = [10, 20, 30];

const fn person(
    name: &'static str,
    attributes: [Option<&'static str>; 3],
    in_family: bool,
    technologies: &'static [&'static str],
    has_depth: bool,
) -> Person {
    Person {
        name,
        attributes,
        in_family,
        technologies,
        has_depth,
    }
}

static PEOPLE: [Person; 6] = [
    person(
        "P1",
        [Some("2"), Some("3"), Some("40")],
        true,
        &["srs-wgs", "srs-wes"],
        true,
    ),
    person(
        "P2",
        [Some("1"), Some("3.0"), Some("51.5")],
        true,
        &["srs-wgs"],
        true,
    ),
    person(
        "P3",
        [Some("1"), Some("4"), None],
        true,
        &["srs-wes"],
        false,
    ),
    person(
        "P 4",
        [Some("2"), None, Some("old")],
        false,
        &["srs-wgs"],
        true,
    ),
    person(
        "P5",
        [None, Some("x"), Some("33")],
        false,
        &["srs-wes"],
        false,
    ),
    person(
        "6",
        [Some("1"), Some("3"), Some("60")],
        false,
        &["srs-wgs"],
        false,
    ),
];

/// Everything that a [`Schema`] borrows.
struct Store {
    contigs: Vec<String>,
    genes: Vec<Gene>,
    effects: Vec<Effect>,
    numbers: Vec<String>,
    texts: Vec<TextField>,
    attributes: Vec<String>,
    groups: Vec<String>,
    technologies: Vec<String>,
    region_sets: Vec<String>,
    definitions: Vec<(String, String)>,
}

impl Store {
    fn new() -> Self {
        let gene = |symbol: &str, id: &str| Gene {
            symbol: symbol.to_owned(),
            id: id.to_owned(),
        };
        let effect = |impact, lof, terms: &str| Effect {
            impact,
            lof,
            terms: terms.to_owned(),
        };
        let define = |(name, expr): (&str, &str)| (name.to_owned(), expr.to_owned());
        Self {
            contigs: strings(&["chr1", "chr2", "chrX", "chrM"]),
            genes: vec![
                gene("PKD1", "ENSG01"),
                gene("PKD2", "ENSG02"),
                gene("HNF1B", ""),
                gene("", "ENSG04"),
                gene("PKD1", "ENSG05"),
            ],
            effects: vec![
                effect(Impact::High, LofConfidence::High, "stop_gained"),
                effect(
                    Impact::Moderate,
                    LofConfidence::None,
                    "missense_variant&splice_region_variant",
                ),
                effect(Impact::Low, LofConfidence::Low, "synonymous_variant"),
                effect(Impact::Unknown, LofConfidence::None, ""),
                effect(Impact::Modifier, LofConfidence::None, "intron_variant"),
            ],
            numbers: strings(&["CADD_PHRED", "gnomADe_AF", "odd field"]),
            texts: vec![
                TextField::new("CLIN_SIG", Some(&CLIN_SIG)),
                TextField::new("HGVSp", None),
            ],
            attributes: strings(&ATTRIBUTES),
            groups: strings(&["family", "nobody", "broken"]),
            technologies: strings(&["srs-wgs", "srs-wes", "lrs-wgs"]),
            region_sets: strings(&["exome_v8", "nothing"]),
            definitions: [
                ("rare_enough", "rare(gnomADe_AF, 0.001)"),
                (
                    "damaging",
                    "impact == HIGH or CADD_PHRED >= 25 and rare_enough",
                ),
                ("good", "carrier and gq >= 20 and pass"),
            ]
            .map(define)
            .into(),
        }
    }

    fn schema(&self) -> Schema<'_> {
        Schema {
            annotation: Some(AnnotationSchema {
                genes: &self.genes,
                effects: &self.effects,
                numbers: &self.numbers,
                texts: &self.texts,
            }),
            contigs: &self.contigs,
            attributes: &self.attributes,
            groups: &self.groups,
            technologies: &self.technologies,
            region_sets: &self.region_sets,
            definitions: &self.definitions,
            reads: StoredReads::Exact,
        }
    }

    fn compile(&self, text: &str) -> Result<Filter, FilterError> {
        compile_with(text, &self.schema())
    }
}

fn compile_with(text: &str, schema: &Schema<'_>) -> Result<Filter, FilterError> {
    let samples: Vec<String> = PEOPLE.iter().map(|p| p.name.to_owned()).collect();
    let sources = Sources {
        samples: &samples,
        text: &read,
        group: &describe,
    };
    Filter::compile("filter", text, schema, &sources)
}

fn compile(text: &str) -> Filter {
    let filter = Store::new().compile(text);
    filter.unwrap_or_else(|err| panic!("{err}"))
}

fn error(text: &str) -> FilterError {
    let result = Store::new().compile(text);
    result.expect_err(text)
}

const EXOME: &str = "chr1\t99\t200\nchr1\t150\t210\t+\n2 500 600\n";

fn read(source: Source<'_>) -> Result<String, String> {
    let text = match source {
        Source::File("genes.txt") => "\u{feff}# a panel\nPKD1\r\n\n  PKD2\nNOTAGENE\n",
        Source::File("my genes.txt") => "HNF1B",
        Source::File("unknown.txt") => "NOTAGENE\nNEITHER\n",
        Source::File("numbers.txt") => "100\n150\n",
        Source::File("empty.txt") => "# nothing\n\n",
        Source::File("panel.bed") => {
            "track name=x\n#c\nchr1\t299\t300\nX\t0\t10\nX\t20\t20\nMT\t98\t101\n"
        }
        Source::File("mixed.bed") => "chr1\t0\t9\nU1\t0\t9\nU1\t5\t9\nU2\t0\t9\n",
        Source::File("foreign.bed") => "a\t0\t1\nb\t0\t1\nc\t0\t1\nd\t0\t1\ne\t0\t1\nf\t0\t1",
        Source::File("bad.bed") => "chr1\t10\t20\nchr1\t30\t25\n",
        Source::RegionSet("exome_v8") => EXOME,
        Source::RegionSet("nothing") => "",
        _ => return Err("no such file".to_owned()),
    };
    Ok(text.to_owned())
}

/// Indices of the samples of a group.
fn members(group: &Group) -> Vec<usize> {
    let belongs = |person: &Person| match group {
        Group::Everyone => true,
        Group::Cases => person.attributes[0] == Some("2"),
        Group::Controls => person.attributes[0] == Some("1"),
        Group::Named(name) => name == "family" && person.in_family,
        Group::Sample(name) => person.name == name,
        Group::Tested | Group::TestedCases | Group::TestedControls => false,
        Group::Attribute(test) => {
            let index = ATTRIBUTES.iter().position(|a| *a == test.attribute);
            test.admits(person.attributes[index.unwrap()])
        }
    };
    let all = PEOPLE.iter().enumerate();
    all.filter(|(_, p)| belongs(p)).map(|(i, _)| i).collect()
}

fn describe(group: &Group, technology: Option<&str>) -> Result<GroupFacts, String> {
    if *group == Group::Named("broken".to_owned()) {
        return Err("the table is damaged".to_owned());
    }
    let mut members = members(group);
    members.retain(|i| technology.is_none_or(|t| PEOPLE[*i].technologies.contains(&t)));
    let with_depth = members.iter().any(|i| PEOPLE[*i].has_depth);
    Ok(GroupFacts {
        samples: members.len(),
        depth: if with_depth {
            DepthLevels::Stored(LEVELS.to_vec())
        } else {
            DepthLevels::NoData
        },
    })
}

/// One allele. Reading what the filter did not ask for fails the test.
#[derive(Debug, Clone)]
struct Site {
    needs: Needs,
    chrom: String,
    pos: u32,
    reference: String,
    alternate: String,
    counts: StoredCounts,
    hets_and_homs: (u64, u64),
    hwe: f64,
    bounds: Option<AlleleBounds>,
    numbers: Vec<f32>,
    text: Vec<u32>,
}

impl Site {
    fn new() -> Self {
        Self {
            needs: Needs {
                annotation: true,
                counts: true,
                hwe: true,
                ..Needs::default()
            },
            chrom: "chr1".to_owned(),
            pos: 100,
            reference: "A".to_owned(),
            alternate: "G".to_owned(),
            counts: StoredCounts {
                ac: 1,
                an: 10,
                carriers: 1,
            },
            hets_and_homs: (1, 0),
            hwe: 0.5,
            bounds: None,
            numbers: vec![25.0, 0.1, f32::NAN],
            text: vec![0],
        }
    }
}

impl SiteValues for Site {
    fn chrom(&self) -> &str {
        &self.chrom
    }
    fn pos(&self) -> u32 {
        self.pos
    }
    fn reference(&self) -> &str {
        &self.reference
    }
    fn alternate(&self) -> &str {
        &self.alternate
    }
    fn counts(&self) -> StoredCounts {
        assert!(self.needs.counts);
        self.counts
    }
    fn hets_and_homs(&self) -> (u64, u64) {
        assert!(self.needs.counts);
        self.hets_and_homs
    }
    fn hwe(&self) -> f64 {
        assert!(self.needs.hwe);
        self.hwe
    }
    fn bounds(&self, _test: usize) -> Option<AlleleBounds> {
        self.bounds
    }
    fn number(&self, field: usize) -> f32 {
        assert!(self.needs.annotation);
        self.numbers[field]
    }
    fn texts(&self, field: usize) -> Vec<&str> {
        assert!(self.needs.annotation);
        if field > 0 {
            return vec!["p.Arg3Ter"];
        }
        self.text.iter().map(|i| CLIN_SIG[*i as usize]).collect()
    }
}

/// What has to be read to evaluate an expression.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[allow(clippy::struct_excessive_bools)] // Independent answers, not states.
pub struct Needs {
    /// Genes, effects or fields of the annotation.
    pub annotation: bool,
    /// `StoredCounts`
    pub counts: bool,
    pub hwe: bool,
    pub genotypes: bool,
    pub gq: bool,
    pub pass: bool,
    pub depth: bool,
}

impl Filter {
    fn needs(&self) -> Needs {
        let mut needs = Needs {
            genotypes: !self.tests.is_empty(),
            gq: self.tests.iter().any(|test| test.condition.uses_gq()),
            pass: self.tests.iter().any(|test| test.condition.uses_pass()),
            depth: self.tests.iter().any(|test| test.condition.uses_depth()),
            ..Needs::default()
        };
        for leaf in &self.leaves {
            match leaf {
                Leaf::Number(field, _) | Leaf::NumberMissing(field) => match field {
                    NumberField::Pos => {}
                    NumberField::Hwe => needs.hwe = true,
                    _ => needs.counts = true,
                },
                Leaf::Column(..)
                | Leaf::ColumnMissing(_)
                | Leaf::Text(..)
                | Leaf::TextMissing(_)
                | Leaf::Gene(..)
                | Leaf::Effect(..) => needs.annotation = true,
                _ => {}
            }
        }
        needs
    }
}
