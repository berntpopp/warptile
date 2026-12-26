//! The filter language of `--where`, as `docs/spec/filter-language.md` specifies it.
//!
//! This part does not know the store. A caller describes what an expression can refer to in a
//! [`Schema`], compiles the expression to a [`Filter`], and asks it about one allele and one of its
//! genes at a time, first without genotypes and again with them if that did not decide.
#![allow(dead_code, unused_imports)] // Until the commands use it.

mod bed;
mod check;
mod check_samples;
mod check_values;
mod definitions;
mod error;
mod evaluate;
mod genotype;
mod lexer;
mod outcomes;
mod parser;
mod prune;
mod schema;
mod syntax;
#[cfg(test)]
mod tests;

pub use definitions::{parse_definition, parse_definitions};
pub use error::FilterError;
pub use evaluate::{Filter, Needs, SampleCount, SampleTest, SiteValues, StoredCounts};
pub use genotype::{ClassTruth, Genotype, GenotypeCondition};
pub use outcomes::Outcomes;
pub use prune::Region;
pub use schema::{
    AnnotationSchema, AttributeTest, DepthLevels, DescribeGroup, Group, GroupFacts, Schema, Source,
    Sources, TextField,
};
