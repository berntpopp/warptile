//! The filter language of `--where`, as `docs/spec/filter-language.md` specifies it.
//!
//! This part does not know the store. A caller describes what an expression can refer to in a
//! [`Schema`], compiles the expression to a [`Filter`], and asks it about one allele and one of its
//! genes at a time, first without genotypes and again with them if that did not decide.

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
mod reads;
mod sample_filter;
mod schema;
mod syntax;
#[cfg(test)]
mod tests;

pub(crate) use bed::Bed;
pub use bed::plain_chrom;
pub use definitions::{is_name, is_word_of_language, parse_definition, parse_definitions};
pub use error::nearest;
pub use evaluate::{
    AlleleBounds, Filter, SampleCount, SampleTest, SiteValues, StoredCounts, allele_type,
};
pub use genotype::{CallCondition, Genotype, GenotypeCondition, MAX_CASES, Verdict};
pub use outcomes::Outcomes;
pub use prune::Region;
pub use reads::StoredReads;
pub use sample_filter::SampleFilter;
pub use schema::{
    AnnotationSchema, AttributeTest, DepthLevels, Group, GroupFacts, SampleNames, Schema, Source,
    Sources,
};

/// Validates that `text` parses as a syntactically complete filter expression, preventing
/// unbalanced parentheses from escaping when composed with `and` clauses (`#76`).
///
/// # Errors
/// Returns [`warptile_core::CoreError::Codec`] with the error location if `text` is malformed.
pub fn validate_expression_syntax(
    origin: &str,
    text: &str,
) -> Result<(), warptile_core::CoreError> {
    parser::parse(text)
        .map(|_| ())
        .map_err(|problem| problem.within(origin, text).into())
}
