//! Named expressions that others use as a word.

use std::collections::BTreeMap;

use super::check::is_field_name;
use super::error::{FilterError, Problem};
use super::lexer::{is_number, is_word_char};
use super::parser::parse;
use super::schema::Group;
use super::syntax::{Expr, FUNCTIONS, Node, Operand, RESERVED, Samples};

/// Reads `NAME=EXPR`, the argument of `--define`. The expression is checked on use.
///
/// # Errors
/// Returns [`FilterError`] if there is no name.
pub fn parse_definition(text: &str) -> Result<(String, String), FilterError> {
    let parts = text.split_once('=');
    let (name, expr) = parts
        .filter(|(name, _)| !name.trim().is_empty())
        .ok_or_else(|| {
            Problem::new(0, "a definition is written as NAME = EXPR").within("definition", text)
        })?;
    Ok((name.trim().to_owned(), expr.trim().to_owned()))
}

/// Whether a definition can have this name.
pub fn is_name(name: &str) -> bool {
    !name.is_empty() && name.chars().all(is_word_char) && !is_number(name)
}

/// Whether a word means something else to the language: a field, a function or a group that is always
/// there.
pub fn is_word_of_language(name: &str) -> bool {
    is_field_name(name) || is_keyword(name) || Group::fixed(name).is_some()
}

fn is_keyword(name: &str) -> bool {
    RESERVED.contains(&name) || FUNCTIONS.contains(&name)
}

/// Reads the text of `--definitions`: a definition per line, which indented lines continue.
///
/// # Errors
/// Returns [`FilterError`] on lines that are no definition.
pub fn parse_definitions(text: &str) -> Result<Vec<(String, String)>, FilterError> {
    let mut whole: Vec<String> = Vec::new();
    for line in text.trim_start_matches('\u{feff}').lines() {
        if line.trim().is_empty() || line.trim_start().starts_with('#') {
            continue;
        }
        if !line.starts_with(char::is_whitespace) {
            whole.push(line.to_owned());
            continue;
        }
        let Some(last) = whole.last_mut() else {
            let problem = Problem::new(
                0,
                "an indented line continues a definition, but none is above",
            );
            return Err(problem.within("definitions", line));
        };
        // Comments end with the line, so the line has to end here too.
        last.push('\n');
        last.push_str(line);
    }
    whole.iter().map(|text| parse_definition(text)).collect()
}

pub(super) struct Definition {
    /// How errors name it.
    pub origin: String,
    pub text: String,
    pub expr: Expr,
}

/// Parses all definitions, whether an expression uses them or not.
pub(super) fn parse_all(
    given: &[(String, String)],
) -> Result<BTreeMap<String, Definition>, FilterError> {
    let mut all = BTreeMap::new();
    for (name, text) in given {
        let origin = format!("definition of {name}");
        let refuse = |why: &str| Err(Problem::new(0, why).within(&origin, name));
        if !is_name(name) {
            return refuse("a name has only letters, digits, \"_\", \".\", \"-\" and \":\"");
        }
        if is_field_name(name) {
            return refuse("this is the name of a field");
        }
        if is_keyword(name) {
            return refuse("this is a word of the language");
        }
        if all.contains_key(name) {
            return refuse("this name is defined twice");
        }
        let expr = parse(text).map_err(|p| p.within(&origin, text))?;
        let text = text.clone();
        all.insert(name.clone(), Definition { origin, text, expr });
    }
    refuse_cycles(&all)?;
    Ok(all)
}

/// Collects the words that can be definitions, with their positions.
fn words<'a>(expr: &'a Expr, found: &mut Vec<(usize, &'a str)>) {
    match &expr.node {
        Node::Or(parts) | Node::And(parts) => parts.iter().for_each(|part| words(part, found)),
        Node::Not(part) => words(part, found),
        Node::Word(word) => found.push((expr.at, word)),
        Node::Samples(_, Samples { genotype, .. })
        | Node::Compare(
            Operand::Count(Samples { genotype, .. }) | Operand::Fraction(Samples { genotype, .. }),
            ..,
        ) => words(genotype, found),
        _ => {}
    }
}

fn refuse_cycles(all: &BTreeMap<String, Definition>) -> Result<(), FilterError> {
    let mut open: BTreeMap<&str, Vec<(usize, &str)>> = BTreeMap::new();
    for (name, definition) in all {
        let mut found = Vec::new();
        words(&definition.expr, &mut found);
        found.retain(|(_, word)| all.contains_key(*word));
        open.insert(name, found);
    }
    // Take away what refers to nothing that is left, until only cycles and their users are.
    loop {
        let before = open.len();
        let left: Vec<&str> = open.keys().copied().collect();
        for uses in open.values_mut() {
            uses.retain(|(_, word)| left.binary_search(word).is_ok());
        }
        open.retain(|_, uses| !uses.is_empty());
        if open.len() == before {
            break;
        }
    }
    // Following the uses ends on a cycle.
    let mut path: Vec<&str> = open.keys().copied().take(1).collect();
    while let Some(name) = path.last()
        && let Some((at, word)) = open.get(name).and_then(|uses| uses.first())
    {
        if let Some(start) = path.iter().position(|seen| seen == word)
            && let Some(definition) = all.get(*name)
        {
            let cycle: Vec<&str> = path.iter().skip(start).copied().chain([*word]).collect();
            let message = format!("a definition refers to itself: {}", cycle.join(" -> "));
            return Err(Problem::new(*at, message).within(&definition.origin, &definition.text));
        }
        path.push(word);
    }
    Ok(())
}
