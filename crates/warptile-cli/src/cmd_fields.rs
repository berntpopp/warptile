//! `warptile fields`: everything that filters can refer to in a store.

use serde_json::{Value, json};
use warptile_core::CoreError;

use crate::args_catalog::FieldsArgs;
use crate::field_catalog::{Section, as_json, full, matching, named, table};
use crate::field_sections::{Contents, Counting, sections};
use crate::store_open::open_store_for_read;

/// Executes `warptile fields`.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if nothing matches the name, or read errors.
pub async fn run_fields(args: &FieldsArgs) -> Result<Value, CoreError> {
    let (engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    meta.ensure_samples_loaded()?;
    let mut contents = Contents {
        engine: &engine,
        meta: &mut meta,
        counting: if args.stats {
            Counting::All
        } else {
            Counting::None
        },
    };
    let all = sections(&mut contents)?;
    let Some(name) = &args.name else {
        let example = example(&all);
        if args.json {
            let mut out = json!({ "sections": as_json(&all, args.stats) });
            crate::cmd_analytics::set(&mut out, "example", example.as_json());
            return Ok(out);
        }
        let more = if args.stats {
            ""
        } else {
            "\nCounts and ranges of annotations: --stats, or `warptile fields NAME` for one field.\n"
        };
        return Ok(format!("{}{more}\n{}\n", table(&all), example.text()).into());
    };
    if !named(&all, name).is_empty() {
        contents.counting = Counting::Field(name);
        let found = if args.stats {
            all
        } else {
            sections(&mut contents)?
        };
        let found = named(&found, name);
        return Ok(if args.json {
            json!({ "sections": as_json(&found, true) })
        } else {
            full(&found).into()
        });
    }
    let found = matching(&all, name);
    if found.is_empty() {
        return Err(CoreError::NotFound(format!(
            "{name:?} is neither in a name nor in a known value; `warptile fields` lists all names"
        )));
    }
    Ok(if args.json {
        json!({ "sections": as_json(&found, true) })
    } else {
        table(&found).into()
    })
}

/// A filter that is valid for a store.
#[derive(Debug, PartialEq, Eq)]
struct Example {
    annotation: Option<String>,
    filter: String,
}

impl Example {
    fn text(&self) -> String {
        let annotation = self.annotation.as_ref();
        let annotation = annotation.map(|name| format!("--annotation {name} "));
        let annotation = annotation.unwrap_or_default();
        format!("Example: {annotation}--where '{}'", self.filter)
    }

    fn as_json(&self) -> Value {
        json!({ "annotation": self.annotation, "where": self.filter })
    }
}

/// Whether a column holds the frequency of alleles in a population, by its name.
fn is_frequency(name: &str) -> bool {
    let mut parts = name.split(|c: char| !c.is_ascii_alphanumeric());
    parts.any(|part| part.eq_ignore_ascii_case("AF"))
}

/// Name of a field in a filter.
fn quoted(name: &str) -> String {
    let plain = |c: char| c.is_ascii_alphanumeric() || "_.-:".contains(c);
    if name.chars().all(plain) {
        name.to_owned()
    } else {
        format!("`{name}`")
    }
}

/// Joins a condition on the effect, one on the frequency and one on the samples, as far as the store
/// has them.
fn example(sections: &[Section]) -> Example {
    let find = |id: &str| sections.iter().find(|s| s.id == id);
    let annotation = find("annotation");
    let field = |name: &str| annotation?.fields.iter().find(|f| f.name == name);
    let has = |name: &str, value: &str| {
        field(name).is_some_and(|f| f.values.iter().any(|v| v.value == value))
    };
    let first = |name: &str| Some(&field(name)?.values.first()?.value);
    let mut parts = Vec::new();
    if has("impact", "MODERATE") || has("impact", "HIGH") {
        parts.push("impact >= MODERATE".to_owned());
    } else if let Some(term) = first("effect") {
        parts.push(format!("effect == {term}"));
    } else if let Some(set) = find("regions").and_then(|s| s.fields.first()) {
        parts.push(format!("in_bed({}, 20)", set.name));
    }
    let numbers = annotation.into_iter().flat_map(|s| &s.fields);
    let mut numbers = numbers.filter(|f| f.kind == "number");
    let frequency = numbers.find(|f| is_frequency(&f.name));
    parts.push(match frequency {
        Some(field) => format!("rare({}, 0.001)", quoted(&field.name)),
        None => "af < 0.01".to_owned(),
    });
    let present = |name: &str| {
        let group = find("groups")?.fields.iter().find(|f| f.name == name);
        group?.present.filter(|p| p.count > 0)
    };
    parts.push(if present("cases").and(present("controls")).is_some() {
        "any(cases, carrier) and none(controls, carrier)".to_owned()
    } else {
        "any(everyone, het)".to_owned()
    });
    let filter = parts.join(" and ");
    let used = annotation.filter(|_| !(parts.len() == 2 || filter.starts_with("in_bed")));
    Example {
        annotation: used.and_then(|s| s.name.clone()),
        filter,
    }
}
