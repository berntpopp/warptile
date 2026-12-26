//! What `warptile fields` shows: sections of fields with their values, as a table or as `JSON`.

use serde_json::{Map, Value, json};

use crate::text_table::{aligned, cell, grouped, widths, wrapped};

/// Values of one field that the table of a single field lists.
const LISTED: usize = 100;

/// A value and, if it was counted, how often it occurs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FieldValue {
    pub value: String,
    pub count: Option<u64>,
}

/// How many of something have a value.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Presence {
    pub count: u64,
    pub of: u64,
}

/// One field, group or name that filters can use.
#[derive(Debug, Clone, Default)]
pub struct Field {
    pub name: String,
    /// Type in a word or two.
    pub kind: &'static str,
    pub meaning: String,
    /// `None` if counting takes a full read that was not asked for, or makes no sense.
    pub present: Option<Presence>,
    /// Smallest and largest number.
    pub range: Option<(f64, f64)>,
    /// Known values, the most frequent ones first if they were counted.
    pub values: Vec<FieldValue>,
    /// Values shown in the table of all fields; the others are only counted there.
    pub shown: usize,
}

/// Fields that belong together.
#[derive(Debug, Clone, Default)]
pub struct Section {
    /// Kind of section, for programs.
    pub id: &'static str,
    /// Which one of several of a kind, such as the name of an annotation.
    pub name: Option<String>,
    pub title: String,
    /// What the numbers in the column `PRESENT` count.
    pub unit: &'static str,
    pub fields: Vec<Field>,
    /// Shown below the fields.
    pub note: Option<String>,
}

/// Text of a number, short also for very small ones.
pub fn number(value: f64) -> String {
    if value != 0.0 && (value.abs() < 1e-4 || value.abs() >= 1e15) {
        format!("{value:e}")
    } else {
        value.to_string()
    }
}

/// Values without counts.
pub fn known_values<T: Into<String>>(values: impl IntoIterator<Item = T>) -> Vec<FieldValue> {
    let values = values.into_iter().map(|value| FieldValue {
        value: value.into(),
        count: None,
    });
    values.collect()
}

/// Values with counts, the most frequent ones first.
pub fn counted_values<T: Into<String>>(
    values: impl IntoIterator<Item = (T, u64)>,
) -> Vec<FieldValue> {
    let values = values.into_iter().map(|(value, count)| FieldValue {
        value: value.into(),
        count: Some(count),
    });
    let mut values: Vec<FieldValue> = values.collect();
    values.sort_by(|a, b| b.count.cmp(&a.count).then_with(|| a.value.cmp(&b.value)));
    values
}

impl Presence {
    #[allow(clippy::cast_precision_loss)]
    fn percent(self) -> f64 {
        if self.of == 0 {
            return 0.0;
        }
        100.0 * self.count as f64 / self.of as f64
    }

    fn text(self) -> String {
        if self.count == self.of {
            return "all".to_owned();
        }
        // A few of many are neither none nor all.
        let percent = match self.percent() {
            p if p > 0.0 && p < 0.1 => "<0.1".to_owned(),
            p if p < 100.0 && p > 99.9 => ">99.9".to_owned(),
            p => format!("{p:.1}"),
        };
        format!("{} ({percent}%)", grouped(self.count))
    }
}

impl Field {
    /// A field that every allele, sample or genotype has.
    pub fn new(name: impl Into<String>, kind: &'static str, meaning: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            kind,
            meaning: meaning.into(),
            shown: usize::MAX,
            ..Self::default()
        }
    }

    fn cells(&self) -> Vec<String> {
        let present = self.present.map_or_else(String::new, Presence::text);
        vec![
            format!("  {}", cell(&self.name)),
            self.kind.to_owned(),
            present,
        ]
    }

    /// Meaning, range and values as words that must not be broken.
    fn words(&self) -> Vec<String> {
        let mut words: Vec<String> = self.meaning.split(' ').map(str::to_owned).collect();
        words.retain(|w| !w.is_empty());
        let more = self.range.is_some() || !self.values.is_empty();
        if let Some(last) = words.last_mut().filter(|_| more) {
            last.push(':');
        }
        // The few values of a number say more than its range.
        if let Some((min, max)) = self.range.filter(|_| self.values.is_empty()) {
            words.push(format!("{} to {}", number(min), number(max)));
        }
        let shown = self.values.len().min(self.shown);
        for (i, value) in self.values.iter().take(shown).enumerate() {
            let count = value.count.map(|n| format!(" ({})", grouped(n)));
            let comma = if i.saturating_add(1) < self.values.len() {
                ","
            } else {
                ""
            };
            let text = cell(&value.value);
            words.push(format!("{text}{}{comma}", count.unwrap_or_default()));
        }
        let hidden = u64::try_from(self.values.len().saturating_sub(shown)).unwrap_or(u64::MAX);
        if hidden > 0 && shown == 0 {
            words.push(format!("{} values", grouped(hidden)));
        } else if hidden > 0 {
            words.push(format!("... {} more", grouped(hidden)));
        }
        words
    }

    fn as_json(&self, all_values: bool) -> Value {
        let mut out = Map::new();
        let mut set = |key: &str, value: Value| _ = out.insert(key.to_owned(), value);
        set("name", json!(self.name));
        set("type", json!(self.kind));
        set("meaning", json!(self.meaning));
        if let Some(present) = self.present {
            set("present", json!(present.count));
            set("of", json!(present.of));
        }
        if let Some((min, max)) = self.range {
            set("min", json!(min));
            set("max", json!(max));
        }
        if !self.values.is_empty() {
            set("different", json!(self.values.len()));
        }
        if !self.values.is_empty() && (all_values || self.shown > 0) {
            let values = self.values.iter().map(|v| match v.count {
                Some(count) => json!({ "value": v.value, "count": count }),
                None => json!({ "value": v.value }),
            });
            set("values", values.collect());
        }
        out.into()
    }

    /// Everything about the field, one value per line.
    fn full(&self, section: &Section) -> String {
        let mut text = format!("{}  {}\n", cell(&self.name), self.kind);
        let mut add = |words: String| {
            let words: Vec<String> = words.split(' ').map(str::to_owned).collect();
            text += &wrapped(&[], &[], &words);
        };
        add(format!("{}, {}", section.title, self.meaning));
        if let Some(present) = self.present {
            let missing = present.of.saturating_sub(present.count);
            add(format!(
                "present: {} of {} {}, missing: {}",
                grouped(present.count),
                grouped(present.of),
                section.unit,
                grouped(missing)
            ));
        }
        if let Some((min, max)) = self.range {
            add(format!(
                "smallest: {}, largest: {}",
                number(min),
                number(max)
            ));
        }
        if self.values.is_empty() {
            return text;
        }
        let counted = self.values.iter().any(|v| v.count.is_some());
        let mut rows = vec![vec!["VALUE".to_owned()]];
        rows.extend(
            self.values
                .iter()
                .take(LISTED)
                .map(|v| vec![cell(&v.value)]),
        );
        if counted {
            let counts = self.values.iter().take(LISTED);
            let counts = counts.map(|v| v.count.map_or_else(|| "-".to_owned(), grouped));
            let counts = std::iter::once(section.unit.to_uppercase()).chain(counts);
            for (row, count) in rows.iter_mut().zip(counts) {
                row.push(count);
            }
        }
        text.push('\n');
        text += &aligned(&rows, &[1]);
        if let Some(hidden @ 1..) = self.values.len().checked_sub(LISTED) {
            let hidden = grouped(u64::try_from(hidden).unwrap_or(u64::MAX));
            text = format!("{text}... {hidden} more values, which --json lists\n");
        }
        text
    }
}

/// The table of all fields.
pub fn table(sections: &[Section]) -> String {
    let fields = sections.iter().flat_map(|s| &s.fields);
    let mut rows = vec![["  NAME", "TYPE", "PRESENT"].map(str::to_owned).to_vec()];
    rows.extend(fields.map(Field::cells));
    let widths = widths(&rows);
    let header = rows.first().map_or(&[][..], Vec::as_slice);
    let mut text = wrapped(header, &widths, &["MEANING AND VALUES".to_owned()]);
    for section in sections {
        text.push('\n');
        text += &wrapped(&[], &[], &split(&section.title));
        for field in &section.fields {
            text += &wrapped(&field.cells(), &widths, &field.words());
        }
        if let Some(note) = &section.note {
            text += &wrapped(&[" ".to_owned()], &[0], &split(note));
        }
    }
    text
}

fn split(text: &str) -> Vec<String> {
    text.split(' ').map(str::to_owned).collect()
}

/// The sections as `JSON`. `all_values` adds long lists of values, such as those of genes.
pub fn as_json(sections: &[Section], all_values: bool) -> Value {
    let sections = sections.iter().map(|section| {
        let fields = section.fields.iter().map(|f| f.as_json(all_values));
        let mut out = json!({
            "section": section.id,
            "title": section.title,
            "present_counts": section.unit,
            "fields": fields.collect::<Vec<_>>(),
        });
        if let (Some(map), Some(name)) = (out.as_object_mut(), &section.name) {
            map.insert("name".to_owned(), json!(name));
        }
        out
    });
    sections.collect()
}

/// Full tables of the fields.
pub fn full(sections: &[Section]) -> String {
    let fields = sections
        .iter()
        .flat_map(|s| s.fields.iter().map(|f| f.full(s)));
    fields.collect::<Vec<_>>().join("\n")
}

/// Keeps the fields called `name`, regardless of upper and lower case.
pub fn named(sections: &[Section], name: &str) -> Vec<Section> {
    select(sections, |field| {
        field.name.eq_ignore_ascii_case(name).then(|| field.clone())
    })
}

/// Keeps the fields whose name has `text` in it, and of others the values that have. Values equal to
/// `text` come first.
pub fn matching(sections: &[Section], text: &str) -> Vec<Section> {
    let text = text.to_lowercase();
    let has = |of: &str| of.to_lowercase().contains(&text);
    select(sections, |field| {
        let mut field = field.clone();
        if has(&field.name) {
            return Some(field);
        }
        field.values.retain(|v| has(&v.value));
        let other = |v: &FieldValue| v.value.to_lowercase() != text;
        field.values.sort_by_key(other);
        field.shown = LISTED;
        field.range = None;
        (!field.values.is_empty()).then_some(field)
    })
}

fn select(sections: &[Section], keep: impl Fn(&Field) -> Option<Field>) -> Vec<Section> {
    let sections = sections.iter().map(|section| Section {
        fields: section.fields.iter().filter_map(&keep).collect(),
        note: None,
        ..section.clone()
    });
    sections
        .filter(|section| !section.fields.is_empty())
        .collect()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    fn sections() -> Vec<Section> {
        let mut effect = Field::new("effect", "terms", "terms");
        effect.values = counted_values([("intron_variant", 3), ("missense_variant", 1200)]);
        let mut score = Field::new("CADD", "number", "");
        score.range = Some((0.5, 40.0));
        score.present = Some(Presence { count: 3, of: 4 });
        let mut gene = Field::new("gene", "text", "symbol");
        gene.values = known_values(["A", "PKD1L1", "PKD1"]);
        gene.shown = 0;
        vec![
            Section {
                id: "annotation",
                name: Some("vep".to_owned()),
                title: "Annotation vep".to_owned(),
                unit: "alleles",
                fields: vec![gene, effect, score],
                note: Some("A note.".to_owned()),
            },
            Section::default(),
        ]
    }

    #[test]
    fn the_table_has_one_layout_for_all_sections() {
        let text = table(&sections()[..1]);
        assert_eq!(
            text,
            "  NAME    TYPE    PRESENT    MEANING AND VALUES\n\
             \n\
             Annotation vep\n\
             \x20 gene    text               symbol: 3 values\n\
             \x20 effect  terms              terms: missense_variant (1,200), intron_variant (3)\n\
             \x20 CADD    number  3 (75.0%)  0.5 to 40\n\
             \x20 A note.\n"
        );
    }

    #[test]
    fn a_search_finds_names_and_values() {
        let all = sections();
        let found = matching(&all, "MISSENSE");
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].fields.len(), 1);
        assert_eq!(found[0].fields[0].values.len(), 1);
        let genes = matching(&all, "pkd1");
        let genes: Vec<&str> = genes[0].fields[0]
            .values
            .iter()
            .map(|v| v.value.as_str())
            .collect();
        assert_eq!(genes, ["PKD1", "PKD1L1"]);
        assert!(matching(&all, "nothing").is_empty());
        assert_eq!(named(&all, "cadd")[0].fields[0].name, "CADD");
        assert!(named(&all, "cad").is_empty());
        let text = full(&named(&all, "effect"));
        assert!(
            text.ends_with(
                "VALUE             ALLELES\nmissense_variant    1,200\nintron_variant          3\n"
            ),
            "{text}"
        );
    }

    #[test]
    fn long_lists_are_in_the_json_only_on_request() {
        let all = sections();
        assert_eq!(as_json(&all, false)[0]["fields"][0]["different"], 3);
        assert_eq!(as_json(&all, false)[0]["fields"][0]["values"], Value::Null);
        assert_eq!(
            as_json(&all, true)[0]["fields"][0]["values"][0]["value"],
            "A"
        );
        assert_eq!(
            as_json(&all, false)[0]["fields"][1]["values"][0]["count"],
            1200
        );
    }

    #[test]
    fn numbers_and_shares_are_short() {
        assert_eq!(number(0.0), "0");
        assert_eq!(number(0.25), "0.25");
        assert_eq!(number(0.000_001_25), "1.25e-6");
        let share = |count, of| Presence { count, of }.text();
        assert_eq!(share(5, 5), "all");
        assert_eq!(share(0, 5), "0 (0.0%)");
        assert_eq!(share(1, 100_000), "1 (<0.1%)");
        assert_eq!(share(99_999, 100_000), "99,999 (>99.9%)");
    }
}
