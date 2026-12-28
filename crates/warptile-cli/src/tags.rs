//! Tags: names that a person has or has not, such as those of cohorts.
//!
//! A tag is a column `tag:NAME` of the sample table, in which the persons who have it have a value.
//! Releases that know no tags see such a column as any other.

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::CoreError;

use crate::filter::{is_name, is_word_of_language};
use crate::sample_columns::Sample;
use crate::sample_table::SampleTable;
use crate::saved_groups::SavedGroup;
use crate::store_meta::StoreMeta;
use crate::subject_table::{SEX, is_missing};

/// Start of the names of the columns that are tags.
pub const PREFIX: &str = "tag:";
/// Column of tables that has all tags of a person, separated by commas.
pub const TAGS: &str = "tags";
/// What the persons with a tag have in its column.
pub const PRESENT: &str = "1";
/// Columns of the table that `warptile samples --out` writes and `--input` cannot set.
pub const FIXED: [&str; 3] = ["sample", "subject_id", SEX];

/// Column of a tag.
pub fn column_of(tag: &str) -> String {
    format!("{PREFIX}{tag}")
}

/// Tags of a person, ascending.
pub fn tags_of<'a>(sample: Sample<'_>, tags: &BTreeSet<&'a str>) -> Vec<&'a str> {
    let has = |tag: &&str| sample.attribute(&column_of(tag)).is_some();
    tags.iter().copied().filter(has).collect()
}

/// Number of persons with each tag.
pub fn count_tags(samples: &SampleTable) -> BTreeMap<&str, usize> {
    let count = |tag: &str| {
        let column = column_of(tag);
        let has = |sample: &Sample<'_>| sample.attribute(&column).is_some();
        samples.values().filter(has).count()
    };
    let tags = samples.tag_names().into_iter();
    tags.map(|tag| (tag, count(tag))).collect()
}

/// The names that a store has, among which new ones must be unlike the others.
#[derive(Debug, Clone)]
pub struct KnownNames {
    tags: BTreeSet<String>,
    attributes: BTreeSet<String>,
    groups: BTreeSet<String>,
}

/// Refuses names of tags and groups that a sample has, because `--samples` could mean both.
///
/// # Errors
/// Returns [`CoreError::Codec`] that names the sample.
pub fn refuse_names_of_samples<'a>(
    samples: &SampleTable,
    names: impl IntoIterator<Item = &'a str>,
) -> Result<(), CoreError> {
    let names: BTreeSet<&str> = names.into_iter().collect();
    if names.is_empty() {
        return Ok(());
    }
    match samples
        .values()
        .find(|sample| names.contains(sample.name()))
    {
        Some(sample) => Err(CoreError::Codec(format!(
            "{:?} cannot be the name of a tag or group: it is the name of a sample",
            sample.name()
        ))),
        None => Ok(()),
    }
}

/// Same as [`refuse_names_of_samples`] for the tags in `known` that the store does not have.
///
/// # Errors
/// Same as [`refuse_names_of_samples`].
pub fn refuse_new_tags(samples: &SampleTable, known: &KnownNames) -> Result<(), CoreError> {
    let stored = samples.tag_names();
    let new = known.tags.iter().map(String::as_str);
    refuse_names_of_samples(samples, new.filter(|tag| !stored.contains(tag)))
}

/// What a name is to be given to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Tag,
    Attribute,
    SavedGroup,
}

impl Kind {
    const fn name(self) -> &'static str {
        match self {
            Self::Tag => "tag",
            Self::Attribute => "column",
            Self::SavedGroup => "saved group",
        }
    }
}

impl KnownNames {
    /// The samples of `meta` must be loaded.
    pub fn of(meta: &StoreMeta, saved: &[SavedGroup]) -> Self {
        let owned = |names: BTreeSet<&str>| names.into_iter().map(str::to_owned).collect();
        Self {
            tags: owned(meta.samples.tag_names()),
            attributes: owned(meta.samples.attribute_names()),
            groups: saved.iter().map(|group| group.name.clone()).collect(),
        }
    }

    pub const fn tags(&self) -> &BTreeSet<String> {
        &self.tags
    }

    /// Refuses a name that cannot be used, or that the store has for something else, and otherwise
    /// remembers it.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] that tells what is wrong with the name.
    pub fn add(&mut self, kind: Kind, name: &str) -> Result<(), CoreError> {
        let refuse = |why: &str| {
            let what = kind.name();
            Err(CoreError::Codec(format!(
                "{name:?} cannot be the name of a {what}: {why}"
            )))
        };
        if kind == Kind::Attribute {
            if FIXED.iter().any(|fixed| fixed.eq_ignore_ascii_case(name)) {
                return refuse("sample, subject_id and sex are set by `warptile ingest`");
            }
            if name.is_empty() || name.contains(',') {
                return refuse("it is empty or has a comma");
            }
            if name == TAGS {
                return refuse("this column lists the tags of a person; use --add-tag or --tag");
            }
            if name.starts_with(PREFIX) {
                return refuse("this is how tags are stored; use --add-tag or --tag");
            }
        } else {
            if !is_name(name) || name.contains(':') || is_missing(name) {
                return refuse("it needs letters, digits, `_`, `-` or `.`, and is no number or NA");
            }
            if is_word_of_language(name) || name.starts_with("tested") {
                return refuse("this is a word of the filter language");
            }
            if name == TAGS || FIXED.contains(&name) {
                return refuse("this is a column of the sample table");
            }
            if kind == Kind::Tag && self.attributes.contains(TAGS) {
                return refuse(
                    "the sample table has a column \"tags\" of an older release, which would be \
                     mistaken for the list of tags; remove it first with `warptile samples --remove \
                     tags`",
                );
            }
        }
        let others = [
            (Kind::Tag, &self.tags),
            (Kind::Attribute, &self.attributes),
            (Kind::SavedGroup, &self.groups),
        ];
        for (other, names) in others {
            if other != kind && names.contains(name) {
                return refuse(&format!("the store has a {} of this name", other.name()));
            }
        }
        let names = match kind {
            Kind::Tag => &mut self.tags,
            Kind::Attribute => &mut self.attributes,
            Kind::SavedGroup => &mut self.groups,
        };
        names.insert(name.to_owned());
        Ok(())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn known() -> KnownNames {
        let names = |names: &[&str]| names.iter().map(|&name| name.to_owned()).collect();
        KnownNames {
            tags: names(&["ukb"]),
            attributes: names(&["batch"]),
            groups: names(&["eur"]),
        }
    }

    #[test]
    fn names_with_another_meaning_are_refused() {
        for name in ["ukb", "freeze-1", "v1.2", "Zürich", "2024_a"] {
            assert!(known().add(Kind::Tag, name).is_ok(), "{name}");
        }
        for name in [
            "", "a b", "a,b", "a:b", "12", "1e5", "NA", ".", "nan", "and", "not", "af", "none",
            "gene", "het", "gq", "cases", "controls", "everyone", "tested", "tested_x", "sex",
            "sample", "tags", "batch", "eur",
        ] {
            assert!(known().add(Kind::Tag, name).is_err(), "{name}");
        }
        for name in ["ukb", "batch", "and", "cases"] {
            assert!(known().add(Kind::SavedGroup, name).is_err(), "{name}");
        }
        assert!(known().add(Kind::SavedGroup, "eur").is_ok());
        for name in ["", "a,b", "Sex", "sample", "tags", "tag:x", "ukb", "eur"] {
            assert!(known().add(Kind::Attribute, name).is_err(), "{name}");
        }
        for name in ["batch", "mean depth", "af"] {
            assert!(known().add(Kind::Attribute, name).is_ok(), "{name}");
        }
    }

    #[test]
    fn new_names_count_as_known() {
        let mut names = known();
        names.add(Kind::Tag, "new").unwrap();
        let error = names.add(Kind::Attribute, "new").unwrap_err();
        assert!(error.to_string().contains("a tag of this name"), "{error}");
    }
}
