//! Output names of the samples of an export.
//!
//! A sample is called by its name, one without an entry `S<subject>`. If several active samples have
//! the same name, `.S<subject>` follows it.

use std::collections::{BTreeMap, BTreeSet};

use warptile_catalog::{CallsetStatus, WarptileEngine};
use warptile_core::{CoreError, GlobalSubjectId, PartitionKind};

use crate::cohort_scan::{ScopeSample, active_subjects};
use crate::filter::Group;
use crate::sample_lookup::NUMERIC_ID_PREFIX;
use crate::sample_table::SampleTable;
use crate::selection::read_list;

/// Loads the samples that an export of `texts`, which are those of `--samples`, needs: only the files
/// that can have them if all are names of samples of `live`, which is ascending, and else everything.
/// `groups` are the names of saved groups.
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt sample files.
pub fn load_wanted(
    table: &mut SampleTable,
    texts: &[String],
    live: &[GlobalSubjectId],
    groups: &BTreeSet<String>,
) -> Result<(), CoreError> {
    table.open()?;
    if texts.is_empty() || !load_named(table, texts, live, groups)? {
        table.load_all()?;
    }
    Ok(())
}

/// Returns `false` if some name is not that of a live sample, or could be something else.
fn load_named(
    table: &mut SampleTable,
    texts: &[String],
    live: &[GlobalSubjectId],
    groups: &BTreeSet<String>,
) -> Result<bool, CoreError> {
    let mut names: BTreeSet<String> = BTreeSet::new();
    for text in texts {
        if let Some(path) = text.strip_prefix('@') {
            let Ok(list) = read_list(path) else {
                return Ok(false);
            };
            let list = list.trim_start_matches('\u{feff}').lines().map(str::trim);
            names.extend(list.filter(|name| !name.is_empty()).map(str::to_owned));
            continue;
        }
        let list: Vec<&str> = text.split(',').map(str::trim).collect();
        let tags = table.tag_names();
        let is_group = |name: &&str| {
            Group::fixed(name).is_some() || groups.contains(*name) || tags.contains(name)
        };
        if !table.knows_all_tags() || list.iter().any(is_group) {
            return Ok(false);
        }
        names.extend(list.into_iter().map(str::to_owned));
    }
    // Subjects by number: `id:7`, and the output names `S7` and `NAME.S7`.
    let mut subjects = BTreeMap::new();
    let mut wanted: BTreeSet<String> = names.clone();
    for name in &names {
        let output = name.rsplit_once(".S").or_else(|| name.split_once('S'));
        let id = name.strip_prefix(NUMERIC_ID_PREFIX);
        let id = id.or_else(|| output.map(|(_, id)| id));
        if let Some(id) = id.and_then(|id| id.parse::<u64>().ok()) {
            subjects.insert(name.as_str(), id);
            wanted.insert(format!("S{id}"));
            wanted.extend(output.map(|(before, _)| before.to_owned()));
        }
    }
    table.load_names(&wanted.iter().map(String::as_str).collect())?;
    table.load_subjects(subjects.values().copied())?;
    // Who has the same name as one of the subjects.
    let own = subjects.values().filter_map(|id| table.get(*id));
    let own: BTreeSet<String> = own.map(|sample| sample.name().to_owned()).collect();
    table.load_names(&own.iter().map(String::as_str).collect())?;
    let is_live = |id: u64| live.binary_search(&GlobalSubjectId(id)).is_ok();
    let known = table.iter().filter(|(id, _)| is_live(*id));
    let known: BTreeSet<&str> = known.map(|(_, sample)| sample.name()).collect();
    let is_output_name = |name: &str| {
        let subject = subjects.get(name).filter(|id| is_live(**id));
        subject.and_then(|id| table.get(*id)).is_some_and(|sample| {
            let suffix = name.strip_prefix(sample.name());
            name.starts_with(NUMERIC_ID_PREFIX) || suffix.is_some_and(|s| s.starts_with(".S"))
        })
    };
    let mut names = names.iter().map(String::as_str);
    Ok(names.all(|name| known.contains(name) || is_output_name(name)))
}

/// The active germline samples with their output names: all by subject, or those of `chosen` in its
/// order.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if a chosen sample is not active.
pub fn scope_samples(
    engine: &WarptileEngine,
    table: &SampleTable,
    chosen: Option<&[GlobalSubjectId]>,
) -> Result<Vec<ScopeSample>, CoreError> {
    let name = |subject: GlobalSubjectId| {
        let entry = table.get(subject.0);
        entry.map_or_else(|| format!("S{}", subject.0), |s| s.name().to_owned())
    };
    let sample = |subject: GlobalSubjectId| {
        engine
            .subject_karyotype(subject)
            .map(|karyotype| ScopeSample {
                subject,
                name: name(subject),
                karyotype,
            })
    };
    let Some(chosen) = chosen else {
        let active = active_subjects(engine, Some(PartitionKind::GermlineDiploid));
        let mut samples: Vec<ScopeSample> =
            active.into_iter().map(sample).collect::<Result<_, _>>()?;
        make_names_unique(&mut samples);
        return Ok(samples);
    };
    // Who else has one of the names decides whether they need a suffix.
    let names: BTreeSet<String> = chosen.iter().map(|subject| name(*subject)).collect();
    let mut subjects: BTreeSet<GlobalSubjectId> = chosen.iter().copied().collect();
    let same = table.iter().filter(|(_, s)| names.contains(s.name()));
    subjects.extend(same.map(|(id, _)| GlobalSubjectId(id)));
    let active = subjects.into_iter().filter(|s| is_active(engine, *s));
    let mut samples: Vec<ScopeSample> = active.map(sample).collect::<Result<_, _>>()?;
    make_names_unique(&mut samples);
    let mut by_subject: BTreeMap<GlobalSubjectId, ScopeSample> =
        samples.into_iter().map(|s| (s.subject, s)).collect();
    let picked = chosen.iter().map(|subject| {
        by_subject.remove(subject).ok_or_else(|| {
            let name = name(*subject);
            CoreError::NotFound(format!(
                "--samples: {name:?} has no active germline callset"
            ))
        })
    });
    picked.collect()
}

/// Same as whether [`active_subjects`] has the subject.
fn is_active(engine: &WarptileEngine, subject: GlobalSubjectId) -> bool {
    let shredded = &engine.staged_snapshot().shredded_subjects;
    let stored = engine.callsets_for_subject(subject).into_iter();
    let mut stored = stored.filter_map(|id| engine.callset(id));
    let has_active = stored.any(|c| {
        c.status == CallsetStatus::Active && c.partition == PartitionKind::GermlineDiploid
    });
    has_active && !shredded.contains(&subject)
}

/// `VCF` forbids repeated sample names; two subjects may share one, so all bearers get a suffix.
fn make_names_unique(samples: &mut [ScopeSample]) {
    let mut uses: BTreeMap<String, usize> = BTreeMap::new();
    for sample in samples.iter() {
        *uses.entry(sample.name.clone()).or_default() += 1;
    }
    for sample in samples {
        if uses.get(&sample.name).is_some_and(|&n| n > 1) {
            sample.name = format!("{}.S{}", sample.name, sample.subject.0);
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use warptile_core::SexKaryotype;

    use super::*;

    #[test]
    fn only_the_files_of_the_named_samples_are_read() {
        let dir = tempfile::tempdir().unwrap();
        let mut table = SampleTable::new(dir.path());
        table.open().unwrap();
        // Three files, of which the last has a tag with the name of a sample of the first.
        for (id, name) in [
            (1, "anna"),
            (2, "ukb"),
            (3, "dora"),
            (70_000, "carl"),
            (200_000, "emma"),
        ] {
            table.set(id, name, SexKaryotype::XX).unwrap();
        }
        table.set_attribute(200_000, "tag:ukb", Some("1")).unwrap();
        table.save().unwrap();
        let list = dir.path().join("list");
        std::fs::write(&list, "ukb\n").unwrap();
        let list = format!("@{}", list.display());
        let groups = BTreeSet::from(["carl".to_owned()]);
        let live = [1, 2, 70_000, 200_000].map(GlobalSubjectId);
        for (text, files) in [
            ("anna", 1),
            ("anna,emma", 2),
            // Its name lies between those of the first file, which could have it too.
            ("id:70000", 2),
            ("anna.S1", 1),
            // A list in a file only has samples.
            (list.as_str(), 1),
            // These are or could be groups, expressions or mistakes.
            ("ukb", 3),
            ("carl", 3),
            ("anna,everyone", 3),
            ("not ukb", 3),
            ("ann", 3),
            // Not live, or not the name of this subject.
            ("dora", 3),
            ("id:3", 3),
            ("S1", 3),
            ("carl.S1", 3),
        ] {
            let mut table = SampleTable::new(dir.path());
            load_wanted(&mut table, &[text.to_owned()], &live, &groups).unwrap();
            let read: BTreeSet<u64> = table.keys().map(|id| id >> 16).collect();
            assert_eq!(read.len(), files, "{text}");
        }
        // As an older release writes the directory.
        let path = dir.path().join(crate::sample_table::DIRECTORY_FILE);
        let text = std::fs::read_to_string(&path).unwrap();
        let without = text
            .replace(",\"tags\":[]", "")
            .replace(",\"tags\":[\"ukb\"]", "");
        assert!(!without.contains("tags"), "{without}");
        std::fs::write(&path, without).unwrap();
        for (text, files) in [("anna", 3), (list.as_str(), 1)] {
            let mut table = SampleTable::new(dir.path());
            load_wanted(&mut table, &[text.to_owned()], &live, &groups).unwrap();
            let read: BTreeSet<u64> = table.keys().map(|id| id >> 16).collect();
            assert_eq!(read.len(), files, "{text}");
        }
    }
}
