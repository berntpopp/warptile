//! Output names of the samples of an export.
//!
//! A sample is called by its name, one without an entry `S<subject>`. If several active samples have
//! the same name, `.S<subject>` follows it. To find a few samples by such names, only those that
//! share the part before it matter, not everybody in the store.

use std::collections::{BTreeMap, BTreeSet};

use warptile_catalog::{CallsetStatus, WarptileEngine};
use warptile_core::{CoreError, GlobalSubjectId, PartitionKind};

use crate::cohort_scan::{ScopeSample, active_subjects};
use crate::sample_table::SampleTable;

/// What `--samples` can refer to.
struct Wanted<'a> {
    /// Names of entries.
    names: BTreeSet<&'a str>,
    /// Subjects, if they have no entry.
    subjects: BTreeSet<u64>,
}

impl<'a> Wanted<'a> {
    fn new(list: &'a [String]) -> Self {
        let mut names = BTreeSet::new();
        for raw in list {
            let name = raw.trim();
            names.insert(name);
            if let Some((before, id)) = name.rsplit_once(".S")
                && id.parse::<u64>().is_ok()
            {
                names.insert(before);
            }
        }
        let subjects = names
            .iter()
            .filter_map(|n| n.strip_prefix('S')?.parse().ok());
        Self {
            subjects: subjects.collect(),
            names,
        }
    }
}

/// Loads the entries that [`scope_samples`] needs for the same list.
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt sample files.
pub fn load_wanted(table: &mut SampleTable, list: &[String]) -> Result<(), CoreError> {
    if list.is_empty() {
        return table.load_all();
    }
    let wanted = Wanted::new(list);
    table.load_names(&wanted.names)?;
    table.load_subjects(wanted.subjects)
}

/// The active germline samples with their output names: all by subject, or those of `list` in its
/// order.
///
/// # Errors
/// Returns [`CoreError::NotFound`] for an unknown name and [`CoreError::Codec`] for a repeated one.
pub fn scope_samples(
    engine: &WarptileEngine,
    table: &SampleTable,
    list: &[String],
) -> Result<Vec<ScopeSample>, CoreError> {
    let sample = |subject: GlobalSubjectId, name: String| {
        engine
            .subject_karyotype(subject)
            .map(|karyotype| ScopeSample {
                subject,
                name,
                karyotype,
            })
    };
    let default_name = |subject: GlobalSubjectId| format!("S{}", subject.0);
    if list.is_empty() {
        let active = active_subjects(engine, Some(PartitionKind::GermlineDiploid));
        let named = active.into_iter().map(|subject| {
            let entry = table.get(subject.0);
            let name = entry.map_or_else(|| default_name(subject), |s| s.name().to_owned());
            sample(subject, name)
        });
        let mut samples: Vec<ScopeSample> = named.collect::<Result<_, _>>()?;
        make_names_unique(&mut samples);
        return Ok(samples);
    }
    let wanted = Wanted::new(list);
    let named = table.iter().filter_map(|(id, sample)| {
        let name = sample.name();
        let is_wanted = wanted.names.contains(name);
        is_wanted.then(|| (GlobalSubjectId(id), name.to_owned()))
    });
    let unnamed = wanted.subjects.iter().map(|id| GlobalSubjectId(*id));
    let unnamed = unnamed.filter(|subject| !table.contains(subject.0));
    let mut samples: Vec<ScopeSample> = named
        .chain(unnamed.map(|subject| (subject, default_name(subject))))
        .filter(|(subject, _)| is_active(engine, *subject))
        .map(|(subject, name)| sample(subject, name))
        .collect::<Result<_, _>>()?;
    samples.sort_by_key(|s| s.subject);
    make_names_unique(&mut samples);
    select_samples(&samples, list)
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

fn select_samples(
    samples: &[ScopeSample],
    wanted: &[String],
) -> Result<Vec<ScopeSample>, CoreError> {
    let by_name: BTreeMap<&str, &ScopeSample> =
        samples.iter().map(|s| (s.name.as_str(), s)).collect();
    let mut seen = BTreeSet::new();
    let mut out = Vec::with_capacity(wanted.len());
    for raw in wanted {
        let name = raw.trim();
        let sample = by_name.get(name).ok_or_else(|| {
            CoreError::NotFound(format!("--samples: no active sample named {name:?}"))
        })?;
        if !seen.insert(name) {
            return Err(CoreError::Codec(format!(
                "--samples: {name:?} is listed twice"
            )));
        }
        out.push((*sample).clone());
    }
    Ok(out)
}
