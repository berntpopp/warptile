//! Output names of the samples of an export.
//!
//! A sample is called by its name, one without an entry `S<subject>`. If several active samples have
//! the same name, `.S<subject>` follows it.

use std::collections::{BTreeMap, BTreeSet};

use warptile_catalog::{CallsetStatus, WarptileEngine};
use warptile_core::{CoreError, GlobalSubjectId, PartitionKind};

use crate::cohort_scan::{ScopeSample, active_subjects};
use crate::sample_table::SampleTable;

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
