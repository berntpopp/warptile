//! Where the samples of a file are stored.

use std::collections::BTreeSet;

use warptile_core::bits::copy_bits;
use warptile_core::{CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot, SubjectStripeId};

/// Where the samples of a file are stored.
pub(super) struct SampleSlots {
    pub(super) stripes: Vec<SubjectStripeId>,
    /// Index into `stripes` and local id, per sample.
    slots: Vec<(usize, LocalSubjectId)>,
    /// Samples after another whose local ids are too; none if there are too many such runs.
    runs: Vec<Run>,
    /// Words of a set of local ids, per stripe.
    words: Vec<usize>,
    /// Ids grow with the sample index inside every stripe.
    pub(super) ascending: bool,
    pub(super) modality: ModalitySlot,
}

struct Run {
    sample: usize,
    stripe: usize,
    local: usize,
    len: usize,
}

fn runs_of(slots: &[(usize, LocalSubjectId)]) -> Vec<Run> {
    let follows = |a: &(usize, LocalSubjectId), b: &(usize, LocalSubjectId)| {
        a.0 == b.0 && a.1.0.checked_add(1) == Some(b.1.0)
    };
    let mut sample = 0;
    let runs = slots.chunk_by(follows).filter_map(|run| {
        let &(stripe, local) = run.first()?;
        let local = usize::from(local.0);
        let len = run.len();
        sample += len;
        Some(Run {
            sample: sample - len,
            stripe,
            local,
            len,
        })
    });
    let few = slots.len() / 64 + 1;
    let runs: Vec<Run> = runs.take(few + 1).collect();
    if runs.len() > few { Vec::new() } else { runs }
}

impl SampleSlots {
    pub(super) fn count(&self) -> usize {
        self.slots.len()
    }

    pub(super) fn new(
        subjects: impl Iterator<Item = GlobalSubjectId>,
        modality: ModalitySlot,
    ) -> Result<Self, CoreError> {
        let subjects: Vec<GlobalSubjectId> = subjects.collect();
        let ids = subjects.iter().map(|s| s.stripe_id());
        let stripes: BTreeSet<SubjectStripeId> = ids.collect::<Result<_, _>>()?;
        let stripes: Vec<SubjectStripeId> = stripes.into_iter().collect();
        let mut slots = Vec::with_capacity(subjects.len());
        for subject in &subjects {
            let stripe = subject.stripe_id()?;
            let index = stripes.partition_point(|s| *s < stripe);
            slots.push((index, subject.local_id()));
        }
        let mut words = vec![0; stripes.len()];
        for (index, local) in &slots {
            if let Some(words) = words.get_mut(*index) {
                *words = usize::from(local.0 / 64 + 1).max(*words);
            }
        }
        Ok(Self {
            runs: runs_of(&slots),
            words,
            ascending: subjects.is_sorted(),
            stripes,
            slots,
            modality,
        })
    }

    pub(super) fn get(&self, sample: u32) -> Option<(usize, LocalSubjectId)> {
        self.slots.get(usize::try_from(sample).ok()?).copied()
    }

    /// Whether [`Self::split`] can divide a set of samples.
    pub(super) const fn can_split(&self) -> bool {
        !self.runs.is_empty()
    }

    /// The local ids of the samples in `set` for each stripe.
    pub(super) fn split(&self, set: &[u64]) -> Vec<Vec<u64>> {
        let mut out: Vec<_> = self.words.iter().map(|words| vec![0; *words]).collect();
        for run in &self.runs {
            if let Some(out) = out.get_mut(run.stripe) {
                copy_bits(set, run.sample, out, run.local, run.len);
            }
        }
        out
    }

    pub(super) fn subject(&self, sample: u32) -> Option<GlobalSubjectId> {
        let (stripe, local) = self.get(sample)?;
        let stripe = *self.stripes.get(stripe)?;
        Some(GlobalSubjectId::from_stripe_and_local(stripe, local))
    }
}
