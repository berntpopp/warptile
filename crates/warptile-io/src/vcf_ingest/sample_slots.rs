//! Where the samples of a file are stored.

use std::collections::BTreeSet;

use warptile_core::{CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot, SubjectStripeId};

/// Where the samples of a file are stored.
pub(super) struct SampleSlots {
    pub(super) stripes: Vec<SubjectStripeId>,
    /// Index into `stripes` and local id, per sample.
    slots: Vec<(usize, LocalSubjectId)>,
    /// Ids grow with the sample index inside every stripe.
    pub(super) ascending: bool,
    pub(super) modality: ModalitySlot,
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
        Ok(Self {
            ascending: subjects.is_sorted(),
            stripes,
            slots,
            modality,
        })
    }

    pub(super) fn get(&self, sample: u32) -> Option<(usize, LocalSubjectId)> {
        self.slots.get(usize::try_from(sample).ok()?).copied()
    }

    pub(super) fn subject(&self, sample: u32) -> Option<GlobalSubjectId> {
        let (stripe, local) = self.get(sample)?;
        let stripe = *self.stripes.get(stripe)?;
        Some(GlobalSubjectId::from_stripe_and_local(stripe, local))
    }
}
