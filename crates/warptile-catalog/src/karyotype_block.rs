//! Karyotypes of the subjects of a stripe.

use warptile_core::{LocalSubjectId, SexKaryotype};

/// Karyotypes of the subjects of a stripe, one byte per subject up to the last known one.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct KaryotypeBlock {
    /// By local id. The last one is known, so that equal contents compare equal.
    of: Vec<SexKaryotype>,
}

impl KaryotypeBlock {
    /// Karyotypes by ascending local id. More than a stripe has cannot be reached.
    pub(crate) fn new(mut of: Vec<SexKaryotype>) -> Self {
        let last = of.iter().rposition(|k| *k != SexKaryotype::Unknown);
        of.truncate(last.map_or(0, |last| last.saturating_add(1)));
        Self { of }
    }

    /// Whether no karyotype is known.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.of.is_empty()
    }

    /// Karyotype of a subject, `Unknown` if there is none.
    #[must_use]
    pub fn get(&self, local: LocalSubjectId) -> SexKaryotype {
        let known = self.of.get(usize::from(local.0));
        known.copied().unwrap_or(SexKaryotype::Unknown)
    }

    /// Sets the karyotype of a subject; `Unknown` removes it.
    pub fn set(&mut self, local: LocalSubjectId, karyotype: SexKaryotype) {
        let at = usize::from(local.0);
        if at >= self.of.len() {
            if karyotype == SexKaryotype::Unknown {
                return;
            }
            self.of.resize(at.saturating_add(1), SexKaryotype::Unknown);
        }
        if let Some(place) = self.of.get_mut(at) {
            *place = karyotype;
        }
        while self.of.last() == Some(&SexKaryotype::Unknown) {
            self.of.pop();
        }
    }

    /// The known karyotypes by ascending subject.
    pub fn iter(&self) -> impl Iterator<Item = (LocalSubjectId, SexKaryotype)> {
        let all = (0..=u16::MAX).map(LocalSubjectId).zip(&self.of);
        all.filter(|(_, k)| **k != SexKaryotype::Unknown)
            .map(|(local, k)| (local, *k))
    }

    /// The karyotypes by local id, up to the last known one.
    pub(crate) fn as_slice(&self) -> &[SexKaryotype] {
        &self.of
    }
}

impl FromIterator<(LocalSubjectId, SexKaryotype)> for KaryotypeBlock {
    fn from_iter<I: IntoIterator<Item = (LocalSubjectId, SexKaryotype)>>(entries: I) -> Self {
        let mut block = Self::default();
        for (local, karyotype) in entries {
            block.set(local, karyotype);
        }
        block
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::collections::BTreeMap;

    use super::*;

    #[test]
    fn a_block_behaves_like_a_map() {
        let mut rng = fastrand::Rng::with_seed(8);
        let kinds = [
            SexKaryotype::XX,
            SexKaryotype::XY,
            SexKaryotype::Unknown,
            SexKaryotype::Unknown,
        ];
        let mut block = KaryotypeBlock::default();
        let mut map = BTreeMap::new();
        for step in 0..3_000 {
            let local = LocalSubjectId(if step % 2 == 0 {
                rng.u16(0..40)
            } else {
                rng.u16(u16::MAX - 3..)
            });
            let karyotype = *rng.choice(&kinds).unwrap();
            block.set(local, karyotype);
            if karyotype == SexKaryotype::Unknown {
                map.remove(&local);
            } else {
                map.insert(local, karyotype);
            }
            assert_eq!(block.is_empty(), map.is_empty());
            assert!(block.iter().eq(map.iter().map(|(l, k)| (*l, *k))));
            assert_eq!(block, map.clone().into_iter().collect());
            assert_eq!(
                map.get(&local).copied(),
                Some(block.get(local)).filter(|k| *k != SexKaryotype::Unknown)
            );
        }
    }
}
