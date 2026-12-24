//! Calls of one `(stripe, window)` stored per allele instead of per call.
//!
//! Bulk ingest of genotype-only files transposes its lines into a [`ColumnarWindow`], so a call
//! costs four bytes and no [`Fact`]. Everything that is not a plain germline call (callability,
//! `*`, ploidy) stays a [`Fact`]. [`ColumnarWindow::into_facts`] gives the equivalent fact list for
//! windows that have to be merged with stored data.

use croaring::Bitmap;
use warptile_codec::bitmap_from_u16s;
use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot, SubjectStripeId,
};

use crate::facts::{CallFact, Fact, SlotKind};

/// One germline carrier of an allele: its stripe-local id and genotype flags in one word, so
/// carriers sort by id.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Carrier(u32);

impl Carrier {
    const PHASED: u32 = 1;
    const TWO_COPIES: u32 = 2;
    const HOM: u32 = 4;
    const FLAG_BITS: u32 = 8;

    /// Carrier `local` with one or two copies (`two_copies`); `hom` when every allele of the
    /// genotype is this one, which also holds for a haploid call.
    #[must_use]
    pub fn new(local: LocalSubjectId, two_copies: bool, hom: bool, phased: bool) -> Self {
        let flag = |set: bool, bit: u32| if set { bit } else { 0 };
        Self(
            (u32::from(local.0) << Self::FLAG_BITS)
                | flag(phased, Self::PHASED)
                | flag(two_copies, Self::TWO_COPIES)
                | flag(hom, Self::HOM),
        )
    }

    /// Stripe-local subject.
    #[must_use]
    pub fn local(self) -> LocalSubjectId {
        LocalSubjectId(u16::try_from(self.0 >> Self::FLAG_BITS).unwrap_or(u16::MAX))
    }

    /// `true` for two copies of the allele.
    #[must_use]
    pub const fn two_copies(self) -> bool {
        self.0 & Self::TWO_COPIES != 0
    }

    /// `true` when every allele of the genotype is this one.
    #[must_use]
    pub const fn is_hom(self) -> bool {
        self.0 & Self::HOM != 0
    }

    /// `true` for a phased genotype.
    #[must_use]
    pub const fn is_phased(self) -> bool {
        self.0 & Self::PHASED != 0
    }
}

/// All carriers of one allele in one stripe, without genotype quality.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CallColumn {
    /// Called allele.
    pub allele_uid: AlleleUid,
    /// `FILTER == PASS` (or no filter) on the allele's record.
    pub pass: bool,
    /// Carriers in strictly ascending order of their local id.
    pub carriers: Vec<Carrier>,
}

/// Calls and other facts of one fresh `(stripe, window)`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ColumnarWindow {
    /// Modality of all columns.
    pub modality: ModalitySlot,
    /// Germline calls, at most one column per allele.
    pub columns: Vec<CallColumn>,
    /// Everything else. Holds no [`Fact::Call`].
    pub facts: Vec<Fact>,
}

impl ColumnarWindow {
    /// Sorts the columns by allele and checks the documented invariants.
    pub(crate) fn normalize(&mut self) -> Result<(), CoreError> {
        self.columns.sort_unstable_by_key(|c| c.allele_uid);
        let repeated = |pair: &[CallColumn]| matches!(pair, [a, b] if a.allele_uid == b.allele_uid);
        let unsorted = |c: &CallColumn| {
            let mut pairs = c.carriers.windows(2);
            pairs.any(|p| matches!(p, [a, b] if a.local() >= b.local()))
        };
        if self.columns.windows(2).any(repeated) || self.columns.iter().any(unsorted) {
            return Err(CoreError::Codec(
                "call columns repeat an allele or a carrier".to_owned(),
            ));
        }
        if self.facts.iter().any(|f| matches!(f, Fact::Call(_))) {
            return Err(CoreError::Codec(
                "columnar window holds single calls".to_owned(),
            ));
        }
        Ok(())
    }

    /// Number of calls and facts.
    #[must_use]
    pub fn event_count(&self) -> usize {
        let calls = self.columns.iter().map(|c| c.carriers.len());
        calls.sum::<usize>().saturating_add(self.facts.len())
    }

    /// The same window as single facts of `stripe`.
    #[must_use]
    pub fn into_facts(self, stripe: SubjectStripeId) -> Vec<Fact> {
        let modality = self.modality;
        let mut facts = self.facts;
        for column in self.columns {
            facts.extend(column.carriers.iter().map(|c| {
                Fact::Call(CallFact {
                    allele_uid: column.allele_uid,
                    subject: GlobalSubjectId::from_stripe_and_local(stripe, c.local()),
                    modality,
                    slot: SlotKind::Germline,
                    dosage: 1 + u8::from(c.two_copies()),
                    hom: c.is_hom(),
                    phased: c.is_phased(),
                    pass: column.pass,
                    gq: 0,
                    somatic: false,
                    somatic_vaf: None,
                    heteroplasmy: None,
                })
            }));
        }
        facts
    }
}

/// Local ids of everybody who carries an allele of `columns`.
pub(crate) fn carrier_set(columns: &[CallColumn]) -> Bitmap {
    let mut words = vec![0_u64; 1024];
    for id in columns
        .iter()
        .flat_map(|c| &c.carriers)
        .map(|c| c.local().0)
    {
        if let Some(word) = words.get_mut(usize::from(id >> 6)) {
            *word |= 1 << (id & 63);
        }
    }
    let has = |id: &u16| {
        let word = words.get(usize::from(id >> 6)).copied().unwrap_or(0);
        (word >> (id & 63)) & 1 == 1
    };
    let ids: Vec<u16> = (0..=u16::MAX).filter(has).collect();
    bitmap_from_u16s(&ids)
}
