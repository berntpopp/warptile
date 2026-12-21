//! Window-scoped logical facts derived from callsets, and their `CapsuleDeltaEvent` encoding.
//!
//! Every ingested callset is decomposed into a *set* of window-clipped facts (calls, reference
//! callability bands, spanning deletions, sub-threshold witnesses, ploidy exceptions). The catalog
//! stores per-`(WindowId, SubjectStripeId)` fact *multisets* (`fact -> signed count`): ingestion adds
//! `+1` per fact, retraction adds `-1`, and a fact is effective while its count is positive.
//!
//! Derivation rules (exact, relied upon by the differential oracle):
//!
//! - Records anchored on a graph snarl are capsule-only (no locus-indexed fact).
//! - Records flagged `IS_SPANNING_DEL_STAR` are skipped (`*` is carried by spanning intervals).
//! - With `idx = max(source_alt_index, 1)`, `dosage = gt.alt_dosage_for(idx)`. A record with
//!   `dosage > 0` yields a [`CallFact`] in the window of its anchor start.
//! - A fully called `0/0` record yields a 1-bp [`BandFact`] with
//!   `CallabilityBand::from_gq_dp(gq, dp, min_dp)`, plus a [`WitnessFact`] when `alt_depth`
//!   qualifies (`AD_alt >= 2` or `VAF >= 3%`).
//! - Somatic callsets contribute **only** call facts (never callability, `*`, witnesses, ploidy).
//! - Intervals are split at `64 kb` window boundaries (boundary-crossing deletions/bands).

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, CallabilityBand, CapsuleDeltaEvent, ContigId, CoreError, GlobalSubjectId,
    LogHeteroplasmy, LogMicroVaf, ModalitySlot, PartitionKind, PloidyException,
    SubthresholdWitness, WindowId,
};

pub use crate::facts_derive::{
    WINDOW_BP, allele_linear_locus, covers, derive_callset_facts, record_locus, split_by_window,
};
use crate::memwal::WalRecord;

/// Callset slot owning a fact: one active germline and one active somatic callset per
/// `(subject, modality)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum SlotKind {
    /// Germline callset slot.
    Germline,
    /// Somatic (tumor / cfDNA) callset slot.
    Somatic,
}

impl SlotKind {
    /// Slot of a callset with `partition`.
    #[must_use]
    pub const fn of(partition: PartitionKind) -> Self {
        match partition {
            PartitionKind::GermlineDiploid => Self::Germline,
            PartitionKind::SomaticDisjoint => Self::Somatic,
        }
    }
}

/// Alternate-allele call with dosage `> 0`.
#[expect(
    clippy::struct_excessive_bools,
    reason = "mirrors the independent genotype flags of `CapsuleDeltaEvent::AlleleCountDelta`"
)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct CallFact {
    /// Called allele.
    pub allele_uid: AlleleUid,
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Owning callset slot.
    pub slot: SlotKind,
    /// Alternate dosage (`>= 1`).
    pub dosage: u8,
    /// Hom-alt genotype.
    pub hom: bool,
    /// Phased genotype.
    pub phased: bool,
    /// `FILTER == PASS`.
    pub pass: bool,
    /// Genotype quality.
    pub gq: u8,
    /// Record routed to the somatic partition.
    pub somatic: bool,
    /// Somatic micro-VAF.
    pub somatic_vaf: Option<LogMicroVaf>,
    /// Mitochondrial heteroplasmy.
    pub heteroplasmy: Option<LogHeteroplasmy>,
}

/// Window-clipped reference callability band (`[start, end)`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct BandFact {
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Inclusive start.
    pub start_0based: u32,
    /// Exclusive end.
    pub end_0based_excl: u32,
    /// Callability band.
    pub band: CallabilityBand,
}

/// Window-clipped spanning deletion (`*`) interval.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct StarFact {
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Inclusive start.
    pub start_0based: u32,
    /// Exclusive end.
    pub end_0based_excl: u32,
    /// `*/*` (hom) vs. `*/x` (het).
    pub is_hom: bool,
    /// Originating deletion allele.
    pub origin_allele: AlleleUid,
}

/// Qualifying sub-threshold alternate-read witness.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct WitnessFact {
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Witnessed allele.
    pub allele_uid: AlleleUid,
    /// Contig.
    pub contig: ContigId,
    /// Position.
    pub pos_0based: u32,
    /// Alternate read count.
    pub ad_alt: u16,
    /// Read depth.
    pub dp: u16,
    /// VAF in basis points.
    pub vaf_bps: u16,
}

impl WitnessFact {
    /// Converts back into the core witness record.
    #[must_use]
    pub const fn witness(&self) -> SubthresholdWitness {
        SubthresholdWitness {
            allele_uid: self.allele_uid,
            contig: self.contig,
            pos_0based: self.pos_0based,
            ad_alt: self.ad_alt,
            dp: self.dp,
            vaf_bps: self.vaf_bps,
        }
    }
}

/// Window-clipped explicit ploidy exception (`copies` in `0..=2`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct PloidyFact {
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Inclusive start.
    pub start_0based: u32,
    /// Exclusive end.
    pub end_0based_excl: u32,
    /// Copy count (`PloidyException::copy_count`).
    pub copies: u8,
}

/// One logical fact stored in a `(WindowId, SubjectStripeId)` multiset.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum Fact {
    /// Alternate-allele call.
    Call(CallFact),
    /// Reference callability band.
    Band(BandFact),
    /// Spanning deletion interval.
    Star(StarFact),
    /// Sub-threshold witness.
    Witness(WitnessFact),
    /// Ploidy exception.
    Ploidy(PloidyFact),
}

/// A fact paired with its enclosing window.
pub type WindowFact = (WindowId, Fact);

fn copies_to_exception(copies: u8) -> Result<PloidyException, CoreError> {
    match copies {
        0 => Ok(PloidyException::ZeroCopy),
        1 => Ok(PloidyException::Haploid),
        2 => Ok(PloidyException::Diploid),
        other => Err(CoreError::Codec(format!(
            "invalid ploidy copy count {other}"
        ))),
    }
}

fn partition_of(somatic: bool) -> PartitionKind {
    if somatic {
        PartitionKind::SomaticDisjoint
    } else {
        PartitionKind::GermlineDiploid
    }
}

impl Fact {
    /// Subject owning the fact.
    #[must_use]
    pub const fn subject(&self) -> GlobalSubjectId {
        match self {
            Self::Call(f) => f.subject,
            Self::Band(f) => f.subject,
            Self::Star(f) => f.subject,
            Self::Witness(f) => f.subject,
            Self::Ploidy(f) => f.subject,
        }
    }

    /// Modality owning the fact.
    #[must_use]
    pub const fn modality(&self) -> ModalitySlot {
        match self {
            Self::Call(f) => f.modality,
            Self::Band(f) => f.modality,
            Self::Star(f) => f.modality,
            Self::Witness(f) => f.modality,
            Self::Ploidy(f) => f.modality,
        }
    }

    /// Owning callset slot (non-call facts are always germline).
    #[must_use]
    pub const fn slot(&self) -> SlotKind {
        match self {
            Self::Call(f) => f.slot,
            Self::Band(_) | Self::Star(_) | Self::Witness(_) | Self::Ploidy(_) => {
                SlotKind::Germline
            }
        }
    }

    /// Encodes `sign * fact` in `window` as a `MemWAL` record.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if a signed dosage does not fit `i8`.
    pub fn to_record(&self, window: WindowId, sign: i8) -> Result<WalRecord, CoreError> {
        let overflow = CoreError::IntegerOverflow {
            context: "signed fact dosage (i8)",
        };
        Ok(match *self {
            Self::Call(f) => {
                let dosage = i8::try_from(f.dosage).map_err(|_| overflow)?;
                WalRecord::CapsuleDelta {
                    slot: f.slot,
                    event: CapsuleDeltaEvent::AlleleCountDelta {
                        window,
                        allele_uid: f.allele_uid,
                        subject: f.subject,
                        modality: f.modality,
                        delta_ac: dosage.checked_mul(sign).ok_or(CoreError::IntegerOverflow {
                            context: "signed fact dosage (i8)",
                        })?,
                        delta_hom: if f.hom { sign } else { 0 },
                        phased: f.phased,
                        pass: f.pass,
                        gq: f.gq,
                        partition: partition_of(f.somatic),
                        somatic_vaf: f.somatic_vaf,
                        heteroplasmy: f.heteroplasmy,
                    },
                }
            }
            Self::Band(f) => WalRecord::CapsuleDelta {
                slot: SlotKind::Germline,
                event: CapsuleDeltaEvent::CallabilityBandDelta {
                    window,
                    subject: f.subject,
                    modality: f.modality,
                    start_0based: f.start_0based,
                    end_0based_excl: f.end_0based_excl,
                    band: f.band,
                    sign,
                },
            },
            Self::Star(f) => WalRecord::CapsuleDelta {
                slot: SlotKind::Germline,
                event: CapsuleDeltaEvent::SpanningDeletionDelta {
                    window,
                    subject: f.subject,
                    modality: f.modality,
                    start_0based: f.start_0based,
                    end_0based_excl: f.end_0based_excl,
                    is_hom: f.is_hom,
                    origin_allele: f.origin_allele,
                    sign,
                },
            },
            Self::Witness(f) => WalRecord::CapsuleDelta {
                slot: SlotKind::Germline,
                event: CapsuleDeltaEvent::SubthresholdWitnessDelta {
                    window,
                    subject: f.subject,
                    modality: f.modality,
                    witness: f.witness(),
                    sign,
                },
            },
            Self::Ploidy(f) => WalRecord::PloidyDelta {
                window,
                subject: f.subject,
                modality: f.modality,
                start_0based: f.start_0based,
                end_0based_excl: f.end_0based_excl,
                exception: copies_to_exception(f.copies)?,
                sign,
            },
        })
    }

    /// Decodes a fact-bearing `MemWAL` record into `(window, fact, sign)`.
    #[must_use]
    pub fn from_record(record: &WalRecord) -> Option<(WindowId, Self, i64)> {
        match record {
            WalRecord::CapsuleDelta { slot, event } => Some(from_event(*slot, event)),
            WalRecord::PloidyDelta {
                window,
                subject,
                modality,
                start_0based,
                end_0based_excl,
                exception,
                sign,
            } => Some((
                *window,
                Self::Ploidy(PloidyFact {
                    subject: *subject,
                    modality: *modality,
                    start_0based: *start_0based,
                    end_0based_excl: *end_0based_excl,
                    copies: exception.copy_count(),
                }),
                i64::from(sign.signum()),
            )),
            _ => None,
        }
    }
}

fn from_event(slot: SlotKind, event: &CapsuleDeltaEvent) -> (WindowId, Fact, i64) {
    match *event {
        CapsuleDeltaEvent::AlleleCountDelta {
            window,
            allele_uid,
            subject,
            modality,
            delta_ac,
            delta_hom,
            phased,
            pass,
            gq,
            partition,
            somatic_vaf,
            heteroplasmy,
        } => (
            window,
            Fact::Call(CallFact {
                allele_uid,
                subject,
                modality,
                slot,
                dosage: delta_ac.unsigned_abs(),
                hom: delta_hom != 0,
                phased,
                pass,
                gq,
                somatic: partition == PartitionKind::SomaticDisjoint,
                somatic_vaf,
                heteroplasmy,
            }),
            i64::from(delta_ac.signum()),
        ),
        CapsuleDeltaEvent::CallabilityBandDelta {
            window,
            subject,
            modality,
            start_0based,
            end_0based_excl,
            band,
            sign,
        } => (
            window,
            Fact::Band(BandFact {
                subject,
                modality,
                start_0based,
                end_0based_excl,
                band,
            }),
            i64::from(sign.signum()),
        ),
        CapsuleDeltaEvent::SpanningDeletionDelta {
            window,
            subject,
            modality,
            start_0based,
            end_0based_excl,
            is_hom,
            origin_allele,
            sign,
        } => (
            window,
            Fact::Star(StarFact {
                subject,
                modality,
                start_0based,
                end_0based_excl,
                is_hom,
                origin_allele,
            }),
            i64::from(sign.signum()),
        ),
        CapsuleDeltaEvent::SubthresholdWitnessDelta {
            window,
            subject,
            modality,
            witness,
            sign,
        } => (
            window,
            Fact::Witness(WitnessFact {
                subject,
                modality,
                allele_uid: witness.allele_uid,
                contig: witness.contig,
                pos_0based: witness.pos_0based,
                ad_alt: witness.ad_alt,
                dp: witness.dp,
                vaf_bps: witness.vaf_bps,
            }),
            i64::from(sign.signum()),
        ),
    }
}
