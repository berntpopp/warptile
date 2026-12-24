//! Window-scoped logical facts, coordinate decoders, and `MemWAL` event conversion.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_capsule::GRAPH_CONTIG;
use warptile_core::{
    AlleleUid, CallabilityBand, CapsuleDeltaEvent, CapsuleVariantRecord, ContigId, CoreError,
    GlobalSubjectId, LocusAnchor, LogHeteroplasmy, LogMicroVaf, ModalitySlot, PartitionKind,
    PloidyException, SubthresholdWitness, WINDOW_SIZE_BP, WindowId,
};

use crate::deletion_vectors::StripeMvccVector;
pub use crate::facts_differ::derive_callset_facts;
pub use crate::facts_star::{explicit_star_origin, is_explicit_star};
use crate::memwal::{WalEntry, WalRecord};

/// Window size in base pairs (`64 kb`).
pub const WINDOW_BP: u32 = WINDOW_SIZE_BP;

/// Maximum `window_idx` used for `GRAPH_CONTIG` snarl windows (reserves `u32::MAX` for `CATALOG_WINDOW`).
pub(crate) const MAX_GRAPH_WINDOW_IDX: u32 = u32::MAX - 1;

/// Returns `true` if half-open `[start, end)` contains `pos`.
#[must_use]
pub const fn covers(start: u32, end: u32, pos: u32) -> bool {
    start <= pos && pos < end
}

/// Splits half-open `[start, end)` on `contig` at `64 kb` window boundaries.
///
/// # Errors
/// Returns [`CoreError::InvalidInterval`] if `start >= end`.
pub fn split_by_window(
    contig: ContigId,
    start: u32,
    end: u32,
) -> Result<Vec<(WindowId, u32, u32)>, CoreError> {
    if start >= end {
        return Err(CoreError::InvalidInterval { start, end });
    }
    warptile_capsule::clip_to_windows(contig, start, end)
}

/// Decodes the linear `(contig, start, span)` locus embedded in an [`AlleleUid`] sort key.
///
/// Returns `None` for graph-snarl alleles.
#[must_use]
pub fn allele_linear_locus(uid: &AlleleUid) -> Option<(ContigId, u32, u32)> {
    let key = &uid.anchor_sort_key;
    let be_u16 = |r: std::ops::Range<usize>| -> Option<u16> {
        Some(u16::from_be_bytes(key.get(r)?.try_into().ok()?))
    };
    let be_u32 = |r: std::ops::Range<usize>| -> Option<u32> {
        Some(u32::from_be_bytes(key.get(r)?.try_into().ok()?))
    };
    match key.first()? {
        1 => Some((ContigId(be_u16(1..3)?), be_u32(4..8)?, be_u32(8..12)?)),
        3 => {
            let start = be_u32(3..7)?;
            let end = be_u32(7..11)?;
            Some((ContigId(be_u16(1..3)?), start, end.checked_sub(start)?))
        }
        _ => None,
    }
}

/// Decodes the `start_node_id` of a pangenome `GraphSnarl` [`AlleleUid`], if tag `== 2`.
#[must_use]
pub fn allele_graph_snarl_node(uid: &AlleleUid) -> Option<u64> {
    let key = &uid.anchor_sort_key;
    if key.first().copied() != Some(2) {
        return None;
    }
    Some(u64::from_be_bytes(key.get(2..10)?.try_into().ok()?))
}

/// Maps a pangenome `start_node_id` onto a `GRAPH_CONTIG` window (disjoint from `CATALOG_WINDOW`)
/// and a window-enclosed pseudo-coordinate for `.wtl` `SoA` indexing.
#[must_use]
pub fn graph_snarl_window_pos(start_node_id: u64) -> (WindowId, u32) {
    let raw_win = start_node_id / u64::from(WINDOW_SIZE_BP);
    let window_idx = u32::try_from(raw_win)
        .unwrap_or(MAX_GRAPH_WINDOW_IDX)
        .min(MAX_GRAPH_WINDOW_IDX);
    let win = WindowId {
        contig: GRAPH_CONTIG,
        window_idx,
    };
    let rem = u32::try_from(start_node_id % u64::from(WINDOW_SIZE_BP)).unwrap_or(0);
    let base = u32::try_from(win.start_pos_0based()).unwrap_or(0);
    (win, base.saturating_add(rem))
}

/// Contig and coordinate under which tiles index an allele: its linear anchor, or the
/// pseudo-coordinate of its graph snarl.
#[must_use]
pub(crate) fn allele_scan_locus(uid: &AlleleUid) -> Option<(ContigId, u32)> {
    if let Some((contig, pos, _)) = allele_linear_locus(uid) {
        return Some((contig, pos));
    }
    let (window, pos) = graph_snarl_window_pos(allele_graph_snarl_node(uid)?);
    Some((window.contig, pos))
}

/// Linear `(contig, start, span)` of a record anchor (`None` for graph snarls).
#[must_use]
pub const fn record_locus(record: &CapsuleVariantRecord) -> Option<(ContigId, u32, u32)> {
    match record.anchor {
        LocusAnchor::Linear {
            contig,
            pos_0based,
            ref_len,
        } => Some((contig, pos_0based, ref_len)),
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            end_0based,
            ..
        } => Some((
            contig,
            start_0based,
            end_0based.saturating_sub(start_0based),
        )),
        LocusAnchor::GraphSnarl { .. } => None,
    }
}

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

/// Alternate-allele or fractional-signal (`somatic_vaf` / `heteroplasmy`) call fact.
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
    /// Alternate dosage (`0` for `GT=0/0` or `./.` somatic/heteroplasmy observations).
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

/// One logical fact in a `(WindowId, SubjectStripeId)` shard.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum Fact {
    /// Alternate-allele or fractional call.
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

pub(crate) fn copies_to_exception(copies: u8) -> Result<PloidyException, CoreError> {
    match copies {
        0 => Ok(PloidyException::ZeroCopy),
        1 => Ok(PloidyException::Haploid),
        2 => Ok(PloidyException::Diploid),
        other => Err(CoreError::Codec(format!(
            "invalid ploidy copy count {other}"
        ))),
    }
}

const fn partition_of(somatic: bool) -> PartitionKind {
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

    /// Encodes `sign * fact` (`sign` in `{-1, +1}`) in `window` as a `MemWAL` record.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if a signed dosage does not fit `i8`.
    pub fn to_record(&self, window: WindowId, sign: i8) -> Result<WalRecord, CoreError> {
        let overflow = || CoreError::IntegerOverflow {
            context: "signed fact dosage (i8)",
        };
        Ok(match *self {
            Self::Call(f) => {
                let dosage = i8::try_from(f.dosage).map_err(|_| overflow())?;
                WalRecord::CapsuleDelta {
                    slot: f.slot,
                    sign,
                    event: CapsuleDeltaEvent::AlleleCountDelta {
                        window,
                        allele_uid: f.allele_uid,
                        subject: f.subject,
                        modality: f.modality,
                        delta_ac: dosage.checked_mul(sign).ok_or_else(overflow)?,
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
                sign,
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
                sign,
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
                sign,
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
            WalRecord::CapsuleDelta { slot, sign, event } => Some(from_event(*slot, *sign, event)),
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

#[expect(
    clippy::too_many_lines,
    reason = "exhaustive 4-variant CapsuleDeltaEvent match"
)]
pub(crate) fn from_event(
    slot: SlotKind,
    explicit_sign: i8,
    event: &CapsuleDeltaEvent,
) -> (WindowId, Fact, i64) {
    match *event {
        CapsuleDeltaEvent::AlleleCountDelta {
            mut window,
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
        } => {
            if window.contig == GRAPH_CONTIG && window.window_idx == u32::MAX {
                window.window_idx = MAX_GRAPH_WINDOW_IDX;
            }
            let effective_sign = if explicit_sign != 0 {
                explicit_sign.signum()
            } else if delta_ac != 0 {
                delta_ac.signum()
            } else {
                delta_hom.signum()
            };
            (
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
                    somatic: slot == SlotKind::Somatic
                        || partition == PartitionKind::SomaticDisjoint,
                    somatic_vaf,
                    heteroplasmy,
                }),
                i64::from(effective_sign),
            )
        }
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

/// Adds `sign` to the count of `fact`, removing zero counts.
pub fn apply_fact_delta(counts: &mut BTreeMap<Fact, i64>, fact: Fact, sign: i64) {
    let entry = counts.entry(fact).or_insert(0);
    *entry = entry.saturating_add(sign);
    if *entry == 0 {
        counts.remove(&fact);
    }
}

/// Folds `base` counts with the fact-bearing `wal` entries of `window`.
#[must_use]
pub fn fold_counts<'a>(
    base: Option<&BTreeMap<Fact, i64>>,
    window: WindowId,
    wal: impl Iterator<Item = &'a WalEntry>,
) -> BTreeMap<Fact, i64> {
    let mut counts = base.cloned().unwrap_or_default();
    for entry in wal {
        if let Some((w, fact, sign)) = Fact::from_record(&entry.record)
            && w == window
        {
            apply_fact_delta(&mut counts, fact, sign);
        }
    }
    counts
}

/// Folds distinct `base` facts with the fact-bearing `wal` entries of `window`, returning the facts
/// with a positive count in ascending order.
pub(crate) fn fold_facts<'a>(
    base: Vec<Fact>,
    window: WindowId,
    wal: impl Iterator<Item = &'a WalEntry>,
) -> Vec<Fact> {
    let mut signed: Vec<(Fact, i64)> = base.into_iter().map(|f| (f, 1)).collect();
    signed.extend(wal.filter_map(|entry| {
        let (w, fact, sign) = Fact::from_record(&entry.record)?;
        (w == window).then_some((fact, sign))
    }));
    signed.sort_unstable_by_key(|&(fact, _)| fact);
    signed
        .chunk_by(|a, b| a.0 == b.0)
        .filter(|run| run.iter().map(|(_, sign)| sign).sum::<i64>() > 0)
        .filter_map(|run| run.first().map(|(fact, _)| *fact))
        .collect()
}

/// Returns `true` if `fact` is visible under the stripe MVCC vector.
#[must_use]
pub fn is_fact_live(fact: &Fact, vector: Option<&StripeMvccVector>) -> bool {
    let Some(vector) = vector else {
        return false;
    };
    let local = fact.subject().local_id();
    if vector.is_tombstoned(local) {
        return false;
    }
    match fact.slot() {
        SlotKind::Germline => vector.is_active(local, fact.modality()),
        SlotKind::Somatic => true,
    }
}

/// Effective live facts: positive folded count and visible under `vector`.
#[must_use]
pub fn live_facts(counts: &BTreeMap<Fact, i64>, vector: Option<&StripeMvccVector>) -> Vec<Fact> {
    counts
        .iter()
        .filter(|(f, c)| **c > 0 && is_fact_live(f, vector))
        .map(|(f, _)| *f)
        .collect()
}
