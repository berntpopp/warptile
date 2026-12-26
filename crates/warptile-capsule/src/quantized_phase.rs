//! Phase sets of quantized calls.
//!
//! Neighbouring calls of a person mostly share a phase set, so runs of calls are stored. Two lists
//! of runs follow each other: one over the phased calls, and one over the calls `0/1` and `1/0`,
//! which a read-backed caller (`PGT` and `PID` of GATK) can have phased without saying so in `GT`.

use serde::{Deserialize, Serialize};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CapsuleVariantRecord, CoreError, ExtTagValue, PhaseInfo};

use crate::decode_limit::DecodeBudget;
use crate::quantize::{GT_FLAG_OTHER_ALT, GT_FLAG_PHASED, PackedQuality};
use crate::wire_ext::{
    get_bytes, get_delta, get_str, get_u32_list, len_u64, put_bytes, put_delta, put_str,
    put_u32_list,
};

/// Tag of a `PS` that is not a number.
const TAG_PS: &str = "FORMAT:PS";
/// Tag of the haplotypes within a [`TAG_PID`] group.
const TAG_PGT: &str = "FORMAT:PGT";
/// Tag of the group of calls that share reads.
const TAG_PID: &str = "FORMAT:PID";
/// Longer names are not kept.
const MAX_NAME_LEN: usize = 255;
/// Longer `PSL` and `PSO` lists are not kept.
const MAX_LIST_LEN: usize = 8;

/// What a run of calls has in common. The low three bits of a run head.
const KIND_NONE: u64 = 0;
const KIND_NUMBER: u64 = 1;
const KIND_NAME: u64 = 2;
const KIND_LISTS: u64 = 3;
/// A `PID` that starts with a position, as in `1234_A_G`.
const KIND_GROUP_AT: u64 = 4;
const KIND_GROUP: u64 = 5;

/// Phase set of a call.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum CallPhaseSet {
    /// `PS`
    Number(u32),
    /// `PS` that is not a number.
    Name(String),
    /// `PSL` and `PSO`
    Lists {
        /// `PSL`
        psl: Vec<u32>,
        /// `PSO`
        pso: Vec<u32>,
    },
    /// `PID`, for calls without `PS`.
    Group {
        /// `PID`
        id: String,
        /// Whether `PGT` is `1|0`, not `0|1`. Not there if `GT` is phased and tells the same.
        is_first: Option<bool>,
    },
}

/// Whether `key` is a tag with a phase set.
pub(crate) fn is_phase_tag(key: &str) -> bool {
    [TAG_PS, TAG_PGT, TAG_PID].contains(&key)
}

fn text_tag<'r>(record: &'r CapsuleVariantRecord, tag: &str) -> Option<&'r str> {
    record.ext_tags.iter().find_map(|(key, value)| match value {
        ExtTagValue::Str(text) if key == tag => Some(text.as_str()),
        _ => None,
    })
}

/// Whether a call can have a [`CallPhaseSet::Group`]: heterozygous, and `REF` on the other copy.
const fn is_plain_het(gt_byte: u8) -> bool {
    matches!(gt_byte & 0x0F, 1 | 3) && gt_byte & GT_FLAG_OTHER_ALT == 0
}

impl CallPhaseSet {
    /// The phase set of `record`, whose packed form is `quality`.
    pub(crate) fn of(record: &CapsuleVariantRecord, quality: PackedQuality) -> Option<Self> {
        let name = |tag| text_tag(record, tag).filter(|name| name.len() <= MAX_NAME_LEN);
        let group = |is_first| {
            name(TAG_PID).map(|id| Self::Group {
                id: id.to_owned(),
                is_first,
            })
        };
        if quality.phased {
            if let Some(set) = record.phase.phase_set {
                return Some(Self::Number(set));
            }
            let PhaseInfo { psl, pso, .. } = &record.phase;
            if !psl.is_empty() && psl.len().max(pso.len()) <= MAX_LIST_LEN {
                let (psl, pso) = (psl.clone(), pso.clone());
                return Some(Self::Lists { psl, pso });
            }
            let name = name(TAG_PS).map(|name| Self::Name(name.to_owned()));
            return name.or_else(|| group(None));
        }
        let [.., gt_byte] = quality.to_bytes();
        let is_first = match text_tag(record, TAG_PGT)? {
            "0|1" => false,
            "1|0" => true,
            _ => return None,
        };
        group(Some(is_first)).filter(|_| is_plain_het(gt_byte))
    }

    /// Adds the phase set to `phase` or `tags` of a record as ingest does.
    pub(crate) fn add_to(&self, phase: &mut PhaseInfo, tags: &mut Vec<(String, ExtTagValue)>) {
        let mut tag = |key: &str, text: &str| {
            let value = ExtTagValue::Str(text.to_owned());
            tags.push((key.to_owned(), value));
        };
        match self {
            Self::Number(set) => phase.phase_set = Some(*set),
            Self::Name(name) => tag(TAG_PS, name),
            Self::Lists { psl, pso } => {
                phase.psl.clone_from(psl);
                phase.pso.clone_from(pso);
            }
            Self::Group { id, is_first } => {
                if let Some(is_first) = is_first {
                    tag(TAG_PGT, if *is_first { "1|0" } else { "0|1" });
                }
                tag(TAG_PID, id);
            }
        }
    }

    /// Whether both calls can be in one run.
    fn is_same_set(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Group { id: a, .. }, Self::Group { id: b, .. }) => a == b,
            _ => self == other,
        }
    }

    const fn is_first(&self) -> bool {
        matches!(
            self,
            Self::Group {
                is_first: Some(true),
                ..
            }
        )
    }

    /// Length of the longest name that [`Self::of`] can take from `record`.
    pub(crate) fn name_len(record: &CapsuleVariantRecord) -> usize {
        let names = [TAG_PS, TAG_PID].into_iter();
        names
            .filter_map(|tag| text_tag(record, tag))
            .map(|name| name.len().min(MAX_NAME_LEN))
            .max()
            .unwrap_or(0)
    }
}

/// Which of the two lists of runs a call belongs to.
const fn is_in_list(gt_byte: u8, phased: bool) -> bool {
    if phased {
        gt_byte & GT_FLAG_PHASED != 0
    } else {
        gt_byte & GT_FLAG_PHASED == 0 && is_plain_het(gt_byte)
    }
}

/// Splits a `PID` such as `1234_A_G` into the position and the rest.
fn split_group(id: &str) -> Option<(u32, &str)> {
    let (digits, rest) = id.split_at(id.find(|c: char| !c.is_ascii_digit())?);
    let pos: u32 = digits.parse().ok()?;
    (pos.to_string() == digits).then_some((pos, rest))
}

/// Writes the value of a run and returns its kind. `pos` is the position of the first call.
fn put_value(w: &mut WireWriter, set: &CallPhaseSet, pos: u32) -> Result<u64, CoreError> {
    Ok(match set {
        CallPhaseSet::Number(number) => {
            put_delta(w, pos, *number);
            KIND_NUMBER
        }
        CallPhaseSet::Name(name) => {
            put_str(w, name)?;
            KIND_NAME
        }
        CallPhaseSet::Lists { psl, pso } => {
            put_u32_list(w, psl)?;
            put_u32_list(w, pso)?;
            KIND_LISTS
        }
        CallPhaseSet::Group { id, .. } => {
            if let Some((named_pos, rest)) = split_group(id) {
                put_delta(w, pos, named_pos);
                put_str(w, rest)?;
                KIND_GROUP_AT
            } else {
                put_str(w, id)?;
                KIND_GROUP
            }
        }
    })
}

fn get_value(cur: &mut WireCursor<'_>, kind: u64, pos: u32) -> Result<CallPhaseSet, CoreError> {
    let group = |id| CallPhaseSet::Group { id, is_first: None };
    let set = match kind {
        KIND_NUMBER => CallPhaseSet::Number(get_delta(cur, pos)?),
        KIND_NAME => CallPhaseSet::Name(get_str(cur)?),
        KIND_LISTS => CallPhaseSet::Lists {
            psl: get_u32_list(cur)?,
            pso: get_u32_list(cur)?,
        },
        KIND_GROUP_AT => {
            let named_pos = get_delta(cur, pos)?;
            group(format!("{named_pos}{}", get_str(cur)?))
        }
        KIND_GROUP => group(get_str(cur)?),
        _ => return Err(CoreError::Codec(format!("unknown phase set kind {kind}"))),
    };
    let is_short = match &set {
        CallPhaseSet::Number(_) => true,
        CallPhaseSet::Name(name) | CallPhaseSet::Group { id: name, .. } => {
            name.len() <= MAX_NAME_LEN
        }
        CallPhaseSet::Lists { psl, pso } => psl.len().max(pso.len()) <= MAX_LIST_LEN,
    };
    if is_short {
        Ok(set)
    } else {
        Err(CoreError::Codec("too long phase set".to_owned()))
    }
}

/// Writes the phase sets of all calls, given with their genotype bytes and `VCF` positions.
pub(crate) fn encode_phase_sets(
    w: &mut WireWriter,
    gt_bytes: &[u8],
    positions: &[u32],
    sets: &[Option<CallPhaseSet>],
) -> Result<(), CoreError> {
    let calls = || gt_bytes.iter().zip(positions).zip(sets);
    for phased in [true, false] {
        let listed: Vec<_> = calls()
            .filter(|((gt, _), _)| is_in_list(**gt, phased))
            .map(|((_, pos), set)| (*pos, set.as_ref()))
            .collect();
        let (mut heads, mut values) = (WireWriter::new(), WireWriter::new());
        // The calls after the last phase set are left out.
        let len = listed.iter().rposition(|(_, set)| set.is_some());
        let listed = listed.get(..len.map_or(0, |i| i.saturating_add(1)));
        let runs = listed
            .unwrap_or_default()
            .chunk_by(|(_, a), (_, b)| match (a, b) {
                (Some(a), Some(b)) => a.is_same_set(b),
                (a, b) => a.is_none() && b.is_none(),
            });
        for run in runs {
            let kind = match run.first() {
                Some((pos, Some(set))) => put_value(&mut values, set, *pos)?,
                _ => KIND_NONE,
            };
            heads.write_varint_u64((len_u64(run.len())? << 3) | kind);
            if !phased && kind != KIND_NONE {
                let is_first =
                    |set: &Option<&CallPhaseSet>| set.is_some_and(CallPhaseSet::is_first);
                for eight in run.chunks(8) {
                    let bits = eight.iter().rev();
                    values.write_u8(
                        bits.fold(0, |byte, (_, set)| (byte << 1) | u8::from(is_first(set))),
                    );
                }
            }
        }
        put_bytes(w, heads.as_slice())?;
        put_bytes(w, values.as_slice())?;
    }
    Ok(())
}

/// Reads what [`encode_phase_sets`] writes, and gives `each` the index and phase set of the calls
/// that are `wanted`.
pub(crate) fn decode_phase_sets(
    cur: &mut WireCursor<'_>,
    gt_bytes: &[u8],
    positions: &[u32],
    budget: &mut DecodeBudget,
    wanted: impl Fn(usize) -> bool,
    mut each: impl FnMut(usize, CallPhaseSet),
) -> Result<(), CoreError> {
    for phased in [true, false] {
        let mut heads = WireCursor::new(get_bytes(cur)?);
        let mut values = WireCursor::new(get_bytes(cur)?);
        let calls = gt_bytes.iter().zip(positions).enumerate();
        let mut calls = calls.filter(|(_, (gt, _))| is_in_list(**gt, phased));
        while !heads.is_eof() {
            let head = heads.read_varint_u64()?;
            let (mut left, kind) = (head >> 3, head & 7);
            let mut run = std::iter::from_fn(|| {
                left = left.checked_sub(1)?;
                Some(calls.next())
            });
            let none_left = || CoreError::Codec("phase set of no call".to_owned());
            let (first, (_, pos)) = run.next().flatten().ok_or_else(none_left)?;
            if kind == KIND_NONE {
                for call in run {
                    call.ok_or_else(none_left)?;
                }
                continue;
            }
            let mut set = get_value(&mut values, kind, *pos)?;
            let mut bits = 0_u8;
            let rest = run.map(|call| call.map(|(idx, _)| idx));
            for (nth, idx) in std::iter::once(Some(first)).chain(rest).enumerate() {
                let idx = idx.ok_or_else(none_left)?;
                if !phased && nth.is_multiple_of(8) {
                    bits = values.read_u8()?;
                }
                if let CallPhaseSet::Group { is_first, .. } = &mut set {
                    *is_first = (!phased).then_some(bits & 1 != 0);
                }
                bits >>= 1;
                if wanted(idx) {
                    if let CallPhaseSet::Name(name) | CallPhaseSet::Group { id: name, .. } = &set {
                        budget.charge_name(name.len())?;
                    }
                    each(idx, set.clone());
                }
            }
        }
        if !values.is_eof() {
            return Err(CoreError::Codec("trailing phase set bytes".to_owned()));
        }
    }
    Ok(())
}
