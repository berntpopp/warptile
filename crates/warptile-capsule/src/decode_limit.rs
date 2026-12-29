//! Limits on how much memory decoding a `.warp` contig group may use.
//!
//! [`crate::MAX_SECTION_BYTES`] bounds the *uncompressed payload* of a section, but payloads
//! reference shared tables: a few bytes per record can each expand into a full record plus a
//! copy of a long allele. The decoder therefore charges every record, interval, and copied
//! table entry against a [`DecodeBudget`] before allocating it.
//!
//! Default rule, documented in `docs/spec/warp-capsule-v1.md`. Two costs are tracked: the fixed
//! size of all records and intervals, and the bytes of copied table entries beyond
//! [`FREE_COPY_BYTES`] per copy. For each of them:
//!
//! - one group may use at most [`MAX_DECODED_GROUP_BYTES`] or [`MAX_COPIED_GROUP_BYTES`];
//! - all groups read by one call may together use at most [`DECODE_FLOOR_BYTES`] plus
//!   [`DECODE_RATIO`] or [`COPY_RATIO`] times the sum of their uncompressed payload lengths.
//!
//! The writer splits a group into several chunks until each satisfies the rule on its own, so
//! no capsule it produces needs the override in [`crate::CapsuleOpenOptions`].

use std::mem::size_of;

use warptile_core::{
    AllelePayload, CapsuleVariantRecord, CoreError, ExtTagValue, OrientedNodeStep,
    ReferenceBlockInterval, SpanningDeletionInterval, SubthresholdWitness,
};

use crate::format::CapsuleMode;
use crate::group::GroupInput;
use crate::quantized_phase::CallPhaseSet;

/// Maximum fixed-size record and interval memory of one contig group (`1 GiB`).
pub const MAX_DECODED_GROUP_BYTES: u64 = 1 << 30;
/// Maximum memory for copied table entries in one contig group (`256 MiB`).
pub const MAX_COPIED_GROUP_BYTES: u64 = 256 << 20;
/// Bytes always allowed per read call for each tracked cost (`32 MiB`).
pub const DECODE_FLOOR_BYTES: u64 = 32 << 20;
/// Fixed-size decoded bytes allowed per uncompressed payload byte.
pub const DECODE_RATIO: u64 = 512;
/// Copied table bytes allowed per uncompressed payload byte.
pub const COPY_RATIO: u64 = 32;
/// Bytes of each table copy that are not charged, so ordinary short alleles and `FILTER` lists
/// never count towards the limit.
pub const FREE_COPY_BYTES: u64 = 64;

fn as_u64(value: usize) -> u64 {
    u64::try_from(value).unwrap_or(u64::MAX)
}

fn times(count: usize, item_bytes: usize) -> u64 {
    as_u64(count).saturating_mul(as_u64(item_bytes))
}

/// Remaining allowance for one tracked cost.
#[derive(Debug)]
struct Allowance {
    per_group: u64,
    ratio: u64,
    pool: u64,
    group_left: u64,
}

impl Allowance {
    const fn new(per_group: u64, ratio: u64, pool: u64) -> Self {
        Self {
            per_group,
            ratio,
            pool,
            group_left: 0,
        }
    }

    fn begin_group(&mut self, payload_len: usize) {
        self.group_left = self.per_group;
        self.pool = self
            .pool
            .saturating_add(as_u64(payload_len).saturating_mul(self.ratio));
    }

    fn charge(&mut self, bytes: u64) -> Result<(), CoreError> {
        match (
            self.group_left.checked_sub(bytes),
            self.pool.checked_sub(bytes),
        ) {
            (Some(group_left), Some(pool)) => {
                self.group_left = group_left;
                self.pool = pool;
                Ok(())
            }
            _ => Err(CoreError::Codec(format!(
                "contig group exceeds the decode memory limit ({} bytes per group, {}x its \
                 payload); raise CapsuleOpenOptions::max_decoded_group_bytes if the capsule is \
                 trusted",
                self.per_group, self.ratio
            ))),
        }
    }
}

/// Remaining decode allowance of one read call.
#[derive(Debug)]
pub(crate) struct DecodeBudget {
    fixed: Allowance,
    copied: Allowance,
}

impl DecodeBudget {
    /// Creates the default budget, or a limit of exactly `override_bytes` per group and cost.
    pub(crate) const fn new(override_bytes: Option<u64>) -> Self {
        match override_bytes {
            Some(limit) => Self {
                fixed: Allowance::new(limit, DECODE_RATIO, u64::MAX),
                copied: Allowance::new(limit, COPY_RATIO, u64::MAX),
            },
            None => Self {
                fixed: Allowance::new(MAX_DECODED_GROUP_BYTES, DECODE_RATIO, DECODE_FLOOR_BYTES),
                copied: Allowance::new(MAX_COPIED_GROUP_BYTES, COPY_RATIO, DECODE_FLOOR_BYTES),
            },
        }
    }

    /// Starts a group whose uncompressed payload is `payload_len` bytes long.
    pub(crate) fn begin_group(&mut self, payload_len: usize) {
        self.fixed.begin_group(payload_len);
        self.copied.begin_group(payload_len);
    }

    /// Charges the fixed-size part of every record and interval declared by a group header.
    pub(crate) fn charge_counts(
        &mut self,
        records: usize,
        ref_blocks: usize,
        spanning: usize,
        witnesses: usize,
    ) -> Result<(), CoreError> {
        self.fixed
            .charge(counts_bytes(records, ref_blocks, spanning, witnesses))
    }

    /// Charges one copy of an interned allele payload.
    pub(crate) fn charge_payload(&mut self, payload: &AllelePayload) -> Result<(), CoreError> {
        self.copied.charge(charged_copy(payload_bytes(payload)))
    }

    /// Charges one copy of a phase set name of `len` bytes.
    pub(crate) fn charge_name(&mut self, len: usize) -> Result<(), CoreError> {
        self.copied.charge(charged_copy(as_u64(len)))
    }

    /// Charges one copy of an interned `FILTER` list.
    pub(crate) fn charge_filter(&mut self, filter: &[String]) -> Result<(), CoreError> {
        self.copied.charge(charged_copy(filter_bytes(filter)))
    }

    /// Charges exact copied bytes of interned columnar tag tables, shared blocks, and tags
    /// without subtracting [`FREE_COPY_BYTES`] per tag (prevents tiny-tag amplification, H-1).
    pub(crate) fn charge_copied_exact(&mut self, bytes: u64) -> Result<(), CoreError> {
        self.copied.charge(bytes)
    }
}

/// Heap + inline memory charged for one interned string entry (`key` or `str_table` element).
#[must_use]
pub(crate) fn interned_str_bytes(s: &str) -> u64 {
    as_u64(size_of::<String>()).saturating_add(as_u64(s.len()))
}

/// Heap + inline memory charged for one decoded `(key, ExtTagValue)` entry (H-1/H-2).
#[must_use]
pub(crate) fn tag_mem_bytes(key: &str, val: &ExtTagValue) -> u64 {
    let base = as_u64(size_of::<(String, ExtTagValue)>()).saturating_add(as_u64(key.len()));
    let extra = match val {
        ExtTagValue::Str(s) => as_u64(s.len()),
        ExtTagValue::IntVec(v) => as_u64(v.len()).saturating_mul(8),
        ExtTagValue::FloatVec(v) => as_u64(v.len()).saturating_mul(4),
        ExtTagValue::Flag | ExtTagValue::Int(_) | ExtTagValue::Float(_) => 0,
    };
    base.saturating_add(extra)
}

const fn charged_copy(bytes: u64) -> u64 {
    bytes.saturating_sub(FREE_COPY_BYTES)
}

fn counts_bytes(records: usize, ref_blocks: usize, spanning: usize, witnesses: usize) -> u64 {
    times(records, size_of::<CapsuleVariantRecord>())
        .saturating_add(times(ref_blocks, size_of::<ReferenceBlockInterval>()))
        .saturating_add(times(spanning, size_of::<SpanningDeletionInterval>()))
        .saturating_add(times(witnesses, size_of::<SubthresholdWitness>()))
}

fn payload_bytes(payload: &AllelePayload) -> u64 {
    match payload {
        AllelePayload::LinearAlt {
            ref_bases,
            alt_bases,
        } => as_u64(ref_bases.len()).saturating_add(as_u64(alt_bases.len())),
        AllelePayload::GraphWalk { steps } => times(steps.len(), size_of::<OrientedNodeStep>()),
        AllelePayload::NovelAssemblySeq { inline_preview, .. } => as_u64(inline_preview.len()),
        AllelePayload::StructuralClaim { .. } => 0,
        AllelePayload::RepeatDiplotype {
            repeat_unit_counts,
            star_allele_tag,
        } => times(repeat_unit_counts.len(), size_of::<u16>())
            .saturating_add(as_u64(star_allele_tag.as_ref().map_or(0, String::len))),
    }
}

fn filter_bytes(filter: &[String]) -> u64 {
    filter.iter().fold(0, |sum, name| {
        sum.saturating_add(as_u64(size_of::<String>()))
            .saturating_add(as_u64(name.len()))
    })
}

/// Returns `true` if encoding a `LosslessClinical` group with `LFLAG_COLUMNAR_EXT_TAGS` (whose
/// total decoded tag/table/shared-block copies equal `columnar_tag_bytes`) stays within the
/// default `COPY_RATIO` and `MAX_COPIED_GROUP_BYTES` limits for a group of at least
/// `payload_len_lower_bound` bytes (H-2).
pub(crate) fn fits_columnar_ext_tags(
    input: &GroupInput<'_>,
    payload_len_lower_bound: usize,
    columnar_tag_bytes: u64,
) -> bool {
    let mut copied = columnar_tag_bytes;
    for rec in &input.records {
        copied = copied.saturating_add(charged_copy(payload_bytes(&rec.payload)));
        copied = copied.saturating_add(charged_copy(filter_bytes(&rec.filter)));
    }
    let limit = as_u64(payload_len_lower_bound)
        .saturating_mul(COPY_RATIO)
        .min(MAX_COPIED_GROUP_BYTES);
    copied <= limit
}

/// Returns `true` if a group encoded into `payload_len` bytes stays within the default rule
/// without using the shared [`DECODE_FLOOR_BYTES`] allowance.
pub(crate) fn fits_default_limits(
    input: &GroupInput<'_>,
    mode: CapsuleMode,
    payload_len: usize,
) -> bool {
    let fixed = counts_bytes(
        input.records.len(),
        input.ref_blocks.len(),
        input.spanning.len(),
        input.witnesses.len(),
    );
    let mut copied = 0_u64;
    for rec in &input.records {
        copied = copied.saturating_add(charged_copy(payload_bytes(&rec.payload)));
        let text = match mode {
            CapsuleMode::LosslessClinical => filter_bytes(&rec.filter),
            CapsuleMode::QuantizedBiobank => as_u64(CallPhaseSet::name_len(rec)),
        };
        copied = copied.saturating_add(charged_copy(text));
    }
    let within = |cost: u64, ratio: u64, cap: u64| {
        cost <= as_u64(payload_len).saturating_mul(ratio).min(cap)
    };
    within(fixed, DECODE_RATIO, MAX_DECODED_GROUP_BYTES)
        && within(copied, COPY_RATIO, MAX_COPIED_GROUP_BYTES)
}
