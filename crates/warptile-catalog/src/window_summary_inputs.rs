//! What a stored window summary depends on.

use sha2::{Digest as _, Sha256};
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::wire::WireWriter;
use warptile_core::{
    AssayScope, ContigPloidyKind, CoreError, ModalitySlot, PrecedenceOrder, SexKaryotype,
    SubjectStripeId, WindowId,
};

use crate::facts::Fact;
use crate::frame::{len_u64, sha256_bytes};
use crate::memwal::WalEntry;
use crate::query::{QueryContext, StripeSubjectSets};
use crate::query_bits::Bits;
use crate::query_overlay::wal_subjects;

/// Version of the genotype evaluation. Increase it whenever a count or statistic changes for the
/// same stored data; summaries of other versions are ignored. The magic changes instead if the
/// reader can correct a summary by itself.
const EVALUATION_VERSION: u32 = 3;
/// Uncompacted records of a window and stripe up to which a summary may apply. Deleting or
/// replacing a callset leaves far fewer; checking many takes longer than it saves.
const MAX_WAL_RECORDS: usize = 1 << 14;

/// The subjects registered in one stripe when the summary was written, as a bit mask. Subjects
/// registered later have no data in the summarized tiles.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct StripeSubjects {
    pub(crate) stripe: SubjectStripeId,
    pub(crate) words: Vec<u64>,
}

impl StripeSubjects {
    pub(crate) fn contains(&self, local: u16) -> bool {
        let word = self.words.get(usize::from(local >> 6));
        word.is_some_and(|w| w >> (local & 63) & 1 == 1)
    }
}

/// What the counts of a window depend on.
#[derive(Default)]
pub(crate) struct InputsNow {
    /// Digest of everything except `later`; `None` if a summary cannot apply.
    pub(crate) digest: Option<[u8; 32]>,
    /// Subjects with uncompacted data that were registered after the summary was written.
    pub(crate) later: StripeSubjectSets,
}

/// Digest of everything that the counts of `window` depend on, for a scan of `modalities` with
/// `order`, apart from the data of subjects that are not in `subjects`. Such data must not be
/// compacted. There is no digest if `subjects` have much uncompacted data or lack a stripe.
pub(crate) fn inputs_digest(
    ctx: QueryContext<'_>,
    window: WindowId,
    order: PrecedenceOrder,
    modalities: u8,
    subjects: &[StripeSubjects],
) -> Result<InputsNow, CoreError> {
    let mut later = StripeSubjectSets::new();
    let mut w = WireWriter::with_capacity(1024);
    let has_sex = write_window_inputs(&mut w, ctx, window, order, modalities)?;
    let mut subjects = subjects.iter();
    for stripe in ctx.stripes_in_window(window) {
        let tile = ctx.partitions.tile_stripe_ref(window, stripe);
        let known = subjects.as_slice().first().filter(|s| s.stripe == stripe);
        let entries = ctx.wal.entries(window, stripe);
        let Some(known) = known else {
            if tile.is_some() {
                return Ok(InputsNow::default());
            }
            let added = wal_subjects(window, entries);
            if !added.is_empty() {
                later.insert(stripe, added);
            }
            continue;
        };
        subjects.next();
        let (Some(vector), Some(tile)) = (ctx.vectors.get(&stripe), tile) else {
            return Ok(InputsNow::default());
        };
        w.write_u32(stripe.0);
        w.write_str_u32(&tile.data_key())?;
        if ctx.wal.has_entries(window, stripe) {
            let Some((records, added)) = wal_digest(window, entries, modalities, known)? else {
                return Ok(InputsNow::default());
            };
            if let Some(records) = records {
                w.write_raw(&records);
            }
            if !added.is_empty() {
                later.insert(stripe, added);
            }
        }
        for modality in ModalitySlot::ALL {
            let active = vector.effective_active(modality);
            let active = Bits::from_bitmap(known.words.len(), &active);
            for (&now, &then) in active.as_words().iter().zip(&known.words) {
                w.write_u64(now & then);
            }
        }
        if has_sex && let Some(karyotypes) = ctx.partitions.stripe_karyotypes(stripe)? {
            for (local, karyotype) in karyotypes.iter() {
                if known.contains(local.0) {
                    w.write_u16(local.0);
                    w.write_u8(karyotype_code(karyotype));
                }
            }
        }
    }
    if subjects.next().is_some() {
        return Ok(InputsNow::default());
    }
    Ok(InputsNow {
        digest: Some(sha256_bytes(w.as_slice())),
        later,
    })
}

/// Digest of what the counts of all subjects of `window` depend on.
pub(crate) fn window_digest(
    ctx: QueryContext<'_>,
    window: WindowId,
    order: PrecedenceOrder,
    modalities: u8,
) -> Result<[u8; 32], CoreError> {
    let mut w = WireWriter::with_capacity(256);
    write_window_inputs(&mut w, ctx, window, order, modalities)?;
    Ok(sha256_bytes(w.as_slice()))
}

/// Writes what the counts of all subjects of `window` depend on. Tells whether these also depend on
/// karyotypes.
fn write_window_inputs(
    w: &mut WireWriter,
    ctx: QueryContext<'_>,
    window: WindowId,
    order: PrecedenceOrder,
    modalities: u8,
) -> Result<bool, CoreError> {
    w.write_u32(EVALUATION_VERSION);
    w.write_u16(window.contig.0);
    w.write_u32(window.window_idx);
    w.write_u8(ctx.policy.min_ref_band as u8);
    w.write_u32(ctx.policy.min_dp);
    let (kind, sex_regions) = match ctx.manifest.contig_kind(window.contig) {
        ContigPloidyKind::Autosome => (0, None),
        ContigPloidyKind::ChrX => (1, Some(&ctx.manifest.par.x_par)),
        ContigPloidyKind::ChrY => (2, Some(&ctx.manifest.par.y_par)),
        ContigPloidyKind::Mitochondrial => (3, None),
    };
    w.write_u8(kind);
    write_intervals(w, sex_regions.into_iter().flatten().copied())?;
    for modality in order.0 {
        if modalities & modality.bit() != 0 {
            write_modality_filters(w, ctx, window, modality)?;
        }
    }
    Ok(sex_regions.is_some())
}

/// Subjects of a stripe without a tile in `window` that have uncompacted data there.
pub(crate) fn unknown_wal_subjects(
    ctx: QueryContext<'_>,
    window: WindowId,
    stripe: SubjectStripeId,
) -> Bitmap {
    wal_subjects(window, ctx.wal.entries(window, stripe))
}

/// Digest of the records of known subjects, if there are any, and the other subjects.
pub(crate) type WalInputs = (Option<[u8; 32]>, Bitmap);

/// Digest of the uncompacted records of a stripe apart from those of subjects that are not `known`,
/// which are returned. `None` if there are too many, or if one is about a modality that is not among
/// `modalities`.
pub(crate) fn wal_digest<'a>(
    window: WindowId,
    entries: impl Iterator<Item = &'a WalEntry>,
    modalities: u8,
    known: &StripeSubjects,
) -> Result<Option<WalInputs>, CoreError> {
    let mut later = Bitmap::new();
    let mut hasher = Sha256::new();
    let mut count = 0_usize;
    for entry in entries {
        if let Some((at, fact, _)) = Fact::from_record(&entry.record) {
            let local = fact.subject().local_id().0;
            if at == window && !known.contains(local) {
                later.add(u32::from(local));
                continue;
            }
            if fact.modality().bit() & modalities == 0 {
                return Ok(None);
            }
        }
        if count >= MAX_WAL_RECORDS {
            return Ok(None);
        }
        count = count.saturating_add(1);
        let record = serde_json::to_vec(&entry.record)
            .map_err(|e| CoreError::Codec(format!("encode WAL record: {e}")))?;
        hasher.update(len_u64(record.len(), "WAL record length")?.to_le_bytes());
        hasher.update(&record);
    }
    let digest = (count > 0).then(|| hasher.finalize().into());
    Ok(Some((digest, later)))
}

/// Assay scope and site filters of `modality` as far as they concern `window`.
fn write_modality_filters(
    w: &mut WireWriter,
    ctx: QueryContext<'_>,
    window: WindowId,
    modality: ModalitySlot,
) -> Result<(), CoreError> {
    w.write_u8(modality.as_u8());
    match ctx.manifest.assay_scope(modality) {
        AssayScope::FullGenome => w.write_u8(0),
        AssayScope::Empty => w.write_u8(1),
        AssayScope::Intervals(intervals) => {
            w.write_u8(2);
            let (start, end) = (window.start_pos_0based(), window.end_pos_0based());
            let here = intervals.iter().filter(|&&(contig, s, e)| {
                contig == window.contig && u64::from(s) < end && u64::from(e) > start
            });
            write_intervals(w, here.map(|&(_, s, e)| (s, e)))?;
        }
    }
    let Some(qc) = ctx.manifest.qc_states.get(&(window, modality)) else {
        w.write_u8(0);
        return Ok(());
    };
    w.write_u8(1);
    write_intervals(w, qc.mappability_fail.iter().copied())?;
    for positions in [&qc.site_fail, &qc.resolution_pass] {
        write_intervals(w, positions.iter().map(|&p| (p, p)))?;
    }
    Ok(())
}

fn write_intervals(
    w: &mut WireWriter,
    intervals: impl Iterator<Item = (u32, u32)>,
) -> Result<(), CoreError> {
    let intervals: Vec<(u32, u32)> = intervals.collect();
    w.write_u64(len_u64(intervals.len(), "summary input intervals")?);
    for (start, end) in intervals {
        w.write_u32(start);
        w.write_u32(end);
    }
    Ok(())
}

pub(crate) const fn karyotype_code(karyotype: SexKaryotype) -> u8 {
    match karyotype {
        SexKaryotype::XX => 1,
        SexKaryotype::XY => 2,
        SexKaryotype::XO => 3,
        SexKaryotype::XXY => 4,
        SexKaryotype::XYY => 5,
        SexKaryotype::Unknown => 0,
    }
}
