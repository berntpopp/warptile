//! Stored per-allele counts of one window (`.wsum`), so that summarizing a compacted region needs
//! no genotypes.
//!
//! A summary holds what [`WarptileEngine::query_window_summary`] returned when it was written. It
//! never changes an answer: it carries a digest of every input of that query, and a reader whose
//! inputs differ evaluates the genotypes instead. The layout is specified in
//! `docs/spec/wtl-supertile-v1.md`.

use std::collections::HashMap;

use sha2::{Digest as _, Sha256};
use warptile_core::popgen::hwe_mid_p;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, AssayScope, ContigPloidyKind, CoreError, ModalitySlot, PrecedenceOrder,
    SexKaryotype, SubjectStripeId, VariantClass, WindowId,
};

use crate::engine::WarptileEngine;
use crate::facts::Fact;
use crate::frame::{decode_frame, encode_frame, len_u64, sha256_bytes, to_usize};
use crate::manifest::WindowSummaryRef;
use crate::memwal::WalEntry;
use crate::query::QueryContext;
use crate::query_bits::{Bits, words_for};
use crate::query_region::{RegionSiteSummary, SiteCounts};

/// Frame magic of a window summary.
pub const MAGIC_WINDOW_SUMMARY_V1: [u8; 8] = *b"WSUM\x01\x00\x00\x00";

/// Same layout, with mid-p values that count equally likely outcomes alike on both sides. Those of
/// version 1 are computed again when it is read.
pub const MAGIC_WINDOW_SUMMARY_V2: [u8; 8] = *b"WSUM\x02\x00\x00\x00";
/// Version of the genotype evaluation. Increase it whenever a count or statistic changes for the
/// same stored data; summaries of other versions are ignored. The magic changes instead if the
/// reader can correct a summary by itself.
const EVALUATION_VERSION: u32 = 3;
const ZSTD_LEVEL: i32 = 3;
/// Uncompacted records of a window and stripe up to which a summary may apply. Deleting or
/// replacing a callset leaves far fewer; checking many takes longer than it saves.
const MAX_WAL_RECORDS: usize = 1 << 14;
const MAX_BODY_BYTES: usize = 1 << 28;

/// Digest identifying a list of alleles, in order.
#[must_use]
pub fn allele_list_digest<'a>(alleles: impl IntoIterator<Item = &'a AlleleUid>) -> [u8; 32] {
    let mut hasher = Sha256::new();
    for uid in alleles {
        hasher.update(uid.to_bytes());
    }
    hasher.finalize().into()
}

/// The subjects registered in one stripe when the summary was written, as a bit mask. Subjects
/// registered later have no data in the summarized tiles.
#[derive(Debug, Clone, PartialEq, Eq)]
struct StripeSubjects {
    stripe: SubjectStripeId,
    words: Vec<u64>,
}

/// Counts of every allele of one window; see the module documentation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WindowSummary {
    inputs: [u8; 32],
    alleles: [u8; 32],
    /// Digest of the alleles that were to be listed even without carriers.
    listed: [u8; 32],
    /// Bit per modality present in the summarized tiles.
    modalities: u8,
    subjects: Vec<StripeSubjects>,
    /// Distinct counts; most alleles are rare and share them with others.
    distinct: Vec<SiteCounts>,
    /// Index into `distinct` per allele.
    row_of: Vec<u32>,
}

impl WindowSummary {
    /// Whether the inputs of the summary are those behind `now`.
    pub(crate) fn is_of(&self, now: InputsDigest) -> bool {
        now == Some(self.inputs)
    }

    /// Whether the summary covers exactly the alleles behind `digest`, see
    /// [`allele_list_digest`]. Alleles are ordered by position, then identifier.
    #[must_use]
    pub fn covers(&self, digest: &[u8; 32]) -> bool {
        self.alleles == *digest
    }

    /// Whether the summary was written for the listed alleles behind `digest`.
    pub(crate) fn lists(&self, digest: &[u8; 32]) -> bool {
        self.listed == *digest
    }

    /// The distinct counts, referred to by [`WindowSummary::rows`].
    #[must_use]
    pub fn distinct(&self) -> &[SiteCounts] {
        &self.distinct
    }

    /// Index into [`WindowSummary::distinct`] of each allele.
    #[must_use]
    pub fn rows(&self) -> &[u32] {
        &self.row_of
    }

    fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::with_capacity(256 + self.row_of.len().saturating_mul(2));
        w.write_raw(&self.inputs);
        w.write_raw(&self.alleles);
        w.write_raw(&self.listed);
        w.write_u8(self.modalities);
        w.write_varint_u64(len_u64(self.subjects.len(), "summary stripes")?);
        for s in &self.subjects {
            w.write_u32(s.stripe.0);
            w.write_varint_u64(len_u64(s.words.len(), "summary subject words")?);
            for &word in &s.words {
                w.write_u64(word);
            }
        }
        w.write_varint_u64(len_u64(self.distinct.len(), "summary distinct counts")?);
        for counts in &self.distinct {
            for value in counts.counts() {
                w.write_varint_u64(value);
            }
            w.write_u64(counts.hwe_mid_p.to_bits());
        }
        w.write_varint_u64(len_u64(self.row_of.len(), "summary alleles")?);
        for &row in &self.row_of {
            w.write_varint_u64(u64::from(row));
        }
        let raw = w.into_bytes();
        let packed = zstd::bulk::compress(&raw, ZSTD_LEVEL)
            .map_err(|e| CoreError::Codec(format!("compress window summary: {e}")))?;
        let mut body = WireWriter::with_capacity(packed.len().saturating_add(8));
        body.write_u64(len_u64(raw.len(), "window summary length")?);
        body.write_raw(&packed);
        encode_frame(MAGIC_WINDOW_SUMMARY_V2, body.as_slice())
    }

    fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let is_first = bytes.starts_with(&MAGIC_WINDOW_SUMMARY_V1);
        let magic = if is_first {
            MAGIC_WINDOW_SUMMARY_V1
        } else {
            MAGIC_WINDOW_SUMMARY_V2
        };
        let mut body = WireCursor::new(decode_frame(magic, bytes)?);
        let raw_len = to_usize(body.read_u64()?, "window summary length")?;
        if raw_len > MAX_BODY_BYTES {
            return Err(CoreError::Codec(format!(
                "window summary of {raw_len} bytes exceeds the limit of {MAX_BODY_BYTES}"
            )));
        }
        let packed = body.read_slice(body.remaining())?;
        let raw = zstd::bulk::decompress(packed, raw_len)
            .map_err(|e| CoreError::Codec(format!("decompress window summary: {e}")))?;
        let mut r = WireCursor::new(&raw);
        // The least size of an element bounds the allocations below.
        let read_len = |r: &mut WireCursor<'_>, min_bytes: usize| -> Result<usize, CoreError> {
            let len = to_usize(r.read_varint_u64()?, "window summary count")?;
            if len > r.remaining() / min_bytes {
                return Err(CoreError::Codec("window summary is truncated".to_owned()));
            }
            Ok(len)
        };
        let inputs = r.read_array()?;
        let alleles = r.read_array()?;
        let listed = r.read_array()?;
        let modalities = r.read_u8()?;
        let mut subjects = Vec::new();
        for _ in 0..read_len(&mut r, 5)? {
            let stripe = SubjectStripeId(r.read_u32()?);
            let words = (0..read_len(&mut r, 8)?)
                .map(|_| r.read_u64())
                .collect::<Result<_, _>>()?;
            subjects.push(StripeSubjects { stripe, words });
        }
        let distinct_count = read_len(&mut r, SiteCounts::FIELDS + 8)?;
        let mut distinct = Vec::with_capacity(distinct_count);
        for _ in 0..distinct_count {
            let mut counts = [0_u64; SiteCounts::FIELDS];
            for value in &mut counts {
                *value = r.read_varint_u64()?;
            }
            let stored = f64::from_bits(r.read_u64()?);
            let mut counts = SiteCounts::new(counts, stored);
            if is_first {
                let [hom_ref, het, hom_alt] = counts.hwe;
                counts.hwe_mid_p = hwe_mid_p(hom_ref, het, hom_alt);
            }
            distinct.push(counts);
        }
        let row_count = read_len(&mut r, 1)?;
        let mut row_of = Vec::with_capacity(row_count);
        for _ in 0..row_count {
            let row = r.read_varint_u64()?;
            let known = usize::try_from(row).is_ok_and(|i| i < distinct.len());
            row_of.push(u32::try_from(row).ok().filter(|_| known).ok_or_else(|| {
                CoreError::Codec(format!("window summary refers to missing counts {row}"))
            })?);
        }
        if !r.is_eof() {
            return Err(CoreError::Codec(
                "window summary has trailing bytes".to_owned(),
            ));
        }
        Ok(Self {
            inputs,
            alleles,
            listed,
            modalities,
            subjects,
            distinct,
            row_of,
        })
    }
}

impl WarptileEngine {
    /// The stored summary of `window`, if there is one and it still equals what
    /// [`WarptileEngine::query_window_summary`] would return for `class`.
    ///
    /// # Errors
    /// Returns object-store or decoding errors.
    pub fn window_summary(
        &self,
        window: WindowId,
        class: VariantClass,
    ) -> Result<Option<WindowSummary>, CoreError> {
        let read = self.read_window_summary(window, class)?;
        Ok(read.and_then(|(summary, now)| summary.is_of(now).then_some(summary)))
    }

    /// The stored summary of `window`, outdated or not, with the digest that its inputs have now.
    pub(crate) fn read_window_summary(
        &self,
        window: WindowId,
        class: VariantClass,
    ) -> Result<Option<(WindowSummary, InputsDigest)>, CoreError> {
        let ctx = self.query_context();
        let Some(WindowSummaryRef {
            object_key,
            byte_len,
        }) = ctx.partitions.window_summary(window)
        else {
            return Ok(None);
        };
        let bytes = ctx
            .tile_cache
            .fetch_range_tracked(object_key, 0..*byte_len)?;
        let summary = WindowSummary::decode(&bytes)?;
        let order = PrecedenceOrder::default_for_class(class);
        let now = inputs_digest(ctx, window, order, summary.modalities, &summary.subjects)?;
        Ok(Some((summary, now)))
    }

    /// Evaluates `window` and encodes its summary; `None` while a summary cannot
    /// apply, see [`inputs_digest`]. `outdated` is what [`Self::read_window_summary`] returned.
    pub(crate) fn build_window_summary(
        &self,
        window: WindowId,
        listed: &[AlleleUid],
        outdated: Option<&(WindowSummary, InputsDigest)>,
    ) -> Result<Option<Vec<u8>>, CoreError> {
        let ctx = self.query_context();
        let mut modalities = 0_u8;
        let mut subjects = Vec::new();
        for stripe in ctx.stripes_in_window(window) {
            let (Some(vector), Some(tile)) = (
                ctx.vectors.get(&stripe),
                ctx.partitions.tile_stripe_ref(window, stripe),
            ) else {
                return Ok(None);
            };
            let mut known = vector.registered_subjects.clone();
            for active in &vector.active_by_modality {
                known.or_inplace(active);
            }
            let words = Bits::from_bitmap(words_for(&known), &known)
                .as_words()
                .to_vec();
            subjects.push(StripeSubjects { stripe, words });
            for entry in ctx.tile_cache.get_or_load_view(tile)?.section_directory()? {
                modalities |= entry.modality.bit();
            }
        }
        let class = VariantClass::Snv;
        let order = PrecedenceOrder::default_for_class(class);
        let same = |old: &&(WindowSummary, InputsDigest)| {
            old.0.modalities == modalities && old.0.subjects == subjects
        };
        // Reading many uncompacted records twice would take as long as the evaluation.
        let inputs = match outdated.filter(same) {
            Some((_, now)) => *now,
            None => inputs_digest(ctx, window, order, modalities, &subjects)?,
        };
        let Some(inputs) = inputs else {
            return Ok(None);
        };
        let rows = self.query_window_summary(window, &(0..u32::MAX), class, listed)?;
        let mut index: HashMap<([u64; SiteCounts::FIELDS], u64), u32> = HashMap::new();
        let mut distinct = Vec::new();
        let mut row_of = Vec::with_capacity(rows.len());
        for row in &rows {
            let counts = row.site_counts();
            let next = u32::try_from(distinct.len()).unwrap_or(u32::MAX);
            let key = (counts.counts(), counts.hwe_mid_p.to_bits());
            row_of.push(*index.entry(key).or_insert_with(|| {
                distinct.push(counts);
                next
            }));
        }
        let summary = WindowSummary {
            inputs,
            alleles: allele_list_digest(rows.iter().map(|r: &RegionSiteSummary| &r.allele_uid)),
            listed: allele_list_digest(listed),
            modalities,
            subjects,
            distinct,
            row_of,
        };
        summary.encode().map(Some)
    }
}

/// See [`inputs_digest`].
type InputsDigest = Option<[u8; 32]>;

/// Digest of everything that the counts of `window` depend on, for a scan of `modalities` with
/// `order`. `None` if a summary cannot apply: a stripe has only uncompacted data or much of it, or
/// is not in `subjects`.
fn inputs_digest(
    ctx: QueryContext<'_>,
    window: WindowId,
    order: PrecedenceOrder,
    modalities: u8,
    subjects: &[StripeSubjects],
) -> Result<InputsDigest, CoreError> {
    let mut w = WireWriter::with_capacity(1024);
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
    write_intervals(&mut w, sex_regions.into_iter().flatten().copied())?;
    for modality in order.0 {
        if modalities & modality.bit() != 0 {
            write_modality_filters(&mut w, ctx, window, modality)?;
        }
    }
    let stripes = ctx.stripes_in_window(window);
    if stripes.len() != subjects.len() {
        return Ok(None);
    }
    for (stripe, known) in stripes.into_iter().zip(subjects) {
        let (Some(vector), Some(tile)) = (
            ctx.vectors.get(&stripe),
            ctx.partitions.tile_stripe_ref(window, stripe),
        ) else {
            return Ok(None);
        };
        if stripe != known.stripe {
            return Ok(None);
        }
        w.write_u32(stripe.0);
        w.write_str_u32(&tile.object_key)?;
        if ctx.wal.has_entries(window, stripe) {
            let Some(records) = wal_digest(ctx.wal.entries(window, stripe), modalities)? else {
                return Ok(None);
            };
            w.write_raw(&records);
        }
        for modality in ModalitySlot::ALL {
            let active = vector.effective_active(modality);
            let active = Bits::from_bitmap(known.words.len(), &active);
            for (&now, &then) in active.as_words().iter().zip(&known.words) {
                w.write_u64(now & then);
            }
        }
        if sex_regions.is_some()
            && let Some(karyotypes) = ctx.partitions.stripe_karyotypes(stripe)
        {
            for (local, &karyotype) in karyotypes {
                let word = known.words.get(usize::from(local.0 >> 6));
                if word.is_some_and(|w| w >> (local.0 & 63) & 1 == 1) {
                    w.write_u16(local.0);
                    w.write_u8(karyotype_code(karyotype));
                }
            }
        }
    }
    Ok(Some(sha256_bytes(w.as_slice())))
}

/// Digest of uncompacted records. `None` if there are too many, or if one is about a modality that
/// is not among `modalities`.
fn wal_digest<'a>(
    entries: impl Iterator<Item = &'a WalEntry>,
    modalities: u8,
) -> Result<Option<[u8; 32]>, CoreError> {
    let mut hasher = Sha256::new();
    for (count, entry) in entries.enumerate() {
        let fact = Fact::from_record(&entry.record);
        let is_known = fact.is_none_or(|(_, fact, _)| fact.modality().bit() & modalities != 0);
        if count >= MAX_WAL_RECORDS || !is_known {
            return Ok(None);
        }
        let record = serde_json::to_vec(&entry.record)
            .map_err(|e| CoreError::Codec(format!("encode WAL record: {e}")))?;
        hasher.update(len_u64(record.len(), "WAL record length")?.to_le_bytes());
        hasher.update(&record);
    }
    Ok(Some(hasher.finalize().into()))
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

const fn karyotype_code(karyotype: SexKaryotype) -> u8 {
    match karyotype {
        SexKaryotype::XX => 1,
        SexKaryotype::XY => 2,
        SexKaryotype::XO => 3,
        SexKaryotype::XXY => 4,
        SexKaryotype::XYY => 5,
        SexKaryotype::Unknown => 0,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    /// The encoded summary whose body ends with `counts` claimed distinct counts and `padding`.
    fn claiming(counts: u64, padding: usize) -> Vec<u8> {
        let mut raw = WireWriter::new();
        raw.write_raw(&[0; 97]);
        raw.write_varint_u64(0);
        raw.write_varint_u64(counts);
        raw.write_raw(&vec![0; padding]);
        let raw = raw.into_bytes();
        let mut body = WireWriter::new();
        body.write_u64(len_u64(raw.len(), "test").unwrap());
        body.write_raw(&zstd::bulk::compress(&raw, 1).unwrap());
        encode_frame(MAGIC_WINDOW_SUMMARY_V1, body.as_slice()).unwrap()
    }

    #[test]
    fn mid_p_values_of_the_first_version_are_computed_again() {
        // Genotype counts 2/4/0, for which the first version had 135 / 495.
        let counts = SiteCounts::new([4, 4, 12, 0, 6, 4, 0, 2, 4, 0], 135.0 / 495.0);
        let summary = WindowSummary {
            inputs: [0; 32],
            alleles: [0; 32],
            listed: [0; 32],
            modalities: 0,
            subjects: Vec::new(),
            distinct: vec![counts],
            row_of: vec![0],
        };
        let new = summary.encode().unwrap();
        let body = decode_frame(MAGIC_WINDOW_SUMMARY_V2, &new).unwrap();
        let old = encode_frame(MAGIC_WINDOW_SUMMARY_V1, body).unwrap();
        let mid_p = |bytes: &[u8]| WindowSummary::decode(bytes).unwrap().distinct[0].hwe_mid_p;
        assert!((mid_p(&new) - 135.0 / 495.0).abs() < 1e-12);
        assert!((mid_p(&old) - 255.0 / 495.0).abs() < 1e-12);
    }

    #[test]
    fn counts_beyond_the_data_are_refused_before_allocating() {
        let entry = SiteCounts::FIELDS + 8;
        // Three entries and the empty row list.
        assert_eq!(
            WindowSummary::decode(&claiming(3, 3 * entry + 1))
                .unwrap()
                .distinct
                .len(),
            3
        );
        // As many entries as bytes used to be accepted, at about a hundred bytes of memory each.
        let err = WindowSummary::decode(&claiming(1000, 1000)).unwrap_err();
        assert!(err.to_string().contains("truncated"), "{err}");
    }
}
