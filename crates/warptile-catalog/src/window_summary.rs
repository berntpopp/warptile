//! Stored per-allele counts of one window (`.wsum`), so that summarizing a compacted region needs
//! no genotypes.
//!
//! A summary holds what [`WarptileEngine::query_window_summary`] returned when it was written. It
//! never changes an answer: it carries a digest of every input of that query, and a reader whose
//! inputs differ evaluates the genotypes instead. Only the uncompacted data of subjects registered
//! later is no part of the digest, because their counts can be added, see
//! `window_summary_extend.rs`. The layout is specified in `docs/spec/wtl-supertile-v1.md`.

use std::collections::HashMap;

use sha2::{Digest as _, Sha256};
use warptile_core::popgen::hwe_mid_p;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, CoreError, PrecedenceOrder, SubjectStripeId, VariantClass, WindowId,
};

use crate::engine::WarptileEngine;
use crate::frame::{decode_frame, encode_frame, len_u64, to_usize};
use crate::manifest::WindowSummaryRef;
use crate::query_bits::{Bits, words_for};
use crate::query_region::{RegionSiteSummary, SiteCounts};
use crate::window_summary_inputs::{InputsNow, StripeSubjects, inputs_digest};

/// Frame magic of a window summary.
pub const MAGIC_WINDOW_SUMMARY_V1: [u8; 8] = *b"WSUM\x01\x00\x00\x00";

/// Same layout, with mid-p values that count equally likely outcomes alike on both sides. Those of
/// version 1 are computed again when it is read.
pub const MAGIC_WINDOW_SUMMARY_V2: [u8; 8] = *b"WSUM\x02\x00\x00\x00";
/// Version 2, followed by the alleles that the summarized tiles do not mention. It is only written
/// if there are any.
pub const MAGIC_WINDOW_SUMMARY_V3: [u8; 8] = *b"WSUM\x03\x00\x00\x00";
const ZSTD_LEVEL: i32 = 3;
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

/// Tells the alleles of one position apart, up to a collision.
pub(crate) fn allele_check(uid: &AlleleUid) -> u32 {
    crc32fast::hash(&uid.to_bytes())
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
    /// Indices of the alleles that no summarized tile mentions, with [`allele_check`].
    untiled: Vec<(u32, u32)>,
    /// Distinct counts; most alleles are rare and share them with others.
    distinct: Vec<SiteCounts>,
    /// Index into `distinct` per allele.
    row_of: Vec<u32>,
}

impl WindowSummary {
    /// Whether the inputs of the summary are those behind `now`, except for later subjects.
    pub(crate) fn is_of(&self, now: &InputsNow) -> bool {
        now.digest == Some(self.inputs)
    }

    /// Check of the allele at `index` if no summarized tile mentions it.
    pub(crate) fn untiled_check(&self, index: u32) -> Option<u32> {
        let at = self
            .untiled
            .binary_search_by_key(&index, |(i, _)| *i)
            .ok()?;
        self.untiled.get(at).map(|(_, check)| *check)
    }

    /// The summary of other alleles, which nobody listed, with counts for each of them.
    pub(crate) fn with_rows(
        self,
        alleles: [u8; 32],
        distinct: Vec<SiteCounts>,
        row_of: Vec<u32>,
    ) -> Self {
        Self {
            alleles,
            untiled: Vec::new(),
            distinct,
            row_of,
            ..self
        }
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
        let magic = if self.untiled.is_empty() {
            MAGIC_WINDOW_SUMMARY_V2
        } else {
            w.write_varint_u64(len_u64(
                self.untiled.len(),
                "summary alleles without a tile",
            )?);
            for &(index, check) in &self.untiled {
                w.write_varint_u64(u64::from(index));
                w.write_u32(check);
            }
            MAGIC_WINDOW_SUMMARY_V3
        };
        let raw = w.into_bytes();
        let packed = zstd::bulk::compress(&raw, ZSTD_LEVEL)
            .map_err(|e| CoreError::Codec(format!("compress window summary: {e}")))?;
        let mut body = WireWriter::with_capacity(packed.len().saturating_add(8));
        body.write_u64(len_u64(raw.len(), "window summary length")?);
        body.write_raw(&packed);
        encode_frame(magic, body.as_slice())
    }

    fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let is_first = bytes.starts_with(&MAGIC_WINDOW_SUMMARY_V1);
        let has_untiled = bytes.starts_with(&MAGIC_WINDOW_SUMMARY_V3);
        let magic = match (is_first, has_untiled) {
            (true, _) => MAGIC_WINDOW_SUMMARY_V1,
            (_, true) => MAGIC_WINDOW_SUMMARY_V3,
            _ => MAGIC_WINDOW_SUMMARY_V2,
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
        let mut untiled = Vec::new();
        if has_untiled {
            for _ in 0..read_len(&mut r, 5)? {
                let index = u32::try_from(r.read_varint_u64()?).unwrap_or(u32::MAX);
                untiled.push((index, r.read_u32()?));
            }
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
            untiled,
            distinct,
            row_of,
        })
    }
}

impl WarptileEngine {
    /// The stored summary of `window`, if there is one and it still equals what
    /// [`WarptileEngine::query_window_summary`] would return for `class`. See
    /// [`WarptileEngine::window_summary_of`] for windows with data of subjects added later.
    ///
    /// # Errors
    /// Returns object-store or decoding errors.
    pub fn window_summary(
        &self,
        window: WindowId,
        class: VariantClass,
    ) -> Result<Option<WindowSummary>, CoreError> {
        let read = self.read_window_summary(window, class)?;
        Ok(read.and_then(|(summary, now)| {
            (summary.is_of(&now) && now.later.is_empty()).then_some(summary)
        }))
    }

    /// The stored summary of `window`, outdated or not, with its inputs as they are now.
    pub(crate) fn read_window_summary(
        &self,
        window: WindowId,
        class: VariantClass,
    ) -> Result<Option<(WindowSummary, InputsNow)>, CoreError> {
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
        outdated: Option<&(WindowSummary, InputsNow)>,
    ) -> Result<Option<Vec<u8>>, CoreError> {
        let ctx = self.query_context();
        let mut modalities = 0_u8;
        let mut subjects = Vec::new();
        let mut tiles = Vec::new();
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
            let tile = ctx.tile_cache.get_or_load_view(tile)?;
            for entry in tile.section_directory()? {
                modalities |= entry.modality.bit();
            }
            tiles.push(tile);
        }
        let class = VariantClass::Snv;
        let order = PrecedenceOrder::default_for_class(class);
        let same = |old: &&(WindowSummary, InputsNow)| {
            old.0.modalities == modalities && old.0.subjects == subjects
        };
        // Reading many uncompacted records twice would take as long as the evaluation.
        let inputs = match outdated.filter(same) {
            Some((_, now)) => now.digest,
            None => inputs_digest(ctx, window, order, modalities, &subjects)?.digest,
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
        let untiled = rows.iter().zip(0..).filter(|(row, _)| {
            let mut tiles = tiles.iter();
            !tiles.any(|tile| tile.allele_index(&row.allele_uid).is_some())
        });
        let untiled = untiled.map(|(row, index)| (index, allele_check(&row.allele_uid)));
        let summary = WindowSummary {
            inputs,
            untiled: untiled.collect(),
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
            untiled: Vec::new(),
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
