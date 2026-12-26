//! Layout of a stored window summary, see `docs/spec/wsum-v4.md`.

use warptile_core::popgen::hwe_mid_p;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, SubjectStripeId};

use crate::frame::{decode_frame, encode_frame, len_u64, to_usize};
use crate::query_region::SiteCounts;
use crate::window_summary::{Inputs, WindowSummary};
use crate::window_summary_inputs::StripeSubjects;
use crate::window_summary_stripes::{read_stripes, write_stripes};
use crate::window_track::CallableTrack;

/// Frame magic of a window summary.
pub const MAGIC_WINDOW_SUMMARY_V1: [u8; 8] = *b"WSUM\x01\x00\x00\x00";

/// Same layout, with mid-p values that count equally likely outcomes alike on both sides. Those of
/// version 1 are computed again when it is read.
pub const MAGIC_WINDOW_SUMMARY_V2: [u8; 8] = *b"WSUM\x02\x00\x00\x00";
/// Version 2, followed by the alleles that the summarized tiles do not mention. It is only written
/// if there are any.
pub const MAGIC_WINDOW_SUMMARY_V3: [u8; 8] = *b"WSUM\x03\x00\x00\x00";
/// Digests per stripe instead of masks of its subjects, a mark per allele, and the counts for other
/// alleles.
pub const MAGIC_WINDOW_SUMMARY_V4: [u8; 8] = *b"WSUM\x04\x00\x00\x00";
const ZSTD_LEVEL: i32 = 3;
const MAX_BODY_BYTES: usize = 1 << 28;

impl WindowSummary {
    /// Encodes a summary with digests per stripe in the current version.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for a summary read from an older version.
    pub(crate) fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let (Inputs::Stripes(window, stripes), Some(track)) = (&self.inputs, &self.track) else {
            return Err(CoreError::Codec(
                "a window summary of an older version cannot be written again".to_owned(),
            ));
        };
        let mut w = WireWriter::with_capacity(256 + self.row_of.len().saturating_mul(8));
        w.write_raw(window);
        w.write_raw(&self.alleles);
        w.write_raw(&self.listed);
        w.write_u8(self.modalities);
        write_stripes(&mut w, stripes)?;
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
        for mark in &self.marks {
            w.write_raw(mark);
        }
        track.write(&mut w)?;
        let raw = w.into_bytes();
        let packed = zstd::bulk::compress(&raw, ZSTD_LEVEL)
            .map_err(|e| CoreError::Codec(format!("compress window summary: {e}")))?;
        let mut body = WireWriter::with_capacity(packed.len().saturating_add(8));
        body.write_u64(len_u64(raw.len(), "window summary length")?);
        body.write_raw(&packed);
        encode_frame(MAGIC_WINDOW_SUMMARY_V4, body.as_slice())
    }

    pub(crate) fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let is_first = bytes.starts_with(&MAGIC_WINDOW_SUMMARY_V1);
        let has_untiled = bytes.starts_with(&MAGIC_WINDOW_SUMMARY_V3);
        let older = [
            MAGIC_WINDOW_SUMMARY_V1,
            MAGIC_WINDOW_SUMMARY_V2,
            MAGIC_WINDOW_SUMMARY_V3,
        ];
        let older = older.into_iter().find(|magic| bytes.starts_with(magic));
        let magic = older.unwrap_or(MAGIC_WINDOW_SUMMARY_V4);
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
        let inputs = if older.is_none() {
            Inputs::Stripes(inputs, read_stripes(&mut r)?)
        } else {
            let mut subjects = Vec::new();
            for _ in 0..read_len(&mut r, 5)? {
                let stripe = SubjectStripeId(r.read_u32()?);
                let words = (0..read_len(&mut r, 8)?)
                    .map(|_| r.read_u64())
                    .collect::<Result<_, _>>()?;
                subjects.push(StripeSubjects { stripe, words });
            }
            Inputs::Whole(inputs, subjects)
        };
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
        let (mut marks, mut track) = (Vec::new(), None);
        if older.is_none() {
            let read = (0..row_count).map(|_| r.read_array());
            marks = read.collect::<Result<_, _>>()?;
            track = Some(CallableTrack::read(&mut r)?);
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
            untiled,
            marks,
            track,
            distinct,
            row_of,
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use super::*;

    /// The encoded summary whose body ends with `counts` claimed distinct counts and `padding`.
    fn claiming(counts: u64, padding: usize) -> Vec<u8> {
        let mut raw = WireWriter::new();
        raw.write_raw(&[0; 97]);
        raw.write_varint_u64(0);
        raw.write_varint_u64(counts);
        raw.write_raw(&vec![0; padding]);
        framed(MAGIC_WINDOW_SUMMARY_V1, raw.as_slice())
    }

    /// Frames `raw` as the body of a summary.
    fn framed(magic: [u8; 8], raw: &[u8]) -> Vec<u8> {
        let mut body = WireWriter::new();
        body.write_u64(len_u64(raw.len(), "test").unwrap());
        body.write_raw(&zstd::bulk::compress(raw, 1).unwrap());
        encode_frame(magic, body.as_slice()).unwrap()
    }

    #[test]
    fn older_versions_are_read() {
        // Genotype counts 2/4/0, for which the first version had 135 / 495.
        let counts = [4, 4, 12, 0, 6, 4, 0, 2, 4, 0];
        let mut raw = WireWriter::new();
        raw.write_raw(&[0; 97]);
        raw.write_varint_u64(1);
        raw.write_u32(7);
        raw.write_varint_u64(1);
        raw.write_u64(0b101);
        raw.write_varint_u64(1);
        for value in counts {
            raw.write_varint_u64(value);
        }
        raw.write_u64((135.0_f64 / 495.0).to_bits());
        raw.write_varint_u64(1);
        raw.write_varint_u64(0);
        let read = |magic, raw: &WireWriter| {
            let summary = WindowSummary::decode(&framed(magic, raw.as_slice())).unwrap();
            assert_eq!(summary.distinct[0].counts(), counts);
            assert_eq!(summary.rows(), [0]);
            let Inputs::Whole(_, subjects) = &summary.inputs else {
                panic!("digests per stripe in an older version");
            };
            assert_eq!(subjects[0].stripe, SubjectStripeId(7));
            assert_eq!(subjects[0].words, [0b101]);
            assert!(summary.encode().is_err());
            summary
        };
        let mid_p = |s: &WindowSummary| s.distinct[0].hwe_mid_p;
        let first = read(MAGIC_WINDOW_SUMMARY_V1, &raw);
        assert!((mid_p(&first) - 255.0 / 495.0).abs() < 1e-12);
        let second = read(MAGIC_WINDOW_SUMMARY_V2, &raw);
        assert!((mid_p(&second) - 135.0 / 495.0).abs() < 1e-12);
        raw.write_varint_u64(1);
        raw.write_varint_u64(0);
        raw.write_u32(99);
        let third = read(MAGIC_WINDOW_SUMMARY_V3, &raw);
        assert_eq!(third.untiled_check(0), Some(99));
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
