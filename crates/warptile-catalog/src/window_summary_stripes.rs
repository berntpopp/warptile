//! What the counts of a window depend on, stripe by stripe.
//!
//! A summary keeps one digest for the window and one per stripe. So a stripe that only gained
//! people can be told from one in which anything else changed, and the digests of all others stay.

use std::borrow::Cow;
use std::collections::BTreeMap;

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{ContigPloidyKind, CoreError, ModalitySlot, SubjectStripeId, WindowId};

use crate::frame::{len_u64, sha256_bytes, to_usize};
use crate::manifest::StripeStateRef;
use crate::query::{QueryContext, StripeSubjectSets};
use crate::query_bits::Bits;
use crate::window_summary_inputs::{
    StripeSubjects, karyotype_code, unknown_wal_subjects, wal_digest,
};

/// Words of a mask over all subjects of a stripe.
const MAX_WORDS: usize = 1024;

/// One stripe of a summary.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct StripeInputs {
    pub(crate) subjects: StripeSubjects,
    /// Digest of everything in the stripe that the counts depend on, apart from the data of
    /// subjects that are not in `subjects`.
    pub(crate) digest: [u8; 32],
}

/// Stripes whose tile was replaced by one that has the same data and that of new subjects, with the
/// [`data_key`](StripeStateRef::data_key) of the tile before, if there was one.
pub(crate) type TilesBefore = BTreeMap<SubjectStripeId, Option<String>>;

/// The stripes of a summary compared with the store.
#[derive(Debug, Default)]
pub(crate) struct StripesNow {
    /// Whether nothing has changed for the subjects of the summary.
    pub(crate) are_same: bool,
    /// Subjects with uncompacted data that are not in the summary.
    pub(crate) later: StripeSubjectSets,
    /// Digests as they are now, as far as compared.
    pub(crate) digests: BTreeMap<SubjectStripeId, [u8; 32]>,
}

/// Compares `stripes` with the store, taking the tiles of `before` for the current ones.
///
/// # Errors
/// Returns encoding errors.
pub(crate) fn compare(
    ctx: QueryContext<'_>,
    window: WindowId,
    modalities: u8,
    stripes: &[StripeInputs],
    before: &TilesBefore,
) -> Result<StripesNow, CoreError> {
    let mut now = StripesNow::default();
    let mut stored = stripes.iter().peekable();
    for stripe in ctx.stripes_in_window(window) {
        let tile = ctx.partitions.tile_stripe_ref(window, stripe);
        let tile = match before.get(&stripe) {
            Some(before) => before.as_deref().map(Cow::Borrowed),
            None => tile.map(StripeStateRef::data_key),
        };
        let Some(known) = stored.next_if(|s| s.subjects.stripe == stripe) else {
            if tile.is_some() {
                return Ok(now);
            }
            let added = unknown_wal_subjects(ctx, window, stripe);
            if !added.is_empty() {
                now.later.insert(stripe, added);
            }
            continue;
        };
        let Some(tile) = tile else {
            return Ok(now);
        };
        let digest = stripe_digest(ctx, window, modalities, &known.subjects, &tile)?;
        let Some((digest, added)) = digest else {
            return Ok(now);
        };
        now.digests.insert(stripe, digest);
        if digest != known.digest {
            return Ok(now);
        }
        if !added.is_empty() {
            now.later.insert(stripe, added);
        }
    }
    now.are_same = stored.next().is_none();
    Ok(now)
}

/// [`StripeInputs::digest`] for `subjects` and the tile whose data has the name `tile`, and the subjects with
/// uncompacted data that are not among them. `None` if a summary cannot apply, see [`wal_digest`].
///
/// # Errors
/// Returns encoding errors.
pub(crate) fn stripe_digest(
    ctx: QueryContext<'_>,
    window: WindowId,
    modalities: u8,
    subjects: &StripeSubjects,
    tile: &str,
) -> Result<Option<([u8; 32], Bitmap)>, CoreError> {
    let stripe = subjects.stripe;
    let Some(vector) = ctx.vectors.get(&stripe) else {
        return Ok(None);
    };
    let mut w = WireWriter::with_capacity(256);
    w.write_u32(stripe.0);
    w.write_str_u32(tile)?;
    let mut later = Bitmap::new();
    let mut records = None;
    if ctx.wal.has_entries(window, stripe) {
        let entries = ctx.wal.entries(window, stripe);
        let Some((digest, added)) = wal_digest(window, entries, modalities, subjects)? else {
            return Ok(None);
        };
        (records, later) = (digest, added);
    }
    w.write_u8(u8::from(records.is_some()));
    w.write_raw(&records.unwrap_or_default());
    for modality in ModalitySlot::ALL {
        let active = vector.effective_active(modality);
        let mut active = Bits::from_bitmap(subjects.words.len(), &active);
        for (now, then) in active.words_mut().iter_mut().zip(&subjects.words) {
            *now &= then;
        }
        write_mask(&mut w, active.as_words())?;
    }
    let kind = ctx.manifest.contig_kind(window.contig);
    if matches!(kind, ContigPloidyKind::ChrX | ContigPloidyKind::ChrY)
        && let Some(karyotypes) = ctx.partitions.stripe_karyotypes(stripe)?
    {
        for (local, karyotype) in karyotypes.iter() {
            if subjects.contains(local.0) {
                w.write_u16(local.0);
                w.write_u8(karyotype_code(karyotype));
            }
        }
    }
    Ok(Some((sha256_bytes(w.as_slice()), later)))
}

pub(crate) fn write_stripes(w: &mut WireWriter, stripes: &[StripeInputs]) -> Result<(), CoreError> {
    w.write_varint_u64(len_u64(stripes.len(), "summary stripes")?);
    for s in stripes {
        w.write_u32(s.subjects.stripe.0);
        w.write_raw(&s.digest);
        write_mask(w, &s.subjects.words)?;
    }
    Ok(())
}

pub(crate) fn read_stripes(r: &mut WireCursor<'_>) -> Result<Vec<StripeInputs>, CoreError> {
    let count = to_usize(r.read_varint_u64()?, "summary stripes")?;
    let mut out = Vec::new();
    for _ in 0..count {
        let stripe = SubjectStripeId(r.read_u32()?);
        let digest = r.read_array()?;
        let words = read_mask(r)?;
        let subjects = StripeSubjects { stripe, words };
        out.push(StripeInputs { subjects, digest });
    }
    Ok(out)
}

/// Writes the runs of set bits as `varint n | n x (varint gap | varint length)`. Subjects are mostly
/// registered in sequence, so these are few.
fn write_mask(w: &mut WireWriter, words: &[u64]) -> Result<(), CoreError> {
    let mut runs = Vec::new();
    let (mut at, mut end) = (0_u64, 0_u64);
    let mut first = None;
    for &word in words {
        let mut bit = 0_u32;
        while bit < 64 {
            let rest = word >> bit;
            let same = match first {
                Some(_) => rest.trailing_ones(),
                None => rest.trailing_zeros(),
            };
            bit = bit.saturating_add(same).min(64);
            if bit < 64 {
                let here = at.saturating_add(u64::from(bit));
                if let Some(start) = first.take() {
                    runs.push((start, here));
                } else {
                    first = Some(here);
                }
            }
        }
        at = at.saturating_add(64);
    }
    runs.extend(first.map(|start| (start, at)));
    w.write_varint_u64(len_u64(runs.len(), "subject runs")?);
    for (start, stop) in runs {
        w.write_varint_u64(start.saturating_sub(end));
        w.write_varint_u64(stop.saturating_sub(start));
        end = stop;
    }
    Ok(())
}

fn read_mask(r: &mut WireCursor<'_>) -> Result<Vec<u64>, CoreError> {
    let mut words = Vec::new();
    let mut end = 0_u64;
    for _ in 0..r.read_varint_u64()? {
        let start = end.saturating_add(r.read_varint_u64()?);
        end = start.saturating_add(r.read_varint_u64()?);
        let len = to_usize(end.div_ceil(64), "subject mask length")?;
        if len > MAX_WORDS || end <= start {
            return Err(CoreError::Codec("invalid subjects of a summary".to_owned()));
        }
        words.resize(len, 0);
        let first = to_usize(start / 64, "subject mask")?;
        for (word, base) in words.iter_mut().zip((0_u64..).step_by(64)).skip(first) {
            let from = start.saturating_sub(base).min(64);
            let to = end.saturating_sub(base).min(64);
            let below = |bits: u64| {
                if bits < 64 {
                    (1_u64 << bits) - 1
                } else {
                    u64::MAX
                }
            };
            *word |= below(to) & !below(from);
        }
    }
    Ok(words)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn masks_are_read_back() {
        let whole = vec![u64::MAX; MAX_WORDS];
        for words in [
            vec![],
            vec![1],
            vec![u64::MAX, 1 << 63],
            vec![
                0,
                0b1011_0000,
                u64::MAX,
                u64::MAX >> 1,
                0xAAAA_AAAA_AAAA_AAAA,
            ],
            whole.clone(),
        ] {
            let mut w = WireWriter::new();
            write_mask(&mut w, &words).unwrap();
            let bytes = w.into_bytes();
            let mut r = WireCursor::new(&bytes);
            assert_eq!(read_mask(&mut r).unwrap(), words);
            assert!(r.is_eof());
        }
        let mut w = WireWriter::new();
        write_mask(&mut w, &whole).unwrap();
        assert!(w.into_bytes().len() <= 5, "a full stripe takes few bytes");
    }

    #[test]
    fn a_mask_beyond_the_stripe_is_refused() {
        let mut w = WireWriter::new();
        for value in [1, 0, 65_537] {
            w.write_varint_u64(value);
        }
        assert!(read_mask(&mut WireCursor::new(&w.into_bytes())).is_err());
    }
}
