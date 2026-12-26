//! Source line, alleles and genotype of quantized calls.

use serde::{Deserialize, Serialize};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CapsuleVariantRecord, CoreError, ExtTagValue, GenotypeCall};

use crate::quantize::{PackedQuality, QuantizedCall};
use crate::record_codec::{get_gt, put_gt};
use crate::wire_ext::{
    get_ext_tags, get_len, get_varint_u16, put_ext_tags, put_len, skip_ext_tags,
};

/// Prefix of the `ext_tags` that tie a record to its source line and spelling. Quantized capsules
/// keep these and no others.
const SOURCE_TAG_PREFIX: &str = "WARP:";

/// Where a quantized call comes from, if [`PackedQuality`] alone would not tell.
///
/// The packed genotype names the record's own allele `1` and any other one `2`, which is enough for
/// a record that is the only `ALT` of its line.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QuantizedSource {
    /// One-based index of the allele in the source `ALT`.
    pub source_alt_index: u16,
    /// Genotype with the allele indices of the source line.
    pub gt: GenotypeCall,
    /// Tags that tell the source line and the spelling of its alleles.
    pub tags: Vec<(String, ExtTagValue)>,
}

/// Whether a quantized capsule keeps the tag `key` for the source line.
pub(crate) fn is_source_tag(key: &str) -> bool {
    key.starts_with(SOURCE_TAG_PREFIX)
}

impl QuantizedSource {
    /// The source of `record`, or `None` if its packed form `quality` says it all.
    pub(crate) fn of(record: &CapsuleVariantRecord, quality: PackedQuality) -> Option<Self> {
        let tags: Vec<_> = record
            .ext_tags
            .iter()
            .filter(|(key, _)| is_source_tag(key))
            .cloned()
            .collect();
        let plain = tags.is_empty()
            && record.source_alt_index <= 1
            && record.gt.alleles == quality.genotype().alleles;
        (!plain).then(|| Self {
            source_alt_index: record.source_alt_index,
            gt: record.gt.clone(),
            tags,
        })
    }
}

/// Writes `sources`, each with the index of its record, in ascending order.
pub(crate) fn encode_sources(
    w: &mut WireWriter,
    sources: &[(usize, QuantizedSource)],
) -> Result<(), CoreError> {
    put_len(w, sources.len())?;
    let mut prev = 0_usize;
    for (idx, source) in sources {
        put_len(w, idx.saturating_sub(prev))?;
        w.write_varint_u64(u64::from(source.source_alt_index));
        put_gt(w, &source.gt)?;
        put_ext_tags(w, &source.tags)?;
        prev = *idx;
    }
    Ok(())
}

/// Reads what [`encode_sources`] writes into the records it belongs to.
pub(crate) fn decode_sources(
    cur: &mut WireCursor<'_>,
    calls: &mut [QuantizedCall],
) -> Result<(), CoreError> {
    let n = calls.len();
    let each = |index: usize, source| {
        if let Some(call) = calls.get_mut(index) {
            call.source = Some(Box::new(source));
        }
    };
    read_sources(cur, n, |_| true, each)
}

/// Reads what [`encode_sources`] writes for `n` records, and gives `each` the index and source of
/// the records that are `wanted`.
pub(crate) fn read_sources(
    cur: &mut WireCursor<'_>,
    n: usize,
    wanted: impl Fn(usize) -> bool,
    mut each: impl FnMut(usize, QuantizedSource),
) -> Result<(), CoreError> {
    let mut prev = None;
    for _ in 0..get_len(cur, 5)? {
        let delta = get_len(cur, 0)?;
        let index = prev.map_or(Some(delta), |prev: usize| {
            prev.checked_add(delta).filter(|_| delta > 0)
        });
        let index = index.filter(|index| *index < n).ok_or_else(|| {
            CoreError::Codec("quantized source of no or an earlier record".to_owned())
        })?;
        prev = Some(index);
        let source_alt_index = get_varint_u16(cur)?;
        let gt = get_gt(cur)?;
        if wanted(index) {
            let tags = get_ext_tags(cur)?;
            each(
                index,
                QuantizedSource {
                    source_alt_index,
                    gt,
                    tags,
                },
            );
        } else {
            skip_ext_tags(cur)?;
        }
    }
    Ok(())
}
