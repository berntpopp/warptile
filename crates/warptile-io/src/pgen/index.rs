//! `.pgen` mode `0x10` header: record types, record lengths and block offsets.
//!
//! The header precedes the records but depends on every record length, so a streaming writer spools
//! records elsewhere, collects them here, and then writes [`PgenIndex::header`] first.

use warptile_core::CoreError;
use warptile_core::wire::WireWriter;

use super::encode::{u32_byte_width, write_le_u32_n};
use super::{
    PGEN_MAGIC, PGEN_MAX_SAMPLE_CT, PGEN_MAX_VARIANT_CT, PGEN_MODE_VARIABLE,
    PGEN_VARIANTS_PER_BLOCK,
};

/// Types and lengths of the variant records written so far.
#[derive(Debug, Clone)]
pub struct PgenIndex {
    sample_ct: u32,
    records: Vec<(u8, u32)>,
}

impl PgenIndex {
    /// Creates an empty index.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] when `sample_ct` exceeds the format limit.
    pub fn new(sample_ct: u32) -> Result<Self, CoreError> {
        if sample_ct > PGEN_MAX_SAMPLE_CT {
            return Err(CoreError::Codec(format!(
                "PGEN sample_ct {sample_ct} exceeds PGEN_MAX_SAMPLE_CT ({PGEN_MAX_SAMPLE_CT})"
            )));
        }
        Ok(Self {
            sample_ct,
            records: Vec::new(),
        })
    }

    /// Registers the next record.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] when the record is longer than `u32::MAX`.
    pub fn push(&mut self, vrtype: u8, payload_len: usize) -> Result<(), CoreError> {
        let len = u32::try_from(payload_len).map_err(|_| CoreError::IntegerOverflow {
            context: "PGEN variant record length (u32)",
        })?;
        self.records.push((vrtype, len));
        Ok(())
    }

    /// Encodes the header for all registered records.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::IntegerOverflow`] past the format limits.
    pub fn header(&self) -> Result<Vec<u8>, CoreError> {
        let variant_ct = u32::try_from(self.records.len())
            .ok()
            .filter(|&n| n <= PGEN_MAX_VARIANT_CT)
            .ok_or_else(|| {
                CoreError::Codec(format!(
                    "PGEN variant count {} exceeds {PGEN_MAX_VARIANT_CT}",
                    self.records.len()
                ))
            })?;
        let max_len = self.records.iter().map(|&(_, len)| len).max().unwrap_or(0);
        let len_byte_ct = u32_byte_width(max_len);
        let n = u64::from(variant_ct);
        // Record types above 15 need a whole byte each.
        let wide_types = self.records.iter().any(|&(vrtype, _)| vrtype > 0x0F);
        let header_len = 12_u64
            .saturating_add(n.div_ceil(65_536).saturating_mul(8))
            .saturating_add(if wide_types { n } else { n.div_ceil(2) })
            .saturating_add(n.saturating_mul(u64::from(len_byte_ct)));

        let mut hdr = WireWriter::with_capacity(usize::try_from(header_len).unwrap_or(1024));
        hdr.write_raw(&PGEN_MAGIC);
        hdr.write_u8(PGEN_MODE_VARIABLE);
        hdr.write_u32(variant_ct);
        hdr.write_u32(self.sample_ct);
        hdr.write_u8(0x40_u8 | (u8::from(wide_types) << 2) | len_byte_ct.saturating_sub(1));
        let mut offset = header_len;
        for (idx, &(_, len)) in self.records.iter().enumerate() {
            if idx % PGEN_VARIANTS_PER_BLOCK == 0 {
                hdr.write_u64(offset);
            }
            offset = offset
                .checked_add(u64::from(len))
                .ok_or(CoreError::IntegerOverflow {
                    context: "PGEN file byte offset",
                })?;
        }
        // Per PLINK 2 (`PwcFinish`), each 65,536-variant block holds its packed record types
        // followed by its record lengths.
        for block in self.records.chunks(PGEN_VARIANTS_PER_BLOCK) {
            if wide_types {
                for &(vrtype, _) in block {
                    hdr.write_u8(vrtype);
                }
            }
            for pair in block.chunks(2).filter(|_| !wide_types) {
                let nibble = |i: usize| pair.get(i).map_or(0, |&(vrtype, _)| vrtype & 0x0F);
                hdr.write_u8(nibble(0) | (nibble(1) << 4));
            }
            for &(_, len) in block {
                write_le_u32_n(&mut hdr, len, len_byte_ct);
            }
        }
        Ok(hdr.into_bytes())
    }
}
