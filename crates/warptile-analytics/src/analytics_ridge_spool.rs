//! Out-of-core Zstd-compressed prediction spool for [`crate::analytics_ridge_combine`] (`#25`).

use std::borrow::Cow;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom, Write};
use std::ops::Range;
use std::sync::Mutex;

use warptile_core::CoreError;

use crate::analytics_ridge::SHARES;

/// Slots that are read or streamed at once (must be a multiple of 64).
pub(crate) const SLOTS_AT_ONCE: usize = 16_384;
/// Fast Zstd level for temporary prediction and Gram spools.
pub(super) const SPOOL_ZSTD_LEVEL: i32 = 1;

/// Metadata for one Zstd-compressed `(column, chunk)` slice in the out-of-core spool.
#[derive(Clone, Copy)]
struct SpoolSlice {
    offset: u64,
    comp_len: u32,
    raw_len: u32,
}

/// Zstd-compressed sequential spool holding Level-0 block predictions.
struct ZstdSpool {
    file: Mutex<File>,
    next_offset: u64,
    /// `blocks[block_idx][col_idx][chunk_idx]` -> compressed slice on disk.
    index: Vec<Vec<Vec<SpoolSlice>>>,
}

/// Predictions of the first step. A block has a column for each trait and shrinkage, with a value
/// for each slot.
pub(crate) struct Predictions {
    slots: usize,
    width: usize,
    /// By block, its contig.
    contigs: Vec<usize>,
    values: Values,
}

enum Values {
    Memory(Vec<Vec<f32>>),
    Spool(ZstdSpool),
}

/// Incremental writer appending `SLOTS_AT_ONCE`-slot chunks of one Level-0 block to [`ZstdSpool`].
pub(crate) struct SpooledBlockWriter<'a> {
    predictions: &'a mut Predictions,
    col_chunks: Vec<Vec<SpoolSlice>>,
}

impl SpooledBlockWriter<'_> {
    /// Compresses and appends one `slot_len`-slot chunk (`width` columns, column-major) to disk.
    pub(crate) fn write_chunk(&mut self, buf: &[f32], slot_len: usize) -> Result<(), CoreError> {
        let Values::Spool(spool) = &mut self.predictions.values else {
            return Err(CoreError::Codec(
                "internal error: spooled write on in-memory Predictions".to_owned(),
            ));
        };
        let file = spool.file.get_mut().map_err(|_| poisoned())?;
        let mut raw = Vec::with_capacity(slot_len.saturating_mul(4));
        for (col, chunks) in self.col_chunks.iter_mut().enumerate() {
            let start = col.saturating_mul(slot_len);
            let slice = buf
                .get(start..start.saturating_add(slot_len))
                .ok_or_else(|| {
                    CoreError::Codec(format!(
                        "ridge prediction spool short write buffer for column {col}: need \
                         {slot_len} slots"
                    ))
                })?;
            raw.clear();
            raw.extend(slice.iter().flat_map(|x| x.to_le_bytes()));
            let compressed =
                zstd::bulk::compress(&raw, SPOOL_ZSTD_LEVEL).map_err(|e| failed(&e))?;
            let offset = spool.next_offset;
            file.write_all(&compressed).map_err(|e| failed(&e))?;
            let comp_len =
                u32::try_from(compressed.len()).map_err(|_| CoreError::IntegerOverflow {
                    context: "spool chunk len",
                })?;
            let raw_len = u32::try_from(raw.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "spool raw len",
            })?;
            spool.next_offset = spool.next_offset.saturating_add(u64::from(comp_len));
            chunks.push(SpoolSlice {
                offset,
                comp_len,
                raw_len,
            });
        }
        Ok(())
    }

    /// Commits this block's chunk index to the spool.
    pub(crate) fn finish(self) {
        if let Values::Spool(spool) = &mut self.predictions.values {
            spool.index.push(self.col_chunks);
        }
    }
}

pub(super) fn failed(error: &std::io::Error) -> CoreError {
    CoreError::Codec(format!(
        "predictions of the blocks do not go through a file in {}: {error}",
        std::env::temp_dir().display()
    ))
}

fn poisoned() -> CoreError {
    CoreError::Codec("another thread stopped while it read predictions".to_owned())
}

impl Predictions {
    pub(crate) fn new(slots: usize, width: usize, to_file: bool) -> Result<Self, CoreError> {
        let values = if to_file {
            let file = tempfile::tempfile().map_err(|e| failed(&e))?;
            Values::Spool(ZstdSpool {
                file: Mutex::new(file),
                next_offset: 0,
                index: Vec::new(),
            })
        } else {
            Values::Memory(Vec::new())
        };
        Ok(Self {
            slots,
            width,
            contigs: Vec::new(),
            values,
        })
    }

    /// Adds the full in-RAM columns of a block of sites.
    pub(crate) fn push_in_ram(
        &mut self,
        contig: usize,
        columns: Vec<f32>,
    ) -> Result<(), CoreError> {
        self.contigs.push(contig);
        match &mut self.values {
            Values::Memory(blocks) => blocks.push(columns),
            Values::Spool(_) => {
                return Err(CoreError::Codec(
                    "internal error: in-RAM push on spooled Predictions".to_owned(),
                ));
            }
        }
        Ok(())
    }

    /// Starts streaming a new block into the Zstd spool.
    pub(crate) fn begin_spooled_block(
        &mut self,
        contig: usize,
    ) -> Result<SpooledBlockWriter<'_>, CoreError> {
        if !matches!(self.values, Values::Spool(_)) {
            return Err(CoreError::Codec(
                "internal error: spooled block started on in-RAM Predictions".to_owned(),
            ));
        }
        self.contigs.push(contig);
        let n_chunks = self.slots.div_ceil(SLOTS_AT_ONCE).max(1);
        let col_chunks = (0..self.width)
            .map(|_| Vec::with_capacity(n_chunks))
            .collect();
        Ok(SpooledBlockWriter {
            predictions: self,
            col_chunks,
        })
    }

    pub(super) fn in_file(&self) -> bool {
        matches!(self.values, Values::Spool(_))
    }

    /// Contigs of the predictors of a trait.
    pub(super) fn predictors(&self) -> Vec<usize> {
        let contigs = self.contigs.iter();
        contigs.flat_map(|c| SHARES.map(|_| *c)).collect()
    }

    /// Slots `range` of the predictors of trait `nth`.
    pub(super) fn read(
        &self,
        nth: usize,
        range: &Range<usize>,
    ) -> Result<Vec<Cow<'_, [f32]>>, CoreError> {
        let shares = SHARES.len();
        let col_range = nth.saturating_mul(shares)..nth.saturating_add(1).saturating_mul(shares);
        let mut out = Vec::with_capacity(self.contigs.len().saturating_mul(shares));
        match &self.values {
            Values::Memory(blocks) => {
                for block in blocks {
                    for col in col_range.clone() {
                        let start = col.saturating_mul(self.slots).saturating_add(range.start);
                        let values = block.get(start..start.saturating_add(range.len()));
                        out.push(Cow::Borrowed(values.unwrap_or_default()));
                    }
                }
            }
            Values::Spool(spool) => {
                if range.is_empty() {
                    for _ in 0..self.contigs.len().saturating_mul(shares) {
                        out.push(Cow::Owned(Vec::new()));
                    }
                    return Ok(out);
                }
                let first_chunk = range.start / SLOTS_AT_ONCE;
                let last_chunk = range.end.saturating_sub(1) / SLOTS_AT_ONCE;
                let mut file = spool.file.lock().map_err(|_| poisoned())?;
                let mut comp_buf = Vec::new();
                for block_idx in &spool.index {
                    for col in col_range.clone() {
                        let mut vals = Vec::with_capacity(range.len());
                        let chunks = block_idx.get(col).map_or(&[][..], Vec::as_slice);
                        for chunk_idx in first_chunk..=last_chunk {
                            let Some(&slice) = chunks.get(chunk_idx) else {
                                return Err(CoreError::Codec(format!(
                                    "ridge prediction spool missing chunk {chunk_idx} for column \
                                     {col}"
                                )));
                            };
                            let c_len = usize::try_from(slice.comp_len).unwrap_or(0);
                            let r_len = usize::try_from(slice.raw_len).unwrap_or(0);
                            comp_buf.resize(c_len, 0);
                            file.seek(SeekFrom::Start(slice.offset))
                                .map_err(|e| failed(&e))?;
                            file.read_exact(&mut comp_buf).map_err(|e| failed(&e))?;
                            let raw =
                                zstd::bulk::decompress(&comp_buf, r_len).map_err(|e| failed(&e))?;
                            if raw.len() != r_len || !raw.len().is_multiple_of(4) {
                                return Err(CoreError::Codec(format!(
                                    "ridge prediction spool chunk {chunk_idx} size mismatch: got \
                                     {} bytes, expected {r_len}",
                                    raw.len()
                                )));
                            }
                            let chunk_slot_start = chunk_idx.saturating_mul(SLOTS_AT_ONCE);
                            let lo = range.start.saturating_sub(chunk_slot_start);
                            let hi = range
                                .end
                                .saturating_sub(chunk_slot_start)
                                .min(raw.len() / 4);
                            let byte_slice = raw
                                .get(lo.saturating_mul(4)..hi.saturating_mul(4))
                                .unwrap_or_default();
                            let (words, _) = byte_slice.as_chunks::<4>();
                            vals.extend(words.iter().map(|b| f32::from_le_bytes(*b)));
                        }
                        if vals.len() != range.len() {
                            return Err(CoreError::Codec(format!(
                                "ridge prediction spool short read for column {col}: got {}, \
                                 expected {}",
                                vals.len(),
                                range.len()
                            )));
                        }
                        out.push(Cow::Owned(vals));
                    }
                }
            }
        }
        Ok(out)
    }
}
