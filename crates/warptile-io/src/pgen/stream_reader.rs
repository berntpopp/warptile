//! File-backed streaming `.pgen` reader (`0x02`/`0x03`/`0x10`) streaming one 65,536-variant
//! vblock header table at a time (`<= 320 KiB` metadata RAM even at 90M variants).

use std::fs::File;
use std::io::{BufReader, Seek as _, SeekFrom};
use std::path::Path;

use warptile_core::CoreError;

use super::fixed::{PGEN_MODE_FIXED_DOSAGE, PGEN_MODE_FIXED_HARDCALL, PGEN_VRTYPE_DOSAGE_DENSE};
use super::{
    PGEN_MAGIC, PGEN_MAX_SAMPLE_CT, PGEN_MAX_VARIANT_CT, PGEN_MODE_VARIABLE,
    PGEN_VARIANTS_PER_BLOCK,
};

/// File-backed streaming `.pgen` reader supporting fixed modes (`0x02`, `0x03`) and variable mode
/// (`0x10`) by streaming one 65,536-variant vblock header table at a time (`<= 320 KiB` RAM).
pub(crate) struct PgenFileStreamer {
    pub(crate) variant_ct: u32,
    pub(crate) sample_ct: u32,
    kind: PgenStreamKind,
    data_reader: BufReader<File>,
    emitted: u32,
}

enum PgenStreamKind {
    Fixed {
        vrtype: u8,
        rec_len: usize,
    },
    Variable {
        header_file: File,
        header_table_pos: u64,
        vrec_len_byte_ct: u8,
        is_8bit_vrtype: bool,
        block_offsets: Vec<u64>,
        cur_block_idx: usize,
        cur_block_types: Vec<u8>,
        cur_block_lens: Vec<u32>,
        cur_block_local: usize,
        running_data_offset: u64,
    },
}

impl PgenFileStreamer {
    #[allow(clippy::too_many_lines)]
    pub(crate) fn open(path: &Path) -> Result<Self, CoreError> {
        let mut header_file = File::open(path)
            .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
        let file_len = header_file
            .metadata()
            .map_err(|e| CoreError::Storage(format!("stat {}: {e}", path.display())))?
            .len();

        let mut prefix = [0_u8; 12];
        read_exact_pgen(&mut header_file, &mut prefix)?;
        if [prefix[0], prefix[1]] != PGEN_MAGIC {
            return Err(CoreError::Codec(format!(
                "invalid PGEN magic {:02x?}, expected {PGEN_MAGIC:02x?}",
                [prefix[0], prefix[1]]
            )));
        }
        let mode = prefix[2];
        if mode != PGEN_MODE_VARIABLE
            && mode != PGEN_MODE_FIXED_HARDCALL
            && mode != PGEN_MODE_FIXED_DOSAGE
        {
            return Err(CoreError::Codec(format!(
                "unsupported PGEN mode {mode:#04x}, expected 0x02, 0x03, or {PGEN_MODE_VARIABLE:#04x}"
            )));
        }
        let variant_ct = u32::from_le_bytes([prefix[3], prefix[4], prefix[5], prefix[6]]);
        let sample_ct = u32::from_le_bytes([prefix[7], prefix[8], prefix[9], prefix[10]]);
        let header_flags = prefix[11];
        if variant_ct > PGEN_MAX_VARIANT_CT {
            return Err(CoreError::Codec(format!(
                "PGEN variant_ct {variant_ct} exceeds maximum {PGEN_MAX_VARIANT_CT}"
            )));
        }
        if sample_ct > PGEN_MAX_SAMPLE_CT || (variant_ct > 0 && sample_ct == 0) {
            return Err(CoreError::Codec(format!(
                "invalid PGEN sample_ct {sample_ct} (must be in 1..={PGEN_MAX_SAMPLE_CT})"
            )));
        }

        let v_u64 = u64::from(variant_ct);
        let n_u64 = u64::from(sample_ct);

        if mode == PGEN_MODE_FIXED_HARDCALL || mode == PGEN_MODE_FIXED_DOSAGE {
            let extra = if (header_flags >> 6) == 3 {
                v_u64.div_ceil(8)
            } else {
                0
            };
            let body_start = 12_u64.saturating_add(extra);
            if body_start > file_len {
                return Err(CoreError::WireEof {
                    needed: usize::try_from(body_start).unwrap_or(usize::MAX),
                    remaining: usize::try_from(file_len).unwrap_or(usize::MAX),
                });
            }
            let remaining = file_len - body_start;
            let hardcall_bytes = n_u64.div_ceil(4);
            let dosage_bytes = n_u64.saturating_mul(2);
            let expected_hard = v_u64.saturating_mul(hardcall_bytes);
            let per_var_dosage = hardcall_bytes.saturating_add(dosage_bytes);
            let expected_dosage = v_u64.saturating_mul(per_var_dosage);
            let (has_dosages, rec_len_u64) = if mode == PGEN_MODE_FIXED_DOSAGE
                && v_u64 > 0
                && remaining == expected_dosage
            {
                (true, per_var_dosage)
            } else if remaining == expected_hard {
                (false, hardcall_bytes)
            } else if remaining < expected_hard {
                return Err(CoreError::WireEof {
                    needed: usize::try_from(expected_hard).unwrap_or(usize::MAX),
                    remaining: usize::try_from(remaining).unwrap_or(usize::MAX),
                });
            } else {
                return Err(CoreError::Codec(format!(
                    "PGEN mode {mode:#04x} body length mismatch: got {remaining} bytes, expected {expected_hard}"
                )));
            };
            let rec_len = usize::try_from(rec_len_u64).map_err(|_| CoreError::IntegerOverflow {
                context: "PGEN fixed record length",
            })?;
            let mut data_file = File::open(path)
                .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
            data_file
                .seek(SeekFrom::Start(body_start))
                .map_err(|e| CoreError::Storage(format!("seek PGEN body: {e}")))?;
            return Ok(Self {
                variant_ct,
                sample_ct,
                kind: PgenStreamKind::Fixed {
                    vrtype: if has_dosages {
                        PGEN_VRTYPE_DOSAGE_DENSE
                    } else {
                        0
                    },
                    rec_len,
                },
                data_reader: BufReader::with_capacity(256 * 1024, data_file),
                emitted: 0,
            });
        }

        if (header_flags & 0x0F) >= 8
            || ((header_flags >> 4) & 0x03) != 0
            || (header_flags >> 6) == 3
        {
            return Err(CoreError::Codec(format!(
                "unsupported PGEN header_ctrl byte {header_flags:#04x}"
            )));
        }
        let vrec_len_byte_ct = (header_flags & 0x03).saturating_add(1);
        let is_8bit_vrtype = (header_flags & 0x0C) != 0;
        let v_usize = usize::try_from(variant_ct).map_err(|_| CoreError::IntegerOverflow {
            context: "PGEN variant_ct",
        })?;
        let block_ct = v_usize.div_ceil(PGEN_VARIANTS_PER_BLOCK);
        let block_table_bytes = u64::try_from(block_ct).unwrap_or(0).saturating_mul(8);
        let vrtype_bytes = if is_8bit_vrtype {
            v_u64
        } else {
            let mut sum = 0_u64;
            for b in 0..block_ct {
                let start = b.saturating_mul(PGEN_VARIANTS_PER_BLOCK);
                let ct = v_usize.saturating_sub(start).min(PGEN_VARIANTS_PER_BLOCK);
                sum = sum.saturating_add(u64::try_from(ct.div_ceil(2)).unwrap_or(0));
            }
            sum
        };
        let len_table_bytes = v_u64.saturating_mul(u64::from(vrec_len_byte_ct));
        let header_end = 12_u64
            .saturating_add(block_table_bytes)
            .saturating_add(vrtype_bytes)
            .saturating_add(len_table_bytes);
        if header_end > file_len {
            return Err(CoreError::WireEof {
                needed: usize::try_from(header_end).unwrap_or(usize::MAX),
                remaining: usize::try_from(file_len).unwrap_or(usize::MAX),
            });
        }

        let mut block_offsets = Vec::with_capacity(block_ct);
        let mut raw_offs = vec![0_u8; block_ct.saturating_mul(8)];
        read_exact_pgen(&mut header_file, &mut raw_offs)?;
        for &arr in raw_offs.as_chunks::<8>().0 {
            block_offsets.push(u64::from_le_bytes(arr));
        }
        let header_table_pos = 12_u64.saturating_add(block_table_bytes);
        let mut data_file = File::open(path)
            .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
        data_file
            .seek(SeekFrom::Start(header_end))
            .map_err(|e| CoreError::Storage(format!("seek PGEN data: {e}")))?;

        Ok(Self {
            variant_ct,
            sample_ct,
            kind: PgenStreamKind::Variable {
                header_file,
                header_table_pos,
                vrec_len_byte_ct,
                is_8bit_vrtype,
                block_offsets,
                cur_block_idx: 0,
                cur_block_types: Vec::new(),
                cur_block_lens: Vec::new(),
                cur_block_local: 0,
                running_data_offset: header_end,
            },
            data_reader: BufReader::with_capacity(256 * 1024, data_file),
            emitted: 0,
        })
    }

    #[allow(clippy::too_many_lines)]
    pub(crate) fn next_record(&mut self) -> Result<(u8, Vec<u8>), CoreError> {
        if self.emitted >= self.variant_ct {
            return Err(CoreError::WireEof {
                needed: 1,
                remaining: 0,
            });
        }
        let idx = self.emitted;
        self.emitted = self.emitted.saturating_add(1);
        match &mut self.kind {
            PgenStreamKind::Fixed { vrtype, rec_len } => {
                let mut buf = vec![0_u8; *rec_len];
                read_exact_pgen(&mut self.data_reader, &mut buf)?;
                Ok((*vrtype, buf))
            }
            PgenStreamKind::Variable {
                header_file,
                header_table_pos,
                vrec_len_byte_ct,
                is_8bit_vrtype,
                block_offsets,
                cur_block_idx,
                cur_block_types,
                cur_block_lens,
                cur_block_local,
                running_data_offset,
            } => {
                if *cur_block_local >= cur_block_types.len() {
                    let v_usize = usize::try_from(self.variant_ct).unwrap_or(0);
                    let block_start = cur_block_idx.saturating_mul(PGEN_VARIANTS_PER_BLOCK);
                    let block_v_ct = v_usize
                        .saturating_sub(block_start)
                        .min(PGEN_VARIANTS_PER_BLOCK);
                    if let Some(&expected_off) = block_offsets.get(*cur_block_idx)
                        && expected_off != *running_data_offset
                    {
                        return Err(CoreError::Codec(format!(
                            "PGEN block offset mismatch at variant {idx}: header={expected_off}, actual={running_data_offset}"
                        )));
                    }
                    header_file
                        .seek(SeekFrom::Start(*header_table_pos))
                        .map_err(|e| CoreError::Storage(format!("seek PGEN vblock table: {e}")))?;

                    cur_block_types.clear();
                    cur_block_types.reserve(block_v_ct);
                    let vt_bytes = if *is_8bit_vrtype {
                        block_v_ct
                    } else {
                        block_v_ct.div_ceil(2)
                    };
                    let mut raw_vt = vec![0_u8; vt_bytes];
                    read_exact_pgen(header_file, &mut raw_vt)?;
                    if *is_8bit_vrtype {
                        cur_block_types.extend_from_slice(&raw_vt);
                    } else {
                        if block_v_ct % 2 == 1
                            && let Some(&last_b) = raw_vt.last()
                            && (last_b >> 4) != 0
                        {
                            return Err(CoreError::Codec(
                                "nonzero trailing nibble in PGEN vrtype header byte".to_owned(),
                            ));
                        }
                        for local_i in 0..block_v_ct {
                            let byte = raw_vt.get(local_i / 2).copied().unwrap_or(0);
                            cur_block_types.push(if local_i % 2 == 0 {
                                byte & 0x0F
                            } else {
                                byte >> 4
                            });
                        }
                    }

                    let len_width = usize::from(*vrec_len_byte_ct);
                    let mut raw_lens = vec![0_u8; block_v_ct.saturating_mul(len_width)];
                    read_exact_pgen(header_file, &mut raw_lens)?;
                    cur_block_lens.clear();
                    cur_block_lens.reserve(block_v_ct);
                    for chunk in raw_lens.chunks_exact(len_width) {
                        let mut val = 0_u32;
                        for (shift, &b) in chunk.iter().enumerate() {
                            let bits = u32::try_from(shift.saturating_mul(8)).unwrap_or(0);
                            val |= u32::from(b) << bits;
                        }
                        cur_block_lens.push(val);
                    }

                    let table_delta =
                        u64::try_from(vt_bytes.saturating_add(raw_lens.len())).unwrap_or(0);
                    *header_table_pos = header_table_pos.saturating_add(table_delta);
                    *cur_block_idx = cur_block_idx.saturating_add(1);
                    *cur_block_local = 0;
                }

                let vrtype = cur_block_types.get(*cur_block_local).copied().unwrap_or(0);
                let vlen = cur_block_lens.get(*cur_block_local).copied().unwrap_or(0);
                *cur_block_local = cur_block_local.saturating_add(1);
                *running_data_offset = running_data_offset.saturating_add(u64::from(vlen));

                let vlen_usize = usize::try_from(vlen).map_err(|_| CoreError::IntegerOverflow {
                    context: "PGEN variant record length",
                })?;
                let mut buf = vec![0_u8; vlen_usize];
                read_exact_pgen(&mut self.data_reader, &mut buf)?;
                Ok((vrtype, buf))
            }
        }
    }
}

fn read_exact_pgen<R: std::io::Read>(reader: &mut R, dst: &mut [u8]) -> Result<(), CoreError> {
    reader.read_exact(dst).map_err(|e| {
        if e.kind() == std::io::ErrorKind::UnexpectedEof {
            CoreError::WireEof {
                needed: dst.len(),
                remaining: 0,
            }
        } else {
            CoreError::Storage(format!("read PGEN: {e}"))
        }
    })
}
