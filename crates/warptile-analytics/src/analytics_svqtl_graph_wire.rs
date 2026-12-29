//! Versioned, CRC32-verified binary wire persistence (`WHPG` v1) for [`PhasedHaplotypeGraph`].

use std::path::Path;

use warptile_codec::WsylBlock;
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{ContigId, CoreError, WindowId};

use super::{
    BACKING_CLADES, BACKING_WSYL, GraphBacking, MAGIC_WHPG_V1, PhasedHaplotypeGraph, WHPG_VERSION,
};

fn decode_wsyl_backing(cur: &mut WireCursor<'_>) -> Result<GraphBacking, CoreError> {
    let n_blocks = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "WHPG block count",
    })?;
    let mut blocks = Vec::with_capacity(n_blocks.min(cur.remaining() / 4));
    let mut variant_count = 0_usize;
    for _ in 0..n_blocks {
        let raw = cur.read_bytes_u32()?;
        let b = WsylBlock::decode_wire(raw)?;
        variant_count = variant_count.saturating_add(b.site_keys().len());
        blocks.push(b);
    }
    Ok(GraphBacking::Wsyl {
        blocks,
        variant_count,
    })
}

fn decode_clades_backing(
    cur: &mut WireCursor<'_>,
    n_samples: usize,
) -> Result<GraphBacking, CoreError> {
    let n_clades = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "WHPG clade count",
    })?;
    let mut clades = Vec::with_capacity(n_clades.min(cur.remaining() / 4));
    for _ in 0..n_clades {
        let m_len = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
            context: "WHPG clade member count",
        })?;
        let mut members = Vec::with_capacity(m_len.min(cur.remaining() / 4));
        for _ in 0..m_len {
            let s = cur.read_u32()?;
            if usize::try_from(s).ok().is_none_or(|u| u >= n_samples) {
                return Err(CoreError::Codec("WHPG sample out of bounds".to_owned()));
            }
            members.push(s);
        }
        clades.push(members);
    }
    let n_vars = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "WHPG variant count",
    })?;
    let mut variant_postings = Vec::with_capacity(n_vars.min(cur.remaining() / 4));
    for _ in 0..n_vars {
        let p_len = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
            context: "WHPG posting count",
        })?;
        let mut postings = Vec::with_capacity(p_len.min(cur.remaining() / 5));
        for _ in 0..p_len {
            let cid = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
                context: "WHPG clade id",
            })?;
            if cid >= clades.len() {
                return Err(CoreError::Codec("WHPG clade id out of bounds".to_owned()));
            }
            let w = cur.read_u8()?;
            if w != 1 && w != 2 {
                return Err(CoreError::Codec("WHPG invalid dosage weight".to_owned()));
            }
            postings.push((cid, f64::from(w)));
        }
        variant_postings.push(postings);
    }
    Ok(GraphBacking::Clades {
        clades,
        variant_postings,
    })
}

impl PhasedHaplotypeGraph {
    /// Serializes this graph to its versioned, CRC32-verified binary wire form (`WHPG` v1).
    ///
    /// # Errors
    /// Returns [`CoreError`] on length overflow or `WSYL` serialization errors.
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        w.write_raw(&MAGIC_WHPG_V1);
        w.write_u8(WHPG_VERSION);
        let kind = match self.backing {
            GraphBacking::Clades { .. } => BACKING_CLADES,
            GraphBacking::Wsyl { .. } => BACKING_WSYL,
        };
        w.write_u8(kind);
        w.write_u8(u8::from(self.window.is_some()));
        w.write_u8(0);
        w.write_u32(
            u32::try_from(self.n_samples).map_err(|_| CoreError::IntegerOverflow {
                context: "WHPG n_samples",
            })?,
        );
        w.write_raw(&self.cohort_digest);
        if let Some(win) = self.window {
            w.write_u16(win.contig.0);
            w.write_u32(win.window_idx);
        }
        match &self.backing {
            GraphBacking::Wsyl { blocks, .. } => {
                w.write_u32(u32::try_from(blocks.len()).map_err(|_| {
                    CoreError::IntegerOverflow {
                        context: "WHPG block count",
                    }
                })?);
                for block in blocks {
                    let raw = block.encode_wire()?;
                    w.write_bytes_u32(&raw)?;
                }
            }
            GraphBacking::Clades {
                clades,
                variant_postings,
            } => {
                w.write_u32(u32::try_from(clades.len()).map_err(|_| {
                    CoreError::IntegerOverflow {
                        context: "WHPG clade count",
                    }
                })?);
                for members in clades {
                    w.write_u32(u32::try_from(members.len()).map_err(|_| {
                        CoreError::IntegerOverflow {
                            context: "WHPG clade member count",
                        }
                    })?);
                    for &s in members {
                        w.write_u32(s);
                    }
                }
                w.write_u32(u32::try_from(variant_postings.len()).map_err(|_| {
                    CoreError::IntegerOverflow {
                        context: "WHPG variant count",
                    }
                })?);
                for postings in variant_postings {
                    w.write_u32(u32::try_from(postings.len()).map_err(|_| {
                        CoreError::IntegerOverflow {
                            context: "WHPG posting count",
                        }
                    })?);
                    for &(cid, weight) in postings {
                        w.write_u32(u32::try_from(cid).map_err(|_| {
                            CoreError::IntegerOverflow {
                                context: "WHPG clade id",
                            }
                        })?);
                        w.write_u8(if weight > 1.5 { 2 } else { 1 });
                    }
                }
            }
        }
        let crc = w.crc32();
        w.write_u32(crc);
        Ok(w.into_bytes())
    }

    /// Decodes and CRC32-verifies a [`PhasedHaplotypeGraph`] written by [`Self::encode_wire`].
    ///
    /// # Errors
    /// Returns [`CoreError`] on bad magic, version, checksum, or truncated/invalid body.
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        let body_len = bytes
            .len()
            .checked_sub(4)
            .ok_or_else(|| CoreError::Codec("WHPG payload too short".to_owned()))?;
        let (body, crc_slice) = bytes.split_at(body_len);
        let expected_crc = u32::from_le_bytes(
            crc_slice
                .try_into()
                .map_err(|_| CoreError::Codec("WHPG CRC slice mismatch".to_owned()))?,
        );
        verify_crc32(body, expected_crc)?;

        let mut cur = WireCursor::new(body);
        if cur.read_array::<4>()? != MAGIC_WHPG_V1 {
            return Err(CoreError::Codec("invalid WHPG magic".to_owned()));
        }
        let version = cur.read_u8()?;
        if version != WHPG_VERSION {
            return Err(CoreError::Codec(format!(
                "unsupported WHPG version {version}"
            )));
        }
        let kind = cur.read_u8()?;
        let has_win = cur.read_u8()?;
        let reserved = cur.read_u8()?;
        if reserved != 0 || has_win > 1 {
            return Err(CoreError::Codec("invalid WHPG header flags".to_owned()));
        }
        let n_samples =
            usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
                context: "WHPG n_samples",
            })?;
        let cohort_digest = cur.read_array::<32>()?;
        let window = if has_win == 1 {
            Some(WindowId {
                contig: ContigId(cur.read_u16()?),
                window_idx: cur.read_u32()?,
            })
        } else {
            None
        };
        let backing = match kind {
            BACKING_WSYL => decode_wsyl_backing(&mut cur)?,
            BACKING_CLADES => decode_clades_backing(&mut cur, n_samples)?,
            _ => {
                return Err(CoreError::Codec(format!(
                    "unknown WHPG backing kind {kind}"
                )));
            }
        };
        if !cur.is_eof() {
            return Err(CoreError::Codec(
                "trailing bytes in WHPG payload".to_owned(),
            ));
        }
        Ok(Self {
            n_samples,
            cohort_digest,
            window,
            backing,
        })
    }

    /// Persists this graph atomically to `path`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors or [`CoreError::Codec`] on encoding errors.
    pub fn save_to_path(&self, path: &Path) -> Result<(), CoreError> {
        let bytes = self.encode_wire()?;
        let tmp = path.with_extension(format!("whpg.{}.tmp", std::process::id()));
        std::fs::write(&tmp, &bytes)
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", tmp.display())))?;
        std::fs::rename(&tmp, path)
            .map_err(|e| CoreError::Storage(format!("rename {}: {e}", path.display())))?;
        Ok(())
    }

    /// Loads and CRC32-verifies a persisted [`PhasedHaplotypeGraph`] from `path`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors or [`CoreError::Codec`] on corruption.
    pub fn load_from_path(path: &Path) -> Result<Self, CoreError> {
        let bytes = std::fs::read(path)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
        Self::decode_wire(&bytes)
    }
}
