//! GBWT RLE node-record decoder and LF-mapping helper for native VG `.gbz` files.

use warptile_core::CoreError;

use crate::gbz_vg_sds::read_gbwt_bytecode;

/// Decoded outgoing edge `(dest_gbwt_node, rank_before_v)` of one GBWT record.
#[derive(Debug, Clone, Copy)]
pub(crate) struct GbwtEdge {
    pub(crate) dest: u64,
    pub(crate) rank: u64,
}

/// Decoded RLE run `(edge_index, run_length)` inside a GBWT record body.
#[derive(Debug, Clone, Copy)]
pub(crate) struct GbwtRun {
    pub(crate) edge_idx: usize,
    pub(crate) len: u64,
}

/// Decoded GBWT node record for one effective alphabet symbol.
#[derive(Debug, Clone, Default)]
pub(crate) struct GbwtRecord {
    pub(crate) edges: Vec<GbwtEdge>,
    pub(crate) runs: Vec<GbwtRun>,
}

impl GbwtRecord {
    /// Decodes a single GBWT node record from its byte slice.
    pub(crate) fn decode(slice: &[u8]) -> Result<Self, CoreError> {
        if slice.is_empty() {
            return Ok(Self::default());
        }
        let mut pos = 0_usize;
        let sigma = read_gbwt_bytecode(slice, &mut pos)?;
        if sigma == 0 {
            return Ok(Self::default());
        }
        let sigma_usize = usize::try_from(sigma).map_err(|_| CoreError::IntegerOverflow {
            context: "GBWT local alphabet sigma",
        })?;
        let mut edges = Vec::with_capacity(sigma_usize.min(4096));
        let mut prev_dest = 0_u64;
        for _ in 0..sigma_usize {
            let delta = read_gbwt_bytecode(slice, &mut pos)?;
            let rank = read_gbwt_bytecode(slice, &mut pos)?;
            let dest = prev_dest
                .checked_add(delta)
                .ok_or(CoreError::IntegerOverflow {
                    context: "GBWT edge destination",
                })?;
            prev_dest = dest;
            edges.push(GbwtEdge { dest, rank });
        }
        let mut runs = Vec::new();
        while pos < slice.len() {
            let (edge_val, run_len) = if sigma < 255 {
                let threshold = 256 / sigma;
                let first = u64::from(*slice.get(pos).ok_or(CoreError::WireEof {
                    needed: 1,
                    remaining: 0,
                })?);
                pos = pos.saturating_add(1);
                let val = first % sigma;
                let q = first / sigma;
                let len = if q + 1 < threshold {
                    q + 1
                } else {
                    let extra = read_gbwt_bytecode(slice, &mut pos)?;
                    threshold
                        .checked_add(extra)
                        .ok_or(CoreError::IntegerOverflow {
                            context: "GBWT run length",
                        })?
                };
                (val, len)
            } else {
                let val = read_gbwt_bytecode(slice, &mut pos)?;
                let len_minus_one = read_gbwt_bytecode(slice, &mut pos)?;
                let len = len_minus_one
                    .checked_add(1)
                    .ok_or(CoreError::IntegerOverflow {
                        context: "GBWT run length",
                    })?;
                (val, len)
            };
            let edge_idx = usize::try_from(edge_val).map_err(|_| CoreError::IntegerOverflow {
                context: "GBWT edge index",
            })?;
            if edge_idx >= edges.len() {
                return Err(CoreError::Codec(format!(
                    "GBWT run references edge {edge_idx} >= sigma {}",
                    edges.len()
                )));
            }
            runs.push(GbwtRun {
                edge_idx,
                len: run_len,
            });
        }
        Ok(Self { edges, runs })
    }

    /// Evaluates `LF(offset)`: returns `(dest_node, next_offset)` for a path visit at `offset`.
    pub(crate) fn lf(&self, offset: u64) -> Option<(u64, u64)> {
        let mut seen = 0_u64;
        let mut rank_for_edge = vec![0_u64; self.edges.len()];
        for run in &self.runs {
            let next_seen = seen.saturating_add(run.len);
            if offset < next_seen {
                let edge = self.edges.get(run.edge_idx)?;
                let within = offset.saturating_sub(seen);
                let prior = rank_for_edge.get(run.edge_idx).copied().unwrap_or(0);
                let next_offset = edge.rank.saturating_add(prior).saturating_add(within);
                return Some((edge.dest, next_offset));
            }
            if let Some(slot) = rank_for_edge.get_mut(run.edge_idx) {
                *slot = slot.saturating_add(run.len);
            }
            seen = next_seen;
        }
        None
    }
}
