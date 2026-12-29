//! GBWT RLE node-record decoder and $O(\log R)$ LF-mapping helper for native VG `.gbz` files.

use warptile_core::CoreError;

use crate::gbz_vg_sds::read_gbwt_bytecode;

/// Maximum permitted total BWT runs across all records in a single VG `.gbz` file.
pub(crate) const MAX_TOTAL_BWT_RUNS: u64 = 16_000_000;
/// Maximum permitted total BWT edges across all records in a single VG `.gbz` file.
pub(crate) const MAX_TOTAL_BWT_EDGES: u64 = 16_000_000;

/// Decoded outgoing edge `(dest_gbwt_node, rank_before_v)` of one GBWT record.
#[derive(Debug, Clone, Copy)]
pub(crate) struct GbwtEdge {
    pub(crate) dest: u64,
    pub(crate) rank: u64,
}

/// Decoded RLE run inside a GBWT record body with precomputed prefix offsets for $O(\log R)$ LF.
#[derive(Debug, Clone, Copy)]
pub(crate) struct GbwtRun {
    pub(crate) edge_idx: usize,
    /// Cumulative start offset of this run within the record.
    pub(crate) cum_start: u64,
    /// Cumulative exclusive end offset (`cum_start + len`) of this run within the record.
    pub(crate) cum_end: u64,
    /// Cumulative rank (`edge.rank + sum of prior run lengths for edge_idx`) at `cum_start`.
    pub(crate) base_rank: u64,
}

/// Decoded GBWT node record for one effective alphabet symbol.
#[derive(Debug, Clone, Default)]
pub(crate) struct GbwtRecord {
    pub(crate) edges: Vec<GbwtEdge>,
    pub(crate) runs: Vec<GbwtRun>,
}

impl GbwtRecord {
    /// Total number of BWT entries (sum of run lengths) in this record.
    #[must_use]
    pub(crate) fn total_len(&self) -> u64 {
        self.runs.last().map_or(0, |r| r.cum_end)
    }

    /// Decodes a single GBWT node record from its byte slice, enforcing global edge & run budgets,
    /// `sigma <= max_records`, and strictly ascending outgoing edge destinations.
    #[expect(
        clippy::too_many_lines,
        reason = "GBWT RLE record decoder with edge/run caps and cumulative prefix ranks"
    )]
    pub(crate) fn decode(
        slice: &[u8],
        max_records: u64,
        total_edges: &mut u64,
        total_runs: &mut u64,
    ) -> Result<Self, CoreError> {
        if slice.is_empty() {
            return Ok(Self::default());
        }
        let mut pos = 0_usize;
        let sigma = read_gbwt_bytecode(slice, &mut pos)?;
        if sigma == 0 {
            return Ok(Self::default());
        }
        if sigma > max_records {
            return Err(CoreError::Codec(format!(
                "VG GBWT record local alphabet sigma ({sigma}) exceeds record count ({max_records})"
            )));
        }
        *total_edges = total_edges.saturating_add(sigma);
        if *total_edges > MAX_TOTAL_BWT_EDGES {
            return Err(CoreError::Codec(format!(
                "VG GBWT total edge count exceeds safety bound {MAX_TOTAL_BWT_EDGES}"
            )));
        }
        let sigma_usize = usize::try_from(sigma).map_err(|_| CoreError::IntegerOverflow {
            context: "GBWT local alphabet sigma",
        })?;
        let mut edges = Vec::with_capacity(sigma_usize.min(4096));
        let mut prev_dest = 0_u64;
        for edge_i in 0..sigma_usize {
            let delta = read_gbwt_bytecode(slice, &mut pos)?;
            let rank = read_gbwt_bytecode(slice, &mut pos)?;
            if edge_i > 0 && delta == 0 {
                return Err(CoreError::Codec(
                    "VG GBWT outgoing edges are not strictly ascending".to_owned(),
                ));
            }
            let dest = prev_dest
                .checked_add(delta)
                .ok_or(CoreError::IntegerOverflow {
                    context: "GBWT edge destination",
                })?;
            prev_dest = dest;
            edges.push(GbwtEdge { dest, rank });
        }
        let mut runs = Vec::new();
        let mut seen = 0_u64;
        let mut rank_for_edge: Vec<u64> = edges.iter().map(|e| e.rank).collect();
        while pos < slice.len() {
            *total_runs = total_runs.saturating_add(1);
            if *total_runs > MAX_TOTAL_BWT_RUNS {
                return Err(CoreError::Codec(format!(
                    "VG GBWT total run count exceeds safety bound {MAX_TOTAL_BWT_RUNS}"
                )));
            }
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
            let cum_end = seen
                .checked_add(run_len)
                .ok_or(CoreError::IntegerOverflow {
                    context: "GBWT record cumulative length",
                })?;
            let base_rank = rank_for_edge.get(edge_idx).copied().unwrap_or(0);
            if let Some(slot) = rank_for_edge.get_mut(edge_idx) {
                *slot = slot
                    .checked_add(run_len)
                    .ok_or(CoreError::IntegerOverflow {
                        context: "GBWT edge cumulative rank",
                    })?;
            }
            runs.push(GbwtRun {
                edge_idx,
                cum_start: seen,
                cum_end,
                base_rank,
            });
            seen = cum_end;
        }
        Ok(Self { edges, runs })
    }

    /// Evaluates `LF(offset)` in $O(\log R)$ time with zero allocations:
    /// returns `(dest_node, next_offset)` for a path visit at `offset`.
    pub(crate) fn lf(&self, offset: u64) -> Option<(u64, u64)> {
        let idx = self.runs.partition_point(|r| r.cum_end <= offset);
        let run = self.runs.get(idx)?;
        let edge = self.edges.get(run.edge_idx)?;
        let within = offset.saturating_sub(run.cum_start);
        let next_offset = run.base_rank.checked_add(within)?;
        Some((edge.dest, next_offset))
    }
}
