//! Finds samples that are called on fewer copies on the line of an allele than elsewhere at its
//! position.
//!
//! Evidence is kept per position, where the most complete call counts, but the line of an allele
//! decides who was called for that allele. The samples listed here keep a record of that line, from
//! which [`Fact::Own`](warptile_catalog::Fact::Own) follows. Only positions with several lines, or
//! with a line inside a reference block, are looked at.

use std::collections::BTreeMap;

use rayon::prelude::*;
use warptile_catalog::{Fact, OwnFact};
use warptile_core::{AlleleFlags, AlleleUid, ContigId, WindowId};

use super::bulk::ParsedLine;
use super::bulk_stream_types::StreamedCallsetMeta;

/// Copies from which on a genotype counts as complete.
pub(super) const COMPLETE: u8 = 2;

/// Call of one sample for one allele of a line, where the position has a call of more copies, or
/// where other lines name the allele too and do not agree.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct OwnCall {
    pub(super) sample: u32,
    /// 1-based allele of the line.
    pub(super) alt: u16,
    /// Called copies on the lines of the allele. With [`COMPLETE`] ones nothing differs from the
    /// position, but all records are needed to tell.
    pub(super) copies: u8,
    /// No earlier line lists this call for the same allele.
    pub(super) first: bool,
}

/// Reference block of an earlier batch that reaches beyond it.
#[derive(Debug)]
struct OpenBlock {
    contig: ContigId,
    start: u32,
    end: u32,
    /// Called copies and end, per sample.
    samples: Vec<(u8, u32)>,
}

/// Reference blocks that later lines may lie in.
#[derive(Debug, Default)]
pub(super) struct OpenBlocks(Vec<OpenBlock>);

#[derive(Clone, Copy)]
enum Block<'b, 'l> {
    Open(&'b OpenBlock),
    Line(&'b ParsedLine<'l>),
}

impl Block<'_, '_> {
    /// Copies called by the block for `sample` at `pos`.
    fn copies(self, sample: u32, pos: u32) -> u8 {
        let index = usize::try_from(sample).unwrap_or(usize::MAX);
        let call = match self {
            Self::Open(block) => block.samples.get(index).copied(),
            Self::Line(line) => block_call(line, index),
        };
        call.filter(|&(_, end)| pos < end).map_or(0, |c| c.0)
    }
}

/// Copies and end that the reference block `line` gives a sample.
fn block_call(line: &ParsedLine<'_>, sample: usize) -> Option<(u8, u32)> {
    Some((line.called_copies(sample)?, line.block_end(sample)))
}

/// All that a batch says about one position.
struct Position<'b, 'l> {
    pos: u32,
    /// Ascending line indices.
    lines: Vec<usize>,
    blocks: Vec<Block<'b, 'l>>,
}

impl OpenBlocks {
    /// Fills [`ParsedLine::own`]. `lines` must hold all lines of a position, except for the blocks
    /// that began before.
    pub(super) fn note_own_calls(&mut self, lines: &mut [ParsedLine<'_>], samples: usize) {
        if samples == 0 {
            return;
        }
        let shared = shared_positions(lines, &self.0, samples);
        if !shared.is_empty() {
            let found: Vec<(usize, OwnCall)> =
                if shared.len() < 16 || rayon::current_thread_index().is_some() {
                    shared
                        .iter()
                        .flat_map(|position| own_calls_at(position, lines, samples))
                        .collect()
                } else {
                    shared
                        .par_iter()
                        .flat_map_iter(|position| own_calls_at(position, lines, samples))
                        .collect()
                };
            drop(shared);
            for (index, own) in found {
                if let Some(line) = lines.get_mut(index) {
                    line.own.push(own);
                    line.list_sample(own.sample);
                }
            }
            for line in &mut *lines {
                if !line.own.is_empty() {
                    line.own.sort_unstable();
                }
            }
        }
        self.carry_over(lines, samples);
    }

    /// Keeps the blocks that reach beyond the last line.
    fn carry_over(&mut self, lines: &[ParsedLine<'_>], samples: usize) {
        let Some(last) = lines.last().map(|l| (l.site.contig, l.site.pos_0based)) else {
            return;
        };
        self.0.retain(|b| b.contig == last.0 && b.end > last.1);
        for line in lines.iter().filter(|l| is_block(l)) {
            let site = &line.site;
            let end = longest_end(line, samples);
            if site.contig == last.0 && end > last.1 {
                let calls = (0..samples).map(|s| block_call(line, s).unwrap_or_default());
                self.0.push(OpenBlock {
                    contig: site.contig,
                    start: site.pos_0based,
                    end,
                    samples: calls.collect(),
                });
            }
        }
    }
}

fn is_block(line: &ParsedLine<'_>) -> bool {
    line.is_germline() && line.site.is_reference_only()
}

fn longest_end(line: &ParsedLine<'_>, samples: usize) -> u32 {
    // Without a length per sample all ends are equal.
    let samples = if line.has_block_lengths() { samples } else { 1 };
    let ends = (0..samples).map(|s| line.block_end(s));
    ends.max().unwrap_or(0)
}

/// Positions of alleles at which more than one line or block is evidence.
fn shared_positions<'b, 'l>(
    lines: &'b [ParsedLine<'l>],
    open: &'b [OpenBlock],
    samples: usize,
) -> Vec<Position<'b, 'l>> {
    let mut calls: Vec<(ContigId, u32, usize)> = Vec::new();
    let earlier = open.iter();
    let mut blocks: Vec<(ContigId, u32, u32, Block<'b, 'l>)> = earlier
        .map(|b| (b.contig, b.start, b.end, Block::Open(b)))
        .collect();
    for (index, line) in lines.iter().enumerate() {
        let site = &line.site;
        if is_block(line) {
            let end = longest_end(line, samples);
            blocks.push((site.contig, site.pos_0based, end, Block::Line(line)));
        } else if line.is_germline() {
            let positions = site.call_positions.iter();
            calls.extend(positions.map(|&pos| (site.contig, pos, index)));
        }
    }
    calls.sort_unstable();
    blocks.sort_by_key(|b| (b.0, b.1));
    let mut waiting = blocks.into_iter().peekable();
    let mut covering: Vec<(ContigId, u32, u32, Block<'b, 'l>)> = Vec::new();
    let mut out = Vec::new();
    for group in calls.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)) {
        let Some(&(contig, pos, _)) = group.first() else {
            continue;
        };
        while let Some(block) = waiting.next_if(|b| (b.0, b.1) <= (contig, pos)) {
            covering.push(block);
        }
        covering.retain(|b| b.0 == contig && b.2 > pos);
        if group.len() > 1 || !covering.is_empty() {
            out.push(Position {
                pos,
                lines: group.iter().map(|c| c.2).collect(),
                blocks: covering.iter().map(|b| b.3).collect(),
            });
        }
    }
    out
}

/// Compares the calls of every allele at `position` with the most complete ones there.
fn own_calls_at(
    position: &Position<'_, '_>,
    lines: &[ParsedLine<'_>],
    samples: usize,
) -> Vec<(usize, OwnCall)> {
    // Called copies by sample, one row per line. Most samples of a position can be incomplete, so
    // rows are cheaper than lists.
    let mut rows: Vec<Vec<u8>> = Vec::with_capacity(position.lines.len());
    let mut alleles: BTreeMap<AlleleUid, Vec<(usize, usize, u16)>> = BTreeMap::new();
    for &index in &position.lines {
        let Some(line) = lines.get(index) else {
            continue;
        };
        let mut row = vec![COMPLETE; samples];
        for (sample, copies) in line.incomplete_calls(samples) {
            let slot = usize::try_from(sample).ok().and_then(|at| row.get_mut(at));
            if let Some(slot) = slot {
                *slot = copies;
            }
        }
        for alt in &line.site.precomputed_alts {
            let is_star = alt.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR);
            if alt.pos_0based == position.pos && !is_star {
                let named = alleles.entry(alt.allele_uid).or_default();
                named.push((rows.len(), index, alt.alt_idx_1based));
            }
        }
        rows.push(row);
    }
    let most = highest(rows.iter(), samples);
    let mut out = Vec::new();
    for named in alleles.values() {
        let named_rows = || named.iter().filter_map(|n| rows.get(n.0));
        let own = highest(named_rows(), samples);
        for ((sample, &own), &most) in (0_u32..).zip(&own).zip(&most) {
            let at = usize::try_from(sample).unwrap_or(usize::MAX);
            let differs = if own == COMPLETE {
                named.len() > 1 && named_rows().any(|row| row.get(at) != Some(&own))
            } else {
                let mut blocks = position.blocks.iter();
                most > own || blocks.any(|b| b.copies(sample, position.pos) > own)
            };
            if differs {
                out.extend(named.iter().enumerate().map(|(n, &(_, index, alt))| {
                    let call = OwnCall {
                        sample,
                        alt,
                        copies: own,
                        first: n == 0,
                    };
                    (index, call)
                }));
            }
        }
    }
    out
}

/// Highest value of each sample over `rows`.
fn highest<'r>(rows: impl Iterator<Item = &'r Vec<u8>>, samples: usize) -> Vec<u8> {
    let mut out = vec![0; samples];
    for row in rows {
        for (max, &copies) in out.iter_mut().zip(row) {
            *max = copies.max(*max);
        }
    }
    out
}

/// Converts [`ParsedLine::own`] entries into `(sample_index, WindowId, Fact::Own)` records for
/// streaming ingest, clearing `line.own` when `clear_line_own` is `true` (locus-only profiles
/// where capsules do not retain per-allele records).
pub(super) fn collect_own_facts(
    lines: &mut [ParsedLine<'_>],
    callsets_meta: &[StreamedCallsetMeta],
    clear_line_own: bool,
) -> Vec<(usize, WindowId, Fact)> {
    let mut out = Vec::new();
    for line in lines {
        for own in line.own.iter().filter(|o| o.first && o.copies < COMPLETE) {
            let index = usize::try_from(own.sample).unwrap_or(usize::MAX);
            let alt = line
                .site
                .precomputed_alts
                .iter()
                .find(|a| a.alt_idx_1based == own.alt);
            let (Some(meta), Some(alt)) = (callsets_meta.get(index), alt) else {
                continue;
            };
            let window = WindowId::from_linear_pos(line.site.contig, alt.pos_0based).0;
            out.push((
                index,
                window,
                Fact::Own(OwnFact {
                    subject: meta.subject,
                    modality: meta.modality,
                    allele_uid: alt.allele_uid,
                    copies: own.copies,
                }),
            ));
        }
        if clear_line_own {
            // Only capsules need the records.
            line.own.clear();
        }
    }
    out
}
