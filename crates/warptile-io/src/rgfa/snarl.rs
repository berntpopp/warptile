//! Bidirected per-contig `rGFA` snarl decomposition (preserving inversions, nested bubbles, and
//! cyclic tandem-repeat walks).

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use warptile_core::{LocusAnchor, OrientedNodeStep};

use super::{RgfaGraph, RgfaLink, RgfaSegment, SnarlSite};

pub(super) fn detect_graph_snarls(graph: &RgfaGraph) -> Vec<SnarlSite> {
    let adj = build_bidirected_adjacency(&graph.links);

    let mut by_contig: BTreeMap<Option<&str>, Vec<OrientedNodeStep>> = BTreeMap::new();
    let mut sr0_by_contig: BTreeMap<Option<&str>, Vec<&RgfaSegment>> = BTreeMap::new();
    for seg in graph.segments.values() {
        if seg.stable_rank == Some(0) {
            sr0_by_contig
                .entry(seg.stable_name.as_deref())
                .or_default()
                .push(seg);
        }
    }

    if sr0_by_contig.is_empty() {
        // HPRC GFA v1.1 fallback: select reference spine per `seq_id` from `W`/`P` walks using
        // priority `GRCh38` > `CHM13` / `T2T` > primary/first walk.
        let mut walks_by_seq: BTreeMap<&str, Vec<&super::RgfaWalk>> = BTreeMap::new();
        for walk in &graph.walks {
            if !walk.steps.is_empty() {
                walks_by_seq
                    .entry(walk.seq_id.as_str())
                    .or_default()
                    .push(walk);
            }
        }
        for (seq_id, walks) in walks_by_seq {
            if let Some(best) = walks
                .into_iter()
                .min_by_key(|w| reference_walk_priority(&w.sample))
            {
                by_contig.insert(Some(seq_id), best.steps.clone());
            }
        }
    } else {
        for (contig, mut spine) in sr0_by_contig {
            spine.sort_by(|a, b| {
                a.stable_offset
                    .cmp(&b.stable_offset)
                    .then_with(|| a.id.cmp(&b.id))
            });
            let steps: Vec<OrientedNodeStep> = spine
                .into_iter()
                .map(|seg| OrientedNodeStep {
                    node_id: seg.id,
                    reverse: false,
                })
                .collect();
            by_contig.insert(contig, steps);
        }
    }

    let mut snarls = Vec::new();
    let mut seen_anchors: BTreeSet<LocusAnchor> = BTreeSet::new();
    for spine in by_contig.into_values() {
        detect_contig_spine_snarls(&spine, &adj, &mut seen_anchors, &mut snarls);
    }
    snarls
}

fn reference_walk_priority(sample: &str) -> u8 {
    let upper = sample.to_ascii_uppercase();
    if upper.contains("GRCH38") || upper.contains("HG38") {
        0
    } else if upper.contains("CHM13") || upper.contains("T2T") {
        1
    } else if upper.contains("GRCH37") || upper.contains("HG19") {
        2
    } else {
        3
    }
}

fn build_bidirected_adjacency(
    links: &[RgfaLink],
) -> BTreeMap<OrientedNodeStep, Vec<OrientedNodeStep>> {
    let mut adj: BTreeMap<OrientedNodeStep, Vec<OrientedNodeStep>> = BTreeMap::new();
    for link in links {
        let u = OrientedNodeStep {
            node_id: link.from_node,
            reverse: link.from_reverse,
        };
        let v = OrientedNodeStep {
            node_id: link.to_node,
            reverse: link.to_reverse,
        };
        adj.entry(u).or_default().push(v);

        let v_rc = OrientedNodeStep {
            node_id: link.to_node,
            reverse: !link.to_reverse,
        };
        let u_rc = OrientedNodeStep {
            node_id: link.from_node,
            reverse: !link.from_reverse,
        };
        adj.entry(v_rc).or_default().push(u_rc);
    }
    for neighbors in adj.values_mut() {
        neighbors.sort_unstable();
        neighbors.dedup();
    }
    adj
}

fn detect_contig_spine_snarls(
    spine: &[OrientedNodeStep],
    adj: &BTreeMap<OrientedNodeStep, Vec<OrientedNodeStep>>,
    seen_anchors: &mut BTreeSet<LocusAnchor>,
    snarls: &mut Vec<SnarlSite>,
) {
    if spine.len() < 2 {
        return;
    }
    let spine_pos: BTreeMap<OrientedNodeStep, usize> = spine
        .iter()
        .enumerate()
        .map(|(idx, &step)| (step, idx))
        .collect();

    for (idx, &start_step) in spine.iter().enumerate() {
        let Some(neighbors) = adj.get(&start_step) else {
            continue;
        };
        let immediate_next = spine.get(idx.saturating_add(1)).copied();
        let has_alt_departure = neighbors.iter().any(|&n| Some(n) != immediate_next);
        if !has_alt_departure {
            continue;
        }

        let conv = explore_alt_branches(start_step, idx, immediate_next, adj, &spine_pos);

        if let Some(end_idx) = conv.forward_end
            && let Some(&end_step) = spine.get(end_idx)
        {
            push_spine_snarl(
                spine,
                idx,
                end_idx,
                start_step,
                end_step,
                &conv.internal_nodes,
                seen_anchors,
                snarls,
            );
        }

        if let Some(min_back_idx) = conv.min_back_reentry {
            let cycle_start_idx = min_back_idx.saturating_sub(1);
            let cycle_end_idx = idx.saturating_add(1).min(spine.len().saturating_sub(1));
            if cycle_end_idx > cycle_start_idx
                && let (Some(&c_start), Some(&c_end)) =
                    (spine.get(cycle_start_idx), spine.get(cycle_end_idx))
            {
                let mut cyc_internal = conv.internal_nodes.clone();
                for mid in spine
                    .get(cycle_start_idx.saturating_add(1)..cycle_end_idx)
                    .unwrap_or_default()
                {
                    cyc_internal.insert(mid.node_id);
                }
                push_spine_snarl(
                    spine,
                    cycle_start_idx,
                    cycle_end_idx,
                    c_start,
                    c_end,
                    &cyc_internal,
                    seen_anchors,
                    snarls,
                );
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn push_spine_snarl(
    spine: &[OrientedNodeStep],
    start_idx: usize,
    end_idx: usize,
    start_step: OrientedNodeStep,
    end_step: OrientedNodeStep,
    raw_internal: &BTreeSet<u64>,
    seen_anchors: &mut BTreeSet<LocusAnchor>,
    snarls: &mut Vec<SnarlSite>,
) {
    let anchor = LocusAnchor::GraphSnarl {
        start_node_id: start_step.node_id,
        start_orient_rev: start_step.reverse,
        end_node_id: end_step.node_id,
        end_orient_rev: end_step.reverse,
    };
    if !seen_anchors.insert(anchor.clone()) {
        return;
    }
    let ref_walk: Vec<OrientedNodeStep> =
        spine.get(start_idx..=end_idx).unwrap_or_default().to_vec();
    let internal_nodes: Vec<u64> = raw_internal
        .iter()
        .copied()
        .filter(|&nid| nid != start_step.node_id && nid != end_step.node_id)
        .collect();
    snarls.push(SnarlSite {
        anchor,
        ref_walk,
        internal_nodes,
    });
}

struct BranchConvergence {
    forward_end: Option<usize>,
    min_back_reentry: Option<usize>,
    internal_nodes: BTreeSet<u64>,
}

fn explore_alt_branches(
    start_step: OrientedNodeStep,
    start_idx: usize,
    immediate_next: Option<OrientedNodeStep>,
    adj: &BTreeMap<OrientedNodeStep, Vec<OrientedNodeStep>>,
    spine_pos: &BTreeMap<OrientedNodeStep, usize>,
) -> BranchConvergence {
    let mut visited: BTreeSet<OrientedNodeStep> = BTreeSet::new();
    let mut internal_nodes: BTreeSet<u64> = BTreeSet::new();
    let mut queue: VecDeque<OrientedNodeStep> = VecDeque::new();
    let mut forward_end: Option<usize> = None;
    let mut min_back_reentry: Option<usize> = None;

    if let Some(neighbors) = adj.get(&start_step) {
        for &next in neighbors {
            if Some(next) == immediate_next {
                continue;
            }
            if let Some(&pos) = spine_pos.get(&next) {
                if pos > start_idx.saturating_add(1) {
                    forward_end = Some(forward_end.map_or(pos, |cur| cur.max(pos)));
                } else if pos <= start_idx {
                    min_back_reentry = Some(min_back_reentry.map_or(pos, |cur| cur.min(pos)));
                }
            } else if visited.insert(next) {
                internal_nodes.insert(next.node_id);
                queue.push_back(next);
            }
        }
    }

    while let Some(step) = queue.pop_front() {
        let Some(neighbors) = adj.get(&step) else {
            continue;
        };
        for &next in neighbors {
            if let Some(&pos) = spine_pos.get(&next) {
                if pos > start_idx {
                    forward_end = Some(forward_end.map_or(pos, |cur| cur.max(pos)));
                } else {
                    min_back_reentry = Some(min_back_reentry.map_or(pos, |cur| cur.min(pos)));
                }
            } else if visited.insert(next) {
                internal_nodes.insert(next.node_id);
                queue.push_back(next);
            }
        }
    }

    BranchConvergence {
        forward_end,
        min_back_reentry,
        internal_nodes,
    }
}

/// Extracts the subwalk spanning `anchor` without truncating cyclic tandem-repeat traversals
/// (selecting the first entry into `start` and the final exit through `end`, and normalizing
/// reverse-complemented walk traversals onto the forward snarl orientation).
pub(super) fn extract_snarl_subwalk(
    walk: &[OrientedNodeStep],
    anchor: &LocusAnchor,
) -> Option<Vec<OrientedNodeStep>> {
    let LocusAnchor::GraphSnarl {
        start_node_id,
        start_orient_rev,
        end_node_id,
        end_orient_rev,
    } = *anchor
    else {
        return None;
    };

    let want_start = OrientedNodeStep {
        node_id: start_node_id,
        reverse: start_orient_rev,
    };
    let want_end = OrientedNodeStep {
        node_id: end_node_id,
        reverse: end_orient_rev,
    };
    if let Some(start_pos) = walk.iter().position(|&s| s == want_start) {
        let tail = walk.get(start_pos..)?;
        let rel_end = tail.iter().rposition(|&s| s == want_end)?;
        if start_node_id != end_node_id || rel_end > 0 {
            return tail.get(..=rel_end).map(<[OrientedNodeStep]>::to_vec);
        }
    }

    // Check reverse-complement walk traversal (`!end` .. `!start`).
    let rc_start = OrientedNodeStep {
        node_id: end_node_id,
        reverse: !end_orient_rev,
    };
    let rc_end = OrientedNodeStep {
        node_id: start_node_id,
        reverse: !start_orient_rev,
    };
    let start_pos = walk.iter().position(|&s| s == rc_start)?;
    let tail = walk.get(start_pos..)?;
    let rel_end = tail.iter().rposition(|&s| s == rc_end)?;
    if start_node_id == end_node_id && rel_end == 0 {
        return None;
    }
    let slice = tail.get(..=rel_end)?;
    Some(
        slice
            .iter()
            .rev()
            .map(|s| OrientedNodeStep {
                node_id: s.node_id,
                reverse: !s.reverse,
            })
            .collect(),
    )
}
