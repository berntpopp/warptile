//! Bidirected per-contig `rGFA` snarl decomposition (preserving inversions, nested bubbles, and
//! cyclic tandem-repeat walks).

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use warptile_core::{CoreError, LocusAnchor, OrientedNodeStep};

use super::{RgfaGraph, RgfaLink, RgfaSegment, RgfaWalk, SnarlSite};

pub(super) fn detect_graph_snarls(
    graph: &RgfaGraph,
    preferred_sample: Option<&str>,
) -> Vec<SnarlSite> {
    detect_graph_snarls_checked(graph, preferred_sample).unwrap_or_default()
}

pub(super) fn detect_graph_snarls_checked(
    graph: &RgfaGraph,
    preferred_sample: Option<&str>,
) -> Result<Vec<SnarlSite>, CoreError> {
    let adj = build_bidirected_adjacency(&graph.links);

    let mut spines: Vec<Vec<OrientedNodeStep>> = Vec::new();
    let mut sr0_by_contig: BTreeMap<Option<&str>, Vec<&RgfaSegment>> = BTreeMap::new();
    for seg in graph.segments.values() {
        if seg.stable_rank == Some(0) {
            sr0_by_contig
                .entry(seg.stable_name.as_deref())
                .or_default()
                .push(seg);
        }
    }

    if preferred_sample.is_some() || sr0_by_contig.is_empty() {
        // Honor an explicit preferred_sample override FIRST (even when SR:i:0 tags exist, erroring
        // if absent!), otherwise select reference sample(s) GLOBALLY once in strict priority order
        // (preserving `RS:Z:` declaration order so the primary reference wins shared anchors!).
        let ref_samples = select_global_reference_samples(graph, preferred_sample)?;
        let mut any_walks = false;
        for ref_sample in ref_samples {
            let mut by_fragment_group: BTreeMap<(u8, &str), Vec<&RgfaWalk>> = BTreeMap::new();
            for walk in &graph.walks {
                if !walk.steps.is_empty() && walk.sample == ref_sample {
                    by_fragment_group
                        .entry((walk.hap_index, walk.seq_id.as_str()))
                        .or_default()
                        .push(walk);
                }
            }
            for mut frags in by_fragment_group.into_values() {
                frags.sort_by_key(|w| w.seq_start.unwrap_or(0));
                for frag in frags {
                    any_walks = true;
                    spines.push(frag.steps.clone());
                }
            }
        }
        if !any_walks {
            return Err(CoreError::Codec(
                "selected reference sample(s) have no non-empty walks".to_owned(),
            ));
        }
    } else {
        for mut spine in sr0_by_contig.into_values() {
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
            spines.push(steps);
        }
    }

    let mut snarls = Vec::new();
    let mut seen_anchors: BTreeSet<LocusAnchor> = BTreeSet::new();
    for spine in &spines {
        detect_contig_spine_snarls(spine, &adj, &mut seen_anchors, &mut snarls);
    }
    Ok(snarls)
}

/// Matches a walk/path sample name against a target reference name, supporting both exact GFA v1.1
/// `W`-line sample names (`"CHM13"`) and PanSN-formatted `P`-line names (`"CHM13#0#chr1"`).
fn sample_matches_target(walk_sample: &str, target: &str) -> bool {
    if walk_sample.eq_ignore_ascii_case(target) {
        return true;
    }
    walk_sample
        .split('#')
        .next()
        .is_some_and(|prefix| prefix.eq_ignore_ascii_case(target))
}

fn select_global_reference_samples<'a>(
    graph: &'a RgfaGraph,
    preferred_sample: Option<&'a str>,
) -> Result<Vec<&'a str>, CoreError> {
    let mut available: Vec<&str> = Vec::new();
    let mut seen_avail: BTreeSet<&str> = BTreeSet::new();
    for w in &graph.walks {
        if !w.steps.is_empty() && seen_avail.insert(w.sample.as_str()) {
            available.push(w.sample.as_str());
        }
    }
    if available.is_empty() {
        return Err(CoreError::Codec(
            "no SR:i:0 segments and no W/P walks found in graph".to_owned(),
        ));
    }

    if let Some(pref) = preferred_sample {
        let chosen: Vec<&str> = available
            .iter()
            .copied()
            .filter(|&s| sample_matches_target(s, pref))
            .collect();
        if !chosen.is_empty() {
            return Ok(chosen);
        }
        return Err(CoreError::Codec(format!(
            "preferred reference sample {pref:?} not found in graph walks"
        )));
    }

    // 1. Respect GFA v1.1 `H ... RS:Z:<samples>` header declarations in exact priority order!
    if !graph.reference_samples.is_empty() {
        let mut chosen = Vec::new();
        let mut seen = BTreeSet::new();
        for declared in &graph.reference_samples {
            for &s in &available {
                if sample_matches_target(s, declared) && seen.insert(s) {
                    chosen.push(s);
                }
            }
        }
        if !chosen.is_empty() {
            return Ok(chosen);
        }
    }

    // 2. Otherwise select the highest-priority known human reference assembly sample globally.
    let mut best_tier: Option<u8> = None;
    for &sample in &available {
        if let Some(tier) = known_reference_tier(sample) {
            best_tier = Some(best_tier.map_or(tier, |b| b.min(tier)));
        }
    }
    if let Some(tier) = best_tier {
        let chosen: Vec<&str> = available
            .into_iter()
            .filter(|&s| known_reference_tier(s) == Some(tier))
            .collect();
        return Ok(chosen);
    }

    Err(CoreError::Codec(
        "no reference spine found (no SR:i:0 segments, no RS:Z: header, and no GRCh38/CHM13/GRCh37 reference walk); pass preferred reference sample explicitly".to_owned(),
    ))
}

fn known_reference_tier(sample: &str) -> Option<u8> {
    let upper = sample.to_ascii_uppercase();
    if upper == "GRCH38"
        || upper.starts_with("GRCH38#")
        || upper.starts_with("GRCH38.")
        || upper == "HG38"
    {
        Some(0)
    } else if upper == "CHM13"
        || upper.starts_with("CHM13#")
        || upper.starts_with("CHM13.")
        || upper.starts_with("T2T")
    {
        Some(1)
    } else if upper == "GRCH37"
        || upper.starts_with("GRCH37#")
        || upper.starts_with("GRCH37.")
        || upper == "HG19"
    {
        Some(2)
    } else {
        None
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
