//! `rGFA` (`S`/`L`/`P`/`W`) snarl & walk parser and `GAF` walk + novel *de novo* assembly
//! sequence ingestion producing content-addressed VRS [`AlleleUid`]s with zero node-splitting.

mod gaf;

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::io::{BufRead, Cursor};

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CapsuleVariantRecord, CoordSystemDigest, CoreError,
    GenotypeCall, LocusAnchor, OrientedNodeStep, PartitionKind, PhaseInfo, sha512t24u,
};

pub use self::gaf::{
    GafWalkRecord, NOVEL_PREVIEW_MAX_BP, ingest_gaf_walks, novel_assembly_record, parse_gaf_line,
    parse_gaf_path,
};

/// One `rGFA` segment (`S` line) with optional `SN:Z:`, `SO:i:`, and `SR:i:` stable coordinates.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RgfaSegment {
    /// Numeric node identifier used in [`OrientedNodeStep`].
    pub id: u64,
    /// Original segment name from the `rGFA` file (e.g., `"s1"`).
    pub name: String,
    /// Segment DNA sequence (uppercase ASCII).
    pub sequence: Vec<u8>,
    /// Stable coordinate sequence name (`SN:Z:`).
    pub stable_name: Option<String>,
    /// Stable coordinate offset (`SO:i:`).
    pub stable_offset: Option<u64>,
    /// Stable rank (`SR:i:`, `0` for primary linear reference spine).
    pub stable_rank: Option<u32>,
}

/// One directed `rGFA` link (`L` line).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RgfaLink {
    /// Source node identifier.
    pub from_node: u64,
    /// Source node orientation (`true` = `-`).
    pub from_reverse: bool,
    /// Target node identifier.
    pub to_node: u64,
    /// Target node orientation (`true` = `-`).
    pub to_reverse: bool,
    /// CIGAR overlap field (typically `"0M"` in blunt `rGFA`).
    pub overlap: String,
}

/// One path or haplotype walk parsed from a `P` or `W` line.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RgfaWalk {
    /// Sample identifier (or path name for `P` lines).
    pub sample: String,
    /// Haplotype index (`0` for `P` lines).
    pub hap_index: u8,
    /// Sequence/contig identifier.
    pub seq_id: String,
    /// Optional 0-based start on `seq_id`.
    pub seq_start: Option<u64>,
    /// Optional 0-based end on `seq_id`.
    pub seq_end: Option<u64>,
    /// Ordered oriented node steps along the walk.
    pub steps: Vec<OrientedNodeStep>,
}

/// A detected snarl bubble bounded by two rank-0 reference spine nodes.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SnarlSite {
    /// Canonical [`LocusAnchor::GraphSnarl`] boundary pair.
    pub anchor: LocusAnchor,
    /// Reference spine walk (`SR:i:0`) spanning the snarl.
    pub ref_walk: Vec<OrientedNodeStep>,
    /// Non-boundary internal node IDs belonging to alternate branches.
    pub internal_nodes: Vec<u64>,
}

/// In-memory `rGFA` pangenome graph supporting immutable snarl detection and walk projection.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RgfaGraph {
    /// `pggname` coordinate-system digest identifying this graph.
    pub coord_system: CoordSystemDigest,
    /// Segments keyed by numeric node ID.
    pub segments: BTreeMap<u64, RgfaSegment>,
    /// Segment name lookup table.
    pub name_to_id: BTreeMap<String, u64>,
    /// Directed edges (`L` lines).
    pub links: Vec<RgfaLink>,
    /// Parsed paths and haplotype walks (`P` and `W` lines).
    pub walks: Vec<RgfaWalk>,
}

impl RgfaGraph {
    /// Parses an `rGFA` stream containing `S`, `L`, `P`, and `W` lines.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on I/O or malformed `rGFA` records.
    pub fn parse<R: BufRead>(reader: R, graph_descriptor: &str) -> Result<Self, CoreError> {
        let mut graph = Self {
            coord_system: CoordSystemDigest::from_descriptor(graph_descriptor),
            segments: BTreeMap::new(),
            name_to_id: BTreeMap::new(),
            links: Vec::new(),
            walks: Vec::new(),
        };
        let mut raw_links: Vec<Vec<String>> = Vec::new();
        let mut raw_walks: Vec<(char, Vec<String>)> = Vec::new();

        for line_res in reader.lines() {
            let line = line_res.map_err(|e| CoreError::Storage(format!("rGFA read: {e}")))?;
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            let rec_type = cols.first().copied().unwrap_or_default();
            match rec_type {
                "S" => graph.parse_segment(&cols)?,
                "L" => raw_links.push(cols.into_iter().map(str::to_owned).collect()),
                "P" => raw_walks.push(('P', cols.into_iter().map(str::to_owned).collect())),
                "W" => raw_walks.push(('W', cols.into_iter().map(str::to_owned).collect())),
                _ => {}
            }
        }
        for cols in &raw_links {
            graph.parse_link(cols)?;
        }
        for (kind, cols) in &raw_walks {
            match kind {
                'P' => graph.parse_path(cols)?,
                'W' => graph.parse_walk(cols)?,
                _ => {}
            }
        }
        Ok(graph)
    }

    /// Parses an `rGFA` string slice.
    ///
    /// # Errors
    /// Propagates [`Self::parse`] errors.
    pub fn parse_str(text: &str, graph_descriptor: &str) -> Result<Self, CoreError> {
        Self::parse(Cursor::new(text.as_bytes()), graph_descriptor)
    }

    /// Returns the number of segments (nodes) in the graph.
    #[must_use]
    pub fn node_count(&self) -> usize {
        self.segments.len()
    }

    /// Resolves a segment name to its numeric node ID.
    #[must_use]
    pub fn resolve_node_id(&self, name: &str) -> Option<u64> {
        self.name_to_id.get(name).copied()
    }

    /// Detects simple snarl bubbles anchored on `SR:i:0` reference spine nodes.
    #[must_use]
    pub fn detect_snarls(&self) -> Vec<SnarlSite> {
        let mut spine: Vec<&RgfaSegment> = self
            .segments
            .values()
            .filter(|s| s.stable_rank == Some(0))
            .collect();
        spine.sort_by(|a, b| {
            a.stable_name
                .cmp(&b.stable_name)
                .then_with(|| a.stable_offset.cmp(&b.stable_offset))
                .then_with(|| a.id.cmp(&b.id))
        });
        let spine_pos: BTreeMap<u64, usize> = spine
            .iter()
            .enumerate()
            .map(|(idx, seg)| (seg.id, idx))
            .collect();
        let mut adj: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        for link in &self.links {
            adj.entry(link.from_node).or_default().push(link.to_node);
        }

        let mut snarls = Vec::new();
        for (idx, start_seg) in spine.iter().enumerate() {
            let Some(neighbors) = adj.get(&start_seg.id) else {
                continue;
            };
            if neighbors.len() < 2 {
                continue;
            }
            if let Some((end_idx, internal)) =
                find_snarl_convergence(start_seg.id, idx, &adj, &spine_pos)
                && let Some(end_seg) = spine.get(end_idx)
            {
                let ref_walk: Vec<OrientedNodeStep> = spine
                    .get(idx..=end_idx)
                    .unwrap_or_default()
                    .iter()
                    .map(|s| OrientedNodeStep {
                        node_id: s.id,
                        reverse: false,
                    })
                    .collect();
                snarls.push(SnarlSite {
                    anchor: LocusAnchor::GraphSnarl {
                        start_node_id: start_seg.id,
                        start_orient_rev: false,
                        end_node_id: end_seg.id,
                        end_orient_rev: false,
                    },
                    ref_walk,
                    internal_nodes: internal,
                });
            }
        }
        snarls
    }

    /// Builds a [`CapsuleVariantRecord`] carrying [`AllelePayload::GraphWalk`].
    #[must_use]
    pub fn walk_to_record(
        &self,
        anchor: LocusAnchor,
        steps: Vec<OrientedNodeStep>,
        gt: GenotypeCall,
        gq: u8,
        dp: u32,
        record_id: Option<String>,
    ) -> CapsuleVariantRecord {
        let payload = AllelePayload::GraphWalk { steps };
        let allele_uid = AlleleUid::compute(self.coord_system, &anchor, &payload);
        CapsuleVariantRecord {
            allele_uid,
            anchor,
            payload,
            flags: AlleleFlags::IS_GRAPH_WALK,
            partition: PartitionKind::GermlineDiploid,
            gt,
            phase: PhaseInfo::default(),
            filter: vec!["PASS".to_owned()],
            gq,
            dp,
            alt_depth: None,
            somatic_vaf: None,
            heteroplasmy: None,
            local_alleles: None,
            source_alt_index: 1,
            record_id,
            qual: None,
            m5mc: None,
            m5hmc: None,
            ploidy_override: None,
            ext_tags: Vec::new(),
        }
    }

    /// Projects parsed `P`/`W` walks against detected snarls into [`CapsuleVariantRecord`]s.
    #[must_use]
    pub fn walks_to_records(&self) -> Vec<CapsuleVariantRecord> {
        let snarls = self.detect_snarls();
        let mut records = Vec::new();
        for walk in &self.walks {
            let mut matched = false;
            for snarl in &snarls {
                if let Some(sub_steps) = extract_snarl_subwalk(&walk.steps, &snarl.anchor) {
                    matched = true;
                    if sub_steps != snarl.ref_walk {
                        records.push(self.walk_to_record(
                            snarl.anchor.clone(),
                            sub_steps,
                            GenotypeCall::haploid(Some(1)),
                            60,
                            30,
                            Some(walk.sample.clone()),
                        ));
                    }
                }
            }
            if !matched && !walk.steps.is_empty() {
                let anchor = anchor_from_steps(&walk.steps);
                records.push(self.walk_to_record(
                    anchor,
                    walk.steps.clone(),
                    GenotypeCall::haploid(Some(1)),
                    60,
                    30,
                    Some(walk.sample.clone()),
                ));
            }
        }
        records
    }

    fn parse_segment(&mut self, cols: &[&str]) -> Result<(), CoreError> {
        let name = cols
            .get(1)
            .copied()
            .ok_or_else(|| CoreError::Codec("rGFA S line missing segment name".to_owned()))?;
        let seq_str = cols
            .get(2)
            .copied()
            .ok_or_else(|| CoreError::Codec("rGFA S line missing sequence".to_owned()))?;
        let id = derive_node_id(name);
        let mut stable_name = None;
        let mut stable_offset = None;
        let mut stable_rank = None;
        for &tag in cols.iter().skip(3) {
            if let Some(val) = tag.strip_prefix("SN:Z:") {
                stable_name = Some(val.to_owned());
            } else if let Some(val) = tag.strip_prefix("SO:i:") {
                stable_offset = Some(
                    val.parse::<u64>()
                        .map_err(|e| CoreError::Codec(format!("invalid rGFA SO:i: {val}: {e}")))?,
                );
            } else if let Some(val) = tag.strip_prefix("SR:i:") {
                stable_rank = Some(
                    val.parse::<u32>()
                        .map_err(|e| CoreError::Codec(format!("invalid rGFA SR:i: {val}: {e}")))?,
                );
            }
        }
        self.name_to_id.insert(name.to_owned(), id);
        self.segments.insert(
            id,
            RgfaSegment {
                id,
                name: name.to_owned(),
                sequence: seq_str.as_bytes().to_ascii_uppercase(),
                stable_name,
                stable_offset,
                stable_rank,
            },
        );
        Ok(())
    }

    fn parse_link(&mut self, cols: &[String]) -> Result<(), CoreError> {
        let from_name = cols
            .get(1)
            .map(String::as_str)
            .ok_or_else(|| CoreError::Codec("rGFA L line missing from_node".to_owned()))?;
        let from_orient = cols
            .get(2)
            .map(String::as_str)
            .ok_or_else(|| CoreError::Codec("rGFA L line missing from_orient".to_owned()))?;
        let to_name = cols
            .get(3)
            .map(String::as_str)
            .ok_or_else(|| CoreError::Codec("rGFA L line missing to_node".to_owned()))?;
        let to_orient = cols
            .get(4)
            .map(String::as_str)
            .ok_or_else(|| CoreError::Codec("rGFA L line missing to_orient".to_owned()))?;
        let overlap = cols.get(5).cloned().unwrap_or_else(|| "0M".to_owned());

        let from_node = self
            .resolve_node_id(from_name)
            .unwrap_or_else(|| derive_node_id(from_name));
        let to_node = self
            .resolve_node_id(to_name)
            .unwrap_or_else(|| derive_node_id(to_name));
        self.links.push(RgfaLink {
            from_node,
            from_reverse: parse_orient_sign(from_orient)?,
            to_node,
            to_reverse: parse_orient_sign(to_orient)?,
            overlap,
        });
        Ok(())
    }

    fn parse_path(&mut self, cols: &[String]) -> Result<(), CoreError> {
        let name = cols
            .get(1)
            .cloned()
            .ok_or_else(|| CoreError::Codec("rGFA P line missing path name".to_owned()))?;
        let segs = cols
            .get(2)
            .map(String::as_str)
            .ok_or_else(|| CoreError::Codec("rGFA P line missing segments".to_owned()))?;
        let mut steps = Vec::new();
        for token in segs.split(',') {
            if token.is_empty() {
                continue;
            }
            let (seg_name, reverse) = if let Some(s) = token.strip_suffix('+') {
                (s, false)
            } else if let Some(s) = token.strip_suffix('-') {
                (s, true)
            } else {
                return Err(CoreError::Codec(format!(
                    "rGFA P segment token missing +/- orientation: {token:?}"
                )));
            };
            let node_id = self
                .resolve_node_id(seg_name)
                .unwrap_or_else(|| derive_node_id(seg_name));
            steps.push(OrientedNodeStep { node_id, reverse });
        }
        self.walks.push(RgfaWalk {
            sample: name.clone(),
            hap_index: 0,
            seq_id: name,
            seq_start: None,
            seq_end: None,
            steps,
        });
        Ok(())
    }

    fn parse_walk(&mut self, cols: &[String]) -> Result<(), CoreError> {
        let sample = cols
            .get(1)
            .cloned()
            .ok_or_else(|| CoreError::Codec("rGFA W line missing sample".to_owned()))?;
        let hap_index = cols.get(2).and_then(|s| s.parse::<u8>().ok()).unwrap_or(0);
        let seq_id = cols.get(3).cloned().unwrap_or_default();
        let seq_start = cols
            .get(4)
            .filter(|s| s.as_str() != "*")
            .and_then(|s| s.parse::<u64>().ok());
        let seq_end = cols
            .get(5)
            .filter(|s| s.as_str() != "*")
            .and_then(|s| s.parse::<u64>().ok());
        let walk_str = cols
            .get(6)
            .map(String::as_str)
            .ok_or_else(|| CoreError::Codec("rGFA W line missing walk column".to_owned()))?;
        let steps = parse_gaf_path(walk_str, self)?;
        self.walks.push(RgfaWalk {
            sample,
            hap_index,
            seq_id,
            seq_start,
            seq_end,
            steps,
        });
        Ok(())
    }
}

pub(super) fn derive_node_id(name: &str) -> u64 {
    let numeric = name
        .strip_prefix('s')
        .or_else(|| name.strip_prefix('S'))
        .unwrap_or(name);
    if let Ok(id) = numeric.parse::<u64>() {
        return id;
    }
    let digest = sha512t24u(name.as_bytes());
    let arr: [u8; 8] = digest
        .get(..8)
        .and_then(|s| s.try_into().ok())
        .unwrap_or([0; 8]);
    u64::from_le_bytes(arr)
}

pub(super) fn parse_orient_sign(s: &str) -> Result<bool, CoreError> {
    match s {
        "+" => Ok(false),
        "-" => Ok(true),
        other => Err(CoreError::Codec(format!(
            "invalid rGFA/GAF orientation {other:?}"
        ))),
    }
}

pub(super) fn anchor_from_steps(steps: &[OrientedNodeStep]) -> LocusAnchor {
    let first = steps.first().copied().unwrap_or(OrientedNodeStep {
        node_id: 0,
        reverse: false,
    });
    let last = steps.last().copied().unwrap_or(first);
    LocusAnchor::GraphSnarl {
        start_node_id: first.node_id,
        start_orient_rev: first.reverse,
        end_node_id: last.node_id,
        end_orient_rev: last.reverse,
    }
}

fn find_snarl_convergence(
    start_id: u64,
    start_idx: usize,
    adj: &BTreeMap<u64, Vec<u64>>,
    spine_pos: &BTreeMap<u64, usize>,
) -> Option<(usize, Vec<u64>)> {
    let mut visited = BTreeSet::new();
    let mut internal = BTreeSet::new();
    let mut queue = VecDeque::new();
    let mut branch_end: Option<usize> = None;

    for &next in adj.get(&start_id)? {
        if let Some(&pos) = spine_pos.get(&next) {
            if pos > start_idx.saturating_add(1) {
                branch_end = Some(branch_end.map_or(pos, |cur| cur.min(pos)));
            }
        } else if visited.insert(next) {
            internal.insert(next);
            queue.push_back(next);
        }
    }
    while let Some(node) = queue.pop_front() {
        if let Some(neighbors) = adj.get(&node) {
            for &next in neighbors {
                if let Some(&pos) = spine_pos.get(&next) {
                    if pos > start_idx {
                        branch_end = Some(branch_end.map_or(pos, |cur| cur.min(pos)));
                    }
                } else if visited.insert(next) {
                    internal.insert(next);
                    queue.push_back(next);
                }
            }
        }
    }
    branch_end.map(|e| (e, internal.into_iter().collect()))
}

fn extract_snarl_subwalk(
    walk: &[OrientedNodeStep],
    anchor: &LocusAnchor,
) -> Option<Vec<OrientedNodeStep>> {
    let LocusAnchor::GraphSnarl {
        start_node_id,
        end_node_id,
        ..
    } = *anchor
    else {
        return None;
    };
    let start_pos = walk.iter().position(|s| s.node_id == start_node_id)?;
    let rel_end = walk
        .get(start_pos..)?
        .iter()
        .position(|s| s.node_id == end_node_id)?;
    walk.get(start_pos..=start_pos.saturating_add(rel_end))
        .map(<[OrientedNodeStep]>::to_vec)
}
