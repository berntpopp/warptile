//! `rGFA` (`S`/`L`/`P`/`W`) snarl & walk parser and `GAF` walk + novel *de novo* assembly
//! sequence ingestion producing content-addressed VRS [`AlleleUid`]s with zero node-splitting.

mod gaf;
mod snarl;

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Cursor, Read};
use std::path::Path;

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CapsuleVariantRecord, CoordSystemDigest, CoreError,
    GenotypeCall, LocusAnchor, OrientedNodeStep, PartitionKind, PhaseInfo, sha512t24u,
};

pub use self::gaf::{
    GafWalkRecord, NOVEL_PREVIEW_MAX_BP, ingest_gaf_reader, ingest_gaf_walks,
    novel_assembly_record, parse_gaf_line, parse_gaf_path,
};
use self::snarl::{detect_graph_snarls, detect_graph_snarls_checked, extract_snarl_subwalk};

/// Maximum single line length (`64 MiB`) permitted while streaming `rGFA` or `GAF` files.
pub const MAX_RGFA_LINE_BYTES: usize = 64 * 1024 * 1024;

/// One `rGFA` segment (`S` line) with optional `SN:Z:`, `SO:i:`, and `SR:i:` stable coordinates.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RgfaSegment {
    /// Collision-free numeric node identifier used in [`OrientedNodeStep`].
    pub id: u64,
    /// Original segment name from the `rGFA` file (e.g., `"s1"`, `"S1"`, `"1"`).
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

/// One bidirected `rGFA` link (`L` line).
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

/// A detected snarl bubble bounded by two rank-0 reference spine nodes on the same `SN:Z:` contig.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SnarlSite {
    /// Canonical [`LocusAnchor::GraphSnarl`] boundary pair.
    pub anchor: LocusAnchor,
    /// Reference spine walk (`SR:i:0`) spanning the snarl.
    pub ref_walk: Vec<OrientedNodeStep>,
    /// Non-boundary internal node IDs belonging to alternate branches.
    pub internal_nodes: Vec<u64>,
}

/// In-memory `rGFA` pangenome graph supporting immutable bidirected snarl detection and walk
/// projection.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RgfaGraph {
    /// `pggname` coordinate-system digest identifying this graph.
    pub coord_system: CoordSystemDigest,
    /// Reference sample names declared via GFA v1.1 header `H\t...\tRS:Z:<samples>`.
    #[serde(default)]
    pub reference_samples: Vec<String>,
    /// Segments keyed by collision-free numeric node ID.
    pub segments: BTreeMap<u64, RgfaSegment>,
    /// Collision-free segment name lookup table (`"s1"`, `"S1"`, `"1"` map to distinct IDs).
    pub name_to_id: BTreeMap<String, u64>,
    /// Bidirected edges (`L` lines).
    pub links: Vec<RgfaLink>,
    /// Parsed paths and haplotype walks (`P` and `W` lines).
    pub walks: Vec<RgfaWalk>,
}

impl RgfaGraph {
    /// Streams and parses an `rGFA` [`BufRead`] containing `H`, `S`, `L`, `P`, and `W` lines.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on I/O or malformed `rGFA` records.
    pub fn parse<R: BufRead>(mut reader: R, graph_descriptor: &str) -> Result<Self, CoreError> {
        let mut graph = Self {
            coord_system: CoordSystemDigest::from_descriptor(graph_descriptor),
            reference_samples: Vec::new(),
            segments: BTreeMap::new(),
            name_to_id: BTreeMap::new(),
            links: Vec::new(),
            walks: Vec::new(),
        };
        let mut allocated_ids: BTreeSet<u64> = BTreeSet::new();
        let mut raw_links: Vec<Vec<String>> = Vec::new();
        let mut raw_walks: Vec<(char, Vec<String>)> = Vec::new();

        let mut line = String::new();
        while read_bounded_line(&mut reader, &mut line, MAX_RGFA_LINE_BYTES, "rGFA")? > 0 {
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            let rec_type = cols.first().copied().unwrap_or_default();
            match rec_type {
                "H" => {
                    for &tag in cols.iter().skip(1) {
                        if let Some(rs) = tag.strip_prefix("RS:Z:") {
                            for sample in rs
                                .split(|c: char| c.is_whitespace() || c == ',')
                                .filter(|s| !s.is_empty())
                            {
                                if !graph.reference_samples.iter().any(|x| x == sample) {
                                    graph.reference_samples.push(sample.to_owned());
                                }
                            }
                        }
                    }
                }
                "S" => graph.parse_segment(&cols, &mut allocated_ids)?,
                "L" => raw_links.push(cols.into_iter().map(str::to_owned).collect()),
                "P" => raw_walks.push(('P', cols.into_iter().map(str::to_owned).collect())),
                "W" => raw_walks.push(('W', cols.into_iter().map(str::to_owned).collect())),
                _ => {}
            }
        }
        for cols in &raw_links {
            graph.parse_link(cols, &mut allocated_ids)?;
        }
        for (kind, cols) in &raw_walks {
            match kind {
                'P' => graph.parse_path(cols, &mut allocated_ids)?,
                'W' => graph.parse_walk(cols, &mut allocated_ids)?,
                _ => {}
            }
        }
        Ok(graph)
    }

    /// Alias for [`Self::parse`] streaming an `rGFA` from any [`BufRead`] reader.
    ///
    /// # Errors
    /// Propagates [`Self::parse`] errors.
    pub fn from_reader<R: BufRead>(reader: R, graph_descriptor: &str) -> Result<Self, CoreError> {
        Self::parse(reader, graph_descriptor)
    }

    /// Streams an `rGFA` file from disk via [`BufReader`].
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on file open failure or propagates [`Self::parse`] errors.
    pub fn from_path(path: &Path, graph_descriptor: &str) -> Result<Self, CoreError> {
        let file = File::open(path)
            .map_err(|e| CoreError::Storage(format!("open rGFA {}: {e}", path.display())))?;
        Self::parse(BufReader::new(file), graph_descriptor)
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

    /// Resolves a segment name to its collision-free numeric node ID.
    #[must_use]
    pub fn resolve_node_id(&self, name: &str) -> Option<u64> {
        self.name_to_id.get(name).copied()
    }

    /// Decomposes snarl bubbles separately per `SN:Z:` contig (or globally selected HPRC `W`-line
    /// reference spine) on the bidirected `(node, orient)` graph, preserving reverse-orientation
    /// inversion edges, nested snarls, and cyclic walks.
    #[must_use]
    pub fn detect_snarls(&self) -> Vec<SnarlSite> {
        detect_graph_snarls(self, None)
    }

    /// Like [`Self::detect_snarls`], allowing an explicit preferred reference sample name and
    /// returning an error if neither `SR:i:0` segments nor a valid reference walk exist.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if no reference spine can be determined.
    pub fn detect_snarls_for_reference(
        &self,
        preferred_sample: Option<&str>,
    ) -> Result<Vec<SnarlSite>, CoreError> {
        detect_graph_snarls_checked(self, preferred_sample)
    }

    /// Like [`Self::detect_snarls`], returning an error if no `SR:i:0` spine or recognized
    /// reference sample exists.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if no reference spine can be determined.
    pub fn detect_snarls_checked(&self) -> Result<Vec<SnarlSite>, CoreError> {
        detect_graph_snarls_checked(self, None)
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
            missing: warptile_core::MissingQuality::empty(),
            ext_tags: Vec::new(),
        }
    }

    /// Projects parsed `P`/`W` walks against detected snarls into [`CapsuleVariantRecord`]s.
    #[must_use]
    pub fn walks_to_records(&self) -> Vec<CapsuleVariantRecord> {
        let snarls = self.detect_snarls();
        self.project_walks_with_snarls(&snarls)
    }

    /// Like [`Self::walks_to_records`], failing cleanly when no reference spine can be resolved.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if no reference spine can be determined.
    pub fn walks_to_records_checked(
        &self,
        preferred_sample: Option<&str>,
    ) -> Result<(Vec<SnarlSite>, Vec<CapsuleVariantRecord>), CoreError> {
        let snarls = self.detect_snarls_for_reference(preferred_sample)?;
        let records = self.project_walks_with_snarls(&snarls);
        Ok((snarls, records))
    }

    fn project_walks_with_snarls(&self, snarls: &[SnarlSite]) -> Vec<CapsuleVariantRecord> {
        let mut records = Vec::new();
        for walk in &self.walks {
            let mut matched = false;
            for snarl in snarls {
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

    fn intern_node_name(&mut self, name: &str, allocated_ids: &mut BTreeSet<u64>) -> u64 {
        if let Some(&existing) = self.name_to_id.get(name) {
            return existing;
        }
        let preferred = preferred_node_id(name);
        let chosen = if preferred != 0 && !allocated_ids.contains(&preferred) {
            preferred
        } else {
            let mut candidate = hash_verbatim_node_id(name);
            while candidate == 0 || allocated_ids.contains(&candidate) {
                candidate = candidate.wrapping_add(1);
            }
            candidate
        };
        allocated_ids.insert(chosen);
        self.name_to_id.insert(name.to_owned(), chosen);
        chosen
    }

    fn parse_segment(
        &mut self,
        cols: &[&str],
        allocated_ids: &mut BTreeSet<u64>,
    ) -> Result<(), CoreError> {
        let name = cols
            .get(1)
            .copied()
            .ok_or_else(|| CoreError::Codec("rGFA S line missing segment name".to_owned()))?;
        if name.is_empty() {
            return Err(CoreError::Codec("rGFA S segment name is empty".to_owned()));
        }
        let seq_str = cols
            .get(2)
            .copied()
            .ok_or_else(|| CoreError::Codec("rGFA S line missing sequence".to_owned()))?;
        let id = self.intern_node_name(name, allocated_ids);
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

    fn parse_link(
        &mut self,
        cols: &[String],
        allocated_ids: &mut BTreeSet<u64>,
    ) -> Result<(), CoreError> {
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

        let from_node = self.intern_node_name(from_name, allocated_ids);
        let to_node = self.intern_node_name(to_name, allocated_ids);
        self.links.push(RgfaLink {
            from_node,
            from_reverse: parse_orient_sign(from_orient)?,
            to_node,
            to_reverse: parse_orient_sign(to_orient)?,
            overlap,
        });
        Ok(())
    }

    fn parse_path(
        &mut self,
        cols: &[String],
        allocated_ids: &mut BTreeSet<u64>,
    ) -> Result<(), CoreError> {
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
            let node_id = self.intern_node_name(seg_name, allocated_ids);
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

    fn parse_walk(
        &mut self,
        cols: &[String],
        allocated_ids: &mut BTreeSet<u64>,
    ) -> Result<(), CoreError> {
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

        // Pre-intern walk segment names so unregistered walk nodes remain collision-free too.
        for seg_name in walk_str.split(['>', '<']).filter(|s| !s.is_empty()) {
            let _ = self.intern_node_name(seg_name, allocated_ids);
        }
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

fn preferred_node_id(name: &str) -> u64 {
    let numeric = name
        .strip_prefix('s')
        .or_else(|| name.strip_prefix('S'))
        .unwrap_or(name);
    if !numeric.is_empty()
        && (!numeric.starts_with('0') || numeric == "0")
        && numeric.bytes().all(|b| b.is_ascii_digit())
        && let Ok(id) = numeric.parse::<u64>()
        && id != 0
    {
        return id;
    }
    hash_verbatim_node_id(name)
}

pub(super) fn hash_verbatim_node_id(name: &str) -> u64 {
    let digest = sha512t24u(name.as_bytes());
    let arr: [u8; 8] = digest
        .get(..8)
        .and_then(|s| s.try_into().ok())
        .unwrap_or([1; 8]);
    let raw = u64::from_le_bytes(arr);
    if raw == 0 { 1 } else { raw }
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

pub(super) fn read_bounded_line<R: BufRead>(
    reader: &mut R,
    out: &mut String,
    max_bytes: usize,
    context: &str,
) -> Result<usize, CoreError> {
    out.clear();
    let limit = u64::try_from(max_bytes)
        .unwrap_or(u64::MAX)
        .saturating_add(1);
    let mut raw = Vec::new();
    let n = reader
        .take(limit)
        .read_until(b'\n', &mut raw)
        .map_err(|e| CoreError::Storage(format!("{context} read: {e}")))?;
    if n > max_bytes {
        return Err(CoreError::Codec(format!(
            "{context} line exceeds maximum permitted length ({max_bytes} bytes)"
        )));
    }
    if n == 0 {
        return Ok(0);
    }
    let text = String::from_utf8(raw)
        .map_err(|e| CoreError::Codec(format!("{context} invalid UTF-8 line: {e}")))?;
    *out = text;
    Ok(n)
}
