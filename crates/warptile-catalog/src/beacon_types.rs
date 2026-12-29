//! Configuration, request, and response types for [`crate::beacon::BeaconService`].

use std::collections::BTreeMap;
use std::sync::Arc;

use serde::{Deserialize, Serialize};
use serde_json::Value;
use warptile_core::ContigId;
use warptile_core::duo::{AccessRequest, ConsentRegistry};
use warptile_core::vrs::{grch38_refget_accession, is_grch38_assembly};

/// Safe non-zero default k-anonymity floor for Beacon v2 disclosures.
pub const DEFAULT_BEACON_MIN_COUNT: u64 = 5;

/// Beacon v2 response granularity ceiling (strictly non-individual-level).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum BeaconGranularity {
    /// Boolean existence only (`exists: true|false`).
    Boolean,
    /// Existence plus total variant/individual count (`exists`, `numTotalResults`).
    Count,
    /// Existence, count, VRS 2.0 variation object, and aggregate Axis-3 `AC`/`AN`/`AF`/`homAlt`.
    Aggregated,
}

/// Static metadata and security policy for a stateless [`crate::beacon::BeaconService`].
#[derive(Debug, Clone)]
pub struct BeaconConfig {
    /// Reverse-domain Beacon identifier (e.g. `"org.warptile.beacon"`).
    pub beacon_id: String,
    /// Human-readable Beacon display name.
    pub name: String,
    /// Operating organization ID & name.
    pub organization_id: String,
    /// Operating organization display name.
    pub organization_name: String,
    /// Genome assembly identifier (e.g. `"GRCh38"`).
    pub assembly_id: String,
    /// Maximum allowed response granularity.
    pub max_granularity: BeaconGranularity,
    /// k-anonymity suppression threshold (default [`DEFAULT_BEACON_MIN_COUNT`] = `5`).
    /// Requires `authorized_subjects >= k`, `distinct_carriers >= k`, AND
    /// `authorized_subjects - distinct_carriers >= k`, plus suppresses small `homAlt`/`starAc`
    /// cells `< k`.
    pub min_count_threshold: u64,
    /// Optional DUO consent registry enforcing per-request RBAC masking.
    pub consent_registry: Option<ConsentRegistry>,
    /// Map of bearer API tokens to verified [`AccessRequest`] DUO claims.
    /// Mandatory whenever `consent_registry` is `Some(_)`.
    pub bearer_tokens: BTreeMap<String, AccessRequest>,
    /// Contig name -> `(ContigId, Option<verified_refget_SQ_accession>)`.
    pub contigs: BTreeMap<String, (ContigId, Option<String>)>,
    /// Optional reference FASTA sequences keyed by `ContigId` for VRS 2.0 indel justification.
    pub reference_sequences: BTreeMap<ContigId, Arc<Vec<u8>>>,
}

impl BeaconConfig {
    /// Builds a default Beacon v2 configuration for `assembly_id` with standard human contigs.
    ///
    /// Authentic GA4GH Refget `SQ.*` accessions are populated ONLY for `GRCh38` / `hg38` / `hs38*`
    /// assemblies (verified against NCBI `RefSeq` `NC_*` GA4GH `SeqCol`
    /// `41Q6kDYWPOs4h-tpnmW0xyNosJFgX8tH`). Other assemblies leave Refget accessions as `None`
    /// unless a reference FASTA is loaded.
    #[must_use]
    pub fn default_human(assembly_id: impl Into<String>) -> Self {
        let asm = assembly_id.into();
        let is_grch38 = is_grch38_assembly(&asm);
        let mut contigs = BTreeMap::new();
        for n in 1_u16..=22 {
            let cname = format!("chr{n}");
            let acc = is_grch38
                .then(|| grch38_refget_accession(&cname).map(str::to_owned))
                .flatten();
            contigs.insert(cname, (ContigId(n), acc.clone()));
            contigs.insert(format!("{n}"), (ContigId(n), acc));
        }
        for (id, ucsc, ensembl) in [
            (ContigId(23), "chrX", "X"),
            (ContigId(24), "chrY", "Y"),
            (ContigId(25), "chrM", "MT"),
        ] {
            let acc = is_grch38
                .then(|| grch38_refget_accession(ucsc).map(str::to_owned))
                .flatten();
            contigs.insert(ucsc.to_owned(), (id, acc.clone()));
            contigs.insert(ensembl.to_owned(), (id, acc));
        }

        Self {
            beacon_id: "org.warptile.beacon".to_owned(),
            name: "Warptile Stateless Beacon v2".to_owned(),
            organization_id: "org.warptile".to_owned(),
            organization_name: "Warptile Genomics".to_owned(),
            assembly_id: asm,
            max_granularity: BeaconGranularity::Aggregated,
            min_count_threshold: DEFAULT_BEACON_MIN_COUNT,
            consent_registry: None,
            bearer_tokens: BTreeMap::new(),
            contigs,
            reference_sequences: BTreeMap::new(),
        }
    }
}

/// Request parameters for `/api/g_variants`.
#[derive(Debug, Clone, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BeaconVariantQuery {
    /// Chromosome / contig name (e.g. `"chr1"` or `"1"`).
    pub reference_name: String,
    /// 0-based start coordinate (Beacon v2 `start` array or scalar).
    pub start: u32,
    /// Reference allele bases.
    pub reference_bases: String,
    /// Alternate allele bases.
    pub alternate_bases: String,
    /// Optional genome assembly check (e.g. `"GRCh38"`).
    #[serde(default)]
    pub assembly_id: Option<String>,
    /// Optional requested granularity (`boolean`, `count`, `aggregated`).
    #[serde(default)]
    pub requested_granularity: Option<BeaconGranularity>,
    /// Optional narrowing DUO filter (never escalates beyond verified bearer token claims; ignored
    /// when `min_count_threshold > 0` to prevent cohort-subtraction attacks).
    #[serde(default)]
    pub duo_codes: Option<String>,
}

/// HTTP-agnostic response tuple `(http_status, json_body)`.
#[derive(Debug, Clone)]
pub struct BeaconHttpResponse {
    /// HTTP status code (`200`, `400`, `401`, `403`, `404`, `500`).
    pub status: u16,
    /// JSON response body.
    pub body: Value,
    /// Server-side Axis-3 query latency in microseconds.
    pub latency_us: u64,
}
