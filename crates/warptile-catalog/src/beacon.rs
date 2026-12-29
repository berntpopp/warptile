//! Stateless read-only GA4GH Beacon v2 query service engine with VRS 2.0 allele objects,
//! DUO RBAC authorization, lock-free read-only keyring support, and `< 50 ms` Axis-3 `AN`
//! frequency queries.
//!
//! Privacy & Zero-Leakage Contract:
//! - Strictly exposes ONLY aggregate statistics (`exists`, `count`, `ac`, `an`, `an_non_star`,
//!   `af`, `hom_alt`, `star_ac`) and VRS 2.0 allele representations.
//! - NEVER emits `GlobalSubjectId`, sample names, carrier lists, genotypes, or raw capsules.

use std::collections::BTreeMap;
use std::sync::Arc;
use std::time::Instant;

use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use warptile_capsule::ReadOnlyStripeKeyring;
use warptile_core::duo::{AccessRequest, ConsentRegistry};
use warptile_core::vrs::{VrsAllele, refget_accession, vrs2_allele_from_linear};
use warptile_core::{
    AllelePayload, AlleleUid, ContigId, CoordSystemDigest, CoreError, GlobalSubjectId, LocusAnchor,
    SubjectStripeId, VariantClass, normalize_linear_allele,
};
use warptile_stripe::StripeBitset;

use crate::engine::WarptileEngine;
use crate::model::LocusQuery;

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

/// Static metadata and security policy for a stateless [`BeaconService`].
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
    /// Optional k-anonymity suppression threshold: aggregate allele counts with `0 < ac < k`
    /// report `exists: false` / suppressed counts to protect ultra-rare carriers.
    pub min_count_threshold: u64,
    /// Optional DUO consent registry enforcing per-request RBAC masking.
    pub consent_registry: Option<ConsentRegistry>,
    /// Optional map of bearer API tokens to verified [`AccessRequest`] DUO claims.
    pub bearer_tokens: BTreeMap<String, AccessRequest>,
    /// Contig name -> `(ContigId, refget_accession)` index for fast zero-I/O locus lookup.
    pub contigs: BTreeMap<String, (ContigId, String)>,
}

impl BeaconConfig {
    /// Builds a default Beacon v2 configuration for `assembly_id` with standard human contigs.
    #[must_use]
    pub fn default_human(assembly_id: impl Into<String>) -> Self {
        let asm = assembly_id.into();
        let mut contigs = BTreeMap::new();
        for n in 1_u16..=22 {
            let acc = refget_accession(format!("{asm}:chr{n}").as_bytes());
            contigs.insert(format!("chr{n}"), (ContigId(n), acc.clone()));
            contigs.insert(format!("{n}"), (ContigId(n), acc));
        }
        let acc_x = refget_accession(format!("{asm}:chrX").as_bytes());
        contigs.insert("chrX".to_owned(), (ContigId(23), acc_x.clone()));
        contigs.insert("X".to_owned(), (ContigId(23), acc_x));
        let acc_y = refget_accession(format!("{asm}:chrY").as_bytes());
        contigs.insert("chrY".to_owned(), (ContigId(24), acc_y.clone()));
        contigs.insert("Y".to_owned(), (ContigId(24), acc_y));
        let acc_m = refget_accession(format!("{asm}:chrM").as_bytes());
        contigs.insert("chrM".to_owned(), (ContigId(25), acc_m.clone()));
        contigs.insert("MT".to_owned(), (ContigId(25), acc_m));

        Self {
            beacon_id: "org.warptile.beacon".to_owned(),
            name: "Warptile Stateless Beacon v2".to_owned(),
            organization_id: "org.warptile".to_owned(),
            organization_name: "Warptile Genomics".to_owned(),
            assembly_id: asm,
            max_granularity: BeaconGranularity::Aggregated,
            min_count_threshold: 0,
            consent_registry: None,
            bearer_tokens: BTreeMap::new(),
            contigs,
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
    /// Optional DUO claim string (e.g. `"HMB,IRB"`) when not supplied via bearer token.
    #[serde(default)]
    pub duo_codes: Option<String>,
}

/// HTTP-agnostic response tuple `(http_status, json_body)`.
#[derive(Debug, Clone)]
pub struct BeaconHttpResponse {
    /// HTTP status code (`200`, `400`, `401`, `403`, `404`).
    pub status: u16,
    /// JSON response body.
    pub body: Value,
    /// Server-side Axis-3 query latency in microseconds.
    pub latency_us: u64,
}

/// Stateless, read-only GA4GH Beacon v2 service backed by [`WarptileEngine`].
pub struct BeaconService {
    engine: Arc<WarptileEngine>,
    config: BeaconConfig,
    coord_digest: CoordSystemDigest,
    readonly_keyring: Option<Arc<ReadOnlyStripeKeyring>>,
}

impl std::fmt::Debug for BeaconService {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("BeaconService")
            .field("beacon_id", &self.config.beacon_id)
            .field("assembly_id", &self.config.assembly_id)
            .field("has_duo_registry", &self.config.consent_registry.is_some())
            .field("has_readonly_keyring", &self.readonly_keyring.is_some())
            .finish_non_exhaustive()
    }
}

impl BeaconService {
    /// Creates a stateless read-only [`BeaconService`] around a pre-opened [`WarptileEngine`].
    #[must_use]
    pub fn new(
        engine: Arc<WarptileEngine>,
        config: BeaconConfig,
        readonly_keyring: Option<Arc<ReadOnlyStripeKeyring>>,
    ) -> Self {
        let asm = engine
            .coord_system()
            .unwrap_or(&config.assembly_id)
            .to_owned();
        let coord_digest = CoordSystemDigest::from_descriptor(&asm);
        Self {
            engine,
            config,
            coord_digest,
            readonly_keyring,
        }
    }

    /// Returns `true` if a lock-free read-only keyring snapshot is attached.
    #[must_use]
    pub const fn has_readonly_keyring(&self) -> bool {
        self.readonly_keyring.is_some()
    }

    /// Resolves caller DUO [`AccessRequest`] from an optional `Authorization: Bearer <token>`
    /// header and/or explicit `duo_codes` parameter.
    fn resolve_access(
        &self,
        bearer_token: Option<&str>,
        duo_codes: Option<&str>,
    ) -> Result<AccessRequest, BeaconHttpResponse> {
        if !self.config.bearer_tokens.is_empty() {
            let Some(tok) = bearer_token else {
                return Err(err_response(
                    401,
                    "missing Authorization: Bearer token for DUO-protected Beacon",
                ));
            };
            let Some(claims) = self.config.bearer_tokens.get(tok) else {
                return Err(err_response(403, "unauthorized Beacon bearer token"));
            };
            return Ok(claims.clone());
        }
        match duo_codes {
            Some(spec) if !spec.trim().is_empty() => AccessRequest::from_duo_codes(spec)
                .map_err(|e| err_response(400, &format!("invalid DUO code claim: {e}"))),
            _ => Ok(AccessRequest::general()),
        }
    }

    fn effective_granularity(&self, requested: Option<BeaconGranularity>) -> BeaconGranularity {
        let req = requested.unwrap_or(self.config.max_granularity);
        match (self.config.max_granularity, req) {
            (BeaconGranularity::Boolean, _) | (_, BeaconGranularity::Boolean) => {
                BeaconGranularity::Boolean
            }
            (BeaconGranularity::Count, _) | (_, BeaconGranularity::Count) => {
                BeaconGranularity::Count
            }
            (BeaconGranularity::Aggregated, BeaconGranularity::Aggregated) => {
                BeaconGranularity::Aggregated
            }
        }
    }

    /// Handles `GET /api/info` (`beaconInfoResponse` v2.0).
    #[must_use]
    pub fn handle_info(&self) -> BeaconHttpResponse {
        let t0 = Instant::now();
        let body = json!({
            "meta": {
                "beaconId": self.config.beacon_id,
                "apiVersion": "v2.0.0",
                "returnedSchemas": [{
                    "entityType": "genomicVariant",
                    "schema": "ga4gh-beacon-variant-v2.0.0"
                }]
            },
            "response": {
                "id": self.config.beacon_id,
                "name": self.config.name,
                "apiVersion": "v2.0.0",
                "environment": "prod",
                "organization": {
                    "id": self.config.organization_id,
                    "name": self.config.organization_name,
                },
                "info": {
                    "assemblyId": self.config.assembly_id,
                    "vrsVersion": "2.0",
                    "duoEnforced": self.config.consent_registry.is_some(),
                    "maxGranularity": self.config.max_granularity,
                    "patientLevelLeakage": false,
                }
            }
        });
        BeaconHttpResponse {
            status: 200,
            body,
            latency_us: elapsed_us(t0),
        }
    }

    /// Handles `GET /api/service-info` (GA4GH Service Info v1.0).
    #[must_use]
    pub fn handle_service_info(&self) -> BeaconHttpResponse {
        let t0 = Instant::now();
        let body = json!({
            "id": self.config.beacon_id,
            "name": self.config.name,
            "type": {
                "group": "org.ga4gh",
                "artifact": "beacon",
                "version": "2.0.0"
            },
            "organization": {
                "name": self.config.organization_name,
                "url": "https://github.com/berntpopp/warptile"
            },
            "version": env!("CARGO_PKG_VERSION"),
            "documentationUrl": "https://docs.genomebeacons.org/"
        });
        BeaconHttpResponse {
            status: 200,
            body,
            latency_us: elapsed_us(t0),
        }
    }

    /// Handles `GET` / `POST /api/individuals` returning strictly aggregate/boolean/count cohort
    /// availability under the caller's DUO RBAC policy (ZERO individual IDs or phenotypes).
    #[must_use]
    pub fn handle_individuals(
        &self,
        bearer_token: Option<&str>,
        duo_codes: Option<&str>,
        requested_granularity: Option<BeaconGranularity>,
    ) -> BeaconHttpResponse {
        let t0 = Instant::now();
        let access = match self.resolve_access(bearer_token, duo_codes) {
            Ok(a) => a,
            Err(resp) => return resp,
        };
        let gran = self.effective_granularity(requested_granularity);
        let authorized_subjects = match &self.config.consent_registry {
            Some(reg) => reg.authorize(&access).authorized_count,
            None => self.engine.inspect_summary().active_callsets,
        };
        let exists =
            authorized_subjects > 0 && authorized_subjects >= self.config.min_count_threshold;
        let mut response_summary = json!({
            "exists": exists,
        });
        if gran != BeaconGranularity::Boolean
            && let Some(obj) = response_summary.as_object_mut()
        {
            obj.insert(
                "numTotalResults".to_owned(),
                json!(if exists { authorized_subjects } else { 0 }),
            );
        }
        let body = json!({
            "meta": {
                "beaconId": self.config.beacon_id,
                "apiVersion": "v2.0.0",
                "returnedGranularity": gran,
            },
            "responseSummary": response_summary,
            "response": {
                "resultSets": [{
                    "id": "warptile-cohort",
                    "setType": "dataset",
                    "exists": exists,
                    "resultsCount": if gran == BeaconGranularity::Boolean {
                        Value::Null
                    } else {
                        json!(if exists { authorized_subjects } else { 0 })
                    },
                    "results": []
                }]
            }
        });
        BeaconHttpResponse {
            status: 200,
            body,
            latency_us: elapsed_us(t0),
        }
    }

    /// Handles `GET` / `POST /api/g_variants` evaluating Axis-3 `AN`/`AC`/`AF`/`homAlt` with
    /// DUO RBAC cohort masking and returning a GA4GH VRS 2.0 `Allele` object.
    #[must_use]
    #[expect(
        clippy::too_many_lines,
        reason = "full Beacon v2 g_variants query & DUO Axis-3 dispatch"
    )]
    pub fn handle_g_variants(
        &self,
        query: &BeaconVariantQuery,
        bearer_token: Option<&str>,
    ) -> BeaconHttpResponse {
        let t0 = Instant::now();
        let access = match self.resolve_access(bearer_token, query.duo_codes.as_deref()) {
            Ok(a) => a,
            Err(resp) => return resp,
        };
        if let Some(ref asm) = query.assembly_id
            && !asm.eq_ignore_ascii_case(&self.config.assembly_id)
        {
            return err_response(
                400,
                &format!(
                    "assembly mismatch: requested {asm}, beacon serves {}",
                    self.config.assembly_id
                ),
            );
        }
        let Some((contig, accession)) = self.config.contigs.get(&query.reference_name) else {
            return err_response(
                400,
                &format!("unknown referenceName {:?}", query.reference_name),
            );
        };
        let ref_upper = query.reference_bases.trim().to_ascii_uppercase();
        let alt_upper = query.alternate_bases.trim().to_ascii_uppercase();
        if ref_upper.is_empty() || alt_upper.is_empty() {
            return err_response(400, "referenceBases and alternateBases must be non-empty");
        }

        let (norm_pos, norm_ref, norm_alt) =
            normalize_linear_allele(query.start, ref_upper.as_bytes(), alt_upper.as_bytes());
        let ref_len = u32::try_from(norm_ref.len()).unwrap_or(1);
        let anchor = LocusAnchor::Linear {
            contig: *contig,
            pos_0based: norm_pos,
            ref_len,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: norm_ref.clone(),
            alt_bases: norm_alt.clone(),
        };
        let allele_uid = AlleleUid::compute(self.coord_digest, &anchor, &payload);

        // Compile DUO RBAC cohort mask (strict deny-by-default when registry is attached).
        let (cohort_masks, duo_restricted) = match &self.config.consent_registry {
            Some(reg) => {
                let mask = reg.authorize(&access);
                let mut map: BTreeMap<SubjectStripeId, StripeBitset> = BTreeMap::new();
                for (stripe, locals) in &mask.by_stripe {
                    let mut bs = StripeBitset::new();
                    for &local in locals {
                        bs.set(local);
                    }
                    map.insert(*stripe, bs);
                }
                (Some(map), mask.is_restricted)
            }
            None => (None, false),
        };

        let locus_query =
            LocusQuery::at(*contig, norm_pos, VariantClass::Snv).with_allele(allele_uid);

        let (ac, an, an_non_star, hom_alt, star_ac) = match &cohort_masks {
            None => match self.engine.query_locus_an(&locus_query) {
                Ok(r) => (
                    r.ac,
                    r.an.an_total_with_star,
                    r.an.an_non_star,
                    r.hom_alt_subjects,
                    r.an.star_ac,
                ),
                Err(CoreError::NotFound(_)) => (0, 0, 0, 0, 0),
                Err(e) => return err_response(500, &format!("Axis-3 query error: {e}")),
            },
            Some(masks) if masks.is_empty() => (0, 0, 0, 0, 0),
            Some(masks) => {
                // DUO RBAC active: bypass whole-cohort summaries and evaluate strictly over
                // authorized subjects in the Axis-3 resolution!
                match self.engine.query_context().resolve(&locus_query) {
                    Ok(res) => {
                        let mut ac = 0_u64;
                        let mut an = 0_u64;
                        let mut an_non_star = 0_u64;
                        let mut hom_alt = 0_u64;
                        let mut star_ac = 0_u64;
                        for subj in res.resolved {
                            let allowed = subj
                                .subject
                                .stripe_id()
                                .ok()
                                .and_then(|st| masks.get(&st))
                                .is_some_and(|bs| bs.contains(subj.subject.local_id()));
                            if !allowed {
                                continue;
                            }
                            let ploidy = u64::from(subj.ploidy);
                            let star = u64::from(subj.star);
                            an = an.saturating_add(ploidy);
                            star_ac = star_ac.saturating_add(star);
                            an_non_star = an_non_star.saturating_add(ploidy.saturating_sub(star));
                            if let Some((call, dosage)) = subj.call {
                                ac = ac.saturating_add(u64::from(dosage));
                                if call.hom && dosage > 0 {
                                    hom_alt = hom_alt.saturating_add(1);
                                }
                            }
                        }
                        (ac, an, an_non_star, hom_alt, star_ac)
                    }
                    Err(CoreError::NotFound(_)) => (0, 0, 0, 0, 0),
                    Err(e) => return err_response(500, &format!("Axis-3 query error: {e}")),
                }
            }
        };

        let vrs_allele = vrs2_allele_from_linear(norm_pos, &norm_ref, &norm_alt);
        self.build_variant_response(
            query,
            accession,
            &vrs_allele,
            ac,
            an,
            an_non_star,
            hom_alt,
            star_ac,
            duo_restricted,
            t0,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn build_variant_response(
        &self,
        query: &BeaconVariantQuery,
        accession: &str,
        vrs_allele: &VrsAllele,
        ac: u64,
        an: u64,
        an_non_star: u64,
        hom_alt: u64,
        star_ac: u64,
        duo_restricted: bool,
        t0: Instant,
    ) -> BeaconHttpResponse {
        let gran = self.effective_granularity(query.requested_granularity);
        let suppressed = ac > 0 && ac < self.config.min_count_threshold;
        let exists = ac > 0 && !suppressed;
        let vrs_json = vrs_allele.to_vrs2_json(accession);
        let af = if an_non_star > 0 && !suppressed {
            #[allow(clippy::cast_precision_loss)]
            {
                (ac as f64) / (an_non_star as f64)
            }
        } else {
            0.0
        };

        let mut summary = json!({ "exists": exists });
        if gran != BeaconGranularity::Boolean
            && let Some(obj) = summary.as_object_mut()
        {
            obj.insert("numTotalResults".to_owned(), json!(u64::from(exists)));
        }

        let results = if gran == BeaconGranularity::Aggregated && exists {
            vec![json!({
                "variation": vrs_json,
                "frequencyInPopulations": [{
                    "source": self.config.beacon_id,
                    "sourceReference": "Axis-3-AN",
                    "frequencies": [{
                        "population": if duo_restricted { "DUO-authorized-subset" } else { "cohort" },
                        "alleleCount": ac,
                        "alleleNumber": an,
                        "alleleNumberNonStar": an_non_star,
                        "alleleFrequency": af,
                        "alleleCountHomozygous": hom_alt,
                        "spanningDeletionCount": star_ac,
                    }]
                }]
            })]
        } else {
            Vec::new()
        };

        let latency_us = elapsed_us(t0);
        let body = json!({
            "meta": {
                "beaconId": self.config.beacon_id,
                "apiVersion": "v2.0.0",
                "returnedGranularity": gran,
                "receivedRequestSummary": {
                    "referenceName": query.reference_name,
                    "start": [query.start],
                    "assemblyId": self.config.assembly_id,
                }
            },
            "responseSummary": summary,
            "response": {
                "resultSets": [{
                    "id": "warptile-axis3",
                    "setType": "dataset",
                    "exists": exists,
                    "resultsCount": if gran == BeaconGranularity::Boolean {
                        Value::Null
                    } else {
                        json!(u64::from(exists))
                    },
                    "results": results,
                }]
            }
        });

        BeaconHttpResponse {
            status: 200,
            body,
            latency_us,
        }
    }

    /// Helper to register all active subjects of a test/cohort store into a [`ConsentRegistry`]
    /// quickly by `(GlobalSubjectId, &str)`.
    #[must_use]
    pub fn build_subject_mask(
        subjects: &[GlobalSubjectId],
    ) -> BTreeMap<SubjectStripeId, StripeBitset> {
        let mut map: BTreeMap<SubjectStripeId, StripeBitset> = BTreeMap::new();
        for &s in subjects {
            if let Ok(stripe) = s.stripe_id() {
                map.entry(stripe).or_default().set(s.local_id());
            }
        }
        map
    }
}

fn err_response(status: u16, message: &str) -> BeaconHttpResponse {
    BeaconHttpResponse {
        status,
        body: json!({
            "error": {
                "errorCode": status,
                "errorMessage": message,
            }
        }),
        latency_us: 0,
    }
}

fn elapsed_us(t0: Instant) -> u64 {
    u64::try_from(t0.elapsed().as_micros()).unwrap_or(u64::MAX)
}
