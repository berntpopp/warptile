//! Stateless read-only GA4GH Beacon v2 query service engine with authentic VRS 2.0 allele
//! objects, authenticated DUO RBAC authorization, k-anonymity + small-cell suppression, lock-free
//! read-only keyring support, and `< 50 ms` Axis-3 `AN` frequency queries.
//!
//! Privacy & Zero-Leakage Contract:
//! - Strictly exposes ONLY aggregate statistics (`exists`, `count`, `ac`, `an`, `an_non_star`,
//!   `af`, `hom_alt`, `star_ac`) and VRS 2.0 allele representations.
//! - NEVER emits `GlobalSubjectId`, sample names, carrier lists, genotypes, or raw capsules.
//! - Fail-closed authentication: whenever a DUO `ConsentRegistry` is attached, requests MUST
//!   authenticate with a valid `Authorization: Bearer <token>` registered in `bearer_tokens`.

use std::collections::BTreeMap;
use std::sync::Arc;
use std::time::Instant;

use serde_json::{Map, Value, json};
use warptile_capsule::ReadOnlyStripeKeyring;
use warptile_core::duo::{AccessRequest, ConsentMask};
use warptile_core::vrs::{VrsAllele, vrs2_substitution_from_linear};
use warptile_core::{
    AllelePayload, AlleleUid, ContigId, CoordSystemDigest, CoreError, GlobalSubjectId, LocusAnchor,
    SubjectStripeId, VariantClass, WindowId, normalize_linear_allele,
};
use warptile_stripe::StripeBitset;

pub use crate::beacon_types::{
    BeaconConfig, BeaconGranularity, BeaconHttpResponse, BeaconVariantQuery,
    DEFAULT_BEACON_MIN_COUNT,
};
use crate::engine::WarptileEngine;
use crate::model::LocusQuery;
use crate::query_lazy::count_active_in_vectors;

#[path = "beacon_lazy.rs"]
mod lazy;
use lazy::LazyBeaconCache;

struct ValidatedVariantRequest {
    contig: ContigId,
    accession: Option<String>,
    norm_pos: u32,
    norm_ref: Vec<u8>,
    norm_alt: Vec<u8>,
}

/// Stateless, read-only GA4GH Beacon v2 service backed by [`WarptileEngine`].
pub struct BeaconService {
    engine: Arc<WarptileEngine>,
    config: BeaconConfig,
    coord_digest: CoordSystemDigest,
    readonly_keyring: Option<Arc<ReadOnlyStripeKeyring>>,
    lazy_cache: Arc<LazyBeaconCache>,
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
        let lazy_cache = Arc::new(LazyBeaconCache::new(Arc::clone(&engine)));
        Self {
            engine,
            config,
            coord_digest,
            readonly_keyring,
            lazy_cache,
        }
    }

    /// The same store with another configuration. Both share the cached windows.
    #[must_use]
    pub fn with_config(&self, config: BeaconConfig) -> Self {
        Self {
            engine: Arc::clone(&self.engine),
            config,
            coord_digest: self.coord_digest,
            readonly_keyring: self.readonly_keyring.clone(),
            lazy_cache: Arc::clone(&self.lazy_cache),
        }
    }

    /// The configuration, with the consent rules that are applied.
    #[must_use]
    pub const fn config(&self) -> &BeaconConfig {
        &self.config
    }

    /// Number of lazily hydrated V9 single-window engines currently cached in RAM.
    #[must_use]
    pub fn cached_lazy_windows(&self) -> usize {
        self.lazy_cache.cached_window_count()
    }

    /// Returns `true` if a lock-free read-only keyring snapshot is attached.
    #[must_use]
    pub const fn has_readonly_keyring(&self) -> bool {
        self.readonly_keyring.is_some()
    }

    /// Returns the Beacon identifier configured on this service.
    #[must_use]
    pub fn beacon_id(&self) -> &str {
        &self.config.beacon_id
    }

    fn err_response(&self, status: u16, message: &str) -> BeaconHttpResponse {
        BeaconHttpResponse {
            status,
            body: json!({
                "meta": {
                    "beaconId": self.config.beacon_id,
                    "apiVersion": "v2.0.0",
                },
                "error": {
                    "errorCode": status,
                    "errorMessage": message,
                }
            }),
            latency_us: 0,
        }
    }

    /// Resolves verified DUO [`AccessRequest`] claims.
    ///
    /// Fail-closed security contract:
    /// - Whenever a `consent_registry` or `bearer_tokens` map is configured, requests MUST supply
    ///   a valid `Authorization: Bearer <token>` present in `bearer_tokens` (HTTP 401 if missing,
    ///   HTTP 403 if invalid or if `bearer_tokens` is empty).
    /// - Unauthenticated `duo_codes` query parameters or headers are NEVER trusted to escalate
    ///   permissions. When `min_count_threshold > 0`, ad-hoc `duo_codes` narrowing is also ignored
    ///   to block cohort-subtraction attacks; when `min_count_threshold == 0`, an authenticated
    ///   caller may strictly narrow (never widen) their token claims via `AccessRequest::narrow`.
    fn resolve_access(
        &self,
        bearer_token: Option<&str>,
        duo_codes: Option<&str>,
    ) -> Result<AccessRequest, BeaconHttpResponse> {
        let auth_required =
            self.config.consent_registry.is_some() || !self.config.bearer_tokens.is_empty();
        if auth_required {
            if self.config.bearer_tokens.is_empty() {
                return Err(self.err_response(
                    403,
                    "DUO-protected Beacon has no registered bearer tokens (fail-closed)",
                ));
            }
            let Some(tok) = bearer_token else {
                return Err(self.err_response(
                    401,
                    "missing Authorization: Bearer token for DUO-protected Beacon",
                ));
            };
            let Some(claims) = lookup_token_ct(&self.config.bearer_tokens, tok) else {
                return Err(self.err_response(403, "unauthorized Beacon bearer token"));
            };
            // Under k-anonymity (min_count > 0), keep the authorized cohort strictly fixed to the
            // authenticated token's claims so attackers cannot subtract subsets via ad-hoc filters.
            if self.config.min_count_threshold > 0 {
                return Ok(claims.clone());
            }
            if let Some(spec) = duo_codes.filter(|s| !s.trim().is_empty()) {
                let req = AccessRequest::from_duo_codes(spec).map_err(|e| {
                    self.err_response(400, &format!("invalid DUO code filter: {e}"))
                })?;
                return Ok(claims.narrow(&req));
            }
            return Ok(claims.clone());
        }
        Ok(AccessRequest::general())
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

    /// Subjects that the consent registry permits for `access`, or `None` without a registry.
    fn permitted(&self, access: &AccessRequest) -> Option<ConsentMask> {
        let registry = self.config.consent_registry.as_ref();
        registry.map(|r| r.authorize(access))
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
                    "minCountThreshold": self.config.min_count_threshold,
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

    fn build_individuals_response(
        &self,
        gran: BeaconGranularity,
        authorized_subjects: u64,
        t0: Instant,
    ) -> BeaconHttpResponse {
        let exists =
            authorized_subjects > 0 && authorized_subjects >= self.config.min_count_threshold;
        let mut response_summary = Map::new();
        response_summary.insert("exists".to_owned(), json!(exists));
        if gran != BeaconGranularity::Boolean {
            response_summary.insert(
                "numTotalResults".to_owned(),
                json!(if exists { authorized_subjects } else { 0 }),
            );
        }
        let mut result_set = Map::new();
        result_set.insert("id".to_owned(), json!("warptile-cohort"));
        result_set.insert("setType".to_owned(), json!("dataset"));
        result_set.insert("exists".to_owned(), json!(exists));
        if gran != BeaconGranularity::Boolean {
            result_set.insert(
                "resultsCount".to_owned(),
                json!(if exists { authorized_subjects } else { 0 }),
            );
        }
        result_set.insert("results".to_owned(), json!([]));
        let body = json!({
            "meta": {
                "beaconId": self.config.beacon_id,
                "apiVersion": "v2.0.0",
                "returnedGranularity": gran,
            },
            "responseSummary": Value::Object(response_summary),
            "info": self.suppression_info(),
            "response": { "resultSets": [Value::Object(result_set)] }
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
        if self.engine.is_lazy_readonly() {
            return self.err_response(500, "beacon requires hydrated catalog engine");
        }
        let permitted = self.permitted(&access);
        let authorized_subjects = count_active_in_vectors(&self.engine.vectors, permitted.as_ref());
        self.build_individuals_response(gran, authorized_subjects, t0)
    }

    /// Async version of [`Self::handle_individuals`] that also supports V9 `lazy_directory: true`
    /// engines (`#29`) and reopens the store when a newer manifest was committed.
    pub async fn handle_individuals_async(
        &self,
        bearer_token: Option<&str>,
        duo_codes: Option<&str>,
        requested_granularity: Option<BeaconGranularity>,
    ) -> BeaconHttpResponse {
        let t0 = Instant::now();
        // M1: enforce auth/access BEFORE any catalog I/O.
        let access = match self.resolve_access(bearer_token, duo_codes) {
            Ok(a) => a,
            Err(resp) => return resp,
        };
        let gran = self.effective_granularity(requested_granularity);
        let permitted = self.permitted(&access);
        let counted = self.lazy_cache.count_active_subjects(permitted.as_ref());
        let authorized_subjects = match counted.await {
            Ok(n) => n,
            Err(e) => {
                tracing::error!(error = %e, "lazy V9 Beacon individual count failed");
                return self.err_response(500, "internal query error");
            }
        };
        self.build_individuals_response(gran, authorized_subjects, t0)
    }

    /// Validates assembly, contig, and allele bases before any window I/O or LRU cache access.
    fn validate_variant_request(
        &self,
        query: &BeaconVariantQuery,
    ) -> Result<ValidatedVariantRequest, BeaconHttpResponse> {
        if let Some(ref asm) = query.assembly_id {
            let alias_match = asm.eq_ignore_ascii_case(&self.config.assembly_id)
                || warptile_core::assembly_names(&self.config.assembly_id)
                    .iter()
                    .any(|a| a.eq_ignore_ascii_case(asm));
            if !alias_match {
                return Err(self.err_response(
                    400,
                    &format!(
                        "assembly mismatch: requested {asm}, beacon serves {}",
                        self.config.assembly_id
                    ),
                ));
            }
        }
        let Some((contig, accession_opt)) = self.config.contigs.get(&query.reference_name) else {
            return Err(self.err_response(
                400,
                &format!("unknown referenceName {:?}", query.reference_name),
            ));
        };
        let ref_upper = query.reference_bases.trim().to_ascii_uppercase();
        let alt_upper = query.alternate_bases.trim().to_ascii_uppercase();
        if ref_upper.is_empty() || alt_upper.is_empty() {
            return Err(
                self.err_response(400, "referenceBases and alternateBases must be non-empty")
            );
        }
        if is_symbolic_or_breakend_allele(&ref_upper, &alt_upper) {
            return Err(self.err_response(
                400,
                &format!(
                    "symbolic or breakend structural-variant query {alt_upper:?} is not supported \
                     by linear Beacon v2 allele lookup; refusing to return a false-negative exists:false"
                ),
            ));
        }
        let is_base = |b: u8| b"ACGTUNRYSWKMBDHV".contains(&b);
        if !ref_upper.bytes().chain(alt_upper.bytes()).all(is_base) {
            return Err(self.err_response(
                400,
                "referenceBases and alternateBases must be IUPAC nucleotide codes",
            ));
        }
        let (norm_pos, norm_ref, norm_alt) =
            normalize_linear_allele(query.start, ref_upper.as_bytes(), alt_upper.as_bytes());
        Ok(ValidatedVariantRequest {
            contig: *contig,
            accession: accession_opt.clone(),
            norm_pos,
            norm_ref,
            norm_alt,
        })
    }

    /// Async version of [`Self::handle_g_variants`] that validates auth/assembly FIRST (`M1`),
    /// refreshes automatically on manifest commit/erase/cleanup (`H6`), and lazily hydrates ONLY
    /// the single queried `64 kb` window via shared-cache single-flight LRU (`M2`/`M3`).
    pub async fn handle_g_variants_async(
        &self,
        query: &BeaconVariantQuery,
        bearer_token: Option<&str>,
    ) -> BeaconHttpResponse {
        // M1: enforce auth/access and validate assembly/contig/bases BEFORE touching cache or I/O!
        let access = match self.resolve_access(bearer_token, query.duo_codes.as_deref()) {
            Ok(a) => a,
            Err(resp) => return resp,
        };
        let req = match self.validate_variant_request(query) {
            Ok(v) => v,
            Err(resp) => return resp,
        };
        let window = WindowId::from_linear_pos(req.contig, req.norm_pos).0;
        let hydrated = match self.lazy_cache.get_or_hydrate_window(window).await {
            Ok(eng) => eng,
            Err(e) => {
                tracing::error!(error = %e, "lazy V9 Beacon window hydration failed");
                return self.err_response(500, "internal query error");
            }
        };
        self.execute_g_variants_validated(&hydrated, query, &access, &req)
    }

    /// Handles `GET` / `POST /api/g_variants` evaluating Axis-3 `AN`/`AC`/`AF`/`homAlt` with
    /// authenticated DUO RBAC cohort masking, k-anonymity + complement/small-cell protection, and
    /// authentic GA4GH VRS 2.0 allele representations.
    #[must_use]
    pub fn handle_g_variants(
        &self,
        query: &BeaconVariantQuery,
        bearer_token: Option<&str>,
    ) -> BeaconHttpResponse {
        let access = match self.resolve_access(bearer_token, query.duo_codes.as_deref()) {
            Ok(a) => a,
            Err(resp) => return resp,
        };
        let req = match self.validate_variant_request(query) {
            Ok(v) => v,
            Err(resp) => return resp,
        };
        self.execute_g_variants_validated(&self.engine, query, &access, &req)
    }

    fn execute_g_variants_validated(
        &self,
        engine: &WarptileEngine,
        query: &BeaconVariantQuery,
        access: &AccessRequest,
        req: &ValidatedVariantRequest,
    ) -> BeaconHttpResponse {
        let t0 = Instant::now();
        let (contig, accession_opt, norm_pos, norm_ref, norm_alt) = (
            req.contig,
            req.accession.as_deref(),
            req.norm_pos,
            req.norm_ref.as_slice(),
            req.norm_alt.as_slice(),
        );
        let ref_len = u32::try_from(norm_ref.len()).unwrap_or(1);
        let anchor = LocusAnchor::Linear {
            contig,
            pos_0based: norm_pos,
            ref_len,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: norm_ref.to_vec(),
            alt_bases: norm_alt.to_vec(),
        };
        let allele_uid = AlleleUid::compute(self.coord_digest, &anchor, &payload);

        let (cohort_masks, duo_restricted) = match &self.config.consent_registry {
            Some(reg) => {
                let mask = reg.authorize(access);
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
            LocusQuery::at(contig, norm_pos, VariantClass::Snv).with_allele(allele_uid);

        let counts = match &cohort_masks {
            None => match engine.query_locus_an(&locus_query) {
                Ok(r) => VariantTallies {
                    ac: r.ac,
                    an: r.an.an_total_with_star,
                    an_non_star: r.an.an_non_star,
                    hom_alt: r.hom_alt_subjects,
                    star_ac: r.an.star_ac,
                    distinct_carriers: r.carrier_subjects,
                    evaluated_subjects: r.an.callable_subjects,
                },
                Err(CoreError::NotFound(_)) => VariantTallies::default(),
                Err(e) => {
                    tracing::error!(error = %e, "Beacon Axis-3 locus query failed");
                    return self.err_response(500, "internal query error");
                }
            },
            Some(masks) if masks.is_empty() => VariantTallies::default(),
            Some(masks) => match engine.query_context().resolve(&locus_query) {
                Ok(res) => {
                    let mut t = VariantTallies::default();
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
                        t.evaluated_subjects = t.evaluated_subjects.saturating_add(1);
                        let ploidy = u64::from(subj.ploidy);
                        let star = u64::from(subj.star);
                        t.an = t.an.saturating_add(ploidy);
                        t.star_ac = t.star_ac.saturating_add(star);
                        t.an_non_star = t.an_non_star.saturating_add(ploidy.saturating_sub(star));
                        if let Some((call, dosage)) = subj.call
                            && dosage > 0
                        {
                            t.ac = t.ac.saturating_add(u64::from(dosage));
                            t.distinct_carriers = t.distinct_carriers.saturating_add(1);
                            if call.hom {
                                t.hom_alt = t.hom_alt.saturating_add(1);
                            }
                        }
                    }
                    t
                }
                Err(CoreError::NotFound(_)) => VariantTallies::default(),
                Err(e) => {
                    tracing::error!(error = %e, "Beacon DUO-masked Axis-3 query failed");
                    return self.err_response(500, "internal query error");
                }
            },
        };

        let variation_json =
            self.build_variation_json(query, contig, accession_opt, norm_pos, norm_ref, norm_alt);
        self.build_variant_response(query, &variation_json, counts, duo_restricted, t0)
    }

    fn build_variation_json(
        &self,
        query: &BeaconVariantQuery,
        contig: ContigId,
        accession_opt: Option<&str>,
        norm_pos: u32,
        norm_ref: &[u8],
        norm_alt: &[u8],
    ) -> Value {
        if let Some(acc) = accession_opt {
            if let Some(seq) = self.config.reference_sequences.get(&contig) {
                // When reference FASTA is loaded, strictly validate against it; if REF disagrees
                // with FASTA (`VrsAllele::new` returns `None`), NEVER emit a fabricated VRS id!
                if let Ok(start_usize) = usize::try_from(norm_pos)
                    && let Some(vrs) =
                        VrsAllele::new(seq.as_slice(), start_usize, norm_ref, norm_alt)
                {
                    return vrs.to_vrs2_json(acc);
                }
            } else if let Some(vrs) = vrs2_substitution_from_linear(norm_pos, norm_ref, norm_alt) {
                return vrs.to_vrs2_json(acc);
            }
        }
        // Honest linear fallback without fabricated VRS ID or Refget accession.
        json!({
            "type": "LinearVariant",
            "referenceName": query.reference_name,
            "start": norm_pos,
            "referenceBases": String::from_utf8_lossy(norm_ref),
            "alternateBases": String::from_utf8_lossy(norm_alt),
        })
    }

    /// Helper to register subjects into a per-stripe mask map.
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

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
#[path = "beacon_tests.rs"]
mod tests;

#[path = "beacon_response.rs"]
mod response;
use response::{VariantTallies, elapsed_us, is_symbolic_or_breakend_allele, lookup_token_ct};
