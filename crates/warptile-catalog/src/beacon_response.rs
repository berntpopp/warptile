//! Beacon v2 response formatting, k-anonymity suppression, and constant-time token lookup.

use std::collections::BTreeMap;
use std::time::Instant;

use serde_json::{Map, Value, json};
use warptile_core::duo::AccessRequest;

use super::{BeaconGranularity, BeaconHttpResponse, BeaconService, BeaconVariantQuery};

impl BeaconService {
    /// The same in every answer, so that it does not tell whether this one hides something.
    pub(super) fn suppression_info(&self) -> Value {
        let k = self.config.min_count_threshold;
        let mut info = json!({ "minCountThreshold": k });
        if k > 0
            && let Some(map) = info.as_object_mut()
        {
            let note = format!(
                "exists:false also covers results where fewer than {k} people carry the allele, \
                 lack it, or were evaluated"
            );
            map.insert("note".to_owned(), json!(note));
        }
        info
    }

    pub(super) fn build_variant_response(
        &self,
        query: &BeaconVariantQuery,
        variation_json: &Value,
        counts: VariantTallies,
        duo_restricted: bool,
        t0: Instant,
    ) -> BeaconHttpResponse {
        let gran = self.effective_granularity(query.requested_granularity);
        let k = self.config.min_count_threshold;
        let non_carriers = counts
            .evaluated_subjects
            .saturating_sub(counts.distinct_carriers);
        // k-anonymity requires BOTH carrier cell AND complement non-carrier cell >= k, plus
        // evaluated cohort size >= k.
        let suppressed = k > 0
            && (counts.evaluated_subjects < k || counts.distinct_carriers < k || non_carriers < k);
        let exists = counts.ac > 0 && !suppressed;
        let af = if counts.an_non_star > 0 && exists {
            #[allow(clippy::cast_precision_loss)]
            {
                (counts.ac as f64) / (counts.an_non_star as f64)
            }
        } else {
            0.0
        };

        let mut summary = Map::new();
        summary.insert("exists".to_owned(), json!(exists));
        if gran != BeaconGranularity::Boolean {
            summary.insert("numTotalResults".to_owned(), json!(u64::from(exists)));
        }

        let results = if gran == BeaconGranularity::Aggregated && exists {
            let mut freq = Map::new();
            freq.insert(
                "population".to_owned(),
                json!(if duo_restricted {
                    "DUO-authorized-subset"
                } else {
                    "cohort"
                }),
            );
            freq.insert("alleleCount".to_owned(), json!(counts.ac));
            freq.insert("alleleNumber".to_owned(), json!(counts.an));
            let star_small = k > 0 && counts.star_ac > 0 && counts.star_ac < k;
            if !star_small {
                freq.insert("alleleNumberNonStar".to_owned(), json!(counts.an_non_star));
                freq.insert("spanningDeletionCount".to_owned(), json!(counts.star_ac));
                freq.insert("alleleFrequency".to_owned(), json!(af));
            }
            let het_carriers = counts.distinct_carriers.saturating_sub(counts.hom_alt);
            let hom_small = k > 0
                && counts.hom_alt > 0
                && (counts.hom_alt < k
                    || counts.evaluated_subjects.saturating_sub(counts.hom_alt) < k);
            let het_small = k > 0 && het_carriers > 0 && het_carriers < k;
            if !hom_small && !het_small {
                freq.insert("alleleCountHomozygous".to_owned(), json!(counts.hom_alt));
            }
            vec![json!({
                "variation": variation_json,
                "frequencyInPopulations": [{
                    "source": self.config.beacon_id,
                    "sourceReference": "Axis-3-AN",
                    "frequencies": [Value::Object(freq)]
                }]
            })]
        } else {
            Vec::new()
        };

        let mut result_set = Map::new();
        result_set.insert("id".to_owned(), json!("warptile-axis3"));
        result_set.insert("setType".to_owned(), json!("dataset"));
        result_set.insert("exists".to_owned(), json!(exists));
        if gran != BeaconGranularity::Boolean {
            result_set.insert("resultsCount".to_owned(), json!(u64::from(exists)));
        }
        result_set.insert("results".to_owned(), Value::Array(results));

        let latency_us = elapsed_us(t0);
        let body = json!({
            "meta": {
                "beaconId": self.config.beacon_id,
                "apiVersion": "v2.0.0",
                "returnedGranularity": gran,
                "receivedRequestSummary": {
                    "referenceName": query.reference_name,
                    "start": [query.start],
                    "referenceBases": query.reference_bases,
                    "alternateBases": query.alternate_bases,
                    "assemblyId": self.config.assembly_id,
                }
            },
            "responseSummary": Value::Object(summary),
            "info": self.suppression_info(),
            "response": {
                "resultSets": [Value::Object(result_set)]
            }
        });

        BeaconHttpResponse {
            status: 200,
            body,
            latency_us,
        }
    }
}

#[derive(Debug, Clone, Copy, Default)]
pub(super) struct VariantTallies {
    pub(super) ac: u64,
    pub(super) an: u64,
    pub(super) an_non_star: u64,
    pub(super) hom_alt: u64,
    pub(super) star_ac: u64,
    pub(super) distinct_carriers: u64,
    pub(super) evaluated_subjects: u64,
}

pub(super) fn lookup_token_ct<'a>(
    tokens: &'a BTreeMap<String, AccessRequest>,
    candidate: &str,
) -> Option<&'a AccessRequest> {
    let cb = candidate.as_bytes();
    let mut found: Option<&'a AccessRequest> = None;
    for (stored, req) in tokens {
        let sb = stored.as_bytes();
        let len_eq = sb.len() == cb.len();
        let mut diff = u8::from(!len_eq);
        for (&a, &b) in sb.iter().zip(cb.iter()) {
            diff |= a ^ b;
        }
        if diff == 0 {
            found = Some(req);
        }
    }
    found
}

pub(super) fn elapsed_us(t0: Instant) -> u64 {
    u64::try_from(t0.elapsed().as_micros()).unwrap_or(u64::MAX)
}

/// Returns `true` when `ref_upper` or `alt_upper` represents a symbolic SV allele (`<DEL>`,
/// `<DUP>`, `<INV>`, `<INS>`, `<CNV>`, ...), spanning deletion (`*`), or VCF breakend (`[...]`,
/// `]...]` or single breakend `.`).
pub(super) fn is_symbolic_or_breakend_allele(ref_upper: &str, alt_upper: &str) -> bool {
    ref_upper.starts_with('<')
        || (alt_upper.starts_with('<') && alt_upper.ends_with('>'))
        || alt_upper.contains('[')
        || alt_upper.contains(']')
        || alt_upper == "*"
        || alt_upper.starts_with('.')
        || alt_upper.ends_with('.')
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod sv_reject_tests {
    use std::sync::Arc;

    use object_store::memory::InMemory;

    use crate::beacon::{BeaconConfig, BeaconGranularity, BeaconService, BeaconVariantQuery};
    use crate::{CasStrategy, EngineConfig, ObjectStoreCatalogKv, WarptileEngine};

    #[tokio::test]
    async fn beacon_returns_400_on_symbolic_and_breakend_sv_queries() {
        let store = Arc::new(InMemory::new());
        let kv = ObjectStoreCatalogKv::new(store.clone(), "", CasStrategy::ConditionalUpdate);
        let engine = WarptileEngine::open_with(store, kv, EngineConfig::default())
            .await
            .unwrap();
        let svc = BeaconService::new(
            Arc::new(engine),
            BeaconConfig::default_human("GRCh38"),
            None,
        );

        for sym in ["<DEL>", "<DUP>", "<INV>", "<CNV>", "G]chr2:7]", ".A", "*"] {
            let q = BeaconVariantQuery {
                reference_name: "chr1".to_owned(),
                start: 1000,
                reference_bases: "N".to_owned(),
                alternate_bases: sym.to_owned(),
                assembly_id: Some("GRCh38".to_owned()),
                requested_granularity: Some(BeaconGranularity::Boolean),
                duo_codes: None,
            };
            let resp = svc.handle_g_variants(&q, None);
            assert_eq!(
                resp.status, 400,
                "symbolic SV query {sym} must return 400 instead of false-negative exists:false"
            );
            assert!(resp.body.get("responseSummary").is_none());
        }
    }
}
