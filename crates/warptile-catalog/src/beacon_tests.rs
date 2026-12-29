use std::sync::Arc;
use std::time::Instant;

use object_store::memory::InMemory;
use serde_json::json;

use super::{BeaconConfig, BeaconGranularity, BeaconService, BeaconVariantQuery, VariantTallies};
use crate::{CasStrategy, EngineConfig, ObjectStoreCatalogKv, WarptileEngine};

#[tokio::test]
async fn small_spanning_deletion_count_suppresses_star_an_and_allele_frequency() {
    let store = Arc::new(InMemory::new());
    let kv = ObjectStoreCatalogKv::new(store.clone(), "", CasStrategy::ConditionalUpdate);
    let engine = WarptileEngine::open_with(store, kv, EngineConfig::default())
        .await
        .unwrap();
    let mut cfg = BeaconConfig::default_human("GRCh38");
    cfg.min_count_threshold = 5;
    cfg.max_granularity = BeaconGranularity::Aggregated;
    let svc = BeaconService::new(Arc::new(engine), cfg, None);

    let q = BeaconVariantQuery {
        reference_name: "chr1".to_owned(),
        start: 1000,
        reference_bases: "A".to_owned(),
        alternate_bases: "G".to_owned(),
        assembly_id: Some("GRCh38".to_owned()),
        requested_granularity: Some(BeaconGranularity::Aggregated),
        duo_codes: None,
    };
    let var_json = json!({"type": "LinearVariant"});

    // 0 < star_ac (2) < k (5): MUST omit spanningDeletionCount, alleleNumberNonStar, AND alleleFrequency!
    let resp_small_star = svc.build_variant_response(
        &q,
        &var_json,
        VariantTallies {
            ac: 7,
            an: 40,
            an_non_star: 38,
            star_ac: 2,
            hom_alt: 0,
            distinct_carriers: 7,
            evaluated_subjects: 20,
        },
        false,
        Instant::now(),
    );
    let freq_small = &resp_small_star.body["response"]["resultSets"][0]["results"][0]["frequencyInPopulations"]
        [0]["frequencies"][0];
    assert_eq!(freq_small["alleleCount"], 7);
    assert_eq!(freq_small["alleleNumber"], 40);
    assert!(freq_small.get("spanningDeletionCount").is_none());
    assert!(freq_small.get("alleleNumberNonStar").is_none());
    assert!(
        freq_small.get("alleleFrequency").is_none(),
        "alleleFrequency must be omitted when 0 < star_ac < k so star_ac cannot be inverted"
    );

    // star_ac == 6 (>= k=5): all three fields are safely disclosed.
    let resp_large_star = svc.build_variant_response(
        &q,
        &var_json,
        VariantTallies {
            ac: 7,
            an: 40,
            an_non_star: 34,
            star_ac: 6,
            hom_alt: 0,
            distinct_carriers: 7,
            evaluated_subjects: 20,
        },
        false,
        Instant::now(),
    );
    let freq_large = &resp_large_star.body["response"]["resultSets"][0]["results"][0]["frequencyInPopulations"]
        [0]["frequencies"][0];
    assert_eq!(freq_large["spanningDeletionCount"], 6);
    assert_eq!(freq_large["alleleNumberNonStar"], 34);
    assert!(freq_large["alleleFrequency"].as_f64().is_some());
}

#[tokio::test]
async fn beacon_individuals_fails_closed_on_lazy_directory_engine() {
    let store = Arc::new(InMemory::new());
    let kv = ObjectStoreCatalogKv::new(store.clone(), "", CasStrategy::ConditionalUpdate);
    let mut engine = WarptileEngine::open_with(store.clone(), kv.clone(), EngineConfig::default())
        .await
        .unwrap();
    engine.enable_two_level_directory().await.unwrap();
    engine.flush().await.unwrap();
    let lazy_cfg = EngineConfig {
        lazy_directory: true,
        ..EngineConfig::default()
    };
    let lazy = WarptileEngine::open_with(store, kv, lazy_cfg)
        .await
        .unwrap();
    assert!(lazy.is_lazy_readonly());
    let svc = BeaconService::new(Arc::new(lazy), BeaconConfig::default_human("GRCh38"), None);
    let resp = svc.handle_individuals(None, None, Some(BeaconGranularity::Count));
    assert_eq!(resp.status, 500);
}
