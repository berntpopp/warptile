//! Which stored data and which quality policy the reported counts rest on. Stores of older releases
//! differ in both, and their counts must not pass for current ones.

use serde_json::json;
use tracing::warn;
use warptile_catalog::{INGEST_RULES_VERSION, QueryPolicy, WarptileEngine};
use warptile_core::CallabilityBand;

const README_HINT: &str = "see \"Stores of older releases\" in the README";

/// Lowest rules version among the active callsets, see [`INGEST_RULES_VERSION`].
fn oldest_rules(engine: &WarptileEngine) -> u16 {
    // A handle for queries does not load the callsets.
    let counts = if engine.partitions().callsets.is_empty() {
        engine.current_snapshot().counts
    } else {
        engine.partitions().counts()
    };
    if counts.active_callsets == 0 {
        INGEST_RULES_VERSION
    } else {
        counts.oldest_ingest_rules
    }
}

/// Smallest `GQ` with which a hom-ref genotype counts as called.
const fn min_gq(policy: QueryPolicy) -> u8 {
    match policy.min_ref_band {
        CallabilityBand::Band0Uncallable | CallabilityBand::Band1Low => 0,
        CallabilityBand::Band2Medium => 20,
        CallabilityBand::Band3HighPass => 30,
    }
}

fn warn_about_old_rules(engine: &WarptileEngine) {
    match oldest_rules(engine) {
        0 => warn!(
            "this store holds data ingested by an older release, which stored hom-ref genotypes \
             without GQ or DP as not called: AN is too low where the source files have such \
             genotypes, and they are reported as missing. Ingest the source files into a new store \
             to correct this; {README_HINT}"
        ),
        1 => warn!(
            "this store holds data ingested by version 0.6.2 or older, which stored no-calls with \
             FORMAT/CN as carriers, and some missing genotypes of PGEN and BGEN files as 0/0 or *. \
             If the source files have such genotypes, ingest each VCF or BCF file again with \
             --make-current; for PGEN, BGEN and files per chromosome use a new store; {README_HINT}"
        ),
        _ => {}
    }
}

/// Adds the policy and the lowest rules version behind the counts to the status `out`.
pub fn state_basis(engine: &WarptileEngine, out: &mut serde_json::Value) {
    let min_gq = min_gq(engine.effective_query_policy());
    // Depth is looked at only when data is ingested, so an option of a query cannot change it.
    let min_dp = engine.current_snapshot().policy.min_dp;
    if let Some(map) = out.as_object_mut() {
        map.insert(
            "policy".to_owned(),
            json!({ "min_gq": min_gq, "min_dp": min_dp }),
        );
        map.insert(
            "ingest_rules_version".to_owned(),
            json!(oldest_rules(engine)),
        );
        if let Some(mode) = engine.assume_hom_ref() {
            map.insert("assume_hom_ref".to_owned(), json!(true));
            if mode.has_targets() {
                map.insert("assume_hom_ref_scoped".to_owned(), json!(true));
            }
        }
    }
}

/// Emits an actionable warning when running cohort analytics or count queries against a
/// variant-only store (`total_ref_blocks == 0`) without `--assume-hom-ref` (`#70`).
pub fn warn_about_variant_only(engine: &WarptileEngine) {
    if engine.assume_hom_ref().is_none() && engine.is_variant_only_store() {
        warn!(
            "this store has no called reference blocks (total_ref_blocks == 0, e.g. single-sample \
             variant-only VCF ingest): non-carriers are stored as uncallable (./.), which corrupts \
             cohort AF, AN, HWE, call rate, and downstream cohort statistics. Re-ingest with gVCF \
             reference blocks, or pass --assume-hom-ref (optionally scoped with \
             --assume-hom-ref-bed <BED>) on supported commands (`query`, `an`, `gwas`, \
             `gene-test`, `pca`, `relatedness`, `sex-check`) to treat absent sites as 0/0"
        );
    }
}

/// Warns if counts or hom-ref genotypes read from `engine` differ from what a store of this release
/// would give. `chosen` says that the user gave the policy on the command line.
pub fn warn_about_basis(engine: &WarptileEngine, chosen: bool) {
    warn_about_old_rules(engine);
    warn_about_variant_only(engine);
    let min_gq = min_gq(engine.effective_query_policy());
    if min_gq > 0 && !chosen {
        warn!(
            "the policy saved in this store by an older release leaves hom-ref genotypes with GQ \
             below {min_gq} out of AN and treats them as missing. `query` and `an` count them with \
             --min-gq 0; for prs and gwas ingest the source files into a new store; {README_HINT}"
        );
    }
}

/// Warns before new data is added to a store of an older release.
pub fn warn_before_ingest(engine: &WarptileEngine) {
    warn_about_old_rules(engine);
    let policy = engine.staged_snapshot().policy;
    if policy != QueryPolicy::default() {
        warn!(
            "the policy saved in this store by an older release also applies to the data added now: \
             hom-ref genotypes with DP below {} are stored as not called, and those with GQ below \
             {} are left out of AN unless a query says --min-gq 0; {README_HINT}",
            policy.min_dp,
            min_gq(policy)
        );
    }
}
