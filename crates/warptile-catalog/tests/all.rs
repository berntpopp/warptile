//! Every integration test of this crate in one binary: each separate one compiles the async
//! engine again, about 25 CPU seconds. `scripts/check_ci_local.sh` finds files missing here.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::ptr_arg
)]

mod durability;
#[path = "durability/erasure.rs"]
mod erasure;
#[path = "../../warptile-core/tests/support/mutate.rs"]
mod mutate;
#[path = "../../warptile-core/tests/support/pieces.rs"]
mod pieces;

mod blob_dict_roundtrip;
mod bulk_ingest_parity;
mod catalog_concurrency_crypto;
mod catalog_mvcc_wtl;
mod catalog_unit;
mod cleanup;
mod durability_faults;
mod durability_formats;
mod durability_regressions;
mod durability_shred;
mod durability_two_engines;
mod erased_alleles;
mod golden_and_mutation_tests;
mod inplace_scrub_parity;
mod multi_wave_bulk_ingest;
mod multi_wave_edge_cases;
mod packed_objects;
mod people_added_by_import;
mod popgen_summary_tests;
mod range_fetch_parity;
mod read_fast_path;
mod readded_slots;
mod region_cursor_parity;
mod streaming_bulk_parity;
mod tile_parts;
mod window_summaries;
mod wsyl_range_fallback_tests;
