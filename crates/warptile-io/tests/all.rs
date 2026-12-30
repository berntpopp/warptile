//! Every integration test of this crate in one binary: each separate one compiles the async
//! engine again, about 10 CPU seconds. `scripts/check_ci_local.sh` finds files missing here.

#[path = "../../warptile-core/tests/support/pieces.rs"]
mod pieces;

mod bgen_roundtrip;
mod capsule_spill_tests;
mod columnar_ingest;
mod export_fields;
mod export_source_form;
mod ingest_containers;
mod ingest_semantics;
mod io_roundtrip;
mod listed_export;
mod streaming_bulk_wave4;
mod vcz_roundtrip;
mod wave5_io_tests;
