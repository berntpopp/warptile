//! Every integration test of this crate in one binary: each separate one compiles the async
//! engine again, about 25 CPU seconds. `scripts/check_ci_local.sh` finds files missing here.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

mod oracle_model;
#[path = "../../warptile-core/tests/support/pieces.rs"]
mod pieces;

mod analytics_tests;
mod contract_genotypes;
mod differential_oracle;
mod group_genotypes;
mod group_reads;
mod gwas_case_control;
mod gwas_covariates;
mod gwas_loco;
mod matmul_engine_tests;
mod plain_genotypes;
mod wave5_catalog_tests;
mod wsyl_edge_parity_tests;
mod wsyl_graph_parity_tests;
mod wsyl_mailman_graph_tests;
