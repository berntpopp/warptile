//! Integration tests for `warptile-io`: `VCFv4.2`/`v4.5` & `GVCF` & `BCFv2.2` lossless
//! round-trip, `WarptileEngine` lifecycle + cohort summary export, `rGFA`/`GAF` VRS digests,
//! Arrow `RecordBatch` consequence pushdown, and PLINK 2 `.pgen` sparse `difflist` verification.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::too_many_lines
)]

#[path = "io_roundtrip/pangenome_arrow_pgen.rs"]
mod pangenome_arrow_pgen;
#[path = "io_roundtrip/vcf_bcf.rs"]
mod vcf_bcf;
