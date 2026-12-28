//! Integration tests for `warptile-io`: `VCFv4.2`/`v4.5` & `GVCF` & `BCFv2.2` lossless
//! round-trip, `WarptileEngine` lifecycle + cohort summary export, `rGFA`/`GAF` VRS digests &
//! bidirected snarl decomposition, streaming `8,192`-row Arrow `RecordBatch` export, and spec-exact
//! PLINK 2 `.pgen` (`vrtype` `{0, 4, 6, 7}`) & `DoS` hardening verification.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::too_many_lines
)]

#[path = "io_roundtrip/cohort_genotypes.rs"]
mod cohort_genotypes;
#[path = "io_roundtrip/collapsed_alleles.rs"]
mod collapsed_alleles;
#[path = "io_roundtrip/export_index.rs"]
mod export_index;
#[path = "io_roundtrip/gvcf_sv_roundtrip.rs"]
mod gvcf_sv_roundtrip;
#[path = "io_roundtrip/pangenome_arrow_pgen.rs"]
mod pangenome_arrow_pgen;
#[path = "io_roundtrip/pgen_spec_hardening.rs"]
mod pgen_spec_hardening;
#[path = "io_roundtrip/rgfa_gaf_arrow_streaming.rs"]
mod rgfa_gaf_arrow_streaming;
#[path = "io_roundtrip/vcf_bcf.rs"]
mod vcf_bcf;
