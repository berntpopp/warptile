//! Full bit-exact differential assertions comparing [`WarptileEngine`] against [`ReferenceOracle`].

use std::collections::BTreeMap;

use warptile_catalog::{CallsetStatus, CarrierCall, LocusQuery, LocusQueryResult, WarptileEngine};
use warptile_core::{CoreError, ModalitySlot, PrecedenceOrder, VariantClass};

use super::oracle::ReferenceOracle;
use super::{ALL_CONSEQUENCES, CHR1, CHRX, CHRY, TRACKED_FIELDS, Universe};

const CUSTOM_ORDER: PrecedenceOrder = PrecedenceOrder([
    ModalitySlot::TargetedAmplicon,
    ModalitySlot::SnpArray,
    ModalitySlot::SrsWes,
    ModalitySlot::OntWgs,
    ModalitySlot::GraphGiraffe,
    ModalitySlot::SrsWgs,
    ModalitySlot::DeNovoAssembly,
    ModalitySlot::HiFiWgs,
]);

/// Asserts 100% bit-exact equivalence across every query surface, detached column, annotation
/// table, stripe generation, and capsule lifecycle status.
pub async fn assert_full_equivalence(
    engine: &WarptileEngine,
    oracle: &ReferenceOracle,
    universe: &Universe,
    step_ctx: &str,
) {
    assert_loci_and_witnesses(engine, oracle, universe, step_ctx);
    assert_consequences(engine, oracle, step_ctx);
    super::assert_analytics::assert_region_summaries(engine, oracle, universe, step_ctx);
    super::assert_analytics::assert_window_summaries(engine, universe, &BTreeMap::new(), step_ctx);
    assert_detached_columns(engine, oracle, universe, step_ctx).await;
    assert_stripes_and_callsets(engine, oracle, universe, step_ctx).await;
}

/// Checks one [`LocusQuery`] for exact equality of `query_locus_an` + `query_carriers` plus
/// internal algebraic invariants.
pub fn assert_locus_query_eq(
    engine: &WarptileEngine,
    oracle: &ReferenceOracle,
    query: &LocusQuery,
    ctx: &str,
) {
    let eng_res = engine
        .query_locus_an(query)
        .unwrap_or_else(|e| panic!("[{ctx}] engine.query_locus_an failed: {e:?}"));
    let eng_carriers = engine
        .query_carriers(query)
        .unwrap_or_else(|e| panic!("[{ctx}] engine.query_carriers failed: {e:?}"));
    let (orc_res, orc_carriers) = oracle
        .evaluate_locus(query)
        .unwrap_or_else(|e| panic!("[{ctx}] oracle.evaluate_locus failed: {e:?}"));

    assert_eq!(
        eng_res, orc_res,
        "[{ctx}] LocusQueryResult mismatch for query {query:?}"
    );
    assert_eq!(
        eng_carriers, orc_carriers,
        "[{ctx}] CarrierCall list mismatch for query {query:?}"
    );
    assert_result_invariants(&eng_res, &eng_carriers, ctx);
}

fn assert_loci_and_witnesses(
    engine: &WarptileEngine,
    oracle: &ReferenceOracle,
    universe: &Universe,
    step_ctx: &str,
) {
    for (idx, locus) in universe.loci.iter().enumerate() {
        let an_only = LocusQuery::at(locus.contig, locus.pos_0based, VariantClass::Snv);
        assert_locus_query_eq(engine, oracle, &an_only, step_ctx);

        let extra_class = match idx % 3 {
            0 => VariantClass::StructuralVariant,
            1 => VariantClass::GraphSnarlAllele,
            _ => VariantClass::CnvPloidy,
        };
        for alt_idx in 0_u8..2 {
            let allele = locus.allele(alt_idx);
            let q_snv = LocusQuery::at(locus.contig, locus.pos_0based, VariantClass::Snv)
                .with_allele(allele);
            assert_locus_query_eq(engine, oracle, &q_snv, step_ctx);

            let q_alt_class =
                LocusQuery::at(locus.contig, locus.pos_0based, extra_class).with_allele(allele);
            assert_locus_query_eq(engine, oracle, &q_alt_class, step_ctx);
        }

        let mut q_custom = LocusQuery::at(locus.contig, locus.pos_0based, VariantClass::Snv)
            .with_allele(locus.alt_c);
        q_custom.precedence = Some(CUSTOM_ORDER);
        assert_locus_query_eq(engine, oracle, &q_custom, step_ctx);

        let eng_w_all = engine
            .query_subthreshold_witnesses(locus.contig, locus.pos_0based, None)
            .unwrap();
        let orc_w_all = oracle.query_subthreshold_witnesses(locus.contig, locus.pos_0based, None);
        assert_eq!(
            eng_w_all, orc_w_all,
            "[{step_ctx}] witnesses(None) mismatch at {}:{}",
            locus.contig.0, locus.pos_0based
        );

        let eng_w_c = engine
            .query_subthreshold_witnesses(locus.contig, locus.pos_0based, Some(locus.alt_c))
            .unwrap();
        let orc_w_c =
            oracle.query_subthreshold_witnesses(locus.contig, locus.pos_0based, Some(locus.alt_c));
        assert_eq!(
            eng_w_c, orc_w_c,
            "[{step_ctx}] witnesses(alt_c) mismatch at {}:{}",
            locus.contig.0, locus.pos_0based
        );
    }
}

fn assert_consequences(engine: &WarptileEngine, oracle: &ReferenceOracle, step_ctx: &str) {
    let ranges = [
        (0_u32, 196_608_u32),
        (5_000, 70_010),
        (65_530, 131_080),
        (5_000, 5_000),
    ];
    for contig in [CHR1, CHRX, CHRY] {
        for (start, end) in ranges {
            for consequence in ALL_CONSEQUENCES {
                let eng = engine
                    .query_alleles_by_consequence(contig, start, end, consequence)
                    .unwrap();
                let orc = oracle.query_alleles_by_consequence(contig, start, end, consequence);
                assert_eq!(
                    eng, orc,
                    "[{step_ctx}] query_alleles_by_consequence mismatch for chr{} [{start},{end}) {consequence:?}",
                    contig.0
                );
            }
        }
    }
}

async fn assert_detached_columns(
    engine: &WarptileEngine,
    oracle: &ReferenceOracle,
    universe: &Universe,
    step_ctx: &str,
) {
    for tile in universe.tracked_super_tiles() {
        for field in TRACKED_FIELDS {
            if let Some(expected) = oracle.read_detached_column(tile, field) {
                let actual = engine
                    .read_detached_column(tile, field)
                    .await
                    .unwrap_or_else(|e| {
                        panic!(
                            "[{step_ctx}] read_detached_column({tile:?}, {field:?}) failed: {e:?}"
                        )
                    });
                assert_eq!(
                    actual.as_ref(),
                    expected,
                    "[{step_ctx}] detached column payload mismatch for ({tile:?}, {field:?})"
                );
            } else {
                let err = engine
                    .read_detached_column(tile, field)
                    .await
                    .expect_err("unset detached column must return NotFound");
                assert!(
                    matches!(err, CoreError::NotFound(_)),
                    "[{step_ctx}] expected NotFound for ({tile:?}, {field:?}), got {err:?}"
                );
            }
        }
    }
}

async fn assert_stripes_and_callsets(
    engine: &WarptileEngine,
    oracle: &ReferenceOracle,
    universe: &Universe,
    step_ctx: &str,
) {
    for &stripe in &universe.stripes {
        assert_eq!(
            engine.stripe_generation(stripe),
            oracle.stripe_generation(stripe),
            "[{step_ctx}] stripe {} generation mismatch",
            stripe.0
        );
    }
    for (&cid, meta) in &oracle.callsets {
        let desc = engine
            .callset(cid)
            .unwrap_or_else(|| panic!("[{step_ctx}] callset {} missing from engine", cid.0));
        assert_eq!(
            desc.status, meta.status,
            "[{step_ctx}] callset {} status mismatch",
            cid.0
        );
        match meta.status {
            CallsetStatus::Shredded => {
                let err = engine
                    .read_callset_capsule(cid)
                    .await
                    .expect_err("shredded callset capsule read must fail");
                assert!(
                    matches!(err, CoreError::CryptoShredded(s) if s == meta.subject),
                    "[{step_ctx}] expected CryptoShredded({}), got {err:?}",
                    meta.subject
                );
            }
            CallsetStatus::Deleted if meta.purged => {
                engine
                    .read_callset_capsule(cid)
                    .await
                    .expect_err("the capsule of a purged callset must be gone");
            }
            CallsetStatus::Active
            | CallsetStatus::Kept
            | CallsetStatus::Replaced { .. }
            | CallsetStatus::Deleted => {
                if meta.capsule_bytes.is_empty() {
                    // Its genotypes are stored in the tiles only.
                    assert_eq!(desc.location, None, "[{step_ctx}] callset {}", cid.0);
                    continue;
                }
                let bytes = engine.read_callset_capsule(cid).await.unwrap_or_else(|e| {
                    panic!("[{step_ctx}] read_callset_capsule({}) failed: {e:?}", cid.0)
                });
                assert_eq!(
                    bytes.as_ref(),
                    meta.capsule_bytes.as_slice(),
                    "[{step_ctx}] callset {} capsule bytes mismatch",
                    cid.0
                );
            }
        }
    }
}

fn assert_result_invariants(res: &LocusQueryResult, carriers: &[CarrierCall], ctx: &str) {
    assert_eq!(
        res.an.an_non_star + res.an.star_ac,
        res.an.an_total_with_star,
        "[{ctx}] AN conservation violated: {:?}",
        res.an
    );
    let mod_sum: u64 = res.resolved_by_modality.iter().sum();
    assert_eq!(
        mod_sum, res.an.callable_subjects,
        "[{ctx}] resolved_by_modality sum != callable_subjects"
    );
    assert!(
        res.ac_pass <= res.ac,
        "[{ctx}] ac_pass ({}) > ac ({})",
        res.ac_pass,
        res.ac
    );
    assert!(
        res.hom_alt_subjects <= res.carrier_subjects,
        "[{ctx}] hom_alt_subjects > carrier_subjects"
    );
    assert!(
        res.carrier_subjects <= res.an.callable_subjects,
        "[{ctx}] carrier_subjects > callable_subjects"
    );
    assert_eq!(
        carriers.len() as u64,
        res.carrier_subjects,
        "[{ctx}] carriers.len() != carrier_subjects"
    );
    for pair in carriers.windows(2) {
        assert!(
            pair[0].subject < pair[1].subject,
            "[{ctx}] carrier subjects not strictly ascending/deduplicated: {:?} vs {:?}",
            pair[0].subject,
            pair[1].subject
        );
    }
    let carrier_ac: u64 = carriers.iter().map(|c| u64::from(c.dosage)).sum();
    assert_eq!(
        carrier_ac, res.ac,
        "[{ctx}] sum of carrier dosages != res.ac"
    );
    let carrier_hom = carriers.iter().filter(|c| c.hom).count() as u64;
    assert_eq!(
        carrier_hom, res.hom_alt_subjects,
        "[{ctx}] count of hom carriers != res.hom_alt_subjects"
    );
    assert!(
        res.concordance.concordant_pairs <= res.concordance.compared_pairs,
        "[{ctx}] concordant_pairs > compared_pairs"
    );
    let all_concordant = res.concordance.concordant_pairs == res.concordance.compared_pairs;
    assert_eq!(
        all_concordant,
        res.concordance.discordant_subjects.is_empty(),
        "[{ctx}] discordant_subjects inconsistent with pair counts"
    );
}
