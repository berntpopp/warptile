//! `scan_genotypes` and `alleles_with_live_calls` must agree with the per-locus queries.

use std::collections::HashSet;

use warptile_catalog::{CohortColumns, LocusQuery, WarptileEngine};
use warptile_core::{AlleleUid, ContigId, VariantClass};

use super::{TestResult, snv_uid, subj};

/// Checks allele `alt` at every position for the subjects `0..n` of stripe 0, in reversed column order.
pub(super) fn assert_scan_parity(
    eng: &WarptileEngine,
    (contig, alt): (ContigId, &[u8]),
    positions: &[u32],
    n: u16,
) -> TestResult {
    let sites: Vec<(u32, AlleleUid)> = positions
        .iter()
        .map(|&pos| (pos, snv_uid(contig, pos, alt)))
        .collect();
    let subjects: Vec<_> = (0..n).rev().map(|local| subj(0, local)).collect();
    let columns = CohortColumns::new(&subjects)?;
    let loci: Vec<LocusQuery> = sites
        .iter()
        .map(|&(pos, uid)| LocusQuery::at(contig, pos, VariantClass::Snv).with_allele(uid))
        .collect();
    let rows = eng.scan_genotypes(&loci, &columns)?;
    assert_eq!(rows.len(), loci.len());
    let mut live = HashSet::new();
    let mut live_without_subject_0 = HashSet::new();
    for ((q, row), &(pos, uid)) in loci.iter().zip(&rows).zip(&sites) {
        assert_eq!(row.len(), subjects.len());
        let summary = eng.query_locus_an(q)?;
        let sum = |f: fn(&warptile_catalog::GenotypeCell) -> u8| {
            row.iter().map(|c| u64::from(f(c))).sum::<u64>()
        };
        assert_eq!(sum(|c| c.dosage), summary.ac, "AC at {pos}");
        assert_eq!(sum(|c| c.star), summary.an.star_ac, "STAR_AC at {pos}");
        assert_eq!(
            sum(|c| c.ploidy),
            summary.an.an_total_with_star,
            "AN at {pos}"
        );
        let mut expected = eng.query_carriers(q)?;
        expected.retain(|c| c.dosage > 0);
        expected.sort_by_key(|c| c.subject);
        let mut carriers: Vec<_> = subjects
            .iter()
            .zip(row)
            .filter(|(_, c)| c.dosage > 0)
            .map(|(&s, c)| (s, c.dosage, c.gq, c.pass, c.ploidy, c.star))
            .collect();
        carriers.sort_by_key(|c| c.0);
        let expected: Vec<_> = expected
            .iter()
            .map(|c| {
                (
                    c.subject,
                    c.dosage,
                    Some(c.gq),
                    c.pass,
                    c.ploidy,
                    c.star_dosage,
                )
            })
            .collect();
        assert_eq!(carriers, expected, "carriers at {pos}");
        if !expected.is_empty() {
            live.insert(uid);
        }
        if expected.iter().any(|c| c.0 != subj(0, 0)) {
            live_without_subject_0.insert(uid);
        }
    }
    let uids: Vec<AlleleUid> = sites.iter().map(|s| s.1).collect();
    let found = eng.alleles_with_live_calls(&uids, None)?;
    assert!(live.is_subset(&found), "a resolved carrier is a live call");
    let found = eng.alleles_with_live_calls(&uids, Some(subj(0, 0)))?;
    assert!(live_without_subject_0.is_subset(&found));
    let mut only_subject_0 = eng.alleles_carried_by(subj(0, 0))?;
    let shared = eng.alleles_with_live_calls(
        &only_subject_0.iter().copied().collect::<Vec<_>>(),
        Some(subj(0, 0)),
    )?;
    only_subject_0.retain(|uid| !shared.contains(uid));
    assert_eq!(eng.alleles_carried_only_by(subj(0, 0))?, only_subject_0);
    Ok(())
}
