//! Sample-group counting, open-call read evaluation, and witness translation for window selection.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use warptile_analytics::{AlleleGroupCounts, AnalyticsEngine, KnownReadsByAllele, allele_window};
use warptile_capsule::{CallReads, ReadCount, ReadShare};
use warptile_catalog::WarptileEngine;
use warptile_core::{AlleleUid, CoreError, SubthresholdWitness, WindowId};

use super::super::Counted;
use super::super::other_reads::OtherReads;
use super::super::reads::SettledCounts;
use super::{CountedAllele, OpenCall, WindowInput};
use crate::filter::{Filter, Outcomes, SampleCount};
use crate::store_meta_v2::{PendingSite, materialize_site};

pub(super) fn uids_of(alleles: &[(usize, &PendingSite<'_>)]) -> Result<Vec<AlleleUid>, CoreError> {
    let sites = alleles.iter().map(|(_, label)| materialize_site(label));
    sites.map(|site| Ok(site?.allele_uid)).collect()
}

/// The counts that [`super::super::Selection::prepare`] has made.
pub(super) fn settled_counts(
    settled: &SettledCounts,
    open: &[(usize, &PendingSite<'_>)],
) -> Result<Vec<CountedAllele>, CoreError> {
    let uids = uids_of(open)?.into_iter().map(|uid| {
        let counts = settled.get(&uid).ok_or_else(|| {
            CoreError::NotFound("counts of an allele that a filter was not prepared for".to_owned())
        })?;
        Ok(CountedAllele {
            uid,
            counts: counts.to_vec(),
            open: Vec::new(),
            open_others: Vec::new(),
            unknown: 0,
            unknown_by_test: Vec::new(),
        })
    });
    uids.collect()
}

/// Counts the samples that each condition asks for, for some alleles of a window.
pub(in crate::selection) fn count_samples(
    (plan, tests): &Counted,
    engine: &WarptileEngine,
    input: &WindowInput<'_>,
    open: &[(usize, &PendingSite<'_>)],
    others: Option<(&OtherReads, &Filter)>,
) -> Result<Vec<CountedAllele>, CoreError> {
    let uids = uids_of(open)?;
    let mut wanted: BTreeMap<WindowId, BTreeSet<AlleleUid>> = BTreeMap::new();
    for uid in &uids {
        let window = allele_window(uid).unwrap_or(input.window);
        wanted.entry(window).or_default().insert(*uid);
    }
    let mut found: HashMap<AlleleUid, CountedAllele> = HashMap::with_capacity(uids.len());
    for (window, alleles) in wanted {
        let known = match others {
            Some((others, _)) => others.of_window(window, &alleles)?,
            None => KnownReadsByAllele::default(),
        };
        let class = input.class;
        let rows =
            engine.group_genotypes_with_reads(plan, window, &alleles, tests, class, &known)?;
        for row in rows {
            found.insert(row.allele_uid, counted(row, others));
        }
    }
    let counted = uids.iter().map(|uid| {
        found.remove(uid).ok_or_else(|| {
            CoreError::NotFound(
                "the filter asks for genotypes of an allele without a position on a chromosome"
                    .to_owned(),
            )
        })
    });
    counted.collect()
}

/// Sorts out what the witnesses decide and what the capsules can still tell.
fn counted(row: AlleleGroupCounts, others: Option<(&OtherReads, &Filter)>) -> CountedAllele {
    let counts = row.counts.iter().map(|c| SampleCount {
        holds: c.count,
        with_locus: c.with_copy,
        open: 0,
        alleles: c.alleles,
    });
    let mut out = CountedAllele {
        uid: row.allele_uid,
        unknown_by_test: vec![0; row.counts.len()],
        counts: counts.collect(),
        open: Vec::new(),
        open_others: Vec::new(),
        unknown: 0,
    };
    let mut unknown = BTreeSet::new();
    for open in row.open {
        let Some(count) = out.counts.get_mut(open.test) else {
            continue;
        };
        if let (Some(witness), Some((_, filter))) = (&open.witness, others) {
            let test = filter.sample_tests().get(open.test);
            let outcome = test.map(|test| {
                let reads = reads_of(witness);
                test.condition.with_reads(open.case, &reads)
            });
            if outcome == Some(Outcomes::TRUE) {
                count.holds = count.holds.saturating_add(1);
            } else if outcome != Some(Outcomes::FALSE) {
                unknown.insert((open.subject, open.modality));
                add_to(&mut out.unknown_by_test, open.test, 1);
            }
            continue;
        }
        count.open = count.open.saturating_add(1);
        out.open.push(OpenCall {
            test: open.test,
            case: open.case,
            subject: open.subject,
            modality: open.modality,
        });
    }
    // The same subjects can be open for several tests.
    let mut masks: BTreeMap<_, Vec<u64>> = BTreeMap::new();
    for mut open in row.open_others {
        let place = (open.stripe, open.modality);
        let without_lines = masks.entry(place).or_default();
        without_lines.resize(without_lines.len().max(open.subjects.len()), 0);
        let (mut left, mut lost) = (0_u32, 0_u32);
        for (nth, (subjects, all)) in open.subjects.iter_mut().zip(without_lines).enumerate() {
            let lines = others.map_or(0, |(others, _)| others.has_lines(place, nth));
            *all |= *subjects & !lines;
            lost = lost.saturating_add((*subjects & !lines).count_ones());
            *subjects &= lines;
            left = left.saturating_add(subjects.count_ones());
        }
        add_to(&mut out.unknown_by_test, open.test, lost);
        if left > 0 {
            if let Some(count) = out.counts.get_mut(open.test) {
                count.open = count.open.saturating_add(left);
            }
            out.open_others.push(open);
        }
    }
    let masks = masks.values().flatten();
    out.unknown = masks.map(|word| u64::from(word.count_ones())).sum::<u64>()
        + u64::try_from(unknown.len()).unwrap_or(u64::MAX);
    out
}

fn add_to(counts: &mut [u32], nth: usize, more: u32) {
    if let Some(count) = counts.get_mut(nth) {
        *count = count.saturating_add(more);
    }
}

/// Reads of a call without the allele. A `DP` of 0 also stands for a missing one.
fn reads_of(witness: &SubthresholdWitness) -> CallReads {
    let (ad, dp) = (witness.ad_alt, witness.dp);
    let mut reads = CallReads::of_counts((dp > 0).then_some(dp.into()), Some(ad.into()));
    // Larger numbers are stored as the largest one.
    if dp == u16::MAX {
        reads.depth = Some(ReadCount::AtLeast(dp.into()));
        let share = f64::from(witness.vaf_bps.min(10_000)) / 10_000.0;
        reads.share = Some(ReadShare::Exact(share));
    }
    if ad == u16::MAX {
        reads.allele = Some(ReadCount::AtLeast(ad.into()));
    }
    reads
}
