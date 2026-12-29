//! Pure helper routines for streaming columnar `BGEN v1.2` and `PLINK 2` `PGEN` ingestion.

use std::collections::{BTreeMap, BTreeSet};

use warptile_catalog::{
    Carrier, CoverFact, Fact, PloidyFact, SharedFact, StarFact, split_by_window,
};
use warptile_codec::bitmap_from_u16s;
use warptile_core::{
    AlleleUid, ContigId, CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot, PloidyException,
    SubjectStripeId, WindowId,
};

pub(crate) fn add_deletion_stars(
    (contig, window, uid): (ContigId, WindowId, AlleleUid),
    (del_start, del_end): (u32, u32),
    (stripe, modality): (SubjectStripeId, ModalitySlot),
    carriers: &[Carrier],
    window_shared: Option<&mut Vec<SharedFact>>,
    spillover: &mut BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>,
) -> Result<(), CoreError> {
    let pieces = split_by_window(contig, del_start, del_end)?;
    let (mut het_ids, mut hom_ids) = (Vec::new(), Vec::new());
    for c in carriers {
        if c.is_hom() {
            hom_ids.push(c.local().0);
        } else {
            het_ids.push(c.local().0);
        }
    }
    let mut shared_ref = window_shared;
    for (w, s, e) in pieces {
        for (is_hom, ids) in [(false, &het_ids), (true, &hom_ids)] {
            if ids.is_empty() {
                continue;
            }
            if w == window {
                if let Some(sh) = shared_ref.as_deref_mut() {
                    let any = GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(0));
                    sh.push(SharedFact {
                        fact: Fact::Star(StarFact {
                            subject: any,
                            modality,
                            start_0based: s,
                            end_0based_excl: e,
                            is_hom,
                            origin_allele: uid,
                            written_first: false,
                            called_ploidy: None,
                        }),
                        subjects: bitmap_from_u16s(ids),
                    });
                }
            } else {
                let spill = spillover.entry((stripe, w)).or_default();
                for &local_u16 in ids {
                    spill.push(Fact::Star(StarFact {
                        subject: GlobalSubjectId::from_stripe_and_local(
                            stripe,
                            LocalSubjectId(local_u16),
                        ),
                        modality,
                        start_0based: s,
                        end_0based_excl: e,
                        is_hom,
                        origin_allele: uid,
                        written_first: false,
                        called_ploidy: None,
                    }));
                }
            }
        }
    }
    Ok(())
}

pub(crate) fn compute_inline_mach_r2(n: u64, an: u64, sum_d: f64, sum_d2: f64) -> Option<f64> {
    if an == 0 || an != n.saturating_mul(2) || n == 0 {
        return None;
    }
    #[allow(clippy::cast_precision_loss)]
    let an_f = an as f64;
    #[allow(clippy::cast_precision_loss)]
    let n_f = n as f64;
    let p = sum_d / an_f;
    let expected = 2.0 * p * (1.0 - p);
    let mean = sum_d / n_f;
    let var = mean.mul_add(-mean, sum_d2 / n_f).max(0.0);
    (expected > 0.0).then_some(var / expected)
}

pub(crate) fn synthetic_imputed_header() -> String {
    let names: BTreeSet<&str> = [
        "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10", "chr11",
        "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr20", "chr21",
        "chr22", "chrX", "chrY", "chrM",
    ]
    .into_iter()
    .collect();
    let mut out = String::from("##fileformat=VCFv4.2\n");
    for c in names {
        out.push_str("##contig=<ID=");
        out.push_str(c);
        out.push_str(">\n");
    }
    out.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    out.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\n");
    out
}

pub(crate) fn build_coverage_positions(raw: &[u32]) -> (Vec<u32>, Vec<u32>) {
    let mut all = raw.to_vec();
    all.sort_unstable();
    all.chunk_by(|a, b| a == b)
        .filter_map(|g| Some((*g.first()?, u32::try_from(g.len()).ok()?)))
        .unzip()
}

pub(crate) fn run_over_slice(positions: &[u32]) -> Option<(u32, u32)> {
    Some((*positions.first()?, positions.last()?.saturating_add(1)))
}

pub(crate) fn coverage_runs(positions: &[u32], counts: &[u32], missing: &[u32]) -> Vec<(u32, u32)> {
    let mut runs = Vec::new();
    let mut rest = positions;
    let mut rest_counts = counts;
    for same in missing.chunk_by(|a, b| a == b) {
        let Some(pos) = same.first() else {
            continue;
        };
        let before = rest.partition_point(|p| p < pos);
        let cnt = rest_counts.get(before).copied().unwrap_or(u32::MAX);
        if rest.get(before) != Some(pos) || u32::try_from(same.len()).is_ok_and(|n| n < cnt) {
            continue;
        }
        if let Some(prefix) = rest.get(..before)
            && let Some(run) = run_over_slice(prefix)
        {
            runs.push(run);
        }
        rest = rest.get(before + 1..).unwrap_or(&[]);
        rest_counts = rest_counts.get(before + 1..).unwrap_or(&[]);
    }
    if let Some(run) = run_over_slice(rest) {
        runs.push(run);
    }
    runs
}

pub(crate) fn coverage_facts(
    positions: &[u32],
    stripe: SubjectStripeId,
    modality: ModalitySlot,
) -> Vec<Fact> {
    positions
        .chunk_by(|a, b| a.saturating_add(1) == *b)
        .filter_map(|g| Some((*g.first()?, g.last()?.saturating_add(1))))
        .map(|(start, end)| Fact::Cover(CoverFact::new(stripe, modality, start, end)))
        .collect()
}

/// Maintains per-subject run-encoded `PloidyFact` spans within an open 64-kb window (H5).
///
/// When `coalesce_gaps` is `true` (sex chromosomes `chrX`/`chrY`), consecutive variants with the
/// same copy count coalesce into O(1) span per subject per window (splitting cleanly on PAR/ploidy
/// transitions). When `coalesce_gaps` is `false` (autosomes/chrM), only directly adjacent or
/// overlapping positions merge so focal haploid calls never bleed across uncalled genomic gaps.
pub(crate) fn update_ploidy_run(
    runs: &mut BTreeMap<LocalSubjectId, (u8, u32, u32)>,
    facts: &mut Vec<Fact>,
    (subject, local, modality): (GlobalSubjectId, LocalSubjectId, ModalitySlot),
    (start, end, override_opt): (u32, u32, Option<PloidyException>),
    coalesce_gaps: bool,
) {
    let flush = |facts: &mut Vec<Fact>, (copies, s, e): (u8, u32, u32)| {
        facts.push(Fact::Ploidy(PloidyFact {
            subject,
            modality,
            start_0based: s,
            end_0based_excl: e,
            copies,
        }));
    };
    if let Some(exc) = override_opt {
        let copies = exc.copy_count();
        match runs.get_mut(&local) {
            Some((c, _, prev_end))
                if *c == copies && *prev_end <= end && (coalesce_gaps || start <= *prev_end) =>
            {
                *prev_end = end;
            }
            Some(prev) => {
                let old = *prev;
                *prev = (copies, start, end);
                flush(facts, old);
            }
            None => {
                runs.insert(local, (copies, start, end));
            }
        }
    } else if let Some(old) = runs.remove(&local) {
        flush(facts, old);
    }
}
