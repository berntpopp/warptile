//! Region/BED/gene/set-list/capsule-filter and TSV/JSON formatting helpers for `warptile stats`.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::Path;

use warptile_analytics::{StatsCountReport, StatsSummary};
use warptile_capsule::WarpCapsuleReader;
use warptile_catalog::WarptileEngine;
use warptile_core::{
    AlleleUid, ConsequenceClass, ContigId, CoreError, EnvelopeCryptor, GlobalSubjectId,
    ModalitySlot,
};
use warptile_io::{ContigRegistry, IngestRegion};

use crate::analytics_input::listed_alleles;
use crate::cmd_relatedness::name_of;
use crate::region_set::RegionSet;
use crate::store_meta::StoreMeta;

/// Parsed genomic interval filter combining `--regions` and `--bed`.
#[derive(Debug, Default)]
pub(crate) struct RegionFilter {
    /// Per-contig merged 0-based half-open intervals. Empty map means unrestricted.
    pub(crate) intervals: BTreeMap<ContigId, Vec<(u32, u32)>>,
    pub(crate) active: bool,
}

impl RegionFilter {
    /// Builds a [`RegionFilter`] from `--regions` and optional `--bed` (file path or named set).
    pub(crate) fn parse(
        regions: &[String],
        bed: Option<&str>,
        meta: &StoreMeta,
    ) -> Result<Self, CoreError> {
        if regions.is_empty() && bed.is_none() {
            return Ok(Self::default());
        }
        let mut by_contig: BTreeMap<ContigId, Vec<(u32, u32)>> = BTreeMap::new();
        for raw in regions {
            let parsed = IngestRegion::parse(raw)?;
            let cid = resolve_contig_name(&parsed.contig, &meta.contigs)?;
            let start = parsed.start_0based;
            let end = parsed.end_0based_excl;
            by_contig.entry(cid).or_default().push((start, end));
        }
        if let Some(bed_spec) = bed {
            let path = Path::new(bed_spec);
            let set = if path.exists() {
                RegionSet::read_bed(path, &meta.contigs)?
            } else if let Some(stored) = RegionSet::open(&meta.regions_dir(), bed_spec)? {
                stored
            } else {
                return Err(CoreError::NotFound(format!(
                    "BED file or stored region set {bed_spec:?}"
                )));
            };
            let bed_text = set.to_bed(&meta.contigs);
            for line in bed_text.lines() {
                let mut cols = line.split('\t');
                let (Some(c), Some(s), Some(e)) = (cols.next(), cols.next(), cols.next()) else {
                    continue;
                };
                if let (Some(cid), Ok(start), Ok(end)) =
                    (meta.contigs.id_of(c), s.parse::<u32>(), e.parse::<u32>())
                {
                    by_contig.entry(cid).or_default().push((start, end));
                }
            }
        }
        for list in by_contig.values_mut() {
            list.sort_unstable();
            let mut merged: Vec<(u32, u32)> = Vec::with_capacity(list.len());
            for (s, e) in list.drain(..) {
                match merged.last_mut() {
                    Some(last) if s <= last.1 => last.1 = last.1.max(e),
                    _ => merged.push((s, e)),
                }
            }
            *list = merged;
        }
        Ok(Self {
            intervals: by_contig,
            active: true,
        })
    }

    /// Returns `true` when `(contig, pos_0based, ref_len)` overlaps the filter (or filter inactive).
    pub(crate) fn matches(&self, contig: ContigId, pos: u32, ref_len: u32) -> bool {
        if !self.active {
            return true;
        }
        let Some(list) = self.intervals.get(&contig) else {
            return false;
        };
        let end = pos.saturating_add(ref_len.max(1));
        let idx = list.partition_point(|iv| iv.1 <= pos);
        list.get(idx).is_some_and(|iv| iv.0 < end)
    }

    /// Returns `true` if the contig has any intervals (or filter inactive).
    pub(crate) fn admits_contig(&self, contig: ContigId) -> bool {
        !self.active || self.intervals.contains_key(&contig)
    }
}

/// Returns `true` when `name` is an unplaced, decoy, alt, patch, or viral contig (`GL*`, `KI*`,
/// `chrUn_*`, `*_random`, `*_alt`, `*_fix`, `hs37d5`, `EBV`, `HLA-*`) that should be excluded from
/// default autosomal PCA / QC / kinship analyses.
pub(crate) fn is_decoy_or_unplaced_contig(name: &str) -> bool {
    let upper = name.to_ascii_uppercase();
    upper.starts_with("GL")
        || upper.starts_with("KI")
        || upper.starts_with("CHRUN")
        || upper.starts_with("UN_")
        || upper.starts_with("HLA-")
        || upper.starts_with("HS37D5")
        || upper.starts_with("NC_007605")
        || upper == "EBV"
        || upper == "CHREBV"
        || upper.ends_with("_RANDOM")
        || upper.ends_with("_ALT")
        || upper.ends_with("_FIX")
        || upper.ends_with("_DECOY")
}

/// Returns the set of primary autosomal [`ContigId`]s in `contigs`:
/// - When the store has any canonical human autosome (`ContigId(1..=22)`), returns strictly those
///   canonical autosomes (`1..=22`), automatically excluding `GL*`/`KI*`/decoy contigs.
/// - Otherwise (non-human synthetic stores), returns all non-X/Y/M contigs that are not decoys.
pub(crate) fn primary_autosome_contigs(contigs: &ContigRegistry) -> BTreeSet<ContigId> {
    let canonical: BTreeSet<ContigId> = contigs
        .iter()
        .filter_map(|(cid, _)| (1..=22).contains(&cid.0).then_some(cid))
        .collect();
    if !canonical.is_empty() {
        return canonical;
    }
    contigs
        .iter()
        .filter_map(|(cid, name)| {
            let is_auto = warptile_io::classify_contig_ploidy(name)
                == warptile_core::ContigPloidyKind::Autosome;
            (is_auto && !is_decoy_or_unplaced_contig(name)).then_some(cid)
        })
        .collect()
}

/// Builds an [`warptile_analytics::AllelesByWindow`] allowlist from an optional `--where`
/// selection, optional `--regions`/`--bed` filter, and optional primary-autosome contig set.
///
/// Returns `Ok(None)` when no restriction applies.
pub(crate) fn build_filtered_alleles_by_window(
    selected: Option<&warptile_analytics::AllelesByWindow>,
    region_filter: &RegionFilter,
    primary_autosomes: Option<&BTreeSet<ContigId>>,
    meta: &mut StoreMeta,
) -> Result<Option<warptile_analytics::AllelesByWindow>, CoreError> {
    if selected.is_none() && !region_filter.active && primary_autosomes.is_none() {
        return Ok(None);
    }
    let contigs = meta.contigs.clone();
    let mut region_sites = meta.region_sites()?;
    let mut out: warptile_analytics::AllelesByWindow = BTreeMap::new();
    let mut windows: Vec<warptile_core::WindowId> = Vec::new();
    for (cid, _) in contigs.iter() {
        if !region_filter.admits_contig(cid) {
            continue;
        }
        if let Some(prim) = primary_autosomes
            && !prim.contains(&cid)
        {
            continue;
        }
        for w in region_sites.windows(cid, &(0..u32::MAX)) {
            if selected.is_none_or(|sel| sel.contains_key(&w)) {
                windows.push(w);
            }
        }
    }
    if windows.is_empty() {
        return Ok(Some(out));
    }
    let win_set: std::collections::HashSet<warptile_core::WindowId> =
        windows.iter().copied().collect();
    let blocks = region_sites.read_where(|w| win_set.contains(&w))?;
    for w in windows {
        let sel_uids = selected.and_then(|sel| sel.get(&w));
        let block = blocks.window(w)?;
        for site in block.sites()? {
            if let Some(allowed) = sel_uids
                && !allowed.contains(&site.allele_uid)
            {
                continue;
            }
            let ref_len = u32::try_from(site.ref_bases.len()).unwrap_or(1);
            if !region_filter.matches(w.contig, site.pos_0based, ref_len) {
                continue;
            }
            out.entry(w).or_default().insert(site.allele_uid);
        }
    }
    Ok(Some(out))
}

fn resolve_contig_name(name: &str, contigs: &ContigRegistry) -> Result<ContigId, CoreError> {
    if let Some(id) = contigs.id_of(name) {
        return Ok(id);
    }
    if let Some(stripped) = name.strip_prefix("chr")
        && let Some(id) = contigs.id_of(stripped)
    {
        return Ok(id);
    }
    let with_chr = format!("chr{name}");
    if let Some(id) = contigs.id_of(&with_chr) {
        return Ok(id);
    }
    Err(CoreError::NotFound(format!("contig {name:?}")))
}

/// Parses a REGENIE `--set-list` file (`SET CHROM POS ALLELE1,ALLELE2,...`), optionally restricted
/// to `genes`, returning the set of matching [`AlleleUid`]s in the store.
pub(crate) fn load_set_list_alleles(
    path: &Path,
    genes: &[String],
    meta: &mut StoreMeta,
) -> Result<BTreeSet<AlleleUid>, CoreError> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| CoreError::Storage(format!("read --set-list {}: {e}", path.display())))?;
    let wanted_genes: BTreeSet<&str> = genes.iter().map(String::as_str).collect();
    let mut ids: Vec<String> = Vec::new();
    for (line_no, raw) in text.lines().enumerate() {
        let trimmed = raw.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split_whitespace().collect();
        let Some(&[set_name, _chrom, _pos, alleles_csv]) = cols.first_chunk::<4>() else {
            return Err(CoreError::Codec(format!(
                "{} line {}: expected `SET CHROM POS ALLELES`",
                path.display(),
                line_no + 1
            )));
        };
        if !wanted_genes.is_empty() && !wanted_genes.contains(set_name) {
            continue;
        }
        for tok in alleles_csv.split(',').filter(|t| !t.is_empty()) {
            ids.push(tok.to_owned());
        }
    }
    let refs: Vec<&str> = ids.iter().map(String::as_str).collect();
    let resolved = listed_alleles(&refs, meta)?;
    Ok(resolved.into_iter().flatten().map(|(_, uid)| uid).collect())
}

/// Maps a [`ConsequenceClass`] to its canonical lowercase CLI/label name.
pub(crate) const fn consequence_label(c: ConsequenceClass) -> &'static str {
    match c {
        ConsequenceClass::LossOfFunction => "lof",
        ConsequenceClass::Missense => "missense",
        ConsequenceClass::Synonymous => "synonymous",
        ConsequenceClass::Splice => "splice",
        ConsequenceClass::Regulatory => "regulatory",
        ConsequenceClass::Intronic => "intronic",
        ConsequenceClass::Intergenic => "intergenic",
        ConsequenceClass::Structural => "structural",
        ConsequenceClass::RepeatExpansion => "repeat_expansion",
    }
}

/// Normalizes a raw consequence / SO term to lowercase underscore form without collapsing
/// specific SO terms (`stop_gained`) into broader classes (`lof`).
pub(crate) fn normalize_consequence_term(raw: &str) -> String {
    raw.trim().to_ascii_lowercase().replace('-', "_")
}

/// Returns `true` when `term` (normalized SO term or class name) matches user filter `filter`.
///
/// Exact SO terms (`stop_gained`, `frameshift_variant`, ...) match strictly; class aliases
/// (`lof`, `missense`, `splice`, `synonymous`, `regulatory`, `intronic`, `intergenic`,
/// `structural`, `repeat`) expand to all SO terms belonging to that class.
pub(crate) fn consequence_matches_filter(term: &str, filter: &str) -> bool {
    if term == filter {
        return true;
    }
    match filter {
        "lof" | "loss_of_function" | "ptv" | "high" => matches!(
            term,
            "lof"
                | "loss_of_function"
                | "transcript_ablation"
                | "splice_acceptor_variant"
                | "splice_donor_variant"
                | "stop_gained"
                | "frameshift_variant"
                | "stop_lost"
                | "start_lost"
        ),
        "missense" => matches!(term, "missense" | "missense_variant"),
        "synonymous" => matches!(term, "synonymous" | "synonymous_variant"),
        "splice" => matches!(
            term,
            "splice"
                | "splice_donor_variant"
                | "splice_acceptor_variant"
                | "splice_region_variant"
                | "splice_polypyrimidine_tract_variant"
                | "splice_donor_5th_base_variant"
        ),
        "regulatory" => matches!(
            term,
            "regulatory" | "regulatory_region_variant" | "tf_binding_site_variant"
        ),
        "intronic" => matches!(term, "intronic" | "intron_variant"),
        "intergenic" => matches!(term, "intergenic" | "intergenic_variant"),
        "structural" | "sv" => matches!(
            term,
            "structural" | "structural_variant" | "feature_truncation" | "feature_elongation"
        ),
        "repeat" | "repeat_expansion" => matches!(term, "repeat" | "repeat_expansion"),
        _ => false,
    }
}

/// VEP/Sequence-Ontology severity ranking (smaller number = more severe).
pub(crate) fn consequence_severity(term: &str) -> u8 {
    match term {
        "transcript_ablation" => 0,
        "splice_acceptor_variant" => 1,
        "splice_donor_variant" => 2,
        "stop_gained" => 3,
        "frameshift_variant" => 4,
        "lof" | "loss_of_function" => 5,
        "stop_lost" => 6,
        "start_lost" => 7,
        "inframe_insertion" | "inframe_deletion" => 8,
        "missense_variant" | "missense" => 9,
        "structural" | "structural_variant" => 10,
        "repeat_expansion" | "repeat" => 11,
        "splice_region_variant" | "splice" => 12,
        "synonymous_variant" | "synonymous" => 13,
        "5_prime_utr_variant" | "3_prime_utr_variant" => 14,
        "regulatory_region_variant" | "regulatory" => 15,
        "intron_variant" | "intronic" => 16,
        "intergenic_variant" | "intergenic" => 17,
        "unannotated" => 255,
        _ => 100,
    }
}

/// Result of capsule-level call and reference-block filtering (`--pass-only`, `--min-dp`, `--min-gq`).
pub(crate) struct CapsuleRejections {
    pub(crate) calls: BTreeMap<AlleleUid, Vec<u32>>,
    pub(crate) ref_intervals: warptile_analytics::RejectedRefIntervals,
    pub(crate) sites: BTreeSet<AlleleUid>,
}

/// Lazily reads capsules for `subjects` ONLY when `--pass-only`, `--min-dp`, or `--min-gq`
/// requires call-level `FILTER`/`DP`/`GQ` inspection on both variant records and reference blocks.
///
/// Evaluates only the precedence-winning germline callset per `(subject, locus)` so a failing
/// lower-precedence modality (e.g. WES) or somatic callset never rejects a passing WGS call.
#[expect(
    clippy::too_many_lines,
    reason = "precedence-ordered germline capsule record + ref-block DP/GQ/FILTER inspection"
)]
pub(crate) async fn collect_capsule_call_rejections(
    engine: &WarptileEngine,
    cryptor: Option<&dyn EnvelopeCryptor>,
    subjects: &[GlobalSubjectId],
    modality: Option<ModalitySlot>,
    pass_only: bool,
    min_dp: Option<u32>,
    min_gq: Option<u8>,
) -> Result<CapsuleRejections, CoreError> {
    if engine.storage_profile().is_locus_only() {
        return Err(CoreError::Codec(format!(
            "--pass-only / --min-dp / exact --min-gq require Axis-1 capsules (store profile is {})",
            engine.storage_profile().as_str()
        )));
    }
    let precedence =
        warptile_core::PrecedenceOrder::default_for_class(warptile_core::VariantClass::Snv);
    let mod_rank = |m: ModalitySlot| -> usize {
        precedence
            .0
            .iter()
            .position(|&slot| slot == m)
            .unwrap_or(precedence.0.len())
    };
    let mut rejected_calls: BTreeMap<AlleleUid, Vec<u32>> = BTreeMap::new();
    let mut rejected_ref_intervals: BTreeMap<(u32, ContigId), Vec<(u32, u32)>> = BTreeMap::new();
    let mut site_has_pass: BTreeMap<AlleleUid, bool> = BTreeMap::new();

    for (sidx, &subject) in subjects.iter().enumerate() {
        let sidx_u32 = u32::try_from(sidx).unwrap_or(u32::MAX);
        // Collect active germline callsets ordered by modality precedence (highest first).
        let mut callsets: Vec<(usize, warptile_core::CallsetId)> = engine
            .callsets_for_subject(subject)
            .into_iter()
            .filter_map(|cid| {
                let meta_cs = engine.callset(cid)?;
                if meta_cs.status != warptile_catalog::CallsetStatus::Active {
                    return None;
                }
                if meta_cs.partition != warptile_core::PartitionKind::GermlineDiploid {
                    return None;
                }
                if modality.is_some_and(|m| meta_cs.modality != m) {
                    return None;
                }
                Some((mod_rank(meta_cs.modality), cid))
            })
            .collect();
        callsets.sort_by_key(|&(rank, cid)| (rank, std::cmp::Reverse(cid.0)));

        let mut decided_alleles: std::collections::HashSet<AlleleUid> =
            std::collections::HashSet::new();
        let mut covered_ref_by_contig: BTreeMap<ContigId, Vec<(u32, u32)>> = BTreeMap::new();

        for (_, cid) in callsets {
            let bytes = engine.read_callset_capsule(cid).await?;
            let capsule = WarpCapsuleReader::open(&bytes, cryptor)?.read_all()?;

            for rec in &capsule.records {
                if !decided_alleles.insert(rec.allele_uid) {
                    // Already resolved by a higher-precedence callset for this subject.
                    continue;
                }
                let filter_pass =
                    rec.filter.is_empty() || rec.filter.iter().any(|f| f == "PASS" || f == ".");
                if pass_only {
                    let entry = site_has_pass.entry(rec.allele_uid).or_insert(false);
                    if filter_pass {
                        *entry = true;
                    }
                }
                let dp_ok = min_dp.is_none_or(|d| {
                    !rec.missing.contains(warptile_core::MissingQuality::DP) && rec.dp >= d
                });
                let gq_ok = min_gq.is_none_or(|g| {
                    !rec.missing.contains(warptile_core::MissingQuality::GQ) && rec.gq >= g
                });
                let pass_ok = !pass_only || filter_pass;
                if !(dp_ok && gq_ok && pass_ok) {
                    rejected_calls
                        .entry(rec.allele_uid)
                        .or_default()
                        .push(sidx_u32);
                    if rec.gt.is_called_ref_only()
                        && let warptile_core::LocusAnchor::Linear {
                            contig, pos_0based, ..
                        } = rec.anchor
                    {
                        rejected_ref_intervals
                            .entry((sidx_u32, contig))
                            .or_default()
                            .push((pos_0based, pos_0based.saturating_add(1)));
                    }
                }
            }

            if min_dp.is_some() || min_gq.is_some() {
                for block in &capsule.ref_blocks {
                    if block.band == warptile_core::CallabilityBand::Band0Uncallable
                        || block.start_0based >= block.end_0based_excl
                    {
                        continue;
                    }
                    let dp_ok = min_dp.is_none_or(|d| block.min_dp >= d);
                    let gq_ok = min_gq.is_none_or(|g| block.min_gq >= g);
                    let covered = covered_ref_by_contig.entry(block.contig).or_default();
                    let uncovered =
                        subtract_covered(block.start_0based, block.end_0based_excl, covered);
                    if (!dp_ok || !gq_ok) && !uncovered.is_empty() {
                        rejected_ref_intervals
                            .entry((sidx_u32, block.contig))
                            .or_default()
                            .extend_from_slice(&uncovered);
                    }
                    for (s, e) in uncovered {
                        covered.push((s, e));
                    }
                    merge_sorted_intervals(covered);
                }
            }
        }
    }
    for list in rejected_calls.values_mut() {
        list.sort_unstable();
        list.dedup();
    }
    for spans in rejected_ref_intervals.values_mut() {
        merge_sorted_intervals(spans);
    }
    let rejected_sites: BTreeSet<AlleleUid> = if pass_only {
        site_has_pass
            .into_iter()
            .filter_map(|(uid, any_pass)| (!any_pass).then_some(uid))
            .collect()
    } else {
        BTreeSet::new()
    };
    Ok(CapsuleRejections {
        calls: rejected_calls,
        ref_intervals: rejected_ref_intervals,
        sites: rejected_sites,
    })
}

fn subtract_covered(start: u32, end: u32, covered: &[(u32, u32)]) -> Vec<(u32, u32)> {
    let mut out = Vec::new();
    let mut cur = start;
    for &(cs, ce) in covered {
        if ce <= cur {
            continue;
        }
        if cs >= end {
            break;
        }
        if cs > cur {
            out.push((cur, cs));
        }
        cur = cur.max(ce);
        if cur >= end {
            break;
        }
    }
    if cur < end {
        out.push((cur, end));
    }
    out
}

fn merge_sorted_intervals(spans: &mut Vec<(u32, u32)>) {
    if spans.len() <= 1 {
        return;
    }
    spans.sort_unstable();
    let mut write = 0_usize;
    for read in 1..spans.len() {
        let Some(&(s, e)) = spans.get(read) else {
            continue;
        };
        if let Some(last) = spans.get_mut(write) {
            if s <= last.1 {
                last.1 = last.1.max(e);
            } else {
                write += 1;
                if let Some(slot) = spans.get_mut(write) {
                    *slot = (s, e);
                }
            }
        }
    }
    spans.truncate(write + 1);
}

/// Formats a [`StatsCountReport`] as tab-separated tables (`COHORT`, optional `CONTIG`, `GROUP`,
/// `CONSEQUENCE`, and `SAMPLE` sections).
pub(crate) fn format_stats_tsv(report: &StatsCountReport, meta: &StoreMeta) -> String {
    let mut out = String::new();
    out.push_str(
        "SECTION\tKEY\tSAMPLES\tRECORDS\tSNVS\tINDELS\tINSERTIONS\tDELETIONS\tMNVS\tSVS\tOTHERS\tMULTIALLELIC\tTS\tTV\tTS_TV\tSINGLETONS\tDOUBLETONS\tTOTAL_AC\tTOTAL_AN\tMEAN_AF\n",
    );
    push_summary_row(&mut out, "COHORT", "ALL", report.n_samples, &report.cohort);
    for row in &report.by_contig {
        push_summary_row(
            &mut out,
            "CONTIG",
            &row.contig,
            report.n_samples,
            &row.summary,
        );
    }
    for row in &report.by_group {
        push_summary_row(&mut out, "GROUP", &row.group, row.n_samples, &row.summary);
    }
    for row in &report.by_consequence {
        push_summary_row(
            &mut out,
            "CONSEQUENCE",
            &row.consequence,
            report.n_samples,
            &row.summary,
        );
    }
    if !report.by_sample.is_empty() {
        out.push_str(
            "\nSAMPLE\tN_SITES\tN_CALLED\tN_MISSING\tCALL_RATE\tN_HOM_REF\tN_HET\tN_HOM_ALT\tN_TS\tN_TV\tTS_TV\tHET_HOM\tN_SNV\tN_INDEL\tN_MNV\tN_SV\tN_SINGLETONS\tN_DOUBLETONS\n",
        );
        for s in &report.by_sample {
            let name = name_of(meta, s.subject);
            let ts_tv = fmt_opt(s.ts_tv);
            let het_hom = fmt_opt(s.het_hom_ratio);
            let _ = writeln!(
                out,
                "{name}\t{}\t{}\t{}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{ts_tv}\t{het_hom}\t{}\t{}\t{}\t{}\t{}\t{}",
                s.n_sites,
                s.n_called,
                s.n_missing,
                s.call_rate,
                s.n_hom_ref,
                s.n_het,
                s.n_hom_alt,
                s.n_ts,
                s.n_tv,
                s.n_snv,
                s.n_indel,
                s.n_mnv,
                s.n_sv,
                s.n_singletons,
                s.n_doubletons
            );
        }
    }
    out
}

fn push_summary_row(out: &mut String, section: &str, key: &str, samples: u64, s: &StatsSummary) {
    let ts_tv = fmt_opt(s.ts_tv);
    let _ = writeln!(
        out,
        "{section}\t{key}\t{samples}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{ts_tv}\t{}\t{}\t{}\t{}\t{:.6}",
        s.records,
        s.snvs,
        s.indels,
        s.insertions,
        s.deletions,
        s.mnvs,
        s.svs,
        s.others,
        s.multiallelic_sites,
        s.ts,
        s.tv,
        s.singletons,
        s.doubletons,
        s.total_ac,
        s.total_an,
        s.mean_af
    );
}

fn fmt_opt(v: Option<f64>) -> String {
    v.map_or_else(|| "NA".to_owned(), |x| format!("{x:.6}"))
}
