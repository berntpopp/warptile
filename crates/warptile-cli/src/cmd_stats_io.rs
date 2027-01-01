//! Region/BED/gene/set-list/capsule-filter and TSV/JSON formatting helpers for `warptile stats`.

#[path = "cmd_stats_caps.rs"]
mod caps;

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::Path;

pub(crate) use caps::collect_capsule_call_rejections;
use warptile_analytics::{StatsCountReport, StatsSummary};
use warptile_catalog::{AssumeHomRef, allele_linear_locus};
use warptile_core::{AlleleUid, ConsequenceClass, ContigId, CoreError, WindowId};
use warptile_io::{CohortVariantSite, ContigRegistry, IngestRegion, separator_hint};

use crate::analytics_input::listed_alleles;
use crate::cmd_relatedness::name_of;
use crate::region_set::RegionSet;
use crate::store_meta::StoreMeta;
use crate::store_sites::RegionSites;
use crate::summary_tsv::frequency_text;

/// Parsed genomic interval filter combining `--regions`, `--bed`, and optional `--exclude-bed`.
#[derive(Debug, Default)]
pub(crate) struct RegionFilter {
    /// Per-contig merged 0-based half-open intervals. Empty map means unrestricted.
    pub(crate) intervals: BTreeMap<ContigId, Vec<(u32, u32)>>,
    pub(crate) active: bool,
    /// Per-contig merged 0-based half-open excluded intervals (`--exclude-bed`).
    pub(crate) exclude_intervals: BTreeMap<ContigId, Vec<(u32, u32)>>,
    pub(crate) has_exclude: bool,
}

fn load_bed_spec_into(
    bed_spec: &str,
    meta: &StoreMeta,
    by_contig: &mut BTreeMap<ContigId, Vec<(u32, u32)>>,
) -> Result<(), CoreError> {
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
    Ok(())
}

fn merge_interval_map(by_contig: &mut BTreeMap<ContigId, Vec<(u32, u32)>>) {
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
}

impl RegionFilter {
    /// Builds a [`RegionFilter`] from `--regions`, optional `--bed`, and optional `--exclude-bed`
    /// (each accepting a BED file path or stored `.wreg` region name).
    pub(crate) fn parse_with_exclude(
        regions: &[String],
        bed: Option<&str>,
        exclude_bed: Option<&str>,
        meta: &StoreMeta,
    ) -> Result<Self, CoreError> {
        if regions.is_empty() && bed.is_none() && exclude_bed.is_none() {
            return Ok(Self::default());
        }
        let mut by_contig: BTreeMap<ContigId, Vec<(u32, u32)>> = BTreeMap::new();
        for raw in regions {
            let parsed = IngestRegion::parse(raw)?;
            let cid = resolve_contig_name(&parsed.contig, &meta.contigs)?;
            by_contig
                .entry(cid)
                .or_default()
                .push((parsed.start_0based, parsed.end_0based_excl));
        }
        if let Some(bed_spec) = bed {
            load_bed_spec_into(bed_spec, meta, &mut by_contig)?;
        }
        merge_interval_map(&mut by_contig);
        let mut exclude_intervals: BTreeMap<ContigId, Vec<(u32, u32)>> = BTreeMap::new();
        if let Some(excl_spec) = exclude_bed {
            load_bed_spec_into(excl_spec, meta, &mut exclude_intervals)?;
            merge_interval_map(&mut exclude_intervals);
        }
        Ok(Self {
            intervals: by_contig,
            active: !regions.is_empty() || bed.is_some(),
            exclude_intervals,
            has_exclude: exclude_bed.is_some(),
        })
    }

    /// Returns `true` when `(contig, pos_0based, ref_len)` overlaps the include filter (if active)
    /// and does NOT overlap the exclude filter (if active).
    pub(crate) fn matches(&self, contig: ContigId, pos: u32, ref_len: u32) -> bool {
        let end = pos.saturating_add(ref_len.max(1));
        if self.active {
            let Some(list) = self.intervals.get(&contig) else {
                return false;
            };
            let idx = list.partition_point(|iv| iv.1 <= pos);
            if list.get(idx).is_none_or(|iv| iv.0 >= end) {
                return false;
            }
        }
        if self.has_exclude
            && let Some(list) = self.exclude_intervals.get(&contig)
        {
            let idx = list.partition_point(|iv| iv.1 <= pos);
            if list.get(idx).is_some_and(|iv| iv.0 < end) {
                return false;
            }
        }
        true
    }

    /// Converts an active exclude filter into an [`AssumeHomRef`] interval mask.
    pub(crate) fn to_exclude_assume_hom_ref(&self) -> Option<AssumeHomRef> {
        self.has_exclude
            .then(|| AssumeHomRef::with_targets(self.exclude_intervals.clone()))
    }

    /// Returns `true` if the contig has any intervals (or filter inactive).
    pub(crate) fn admits_contig(&self, contig: ContigId) -> bool {
        !self.active || self.intervals.contains_key(&contig)
    }

    /// Windows of the site index that can hold an allele overlapping the filter, ascending. A
    /// window counts `longest - 1` bp further, so that deletions starting in the window before an
    /// interval are kept (all windows if the filter is inactive).
    pub(crate) fn admitted_windows(
        &self,
        sites: &mut RegionSites<'_>,
        contigs: &ContigRegistry,
    ) -> Result<Vec<WindowId>, CoreError> {
        if !self.active {
            let mut all = sites.all_windows();
            all.retain(|w| contigs.name_of(w.contig).is_some());
            return Ok(all);
        }
        let admitted = sites.longest_spans()?.into_iter().filter(|&(w, longest)| {
            let Some(list) = self.intervals.get(&w.contig) else {
                return false;
            };
            let end = w.end_pos_0based().saturating_add(longest.saturating_sub(1));
            let idx = list.partition_point(|iv| u64::from(iv.1) <= w.start_pos_0based());
            contigs.name_of(w.contig).is_some()
                && list.get(idx).is_some_and(|iv| u64::from(iv.0) < end)
        });
        Ok(admitted.map(|(w, _)| w).collect())
    }

    /// Converts an active filter into an [`AssumeHomRef`] interval mask for streaming analytics.
    pub(crate) fn to_assume_hom_ref(&self) -> AssumeHomRef {
        AssumeHomRef::with_targets(self.intervals.clone())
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
    if selected.is_none()
        && !region_filter.active
        && !region_filter.has_exclude
        && primary_autosomes.is_none()
    {
        return Ok(None);
    }
    let contigs = meta.contigs.clone();
    let mut region_sites = meta.region_sites()?;
    let mut out: warptile_analytics::AllelesByWindow = BTreeMap::new();
    let mut windows = region_filter.admitted_windows(&mut region_sites, &contigs)?;
    windows.retain(|w| {
        primary_autosomes.is_none_or(|prim| prim.contains(&w.contig))
            && selected.is_none_or(|sel| sel.contains_key(w))
    });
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
            if !region_filter.matches(w.contig, site.pos_0based, site_span(&site)) {
                continue;
            }
            out.entry(w).or_default().insert(site.allele_uid);
        }
    }
    Ok(Some(out))
}

/// Reference span of a site as its allele identifier records it (the real extent of a symbolic
/// allele), the same that the analytics use to filter by region.
pub(crate) fn site_span(site: &CohortVariantSite) -> u32 {
    allele_linear_locus(&site.allele_uid).map_or(1, |(_, _, span)| span.max(1))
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
    let hint = separator_hint(name);
    Err(CoreError::NotFound(format!("contig {name:?}{hint}")))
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
        "{section}\t{key}\t{samples}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{ts_tv}\t{}\t{}\t{}\t{}\t{}",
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
        frequency_text(s.mean_af)
    );
}

fn fmt_opt(v: Option<f64>) -> String {
    v.map_or_else(|| "NA".to_owned(), |x| format!("{x:.6}"))
}
