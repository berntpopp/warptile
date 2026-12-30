//! Streaming `tralala` / `TRGT` / `ExpansionHunter` / `GangSTR` VCF parser for [`TrCatalog`].
//!
//! Handles native `tralala` semantics:
//! - `REPCN` takes precedence over `MC` when both are present on single-motif or conflicting calls.
//! - `<VNTRMUT>` records attach to their parent locus via `INFO/VMUT_TRID` without creating phantom loci.
//! - `FORMAT/METH` fallback when `FORMAT/AM` is absent.
//! - Preserves `FILTER`/`FORMAT/FT`, `REPCI`, `AP`, `GQ`, `CLASS`, `RUS` (motif switch), and
//!   `SECOND_COPY_UNSEEN`.
//! - Corrects VCF 4.2 1-bp anchor `POS` offset (`tralala` / `<TR>` / 1-bp padding base).

use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufRead, Cursor};

use warptile_core::{ContigId, CoreError, GlobalSubjectId};

use super::vcf_fields::{
    allele_lengths_from_ref_alt, build_tralala_meta, contains_filter_token, detects_motif_switch,
    gt_has_alt, has_vcf_padding_base, info_has_flag, info_value, is_pass_filter, parse_bps_pair,
    parse_gt_opt_lengths, parse_mc_opt_pair, parse_repci_opt_pair, parse_repcn_opt_pair,
    parse_u16_opt_pair, parse_u32_opt_pair, resolve_allele_bp_and_counts,
};
use super::{
    TrAlleleCall, TrCallFlags, TrCatalog, TrLocusRecord, TrSampleCall, TrVntrMut,
    known_pathogenic_units,
};

/// Parses a `tralala`, `TRGT`, `ExpansionHunter`, or `GangSTR` VCF text slice into a [`TrCatalog`].
///
/// # Errors
/// Returns [`CoreError::Codec`] or resolver errors on malformed header, unknown contig/sample,
/// or malformed locus lines.
pub fn parse_trgt_vcf(
    text: &str,
    resolve_subject: &dyn Fn(&str) -> Result<GlobalSubjectId, CoreError>,
    resolve_contig: &dyn Fn(&str) -> Result<ContigId, CoreError>,
) -> Result<TrCatalog, CoreError> {
    parse_trgt_vcf_reader(
        Cursor::new(text.as_bytes()),
        resolve_subject,
        resolve_contig,
    )
}

/// Streams a `tralala`, `TRGT`, `ExpansionHunter`, or `GangSTR` VCF from `reader` line by line.
///
/// # Errors
/// Returns I/O, [`CoreError::Codec`], or resolver errors.
pub fn parse_trgt_vcf_reader<R: BufRead>(
    reader: R,
    resolve_subject: &dyn Fn(&str) -> Result<GlobalSubjectId, CoreError>,
    resolve_contig: &dyn Fn(&str) -> Result<ContigId, CoreError>,
) -> Result<TrCatalog, CoreError> {
    Ok(parse_trgt_vcf_reader_with_subjects(reader, resolve_subject, resolve_contig)?.0)
}

/// Like [`parse_trgt_vcf_reader`], also returning the resolved header subject list `(name, sid)`
/// so batched `--input-list` ingestion can reject duplicate sample IDs across files.
///
/// # Errors
/// Returns I/O, [`CoreError::Codec`], or resolver errors.
#[expect(
    clippy::too_many_lines,
    reason = "streaming tralala/TRGT/ExpansionHunter/GangSTR VCF parser"
)]
pub fn parse_trgt_vcf_reader_with_subjects<R: BufRead>(
    mut reader: R,
    resolve_subject: &dyn Fn(&str) -> Result<GlobalSubjectId, CoreError>,
    resolve_contig: &dyn Fn(&str) -> Result<ContigId, CoreError>,
) -> Result<(TrCatalog, Vec<(String, GlobalSubjectId)>), CoreError> {
    let mut samples: Vec<(String, GlobalSubjectId)> = Vec::new();
    let mut catalog = TrCatalog::new();
    let mut pending_vmuts: BTreeMap<String, Vec<TrVntrMut>> = BTreeMap::new();
    let mut is_tralala_vcf = false;
    let mut buf = String::new();
    let mut line_no = 0_usize;

    loop {
        buf.clear();
        let n = reader
            .read_line(&mut buf)
            .map_err(|e| CoreError::Storage(format!("read TR VCF: {e}")))?;
        if n == 0 {
            break;
        }
        line_no = line_no.saturating_add(1);
        let line = buf.trim_end_matches(['\r', '\n']);
        if line.is_empty() {
            continue;
        }
        if line.starts_with("##") {
            let lower = line.to_ascii_lowercase();
            if lower.contains("tralala")
                || line.contains("ID=VMUT_TRID")
                || line.contains("ID=SECOND_COPY_UNSEEN")
            {
                is_tralala_vcf = true;
            }
            continue;
        }
        if let Some(header) = line.strip_prefix("#CHROM\t") {
            samples.clear();
            let mut seen = BTreeSet::new();
            for name in header.split('\t').skip(8) {
                let sid = resolve_subject(name)?;
                if !seen.insert(sid) {
                    return Err(CoreError::Codec(format!(
                        "TR VCF header contains duplicate sample {name:?} (subject_id={})",
                        sid.0
                    )));
                }
                samples.push((name.to_owned(), sid));
            }
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 10 {
            return Err(CoreError::Codec(format!(
                "TR VCF line {line_no}: expected >= 10 columns, got {}",
                cols.len()
            )));
        }
        let chrom = cols.first().copied().unwrap_or_default();
        let contig_id = resolve_contig(chrom)?;
        let pos_1based = cols
            .get(1)
            .and_then(|s| s.parse::<u32>().ok())
            .ok_or_else(|| CoreError::Codec(format!("TR VCF line {line_no}: invalid POS")))?;
        let ref_seq = cols.get(3).copied().unwrap_or_default();
        let alt_col = cols.get(4).copied().unwrap_or_default();
        let filter_col = cols.get(6).copied().unwrap_or(".");
        let info = cols.get(7).copied().unwrap_or_default();
        let fmt = cols.get(8).copied().unwrap_or_default();

        // Bug 3: `<VNTRMUT>` attaches via `VMUT_TRID` rather than creating a phantom locus.
        if alt_col.contains("<VNTRMUT>") || info_value(info, "VMUT_TRID").is_some() {
            if let Some(parent_trid) = info_value(info, "VMUT_TRID") {
                let fmt_keys: Vec<&str> = fmt.split(':').collect();
                let gt_i = fmt_keys.iter().position(|&k| k == "GT");
                let entry = pending_vmuts.entry(parent_trid.to_owned()).or_default();
                let vmut_pos = pos_1based.saturating_sub(1);
                for (sample_idx, cell) in cols.iter().skip(9).enumerate() {
                    let (_, subject_id) = samples.get(sample_idx).cloned().ok_or_else(|| {
                        CoreError::Codec(format!(
                            "TR VCF line {line_no}: sample column {sample_idx} exceeds header"
                        ))
                    })?;
                    let fields: Vec<&str> = cell.split(':').collect();
                    let gt = gt_i.and_then(|i| fields.get(i).copied()).unwrap_or(".");
                    if gt_has_alt(gt) {
                        entry.push(TrVntrMut {
                            subject_id,
                            pos_0based: vmut_pos,
                            gt: gt.to_owned(),
                            filter: filter_col.to_owned(),
                            info: info.to_owned(),
                        });
                    }
                }
            }
            continue;
        }

        let motifs: Vec<String> = info_value(info, "MOTIFS")
            .or_else(|| info_value(info, "MOTIF"))
            .or_else(|| info_value(info, "RU"))
            .map_or_else(
                || vec!["N".to_owned()],
                |m| {
                    m.split(',')
                        .filter(|s| !s.is_empty())
                        .map(ToOwned::to_owned)
                        .collect()
                },
            );
        let primary_motif = motifs.first().map_or("N", String::as_str);

        // Bug 6: VCF 4.2 1-bp anchor base precedes the repeat (`start_0based = pos_1based`),
        // avoiding the off-by-1 bp shift on `tralala` / `<TR>` / 1-bp anchor records.
        let has_anchor_base = is_tralala_vcf
            || alt_col.contains("<TR>")
            || (ref_seq.len() == 1 && primary_motif.len() > 1)
            || has_vcf_padding_base(ref_seq, alt_col, &motifs);
        let start_0based = if has_anchor_base {
            pos_1based
        } else {
            pos_1based.saturating_sub(1)
        };
        let end_0based_excl = info_value(info, "END")
            .and_then(|v| v.parse::<u32>().ok())
            .unwrap_or_else(|| {
                start_0based.saturating_add(u32::try_from(ref_seq.len().max(1)).unwrap_or(1))
            })
            .max(start_0based);

        let trid = info_value(info, "TRID")
            .or_else(|| info_value(info, "VARID"))
            .or_else(|| info_value(info, "REPID"))
            .map_or_else(
                || format!("{chrom}:{start_0based}-{end_0based_excl}:{primary_motif}"),
                ToOwned::to_owned,
            );
        let motif_bp = u32::try_from(primary_motif.len().max(1)).unwrap_or(1);
        let alt_lens = allele_lengths_from_ref_alt(ref_seq, alt_col, motif_bp);
        let fmt_keys: Vec<&str> = fmt.split(':').collect();
        let idx_of = |key: &str| fmt_keys.iter().position(|&k| k == key);
        let (
            gt_i,
            len_i,
            mc_i,
            repcn_i,
            ci_i,
            sd_i,
            adsp_i,
            am_i,
            meth_i,
            purity_i,
            qual_i,
            ft_i,
            class_i,
            rus_i,
        ) = (
            idx_of("GT"),
            idx_of("AL"),
            idx_of("MC"),
            idx_of("REPCN"),
            idx_of("REPCI"),
            idx_of("SD"),
            idx_of("ADSP"),
            idx_of("AM"),
            idx_of("METH"),
            idx_of("AP"),
            idx_of("GQ"),
            idx_of("FT"),
            idx_of("CLASS"),
            idx_of("RUS"),
        );
        let info_class = info_value(info, "CLASS");
        let info_rus = info_value(info, "RUS");
        let info_scu = info_has_flag(info, "SECOND_COPY_UNSEEN");

        let locus = catalog
            .loci
            .entry(trid.clone())
            .or_insert_with(|| TrLocusRecord {
                pathogenic_units: known_pathogenic_units(&trid, &motifs),
                trid: trid.clone(),
                contig: chrom.to_owned(),
                contig_id,
                start_0based,
                end_0based_excl,
                motifs: motifs.clone(),
                calls: Vec::new(),
                vntr_muts: Vec::new(),
            });

        for (sample_idx, cell) in cols.iter().skip(9).enumerate() {
            let (sample_name, subject_id) = samples.get(sample_idx).cloned().ok_or_else(|| {
                CoreError::Codec(format!(
                    "TR VCF line {line_no}: sample column {sample_idx} exceeds header"
                ))
            })?;
            let fields: Vec<&str> = cell.split(':').collect();
            let field = |i: Option<usize>| i.and_then(|k| fields.get(k).copied());
            let gt = field(gt_i).unwrap_or(".");
            let phased = gt.contains('|');
            let len_vals = field(len_i).map(parse_u32_opt_pair).unwrap_or_default();
            let mc_vals = field(mc_i).map(parse_mc_opt_pair).unwrap_or_default();
            let repcn_vals = field(repcn_i).map(parse_repcn_opt_pair).unwrap_or_default();
            let ci_vals = field(ci_i).map(parse_repci_opt_pair).unwrap_or_default();
            let gt_lens = parse_gt_opt_lengths(gt, &alt_lens);
            let sd_vals = field(sd_i)
                .or_else(|| field(adsp_i))
                .map(parse_u16_opt_pair)
                .unwrap_or_default();
            // Bug 4: `FORMAT/METH` fallback when `FORMAT/AM` is absent.
            let meth_vals = field(am_i)
                .or_else(|| field(meth_i))
                .map(parse_bps_pair)
                .unwrap_or_default();
            let ap_vals = field(purity_i).map(parse_bps_pair).unwrap_or_default();
            let gq = field(qual_i).and_then(|s| s.parse::<u16>().ok());
            let ft_opt = field(ft_i).filter(|&s| !s.is_empty() && s != ".");
            let class_opt = field(class_i)
                .filter(|&s| !s.is_empty() && s != ".")
                .or(info_class);
            let rus_opt = field(rus_i)
                .filter(|&s| !s.is_empty() && s != ".")
                .or(info_rus);

            let mut flags = TrCallFlags::EMPTY;
            if is_pass_filter(filter_col) && ft_opt.is_none_or(is_pass_filter) {
                flags.insert(TrCallFlags::PASS);
            }
            if contains_filter_token(filter_col, "SECOND_COPY_UNSEEN")
                || ft_opt.is_some_and(|ft| contains_filter_token(ft, "SECOND_COPY_UNSEEN"))
                || info_scu
            {
                flags.insert(TrCallFlags::SECOND_COPY_UNSEEN);
            }
            if let Some(rus) = rus_opt
                && detects_motif_switch(rus, &locus.motifs)
            {
                flags.insert(TrCallFlags::MOTIF_SWITCH);
            }
            let tralala_meta = build_tralala_meta(filter_col, ft_opt, class_opt, rus_opt);

            let ploidy = len_vals
                .len()
                .max(repcn_vals.len())
                .max(mc_vals.len())
                .max(gt_lens.len());
            if ploidy == 0 {
                continue;
            }
            let mut alleles: Vec<Option<TrAlleleCall>> = Vec::with_capacity(ploidy);
            let mut any_called = false;
            for h in 0..ploidy {
                let bp_opt = len_vals.get(h).copied().flatten();
                let mc_opt = mc_vals.get(h).and_then(Clone::clone);
                let repcn_opt = repcn_vals.get(h).copied().flatten();
                let gt_bp_opt = gt_lens.get(h).copied().flatten();
                let ci_opt = ci_vals.get(h).copied().flatten();

                // Bug 2: `REPCN` takes precedence over `MC` when both are present.
                let (length_bp, motif_counts) = resolve_allele_bp_and_counts(
                    bp_opt,
                    repcn_opt,
                    mc_opt,
                    gt_bp_opt,
                    &locus.motifs,
                    motif_bp,
                );
                let Some((length_bp, motif_counts)) = length_bp.map(|bp| (bp, motif_counts)) else {
                    alleles.push(None);
                    continue;
                };
                any_called = true;
                alleles.push(Some(TrAlleleCall {
                    length_bp,
                    motif_counts,
                    span_reads: sd_vals.get(h).copied().flatten(),
                    meth_bps: meth_vals.get(h).copied().flatten(),
                    repcn: repcn_opt,
                    ci_lo: ci_opt.map(|(lo, _)| lo),
                    ci_hi: ci_opt.map(|(_, hi)| hi),
                    ap_bps: ap_vals.get(h).copied().flatten(),
                }));
            }
            if !any_called {
                continue;
            }
            locus.calls.push(TrSampleCall {
                subject_id,
                sample_name,
                alleles,
                phased,
                gq,
                flags,
                tralala_meta,
            });
        }
        locus.calls.sort_by_key(|c| c.subject_id);
    }

    // Attach collected `<VNTRMUT>` records to their parent loci via `VMUT_TRID`.
    for (parent_trid, mut muts) in pending_vmuts {
        if let Some(locus) = catalog.loci.get_mut(&parent_trid) {
            for m in &muts {
                if let Ok(idx) = locus
                    .calls
                    .binary_search_by_key(&m.subject_id, |c| c.subject_id)
                    && let Some(call) = locus.calls.get_mut(idx)
                {
                    call.flags.insert(TrCallFlags::HAS_VNTR_MUT);
                }
            }
            locus.vntr_muts.append(&mut muts);
            locus.vntr_muts.sort_by(|a, b| {
                a.subject_id
                    .cmp(&b.subject_id)
                    .then_with(|| a.pos_0based.cmp(&b.pos_0based))
            });
            locus.vntr_muts.dedup();
        }
    }

    Ok((catalog, samples))
}
