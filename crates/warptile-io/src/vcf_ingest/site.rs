//! Site-level `VCF` line staging: strict fixed-column validation, `GVCF` `<NON_REF>`/`<*>` ALT
//! partitioning, allele trimming, and once-per-site `AlleleUid` precomputation.

use std::collections::BTreeSet;

use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, AlleleUidHashSet, ContigId, ContigPloidyKind, CoreError,
    ExtTagValue, LocusAnchor, SvClaim, normalize_linear_allele,
};

use super::VcfIngestOptions;
use super::notes::RepeatedAlleles;
use super::own_calls::OpenBlocks;
use super::sv::{
    DEFAULT_MAX_SPANNING_DEL_BP, SymbolicSvInput, build_symbolic_sv_allele,
    compute_linear_allele_flags, is_gvcf_symbolic_alt, is_symbolic_sv_alt, normalize_alt_bytes,
};
use crate::contig::ContigRegistry;
use crate::site_list::ListedSite;

/// Sequential state across the lines of one file: contig order, co-located line tagging, and the
/// furthest position covered so far.
#[derive(Debug, Default)]
pub(super) struct IngestStreamState {
    last_locus: Option<(ContigId, u32)>,
    finished_contigs: BTreeSet<ContigId>,
    next_line_id: i64,
    site_ordinal: u32,
    /// `(contig, end)` of the furthest trimmed call position or reference block seen beyond its line's
    /// `POS`.
    shifted_end: Option<(ContigId, u32)>,
    pub(super) repeated: RepeatedAlleles,
    pub(super) open_blocks: OpenBlocks,
}

impl IngestStreamState {
    /// Fills [`SiteContext::bridge_floor`]; call once per line in file order. `block_end` is the end of
    /// the calls of `REF`.
    pub(super) fn note_call_positions(&mut self, site: &mut SiteContext, block_end: u32) {
        let prior = self
            .shifted_end
            .filter(|(contig, _)| *contig == site.contig)
            .map_or(0, |(_, end)| end);
        site.bridge_floor = prior;
        let last = site.call_positions.last();
        let end = last.map_or(0, |last| last.saturating_add(1)).max(block_end);
        if end > site.pos_0based.saturating_add(1) {
            self.shifted_end = Some((site.contig, prior.max(end)));
        }
    }

    /// Checks coordinate order and returns the `WARP:LINE_ID` tag and site ordinal of a line.
    ///
    /// Co-located lines receive distinct tags; single-line biallelic records need none.
    fn advance(
        &mut self,
        contig: ContigId,
        pos_0based: u32,
        real_alt_count: usize,
    ) -> Result<(Option<i64>, u32), CoreError> {
        self.next_line_id = self.next_line_id.saturating_add(1);
        let same_as_prev = self.last_locus == Some((contig, pos_0based));
        if let Some((last_contig, last_pos)) = self.last_locus {
            if last_contig == contig && pos_0based < last_pos {
                return Err(unsorted(&format!(
                    "POS {} follows POS {}",
                    u64::from(pos_0based) + 1,
                    u64::from(last_pos) + 1
                )));
            }
            if last_contig != contig {
                self.finished_contigs.insert(last_contig);
                if self.finished_contigs.contains(&contig) {
                    return Err(unsorted("the contig's records are not contiguous"));
                }
            }
        }
        if !same_as_prev {
            self.site_ordinal = self.site_ordinal.saturating_add(1);
            self.last_locus = Some((contig, pos_0based));
        }
        let tag = (same_as_prev || real_alt_count > 1).then_some(self.next_line_id);
        Ok((tag, self.site_ordinal))
    }
}

pub(super) fn unsorted(what: &str) -> CoreError {
    CoreError::Codec(format!(
        "file is not coordinate-sorted ({what}); sort it with `bcftools sort`"
    ))
}

pub(super) struct PrecomputedAlt {
    pub(super) alt_str: String,
    pub(super) alt_idx_1based: u16,
    pub(super) is_sym_sv: bool,
    pub(super) anchor: LocusAnchor,
    pub(super) payload: AllelePayload,
    pub(super) flags: AlleleFlags,
    pub(super) allele_uid: AlleleUid,
    /// Trimmed 0-based position, where the allele is counted.
    pub(super) pos_0based: u32,
    /// `POS:REF:ALT` of the source line when trimming changed the allele.
    pub(super) source_tag: Option<String>,
}

pub(super) struct SiteContext {
    pub(super) contig: ContigId,
    pub(super) contig_kind: ContigPloidyKind,
    pub(super) pos_0based: u32,
    pub(super) site_ordinal: u32,
    pub(super) ref_bases: Vec<u8>,
    pub(super) alts: Vec<String>,
    pub(super) real_alts: Vec<String>,
    pub(super) precomputed_alts: Vec<PrecomputedAlt>,
    /// Runs that end before this position must not be bridged: an earlier line was evidence beyond its
    /// own `POS`, at a trimmed position or as a reference block.
    pub(super) bridge_floor: u32,
    /// Ascending trimmed positions of the line's alleles: where its genotypes are evidence.
    pub(super) call_positions: Vec<u32>,
    pub(super) gvcf_non_ref: Option<String>,
    pub(super) old_to_new_allele: Option<Vec<u16>>,
    pub(super) effective_total_alts: u16,
    pub(super) line_tag: Option<i64>,
    pub(super) filter: Vec<String>,
    pub(super) record_id: Option<String>,
    pub(super) qual: Option<f32>,
    pub(super) info_end: Option<u32>,
    /// `INFO/DP`, kept only when the file has a single sample it can describe.
    pub(super) info_dp: Option<u32>,
    pub(super) info_svlen: Vec<Option<i32>>,
    pub(super) info_svtype: Option<String>,
    pub(super) info_svclaim: Option<SvClaim>,
    pub(super) info_somatic: bool,
    pub(super) info_m5mc: Option<u8>,
    pub(super) info_m5hmc: Option<u8>,
    pub(super) info_ext_tags: Vec<(String, ExtTagValue)>,
    pub(super) is_mito: bool,
    pub(super) max_spanning_del_bp: u32,
}

impl SiteContext {
    /// `true` when the line only asserts reference (`ALT=.` or nothing but `<NON_REF>`/`<*>`).
    pub(super) fn is_reference_only(&self) -> bool {
        self.real_alts.is_empty()
    }

    /// `true` for the reference block of a gVCF, as opposed to a single site without `ALT`.
    pub(super) const fn is_block_record(&self) -> bool {
        self.real_alts.is_empty() && (self.info_end.is_some() || !self.alts.is_empty())
    }

    /// The fixed columns for the site list, with the alleles in the order their numbers have in
    /// records.
    pub(super) fn listed(&self, phased_ref: bool) -> ListedSite {
        let alts = self.real_alts.iter().chain(&self.gvcf_non_ref);
        ListedSite {
            contig: self.contig,
            pos_0based: self.pos_0based,
            record_id: self.record_id.clone(),
            ref_bases: String::from_utf8_lossy(&self.ref_bases).into_owned(),
            alts: alts.cloned().map(Some).collect(),
            qual: self.qual,
            filter: (!self.filter.is_empty()).then(|| self.filter.join(";")),
            end: self.info_end,
            phased_ref,
            reads: None,
        }
    }

    /// Number that the allele with source number `n` has in records.
    pub(super) fn stored_allele(&self, n: u16) -> u16 {
        let map = self.old_to_new_allele.as_ref();
        map.and_then(|m| m.get(usize::from(n)).copied())
            .unwrap_or(n)
    }

    /// `SVLEN` of the 1-based allele `alt`; a single value applies to every allele.
    pub(super) fn svlen(&self, alt_1based: u16) -> Option<i32> {
        match self.info_svlen.as_slice() {
            [one] => *one,
            many => many
                .get(usize::from(alt_1based).saturating_sub(1))
                .copied()
                .flatten(),
        }
    }

    /// Exclusive end of the reference block a reference-only line describes.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] when `INFO/END` precedes `POS`.
    pub(super) fn ref_block_end(&self, format_len: Option<u32>) -> Result<u32, CoreError> {
        if let Some(len) = format_len.filter(|&l| l > 0) {
            return Ok(self.pos_0based.saturating_add(len));
        }
        if let Some(end) = self.info_end {
            if end <= self.pos_0based {
                return Err(CoreError::Codec(format!(
                    "INFO/END {end} precedes POS {}",
                    u64::from(self.pos_0based) + 1
                )));
            }
            return Ok(end);
        }
        let ref_len = u32::try_from(self.ref_bases.len()).unwrap_or(u32::MAX);
        Ok(self.pos_0based.saturating_add(ref_len))
    }
}

/// The unparsed remainder of a staged line.
pub(super) struct StagedLine<'a> {
    pub(super) site: SiteContext,
    pub(super) info_str: &'a str,
    pub(super) format_str: Option<&'a str>,
    pub(super) sample_tail: Option<&'a str>,
}

/// Validates the fixed columns of one data line and advances the sequential contig/site state.
pub(super) fn stage_line<'a>(
    line: &'a str,
    state: &mut IngestStreamState,
    contigs: &mut ContigRegistry,
) -> Result<StagedLine<'a>, CoreError> {
    let mut cols = line.splitn(10, '\t');
    let chrom = next_col(&mut cols, "CHROM")?;
    let pos_str = next_col(&mut cols, "POS")?;
    let id_str = next_col(&mut cols, "ID")?;
    let ref_str = next_col(&mut cols, "REF")?;
    let alt_str = next_col(&mut cols, "ALT")?;
    let qual_str = next_col(&mut cols, "QUAL")?;
    let filter_str = next_col(&mut cols, "FILTER")?;
    let info_str = next_col(&mut cols, "INFO")?;
    let format_str = cols.next();
    let sample_tail = cols.next();

    if chrom.contains(' ') {
        return Err(CoreError::Codec(format!("invalid CHROM '{chrom}'")));
    }
    let pos_1based: u32 = pos_str
        .parse()
        .map_err(|e| CoreError::Codec(format!("invalid POS '{pos_str}': {e}")))?;
    let pos_0based = pos_1based
        .checked_sub(1)
        .ok_or_else(|| CoreError::Codec("POS 0 (telomere) records are not supported".to_owned()))?;
    if !ref_str.bytes().all(|b| b.is_ascii_alphabetic()) {
        return Err(CoreError::Codec(format!("invalid REF '{ref_str}'")));
    }
    let contig = contigs.register(chrom)?;
    let ref_bases = ref_str.as_bytes().to_ascii_uppercase();
    let alts = parse_alts(alt_str)?;
    let (real_alts, gvcf_non_ref, old_to_new_allele, effective_total_alts) =
        partition_gvcf_alts(&alts)?;
    let (line_tag, site_ordinal) = state.advance(contig, pos_0based, real_alts.len())?;

    let filter: Vec<String> = if filter_str == "." {
        Vec::new()
    } else {
        filter_str.split(';').map(str::to_owned).collect()
    };
    let qual = if qual_str == "." {
        None
    } else {
        Some(
            qual_str
                .parse::<f32>()
                .map_err(|e| CoreError::Codec(format!("invalid QUAL '{qual_str}': {e}")))?,
        )
    };
    let site = SiteContext {
        contig,
        contig_kind: contigs.ploidy_kind(contig),
        pos_0based,
        site_ordinal,
        ref_bases,
        alts,
        real_alts,
        precomputed_alts: Vec::new(),
        bridge_floor: 0,
        call_positions: Vec::new(),
        gvcf_non_ref,
        old_to_new_allele,
        effective_total_alts,
        line_tag,
        filter,
        record_id: (id_str != ".").then(|| id_str.to_owned()),
        qual,
        info_end: None,
        info_dp: None,
        info_svlen: Vec::new(),
        info_svtype: None,
        info_svclaim: None,
        info_somatic: false,
        info_m5mc: None,
        info_m5hmc: None,
        info_ext_tags: Vec::new(),
        is_mito: contigs.is_mitochondrial(contig),
        max_spanning_del_bp: DEFAULT_MAX_SPANNING_DEL_BP,
    };
    Ok(StagedLine {
        site,
        info_str,
        format_str,
        sample_tail,
    })
}

fn next_col<'a>(cols: &mut std::str::SplitN<'a, char>, name: &str) -> Result<&'a str, CoreError> {
    cols.next()
        .filter(|c| !c.is_empty())
        .ok_or_else(|| CoreError::Codec(format!("missing {name} column")))
}

/// Parses `ALT`; a missing allele (`.`) means the line has no alternate allele.
fn parse_alts(alt_str: &str) -> Result<Vec<String>, CoreError> {
    if alt_str == "." {
        return Ok(Vec::new());
    }
    let alts: Vec<String> = alt_str.split(',').map(str::to_owned).collect();
    let bad = |a: &String| {
        a.is_empty() || a == "." || a.bytes().any(|b| b.is_ascii_whitespace() || !b.is_ascii())
    };
    if alts.iter().any(bad) {
        return Err(CoreError::Codec(format!("invalid ALT '{alt_str}'")));
    }
    Ok(alts)
}

/// Resolves every real `ALT` to its trimmed allele and fills `call_positions`.
pub(super) fn precompute_site_alts(
    site: &mut SiteContext,
    options: &VcfIngestOptions,
) -> Result<(), CoreError> {
    site.max_spanning_del_bp = options.max_spanning_del_bp;
    let mut out = Vec::with_capacity(site.real_alts.len());
    for (idx_0, alt_str) in site.real_alts.iter().enumerate() {
        let alt_idx_1based =
            u16::try_from(idx_0.saturating_add(1)).map_err(|_| CoreError::IntegerOverflow {
                context: "VCF ALT index (u16)",
            })?;
        out.push(resolve_alt_allele(site, alt_str, alt_idx_1based, options)?);
    }
    let mut names = AlleleUidHashSet::default();
    if out.len() > 1
        && let Some(twice) = out.iter().find(|a| !names.insert(a.allele_uid))
    {
        return Err(CoreError::Codec(format!(
            "ALT lists the allele '{}' twice",
            twice.alt_str
        )));
    }
    let mut positions: Vec<u32> = out
        .iter()
        .map(|a| {
            if a.is_sym_sv {
                site.pos_0based
            } else {
                a.pos_0based
            }
        })
        .collect();
    if positions.is_empty() {
        positions.push(site.pos_0based);
    }
    positions.sort_unstable();
    positions.dedup();
    site.call_positions = positions;
    site.precomputed_alts = out;
    Ok(())
}

type PartitionedAlts = (Vec<String>, Option<String>, Option<Vec<u16>>, u16);

/// Splits off `<NON_REF>`/`<*>` and, when it is not last, maps source allele numbers to an order
/// with the real alleles first.
fn partition_gvcf_alts(alts: &[String]) -> Result<PartitionedAlts, CoreError> {
    let overflow = |_| CoreError::IntegerOverflow {
        context: "VCF ALT count (u16)",
    };
    let real_alts: Vec<String> = alts
        .iter()
        .filter(|a| !is_gvcf_symbolic_alt(a))
        .cloned()
        .collect();
    let symbolic: Vec<&String> = alts.iter().filter(|a| is_gvcf_symbolic_alt(a)).collect();
    if symbolic.len() > 1 {
        return Err(CoreError::Codec(
            "ALT lists more than one of <NON_REF> and <*>".to_owned(),
        ));
    }
    let gvcf_non_ref = symbolic.first().map(|a| (*a).clone());
    let real_ct = u16::try_from(real_alts.len()).map_err(overflow)?;
    let has_trailing = !real_alts.is_empty() && gvcf_non_ref.is_some();
    let total = u16::try_from(real_alts.len() + usize::from(has_trailing)).map_err(overflow)?;
    let is_last = alts.last().is_some_and(|a| is_gvcf_symbolic_alt(a));
    let remap = (has_trailing && !is_last).then(|| {
        let mut next_real = 0_u16;
        std::iter::once(0)
            .chain(alts.iter().map(|alt| {
                if is_gvcf_symbolic_alt(alt) {
                    real_ct.saturating_add(1)
                } else {
                    next_real = next_real.saturating_add(1);
                    next_real
                }
            }))
            .collect()
    });
    Ok((real_alts, gvcf_non_ref, remap, total))
}

fn resolve_alt_allele(
    site: &SiteContext,
    alt_str: &str,
    alt_idx_1based: u16,
    options: &VcfIngestOptions,
) -> Result<PrecomputedAlt, CoreError> {
    let source_bases = normalize_alt_bytes(alt_str);
    let is_sym_sv = is_symbolic_sv_alt(alt_str);
    let (pos_0based, anchor, payload, flags) = if is_sym_sv {
        let mut sv_input = SymbolicSvInput {
            contig: site.contig,
            pos_0based: site.pos_0based,
            ref_bases: &site.ref_bases,
            alt_str,
            info_end: site.info_end,
            info_svlen: site.svlen(alt_idx_1based),
            info_svtype: site.info_svtype.as_deref(),
            info_svclaim: site.info_svclaim,
        };
        let eff_pos = if let Some(rep) = options
            .sv_cluster_map
            .as_deref()
            .and_then(|m| m.lookup(&sv_input))
        {
            sv_input.pos_0based = rep.pos_0based;
            sv_input.ref_bases = &rep.ref_bases;
            sv_input.alt_str = &rep.alt_str;
            sv_input.info_end = rep.info_end;
            sv_input.info_svlen = rep.info_svlen;
            sv_input.info_svtype = Some(&rep.info_svtype);
            sv_input.info_svclaim = rep.info_svclaim;
            rep.pos_0based
        } else {
            site.pos_0based
        };
        let (anchor, payload, flags) = build_symbolic_sv_allele(&sv_input);
        (eff_pos, anchor, payload, flags)
    } else {
        let (pos, ref_bases, alt_bases) =
            normalize_linear_allele(site.pos_0based, &site.ref_bases, &source_bases);
        if ref_bases == alt_bases {
            return Err(CoreError::Codec(format!(
                "ALT '{alt_str}' is identical to REF"
            )));
        }
        let ref_len = u32::try_from(ref_bases.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "VCF REF length (u32)",
        })?;
        let anchor = LocusAnchor::Linear {
            contig: site.contig,
            pos_0based: pos,
            ref_len,
        };
        let flags = compute_linear_allele_flags(pos, &ref_bases, &alt_bases, alt_str);
        let payload = AllelePayload::LinearAlt {
            ref_bases,
            alt_bases,
        };
        (pos, anchor, payload, flags)
    };
    let trimmed = matches!(&payload, AllelePayload::LinearAlt { ref_bases, .. }
        if ref_bases.len() != site.ref_bases.len());
    let source_tag = trimmed.then(|| {
        format!(
            "{}:{}:{alt_str}",
            u64::from(site.pos_0based) + 1,
            String::from_utf8_lossy(&site.ref_bases)
        )
    });
    let allele_uid = AlleleUid::compute(options.coord_system, &anchor, &payload);
    Ok(PrecomputedAlt {
        alt_str: alt_str.to_owned(),
        alt_idx_1based,
        is_sym_sv,
        allele_uid,
        anchor,
        payload,
        flags,
        pos_0based,
        source_tag,
    })
}
