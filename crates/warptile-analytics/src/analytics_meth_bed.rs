//! Streaming `bedMethyl` (`modkit` + `pb-CpG-tools`) parser with CpG-only context filtering and
//! strand normalization (`--combine-strands`).

use std::collections::BTreeMap;
use std::io::{BufRead, Cursor};

use warptile_core::{CoreError, GlobalSubjectId};

use super::{HaplotypeTrack, MAX_MOD_BPS, MethModKind, MethSampleTrack, MethSite};

/// Options controlling `bedMethyl` parsing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BedMethylParseOptions {
    /// Collapse `-`-strand `CpG` rows (`pos - 1`) into canonical `+`-strand `CpG` coordinates and
    /// sum exact `(valid_cov, mod_count)` across strands (default: `true`).
    pub combine_strands: bool,
}

impl Default for BedMethylParseOptions {
    fn default() -> Self {
        Self {
            combine_strands: true,
        }
    }
}

/// Exact parsed `CpG` site preserving integer `(valid_cov, mod_count)` for `WMTH\x02`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ParsedMethSite {
    pub pos_0based: u32,
    pub valid_cov: u16,
    pub mod_count: u16,
    pub mod_bps: u16,
}

/// One parsed sample methylation track preserving exact `(n, k)` counts.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParsedMethTrack {
    pub subject_id: GlobalSubjectId,
    pub sample_name: String,
    pub mod_kind: MethModKind,
    pub haplotype: HaplotypeTrack,
    pub contigs: BTreeMap<String, Vec<ParsedMethSite>>,
    /// Inferred caller (`"modkit"` or `"pb-CpG-tools"`).
    pub inferred_caller: String,
}

/// Parses a `modkit` (11-18 col, tab or whitespace, including `m,CG,0`) or `pb-CpG-tools` (9-col)
/// `bedMethyl` string into [`MethSampleTrack`]s (with CpG-only filtering and strand collapse).
///
/// # Errors
/// Returns [`CoreError::Codec`] on malformed lines or if zero rows match.
pub fn parse_bedmethyl(
    text: &str,
    sample_name: &str,
    subject_id: GlobalSubjectId,
    haplotype: HaplotypeTrack,
    only_mod: Option<MethModKind>,
    min_cov: u16,
) -> Result<Vec<MethSampleTrack>, CoreError> {
    parse_bedmethyl_with_options(
        text,
        sample_name,
        subject_id,
        haplotype,
        only_mod,
        min_cov,
        BedMethylParseOptions::default(),
    )
}

/// Parses a `bedMethyl` string with explicit [`BedMethylParseOptions`].
///
/// # Errors
/// Returns [`CoreError::Codec`] on malformed lines or if zero rows match.
pub fn parse_bedmethyl_with_options(
    text: &str,
    sample_name: &str,
    subject_id: GlobalSubjectId,
    haplotype: HaplotypeTrack,
    only_mod: Option<MethModKind>,
    min_cov: u16,
    opts: BedMethylParseOptions,
) -> Result<Vec<MethSampleTrack>, CoreError> {
    parse_bedmethyl_reader_with_options(
        Cursor::new(text.as_bytes()),
        sample_name,
        subject_id,
        haplotype,
        only_mod,
        min_cov,
        opts,
        &|_| Ok(()),
    )
}

/// Streams a `modkit` or `pb-CpG-tools` `bedMethyl` file line by line without loading the whole
/// file into memory. Validates contigs via `validate_contig` and fails if 0 rows match.
///
/// # Errors
/// Returns I/O, [`CoreError::Codec`], or contig validation errors.
pub fn parse_bedmethyl_reader<R: BufRead>(
    reader: R,
    sample_name: &str,
    subject_id: GlobalSubjectId,
    haplotype: HaplotypeTrack,
    only_mod: Option<MethModKind>,
    min_cov: u16,
    validate_contig: &dyn Fn(&str) -> Result<(), CoreError>,
) -> Result<Vec<MethSampleTrack>, CoreError> {
    parse_bedmethyl_reader_with_options(
        reader,
        sample_name,
        subject_id,
        haplotype,
        only_mod,
        min_cov,
        BedMethylParseOptions::default(),
        validate_contig,
    )
}

/// Streams a `bedMethyl` file into [`MethSampleTrack`]s with explicit [`BedMethylParseOptions`].
///
/// # Errors
/// Returns I/O, [`CoreError::Codec`], or contig validation errors.
#[expect(clippy::too_many_arguments, reason = "extends parse_bedmethyl_reader")]
pub fn parse_bedmethyl_reader_with_options<R: BufRead>(
    reader: R,
    sample_name: &str,
    subject_id: GlobalSubjectId,
    haplotype: HaplotypeTrack,
    only_mod: Option<MethModKind>,
    min_cov: u16,
    opts: BedMethylParseOptions,
    validate_contig: &dyn Fn(&str) -> Result<(), CoreError>,
) -> Result<Vec<MethSampleTrack>, CoreError> {
    let exact = parse_bedmethyl_exact_reader(
        reader,
        sample_name,
        subject_id,
        haplotype,
        only_mod,
        min_cov,
        opts,
        validate_contig,
    )?;
    Ok(exact
        .into_iter()
        .map(|t| MethSampleTrack {
            subject_id: t.subject_id,
            sample_name: t.sample_name,
            mod_kind: t.mod_kind,
            haplotype: t.haplotype,
            contigs: t
                .contigs
                .into_iter()
                .map(|(c, sites)| {
                    (
                        c,
                        sites
                            .into_iter()
                            .map(|s| MethSite {
                                pos_0based: s.pos_0based,
                                valid_cov: s.valid_cov,
                                mod_bps: s.mod_bps,
                            })
                            .collect(),
                    )
                })
                .collect(),
        })
        .collect())
}

/// Streams a `bedMethyl` file into exact [`ParsedMethTrack`]s preserving integer `(n, k)` counts,
/// filtering non-CpG contexts (`CHH`/`CHG`), and optionally collapsing `-` strand onto `pos - 1`.
///
/// # Errors
/// Returns I/O, [`CoreError::Codec`], or contig validation errors.
#[expect(
    clippy::too_many_arguments,
    clippy::too_many_lines,
    reason = "streaming bedMethyl parser supporting modkit and pb-CpG-tools"
)]
pub fn parse_bedmethyl_exact_reader<R: BufRead>(
    mut reader: R,
    sample_name: &str,
    subject_id: GlobalSubjectId,
    haplotype: HaplotypeTrack,
    only_mod: Option<MethModKind>,
    min_cov: u16,
    opts: BedMethylParseOptions,
    validate_contig: &dyn Fn(&str) -> Result<(), CoreError>,
) -> Result<Vec<ParsedMethTrack>, CoreError> {
    type RawByKind = BTreeMap<MethModKind, BTreeMap<String, Vec<(u32, u32, u32)>>>;
    let mut by_kind: RawByKind = BTreeMap::new();
    let mut buf = String::new();
    let mut line_no = 0_usize;
    let mut matched_rows = 0_usize;
    let mut saw_pbcpg = false;
    let mut saw_modkit = false;

    loop {
        buf.clear();
        let n = reader
            .read_line(&mut buf)
            .map_err(|e| CoreError::Storage(format!("read bedMethyl: {e}")))?;
        if n == 0 {
            break;
        }
        line_no = line_no.saturating_add(1);
        let trimmed = buf.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') || trimmed.starts_with("track ") {
            continue;
        }
        let cols: Vec<&str> = trimmed.split_whitespace().collect();
        let (chrom, raw_pos, strand, mod_kind, valid_cov, mod_count) =
            if let Some(parsed) = parse_pbcpg_9col(&cols, line_no)? {
                saw_pbcpg = true;
                parsed
            } else if cols.len() >= 11 {
                saw_modkit = true;
                let chrom = cols.first().copied().unwrap_or_default();
                let pos_0based =
                    cols.get(1)
                        .and_then(|s| s.parse::<u32>().ok())
                        .ok_or_else(|| {
                            CoreError::Codec(format!("bedMethyl line {line_no}: invalid start"))
                        })?;
                let code = cols.get(3).copied().unwrap_or_default();
                let Some(mod_kind) = MethModKind::from_bedmethyl_code(code) else {
                    continue;
                };
                let strand = cols.get(5).copied().unwrap_or(".");
                let cov_u32 = cols
                    .get(9)
                    .and_then(|s| s.parse::<u32>().ok())
                    .or_else(|| cols.get(4).and_then(|s| s.parse::<u32>().ok()))
                    .ok_or_else(|| {
                        CoreError::Codec(format!("bedMethyl line {line_no}: invalid Nvalid_cov"))
                    })?;
                let pct = cols
                    .get(10)
                    .and_then(|s| s.parse::<f64>().ok())
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| {
                        CoreError::Codec(format!(
                            "bedMethyl line {line_no}: invalid fraction_modified"
                        ))
                    })?;
                let k_u32 = cols
                    .get(11)
                    .and_then(|s| s.parse::<u32>().ok())
                    .filter(|&k| k <= cov_u32)
                    .unwrap_or_else(|| pct_to_count(cov_u32, pct));
                (chrom, pos_0based, strand, mod_kind, cov_u32, k_u32)
            } else {
                return Err(CoreError::Codec(format!(
                    "bedMethyl line {line_no}: expected 9-col pb-CpG-tools or >=11-col modkit \
                     bedMethyl, got {} columns",
                    cols.len()
                )));
            };

        if only_mod.is_some_and(|wanted| wanted != mod_kind) {
            continue;
        }
        validate_contig(chrom)?;
        let pos_0based = if opts.combine_strands && strand == "-" && raw_pos > 0 {
            raw_pos.saturating_sub(1)
        } else {
            raw_pos
        };
        by_kind
            .entry(mod_kind)
            .or_default()
            .entry(chrom.to_owned())
            .or_default()
            .push((pos_0based, valid_cov, mod_count));
    }

    let inferred_caller = match (saw_modkit, saw_pbcpg) {
        (true, false) => "modkit".to_owned(),
        (false, true) => "pb-CpG-tools".to_owned(),
        _ => String::new(),
    };

    let mut tracks = Vec::with_capacity(by_kind.len());
    for (mod_kind, raw_contigs) in by_kind {
        let mut contigs = BTreeMap::new();
        for (chrom, mut entries) in raw_contigs {
            entries.sort_unstable_by_key(|e| e.0);
            let mut merged: Vec<ParsedMethSite> = Vec::with_capacity(entries.len());
            let mut idx = 0_usize;
            while let Some(&(pos, mut n_sum, mut k_sum)) = entries.get(idx) {
                idx = idx.saturating_add(1);
                while let Some(&(next_pos, next_n, next_k)) = entries.get(idx) {
                    if next_pos != pos {
                        break;
                    }
                    n_sum = n_sum.saturating_add(next_n);
                    k_sum = k_sum.saturating_add(next_k);
                    idx = idx.saturating_add(1);
                }
                let valid_cov = u16::try_from(n_sum).unwrap_or(u16::MAX);
                if valid_cov < min_cov {
                    continue;
                }
                let mod_count = if n_sum > u32::from(u16::MAX) {
                    let scaled = (u64::from(k_sum).saturating_mul(u64::from(u16::MAX))
                        + u64::from(n_sum) / 2)
                        / u64::from(n_sum);
                    u16::try_from(scaled).unwrap_or(u16::MAX).min(valid_cov)
                } else {
                    u16::try_from(k_sum).unwrap_or(valid_cov).min(valid_cov)
                };
                let mod_bps = count_to_bps(valid_cov, mod_count);
                merged.push(ParsedMethSite {
                    pos_0based: pos,
                    valid_cov,
                    mod_count,
                    mod_bps,
                });
                matched_rows = matched_rows.saturating_add(1);
            }
            if !merged.is_empty() {
                contigs.insert(chrom, merged);
            }
        }
        if !contigs.is_empty() {
            tracks.push(ParsedMethTrack {
                subject_id,
                sample_name: sample_name.to_owned(),
                mod_kind,
                haplotype,
                contigs,
                inferred_caller: inferred_caller.clone(),
            });
        }
    }

    if matched_rows == 0 {
        return Err(CoreError::Codec(
            "bedMethyl input contained 0 matching CpG rows after filtering".to_owned(),
        ));
    }
    Ok(tracks)
}

type ParsedBedRow<'a> = (&'a str, u32, &'a str, MethModKind, u32, u32);

/// Parses 9-column `pb-CpG-tools` format:
/// `chrom start end mod_score haplotype cov mod_count unmod_count ...` (`5mC`).
fn parse_pbcpg_9col<'a>(
    cols: &[&'a str],
    line_no: usize,
) -> Result<Option<ParsedBedRow<'a>>, CoreError> {
    if cols.len() != 9 {
        return Ok(None);
    }
    let Some(pct) = cols
        .get(3)
        .and_then(|s| s.parse::<f64>().ok())
        .filter(|v| v.is_finite() && (0.0..=100.0).contains(v))
    else {
        return Ok(None);
    };
    let Some(cov_u32) = cols.get(5).and_then(|s| s.parse::<u32>().ok()) else {
        return Ok(None);
    };
    let chrom = cols.first().copied().unwrap_or_default();
    let pos_0based = cols
        .get(1)
        .and_then(|s| s.parse::<u32>().ok())
        .ok_or_else(|| CoreError::Codec(format!("pb-CpG-tools line {line_no}: invalid start")))?;
    let mod_count = cols
        .get(6)
        .and_then(|s| s.parse::<u32>().ok())
        .filter(|&k| k <= cov_u32)
        .unwrap_or_else(|| pct_to_count(cov_u32, pct));
    Ok(Some((
        chrom,
        pos_0based,
        ".",
        MethModKind::M5mC,
        cov_u32,
        mod_count,
    )))
}

fn pct_to_count(cov: u32, pct: f64) -> u32 {
    let k_f = (f64::from(cov) * (pct.clamp(0.0, 100.0) / 100.0)).round();
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "clamped and rounded within 0..=cov"
    )]
    let out = (k_f as u32).min(cov);
    out
}

fn count_to_bps(valid_cov: u16, mod_count: u16) -> u16 {
    if valid_cov == 0 {
        return 0;
    }
    let n = u64::from(valid_cov);
    let k = u64::from(mod_count.min(valid_cov));
    let bps = (k
        .saturating_mul(u64::from(MAX_MOD_BPS))
        .saturating_add(n / 2))
        / n;
    u16::try_from(bps).unwrap_or(MAX_MOD_BPS).min(MAX_MOD_BPS)
}
