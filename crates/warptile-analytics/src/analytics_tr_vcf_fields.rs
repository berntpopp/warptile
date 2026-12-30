//! Helper parsers for `tralala` / `TRGT` / `ExpansionHunter` / `GangSTR` VCF fields.

use super::canonical_motif;

const MAX_BPS: u16 = 10_000;

pub(super) fn resolve_allele_bp_and_counts(
    bp_opt: Option<u32>,
    repcn_opt: Option<u32>,
    mc_opt: Option<Vec<u32>>,
    gt_bp_opt: Option<u32>,
    motifs: &[String],
    motif_bp: u32,
) -> (Option<u32>, Vec<u32>) {
    if let Some(bp) = bp_opt {
        let counts = if motifs.len() == 1 {
            if let Some(u) = repcn_opt {
                vec![u]
            } else if let Some(mc) = mc_opt {
                mc
            } else {
                vec![bp / motif_bp]
            }
        } else if let Some(mc) = mc_opt
            && mc.len() == motifs.len()
        {
            mc
        } else {
            Vec::new()
        };
        return (Some(bp), counts);
    }
    if let Some(u) = repcn_opt {
        let counts = if motifs.len() == 1 {
            vec![u]
        } else if let Some(mc) = mc_opt
            && mc.len() == motifs.len()
        {
            mc
        } else {
            Vec::new()
        };
        return (Some(u.saturating_mul(motif_bp)), counts);
    }
    if let Some(counts) = mc_opt {
        let bp = counts
            .iter()
            .zip(motifs.iter())
            .map(|(&c, m)| c.saturating_mul(u32::try_from(m.len().max(1)).unwrap_or(1)))
            .fold(0_u32, u32::saturating_add);
        let bp = if bp > 0 {
            bp
        } else {
            counts
                .first()
                .copied()
                .unwrap_or(0)
                .saturating_mul(motif_bp)
        };
        return (Some(bp), counts);
    }
    if let Some(bp) = gt_bp_opt {
        let counts = if motifs.len() == 1 {
            vec![bp / motif_bp]
        } else {
            Vec::new()
        };
        return (Some(bp), counts);
    }
    (None, Vec::new())
}

pub(super) fn has_vcf_padding_base(ref_seq: &str, alt_col: &str, motifs: &[String]) -> bool {
    if ref_seq.len() <= 1 || alt_col.starts_with('<') {
        return false;
    }
    let Some(first_ref) = ref_seq.as_bytes().first().copied() else {
        return false;
    };
    let rest_ref = ref_seq.get(1..).unwrap_or_default();
    let alt_matches_anchor = alt_col
        .split(',')
        .all(|a| a.as_bytes().first().copied() == Some(first_ref));
    if !alt_matches_anchor {
        return false;
    }
    let starts_with_motif = |s: &str| {
        motifs
            .iter()
            .any(|m| !m.is_empty() && m != "N" && s.starts_with(m.as_str()))
    };
    !starts_with_motif(ref_seq) && starts_with_motif(rest_ref)
}

pub(super) fn gt_has_alt(gt: &str) -> bool {
    gt.split(['/', '|'])
        .any(|tok| tok.parse::<u32>().is_ok_and(|a| a > 0))
}

pub(super) fn is_pass_filter(raw: &str) -> bool {
    let t = raw.trim();
    t.is_empty() || t == "." || t.eq_ignore_ascii_case("PASS")
}

pub(super) fn contains_filter_token(raw: &str, needle: &str) -> bool {
    raw.split([';', ','])
        .any(|tok| tok.trim().eq_ignore_ascii_case(needle))
}

pub(super) fn info_has_flag(info: &str, flag: &str) -> bool {
    info.split(';').any(|item| item == flag)
}

pub(super) fn detects_motif_switch(rus: &str, ref_motifs: &[String]) -> bool {
    let primary_canon = ref_motifs
        .first()
        .map(|m| canonical_motif(m))
        .unwrap_or_default();
    if primary_canon.is_empty() || primary_canon == "N" {
        return false;
    }
    let mut found_dna = false;
    let mut any_non_primary = false;
    for tok in rus.split(|c: char| !c.is_ascii_alphabetic()) {
        if tok.len() >= 2
            && tok
                .bytes()
                .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
        {
            found_dna = true;
            if canonical_motif(tok) != primary_canon {
                any_non_primary = true;
            }
        }
    }
    found_dna && any_non_primary
}

pub(super) fn build_tralala_meta(
    filter_col: &str,
    ft_opt: Option<&str>,
    class_opt: Option<&str>,
    rus_opt: Option<&str>,
) -> String {
    let mut parts: Vec<String> = Vec::new();
    if !is_pass_filter(filter_col) {
        parts.push(format!("FILTER={filter_col}"));
    }
    if let Some(ft) = ft_opt
        && !is_pass_filter(ft)
    {
        parts.push(format!("FT={ft}"));
    }
    if let Some(cls) = class_opt {
        parts.push(format!("CLASS={cls}"));
    }
    if let Some(rus) = rus_opt {
        parts.push(format!("RUS={rus}"));
    }
    parts.join(";")
}

pub(super) fn info_value<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    info.split(';').find_map(|item| {
        let (k, v) = item.split_once('=')?;
        (k == key).then_some(v)
    })
}

pub(super) fn parse_u32_opt_pair(raw: &str) -> Vec<Option<u32>> {
    raw.split([',', '/', '|'])
        .map(|tok| tok.parse::<u32>().ok())
        .collect()
}

pub(super) fn parse_repcn_opt_pair(raw: &str) -> Vec<Option<u32>> {
    raw.split([',', '/', '|'])
        .map(parse_u32_or_rounded_f64)
        .collect()
}

fn parse_u32_or_rounded_f64(tok: &str) -> Option<u32> {
    let t = tok.trim();
    if t.is_empty() || t == "." {
        return None;
    }
    if let Ok(v) = t.parse::<u32>() {
        return Some(v);
    }
    let f = t
        .parse::<f64>()
        .ok()
        .filter(|v| v.is_finite() && *v >= 0.0)?;
    let r = f.round();
    if r <= f64::from(u32::MAX) {
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "checked finite and within 0..=u32::MAX"
        )]
        Some(r as u32)
    } else {
        None
    }
}

/// Parses `FORMAT/REPCI` pairs like `29-31/46-50` or `29-31,46-50` into `(ci_lo, ci_hi)`.
pub(super) fn parse_repci_opt_pair(raw: &str) -> Vec<Option<(u32, u32)>> {
    raw.split([',', '/', '|'])
        .map(|tok| {
            let trimmed = tok.trim();
            if trimmed.is_empty() || trimmed == "." {
                return None;
            }
            let (lo_s, hi_s) = trimmed.split_once('-')?;
            let lo = parse_u32_or_rounded_f64(lo_s)?;
            let hi = parse_u32_or_rounded_f64(hi_s)?;
            Some((lo.min(hi), lo.max(hi)))
        })
        .collect()
}

/// Parses `FORMAT/MC` preserving missing alleles (`None`) and per-motif counts (`30_10` -> `vec![30, 10]`).
pub(super) fn parse_mc_opt_pair(raw: &str) -> Vec<Option<Vec<u32>>> {
    raw.split([',', '/', '|'])
        .map(|tok| {
            let trimmed = tok.trim();
            if trimmed.is_empty() || trimmed == "." {
                return None;
            }
            let parts: Option<Vec<u32>> = trimmed
                .split('_')
                .map(|sub| sub.parse::<u32>().ok())
                .collect();
            parts.filter(|v| !v.is_empty())
        })
        .collect()
}

pub(super) fn parse_u16_opt_pair(raw: &str) -> Vec<Option<u16>> {
    raw.split([',', '/', '|'])
        .map(|tok| tok.parse::<u16>().ok())
        .collect()
}

pub(super) fn parse_bps_pair(raw: &str) -> Vec<Option<u16>> {
    raw.split([',', '/', '|'])
        .map(|tok| {
            let val = tok.parse::<f64>().ok().filter(|v| v.is_finite())?;
            let clamped = val.clamp(0.0, 1.0);
            let scaled = (clamped * f64::from(MAX_BPS)).round();
            if scaled >= 0.0 && scaled <= f64::from(MAX_BPS) {
                #[expect(
                    clippy::cast_possible_truncation,
                    clippy::cast_sign_loss,
                    reason = "clamped and rounded within 0..=10000"
                )]
                Some(scaled as u16)
            } else {
                None
            }
        })
        .collect()
}

pub(super) fn allele_lengths_from_ref_alt(ref_seq: &str, alt_col: &str, motif_bp: u32) -> Vec<u32> {
    let mut lens = vec![u32::try_from(ref_seq.len()).unwrap_or(0)];
    for alt in alt_col.split(',') {
        if let Some(inner) = alt.strip_prefix("<STR").and_then(|s| s.strip_suffix('>'))
            && let Ok(units) = inner.parse::<u32>()
        {
            lens.push(units.saturating_mul(motif_bp));
        } else {
            lens.push(u32::try_from(alt.len()).unwrap_or(0));
        }
    }
    lens
}

pub(super) fn parse_gt_opt_lengths(gt: &str, allele_lens: &[u32]) -> Vec<Option<u32>> {
    gt.split(['/', '|'])
        .map(|tok| {
            let idx = tok.parse::<usize>().ok()?;
            allele_lens.get(idx).copied()
        })
        .collect()
}
