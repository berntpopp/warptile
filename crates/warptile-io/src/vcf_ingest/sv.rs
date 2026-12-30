//! Symbolic structural variant (`<DEL>`, `<DUP>`, `<INV>`, `<CNV>`, `<INS>`) `AlleleUid`
//! construction, `BND` mate-contig case preservation, and spanning-deletion helpers.

use warptile_capsule::linear_spanning_deletion;
use warptile_core::wire::WireWriter;
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, ContigId, LocusAnchor, PloidyException,
    SpanningDeletionInterval, SubthresholdWitness, SvClaim, WINDOW_SIZE_BP, sha512t24u,
};

use super::record::ploidy_override;
use super::site::{PrecomputedAlt, SiteContext};

/// Minimum deleted base count (`ref_len - alt_len`) triggering a [`SpanningDeletionInterval`].
const SPANNING_DEL_MIN_BP: usize = 1;
/// Default maximum symbolic `<DEL>` span (`1 Mb`) that emits inferred `Fact::Star` intervals
/// across covered windows (`#86.2`). Larger symbolic `<DEL>`s still store the full `<DEL>` allele
/// with its true `END`/`symbolic_span`.
pub const DEFAULT_MAX_SPANNING_DEL_BP: u32 = 1_000_000;
/// Minimum length delta classifying a linear indel as a structural variant (`>= 50 bp`).
pub(super) const SV_MIN_BP: usize = 50;

/// Returns `true` if `alt` is a `GVCF` reference-block symbolic allele (`<NON_REF>` or `<*>`).
pub(super) fn is_gvcf_symbolic_alt(alt: &str) -> bool {
    alt == "<NON_REF>" || alt == "<*>"
}

/// Returns `true` if `alt` is a symbolic structural variant allele (`<DEL>`, `<DUP>`, `<INV>`,
/// `<CNV>`, `<INS>`, `<DUP:TANDEM>`, etc.).
pub(super) fn is_symbolic_sv_alt(alt: &str) -> bool {
    alt.starts_with('<') && alt.ends_with('>') && !is_gvcf_symbolic_alt(alt)
}

/// Normalizes a `VCF` `ALT` token to canonical bytes while preserving exact mate-contig name
/// casing inside `VCFv4.2`–`v4.5` breakend (`BND`) brackets (e.g., `g]chr1_Alt:100]` ->
/// `G]chr1_Alt:100]`).
#[must_use]
pub fn normalize_alt_bytes(alt_str: &str) -> Vec<u8> {
    if alt_str.starts_with('<') || alt_str == "*" {
        return alt_str.as_bytes().to_vec();
    }
    let bytes = alt_str.as_bytes();
    let first_bracket = bytes.iter().position(|&b| b == b'[' || b == b']');
    if let Some(b1) = first_bracket
        && let Some(rel_b2) = bytes
            .get(b1.saturating_add(1)..)
            .and_then(|rest| rest.iter().position(|&b| b == b'[' || b == b']'))
    {
        let b2 = b1.saturating_add(1).saturating_add(rel_b2);
        let mut out = Vec::with_capacity(bytes.len());
        if let Some(prefix) = bytes.get(..b1) {
            out.extend(prefix.iter().map(u8::to_ascii_uppercase));
        }
        if let Some(mate_locator) = bytes.get(b1..=b2) {
            out.extend_from_slice(mate_locator);
        }
        if let Some(suffix) = bytes.get(b2.saturating_add(1)..) {
            out.extend(suffix.iter().map(u8::to_ascii_uppercase));
        }
        return out;
    }
    bytes.to_ascii_uppercase()
}

/// What a `VCF` record says about a symbolic allele.
#[derive(Debug, Clone, Copy)]
#[allow(missing_docs, reason = "named as the fields of `INFO`")]
pub struct SymbolicSvInput<'a> {
    pub contig: ContigId,
    pub pos_0based: u32,
    pub ref_bases: &'a [u8],
    pub alt_str: &'a str,
    pub info_end: Option<u32>,
    pub info_svlen: Option<i32>,
    pub info_svtype: Option<&'a str>,
    pub info_svclaim: Option<SvClaim>,
}

/// Type of the event in capitals, and its length: negative for deletions, 0 if unknown.
fn type_and_length(sv: &SymbolicSvInput<'_>) -> (String, i32) {
    let raw_sym = sv
        .alt_str
        .strip_prefix('<')
        .and_then(|s| s.strip_suffix('>'))
        .unwrap_or(sv.alt_str);
    let svtype = sv
        .info_svtype
        .filter(|s| !s.is_empty())
        .unwrap_or(raw_sym)
        .to_ascii_uppercase();

    let is_del = svtype.starts_with("DEL") || raw_sym.eq_ignore_ascii_case("DEL");
    let is_ins = svtype.starts_with("INS") || raw_sym.eq_ignore_ascii_case("INS");

    let length_bp: i32 = if let Some(svlen) = sv.info_svlen {
        if is_del && svlen > 0 {
            svlen.saturating_neg()
        } else {
            svlen
        }
    } else if let Some(end_1based) = sv.info_end {
        let span = end_1based.saturating_sub(sv.pos_0based.saturating_add(1));
        let span_i32 = i32::try_from(span).unwrap_or(i32::MAX);
        if is_del {
            span_i32.saturating_neg()
        } else if is_ins {
            0
        } else {
            span_i32
        }
    } else {
        0
    };
    (svtype, length_bp)
}

/// Number of reference bases from `POS` to the end of a symbolic allele, by which the store tells
/// events of one type at the same position apart. An insertion has those of `REF`.
#[must_use]
pub fn symbolic_span(sv: &SymbolicSvInput<'_>) -> u32 {
    let (svtype, length_bp) = type_and_length(sv);
    let raw_sym = sv.alt_str.trim_start_matches('<').trim_end_matches('>');
    let is_ins = svtype.starts_with("INS") || raw_sym.eq_ignore_ascii_case("INS");
    let base_ref_len = u32::try_from(sv.ref_bases.len().max(1)).unwrap_or(1);
    if is_ins {
        base_ref_len
    } else if let Some(end_1based) = sv.info_end
        && end_1based > sv.pos_0based
    {
        end_1based.saturating_sub(sv.pos_0based)
    } else if length_bp != 0 {
        length_bp.unsigned_abs().saturating_add(1)
    } else {
        base_ref_len
    }
}

/// Builds `(LocusAnchor, AllelePayload::StructuralClaim, AlleleFlags)` for a symbolic SV so that
/// distinct event types, `END` coordinates, and `SVLEN` spans at the same `POS` always receive
/// distinct `AlleleUid`s and proper `IS_BOUNDARY_CROSSING` flags.
pub(super) fn build_symbolic_sv_allele(
    sv: &SymbolicSvInput<'_>,
) -> (LocusAnchor, AllelePayload, AlleleFlags) {
    let (svtype, length_bp) = type_and_length(sv);
    let ref_len = symbolic_span(sv);

    let claim = sv.info_svclaim.unwrap_or_else(|| default_sv_claim(&svtype));
    let sv_cluster_id = compute_sv_cluster_id(
        sv.contig,
        sv.pos_0based,
        ref_len,
        &svtype,
        sv.alt_str,
        sv.info_end,
        length_bp,
    );

    let anchor = LocusAnchor::Linear {
        contig: sv.contig,
        pos_0based: sv.pos_0based,
        ref_len,
    };
    let payload = AllelePayload::StructuralClaim {
        claim,
        sv_cluster_id,
        length_bp,
    };
    let mut flags = AlleleFlags::IS_SV;
    let end_incl = sv.pos_0based.saturating_add(ref_len.saturating_sub(1));
    if (sv.pos_0based / WINDOW_SIZE_BP) != (end_incl / WINDOW_SIZE_BP) {
        flags |= AlleleFlags::IS_BOUNDARY_CROSSING;
    }
    (anchor, payload, flags)
}

pub(crate) fn compute_linear_allele_flags(
    pos_0based: u32,
    ref_bases: &[u8],
    alt_bases: &[u8],
    alt_str: &str,
) -> AlleleFlags {
    let mut flags = AlleleFlags::empty();
    if alt_str == "*" {
        flags |= AlleleFlags::IS_SPANNING_DEL_STAR;
    } else if alt_str.starts_with('<') || alt_str.contains(['[', ']']) {
        flags |= AlleleFlags::IS_SV;
    } else if ref_bases.len() == 1 && alt_bases.len() == 1 {
        flags |= AlleleFlags::IS_SNV;
    } else if ref_bases.len().abs_diff(alt_bases.len()) >= SV_MIN_BP {
        flags |= AlleleFlags::IS_SV;
    }
    let ref_len = u32::try_from(ref_bases.len()).unwrap_or(u32::MAX);
    let end_incl = pos_0based.saturating_add(ref_len.saturating_sub(1));
    if (pos_0based / WINDOW_SIZE_BP) != (end_incl / WINDOW_SIZE_BP) {
        flags |= AlleleFlags::IS_BOUNDARY_CROSSING;
    }
    flags
}

pub(super) fn compute_vaf_bps(ad_alt: u32, dp: u32) -> u16 {
    let vaf_bps_u64 = if dp > 0 {
        (u64::from(ad_alt).saturating_mul(10_000) / u64::from(dp)).min(u64::from(u16::MAX))
    } else {
        0
    };
    u16::try_from(vaf_bps_u64).unwrap_or(u16::MAX)
}

pub(super) fn build_witness(
    allele_uid: AlleleUid,
    contig: ContigId,
    pos_0based: u32,
    ad_alt: u32,
    dp: u32,
    min_witness_ad: u16,
) -> Option<SubthresholdWitness> {
    let ad_u16 = u16::try_from(ad_alt).unwrap_or(u16::MAX);
    let dp_u16 = u16::try_from(dp).unwrap_or(u16::MAX);
    let vaf_bps = compute_vaf_bps(ad_alt, dp);
    SubthresholdWitness::qualifies_with_min_ad(ad_u16, vaf_bps, min_witness_ad).then_some(
        SubthresholdWitness {
            allele_uid,
            contig,
            pos_0based,
            ad_alt: ad_u16,
            dp: dp_u16,
            vaf_bps,
        },
    )
}

/// `called` as [`SpanningDeletionInterval::called_ploidy`]. Unsupported ploidies are reported where
/// the genotype itself is stored.
pub(super) fn called_ploidy(site: &SiteContext, called: u8) -> Option<u8> {
    let exception = ploidy_override(site, called).ok().flatten();
    exception.map(PloidyException::copy_count)
}

/// Spanning deletion implied by a called deletion allele (linear or symbolic `<DEL>`). `called` is
/// the number of alleles the genotype calls.
pub(super) fn compute_spanning_deletion(
    site: &SiteContext,
    alt: &PrecomputedAlt,
    is_hom: bool,
    called: u8,
) -> Option<SpanningDeletionInterval> {
    let called_ploidy = called_ploidy(site, called);
    let alt_str = alt.alt_str.as_str();
    let start = site.pos_0based.saturating_add(1);
    if alt_str.eq_ignore_ascii_case("<DEL>") || alt_str.starts_with("<DEL:") {
        let del_bp = site
            .svlen(alt.alt_idx_1based)
            .filter(|&len| len != 0)
            .map(i32::unsigned_abs)
            .or_else(|| site.info_end.and_then(|end| end.checked_sub(start)))?;
        if usize::try_from(del_bp).unwrap_or(usize::MAX) < SPANNING_DEL_MIN_BP
            || del_bp > site.max_spanning_del_bp
        {
            return None;
        }
        return Some(SpanningDeletionInterval {
            contig: site.contig,
            start_0based: start,
            end_0based_excl: start.saturating_add(del_bp),
            is_hom,
            origin_allele: alt.allele_uid,
            called_ploidy,
        });
    }
    if alt_str.starts_with('<') || alt_str == "*" || alt_str.contains(['[', ']']) {
        return None;
    }
    let AllelePayload::LinearAlt {
        ref_bases,
        alt_bases,
    } = &alt.payload
    else {
        return None;
    };
    linear_spanning_deletion(
        site.contig,
        alt.pos_0based,
        ref_bases,
        alt_bases,
        is_hom,
        alt.allele_uid,
    )
    .map(|span| SpanningDeletionInterval {
        called_ploidy,
        ..span
    })
}

fn default_sv_claim(svtype_upper: &str) -> SvClaim {
    if svtype_upper.starts_with("CNV") {
        SvClaim::Abundance
    } else if svtype_upper.starts_with("INV")
        || svtype_upper.starts_with("INS")
        || svtype_upper.starts_with("BND")
    {
        SvClaim::Junction
    } else {
        SvClaim::AbundanceAndJunction
    }
}

fn compute_sv_cluster_id(
    contig: ContigId,
    pos_0based: u32,
    ref_len: u32,
    svtype_upper: &str,
    alt_str: &str,
    info_end: Option<u32>,
    length_bp: i32,
) -> u64 {
    let mut w = WireWriter::with_capacity(64);
    w.write_u16(contig.0);
    w.write_u32(pos_0based);
    w.write_u32(ref_len);
    w.write_u32(info_end.unwrap_or(0));
    w.write_i32(length_bp);
    w.write_varint_u64(u64::try_from(svtype_upper.len()).unwrap_or(0));
    w.write_raw(svtype_upper.as_bytes());
    w.write_varint_u64(u64::try_from(alt_str.len()).unwrap_or(0));
    w.write_raw(alt_str.as_bytes());
    let digest = sha512t24u(w.as_slice());
    let arr: [u8; 8] = digest
        .get(..8)
        .and_then(|s| s.try_into().ok())
        .unwrap_or([0_u8; 8]);
    u64::from_le_bytes(arr)
}
