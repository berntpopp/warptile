//! Open-standards pangenome & GA4GH VRS `sha512t24u` allele identity.

use base64::Engine as _;
use base64::engine::general_purpose::URL_SAFE_NO_PAD;
use bitflags::bitflags;
use serde::{Deserialize, Serialize};
use sha2::{Digest as _, Sha512};

use crate::error::CoreError;
use crate::ids::ContigId;
use crate::wire::{WireCursor, WireWriter};

/// Computes the GA4GH VRS `sha512t24u` 24-byte truncated SHA-512 digest.
#[must_use]
pub fn sha512t24u(bytes: &[u8]) -> [u8; 24] {
    let digest = Sha512::digest(bytes);
    let mut out = [0_u8; 24];
    if let Some(prefix) = digest.get(..24) {
        out.copy_from_slice(prefix);
    }
    out
}

/// Encodes [`sha512t24u`] as URL-safe unpadded Base64 (32 ASCII characters).
#[must_use]
pub fn sha512t24u_b64url(bytes: &[u8]) -> String {
    URL_SAFE_NO_PAD.encode(sha512t24u(bytes))
}

/// Applies Tan et al. (2015) parsimony normalization (shared suffix trim + shared prefix trim)
/// to a linear `(pos_0based, ref_bases, alt_bases)` allele without requiring a full reference
/// FASTA. Preserves at least one anchor base for indels and returns uppercase bytes.
///
/// Breakends (`G]chr2:7]`, `G.`, `.G`) are returned as they are: their brackets and mate contig are
/// not sequence, and trimming `POS` would move the breakpoint.
#[must_use]
pub fn normalize_linear_allele(
    pos_0based: u32,
    ref_bases: &[u8],
    alt_bases: &[u8],
) -> (u32, Vec<u8>, Vec<u8>) {
    if alt_bases.iter().any(|b| matches!(b, b'[' | b']' | b'.')) {
        return (
            pos_0based,
            ref_bases.to_ascii_uppercase(),
            alt_bases.to_vec(),
        );
    }
    let mut r: Vec<u8> = ref_bases.iter().map(u8::to_ascii_uppercase).collect();
    let mut a: Vec<u8> = alt_bases.iter().map(u8::to_ascii_uppercase).collect();
    if r.is_empty() || a.is_empty() || a == b"*" || a.first() == Some(&b'<') {
        return (pos_0based, r, a);
    }
    let mut pos = pos_0based;
    // Trim matching suffix while keeping at least 1 base in both REF and ALT.
    while r.len() > 1 && a.len() > 1 && r.last() == a.last() {
        r.pop();
        a.pop();
    }
    // Trim matching prefix while keeping at least 1 base in both REF and ALT.
    let mut lead: usize = 0;
    while r.len().saturating_sub(lead) > 1
        && a.len().saturating_sub(lead) > 1
        && r.get(lead) == a.get(lead)
    {
        lead = lead.saturating_add(1);
    }
    if lead > 0 {
        let shift = u32::try_from(lead).unwrap_or(u32::MAX);
        pos = pos.saturating_add(shift);
        r.drain(..lead);
        a.drain(..lead);
    }
    (pos, r, a)
}

/// 24-byte digest identifying a `seqcol` linear reference or `pggname` pangenome graph.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct CoordSystemDigest(pub [u8; 24]);

impl CoordSystemDigest {
    /// Computes a digest from a canonical coordinate-system descriptor string.
    #[must_use]
    pub fn from_descriptor(descriptor: &str) -> Self {
        Self(sha512t24u(descriptor.as_bytes()))
    }
}

/// One oriented node step inside a `rGFA`/`GBZ` graph walk.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct OrientedNodeStep {
    /// Pangenome segment/node identifier.
    pub node_id: u64,
    /// `false` for forward (`>`/`+`), `true` for reverse complement (`<`/`-`).
    pub reverse: bool,
}

/// Structural-variant claim semantics (`VCFv4.5` `SVCLAIM`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum SvClaim {
    /// Copy-number / read-depth abundance evidence.
    Abundance = 1,
    /// Split-read / breakpoint junction evidence.
    Junction = 2,
    /// Combined abundance and junction evidence.
    AbundanceAndJunction = 3,
}

/// Anchor locating a linear site, graph snarl, or repeat region.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum LocusAnchor {
    /// Linear genomic reference locus.
    Linear {
        /// Contig identifier.
        contig: ContigId,
        /// Zero-based inclusive start coordinate.
        pos_0based: u32,
        /// Reference span length in base pairs.
        ref_len: u32,
    },
    /// Pangenome `rGFA`/`GBZ` snarl boundary pair.
    GraphSnarl {
        /// Start boundary node ID.
        start_node_id: u64,
        /// Start boundary orientation (`true` = reverse).
        start_orient_rev: bool,
        /// End boundary node ID.
        end_node_id: u64,
        /// End boundary orientation (`true` = reverse).
        end_orient_rev: bool,
    },
    /// Region-anchored tandem repeat / VNTR / `PGx` / HLA locus.
    RegionRepeat {
        /// Contig identifier.
        contig: ContigId,
        /// Zero-based inclusive start coordinate.
        start_0based: u32,
        /// Zero-based exclusive end coordinate.
        end_0based: u32,
        /// Truncated digest identifying the canonical repeat motif or locus name.
        motif_digest: [u8; 8],
    },
}

impl LocusAnchor {
    /// Encodes a deterministic 16-byte big-endian sort key for locus ordering.
    #[must_use]
    pub fn sort_key(&self) -> [u8; 16] {
        let mut key = [0_u8; 16];
        let bytes = match self {
            Self::Linear {
                contig,
                pos_0based,
                ref_len,
            } => {
                let mut tmp = [0_u8; 16];
                write_be_u8(&mut tmp, 0, 1);
                write_be_u16(&mut tmp, 1, contig.0);
                write_be_u32(&mut tmp, 4, *pos_0based);
                write_be_u32(&mut tmp, 8, *ref_len);
                tmp
            }
            Self::GraphSnarl {
                start_node_id,
                start_orient_rev,
                end_node_id,
                end_orient_rev,
            } => {
                let mut tmp = [0_u8; 16];
                write_be_u8(&mut tmp, 0, 2);
                let flags = u8::from(*start_orient_rev) | (u8::from(*end_orient_rev) << 1);
                write_be_u8(&mut tmp, 1, flags);
                write_be_u64(&mut tmp, 2, *start_node_id);
                let end_fold = u32::try_from(*end_node_id & 0xFFFF_FFFF).unwrap_or(0);
                write_be_u32(&mut tmp, 10, end_fold);
                tmp
            }
            Self::RegionRepeat {
                contig,
                start_0based,
                end_0based,
                motif_digest,
            } => {
                let mut tmp = [0_u8; 16];
                write_be_u8(&mut tmp, 0, 3);
                write_be_u16(&mut tmp, 1, contig.0);
                write_be_u32(&mut tmp, 3, *start_0based);
                write_be_u32(&mut tmp, 7, *end_0based);
                if let (Some(dst), Some(src)) = (tmp.get_mut(11..16), motif_digest.get(..5)) {
                    dst.copy_from_slice(src);
                }
                tmp
            }
        };
        key.copy_from_slice(&bytes);
        key
    }
}

/// Canonical payload variants unified under [`AlleleUid`].
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum AllelePayload {
    /// Linear VCF REF/ALT allele (including `*` spanning deletion and symbolic alleles).
    LinearAlt {
        /// Reference bases (uppercase ASCII).
        ref_bases: Vec<u8>,
        /// Alternate bases (uppercase ASCII or symbolic token).
        alt_bases: Vec<u8>,
    },
    /// Oriented `rGFA`/`GBZ` walk across existing pangenome nodes.
    GraphWalk {
        /// Ordered oriented node steps.
        steps: Vec<OrientedNodeStep>,
    },
    /// Content-addressed novel *de novo* assembly sequence (avoids graph node splitting).
    NovelAssemblySeq {
        /// `sha512t24u` digest of the full novel sequence.
        seq_vrs_digest: [u8; 24],
        /// Full sequence length in base pairs.
        length_bp: u32,
        /// Optional inline prefix preview for diagnostics.
        inline_preview: Vec<u8>,
    },
    /// Structural variant claim linked to an `sv_cluster_id`.
    StructuralClaim {
        /// Evidence claim type (`VCFv4.5` `SVCLAIM`).
        claim: SvClaim,
        /// Canonical cluster identifier grouping redundant SV representations.
        sv_cluster_id: u64,
        /// Signed event length in base pairs (negative for deletions).
        length_bp: i32,
    },
    /// Region-anchored repeat-unit-relative VNTR / `PGx` / HLA diplotype.
    RepeatDiplotype {
        /// Repeat unit copy counts for each haplotype.
        repeat_unit_counts: Vec<u16>,
        /// Optional star-allele or HLA field label (e.g., `"*1/*4"`).
        star_allele_tag: Option<String>,
    },
}

bitflags! {
    /// Metadata flags describing an allele's structural and phase properties.
    #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
    pub struct AlleleFlags: u16 {
        /// Part of a cis multi-nucleotide variant haplotype.
        const HAS_CIS_MNV         = 1 << 0;
        /// Represents the spanning deletion `*` symbolic allele.
        const IS_SPANNING_DEL_STAR = 1 << 1;
        /// Multi-base allele crosses a `64 kb` window boundary.
        const IS_BOUNDARY_CROSSING = 1 << 2;
        /// Simple single-nucleotide substitution (`ref_len == 1 && alt_len == 1`).
        const IS_SNV              = 1 << 3;
        /// Structural variant (`>= 50 bp` or `StructuralClaim`).
        const IS_SV               = 1 << 4;
        /// Pangenome graph walk allele.
        const IS_GRAPH_WALK       = 1 << 5;
        /// Content-addressed novel assembly sequence.
        const IS_NOVEL_SEQ        = 1 << 6;
    }
}

/// Fixed 64-byte universal allele identifier across linear, graph, SV, and repeat domains.
///
/// Layout: `coord_system (24 B) | anchor_sort_key (16 B) | vrs_digest (24 B)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct AlleleUid {
    /// `seqcol` or `pggname` coordinate-system digest.
    pub coord_system: CoordSystemDigest,
    /// Deterministic 16-byte locus ordering key.
    pub anchor_sort_key: [u8; 16],
    /// GA4GH VRS `sha512t24u` digest of `(coord_system, anchor, payload)`.
    pub vrs_digest: [u8; 24],
}

impl AlleleUid {
    /// Fixed serialized size in bytes.
    pub const WIRE_LEN: usize = 64;

    /// Deterministically computes an [`AlleleUid`] from coordinate system, anchor, and payload.
    #[must_use]
    pub fn compute(
        coord_system: CoordSystemDigest,
        anchor: &LocusAnchor,
        payload: &AllelePayload,
    ) -> Self {
        if let (
            LocusAnchor::Linear {
                contig,
                pos_0based,
                ref_len,
            },
            AllelePayload::LinearAlt {
                ref_bases,
                alt_bases,
            },
        ) = (anchor, payload)
            && usize::try_from(*ref_len).ok() == Some(ref_bases.len())
        {
            return Self::compute_linear(coord_system, *contig, *pos_0based, ref_bases, alt_bases);
        }
        let mut w = WireWriter::with_capacity(128);
        w.write_raw(&coord_system.0);
        encode_anchor_for_hash(&mut w, anchor);
        encode_payload_for_hash(&mut w, payload);
        Self {
            coord_system,
            anchor_sort_key: anchor.sort_key(),
            vrs_digest: sha512t24u(w.as_slice()),
        }
    }

    /// Same as [`Self::compute`] for a [`LocusAnchor::Linear`] spanning `ref_bases` and an
    /// [`AllelePayload::LinearAlt`], without building either.
    #[must_use]
    pub fn compute_linear(
        coord_system: CoordSystemDigest,
        contig: ContigId,
        pos_0based: u32,
        ref_bases: &[u8],
        alt_bases: &[u8],
    ) -> Self {
        let ref_len = u32::try_from(ref_bases.len()).unwrap_or(u32::MAX);
        let anchor = LocusAnchor::Linear {
            contig,
            pos_0based,
            ref_len,
        };
        // Zero-allocation stack path for SNVs and short indels (<= 58 total bases).
        if ref_bases.len() < 128
            && alt_bases.len() < 128
            && ref_bases.len().saturating_add(alt_bases.len()) <= 58
        {
            let mut buf = [0_u8; 96];
            let mut pos = 0_usize;
            let mut push = |src: &[u8]| {
                let end = pos.saturating_add(src.len());
                if let Some(dst) = buf.get_mut(pos..end) {
                    dst.copy_from_slice(src);
                }
                pos = end;
            };
            push(&coord_system.0);
            push(&[1]);
            push(&contig.0.to_le_bytes());
            push(&pos_0based.to_le_bytes());
            push(&ref_len.to_le_bytes());
            push(&[1, u8::try_from(ref_bases.len()).unwrap_or(0)]);
            push(ref_bases);
            push(&[u8::try_from(alt_bases.len()).unwrap_or(0)]);
            push(alt_bases);
            let slice = buf.get(..pos).unwrap_or_default();
            return Self {
                coord_system,
                anchor_sort_key: anchor.sort_key(),
                vrs_digest: sha512t24u(slice),
            };
        }
        let mut w = WireWriter::with_capacity(64);
        w.write_raw(&coord_system.0);
        encode_anchor_for_hash(&mut w, &anchor);
        encode_linear_alt_for_hash(&mut w, ref_bases, alt_bases);
        Self {
            coord_system,
            anchor_sort_key: anchor.sort_key(),
            vrs_digest: sha512t24u(w.as_slice()),
        }
    }

    /// Serializes this identifier into exactly 64 bytes.
    #[must_use]
    pub fn to_bytes(self) -> [u8; Self::WIRE_LEN] {
        let mut out = [0_u8; Self::WIRE_LEN];
        if let Some(s) = out.get_mut(0..24) {
            s.copy_from_slice(&self.coord_system.0);
        }
        if let Some(s) = out.get_mut(24..40) {
            s.copy_from_slice(&self.anchor_sort_key);
        }
        if let Some(s) = out.get_mut(40..64) {
            s.copy_from_slice(&self.vrs_digest);
        }
        out
    }

    /// Parses an [`AlleleUid`] from exactly 64 bytes.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] if decoding fails.
    pub fn from_bytes(bytes: [u8; Self::WIRE_LEN]) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(&bytes);
        let coord = cur.read_array::<24>()?;
        let anchor_sort_key = cur.read_array::<16>()?;
        let vrs_digest = cur.read_array::<24>()?;
        Ok(Self {
            coord_system: CoordSystemDigest(coord),
            anchor_sort_key,
            vrs_digest,
        })
    }
}

fn encode_anchor_for_hash(w: &mut WireWriter, anchor: &LocusAnchor) {
    match anchor {
        LocusAnchor::Linear {
            contig,
            pos_0based,
            ref_len,
        } => {
            w.write_u8(1);
            w.write_u16(contig.0);
            w.write_u32(*pos_0based);
            w.write_u32(*ref_len);
        }
        LocusAnchor::GraphSnarl {
            start_node_id,
            start_orient_rev,
            end_node_id,
            end_orient_rev,
        } => {
            w.write_u8(2);
            w.write_u64(*start_node_id);
            w.write_u8(u8::from(*start_orient_rev));
            w.write_u64(*end_node_id);
            w.write_u8(u8::from(*end_orient_rev));
        }
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            end_0based,
            motif_digest,
        } => {
            w.write_u8(3);
            w.write_u16(contig.0);
            w.write_u32(*start_0based);
            w.write_u32(*end_0based);
            w.write_raw(motif_digest);
        }
    }
}

fn encode_linear_alt_for_hash(w: &mut WireWriter, ref_bases: &[u8], alt_bases: &[u8]) {
    w.write_u8(1);
    w.write_varint_u64(u64::try_from(ref_bases.len()).unwrap_or(u64::MAX));
    w.write_raw(ref_bases);
    w.write_varint_u64(u64::try_from(alt_bases.len()).unwrap_or(u64::MAX));
    w.write_raw(alt_bases);
}

fn encode_payload_for_hash(w: &mut WireWriter, payload: &AllelePayload) {
    match payload {
        AllelePayload::LinearAlt {
            ref_bases,
            alt_bases,
        } => encode_linear_alt_for_hash(w, ref_bases, alt_bases),
        AllelePayload::GraphWalk { steps } => {
            w.write_u8(2);
            w.write_varint_u64(u64::try_from(steps.len()).unwrap_or(u64::MAX));
            for step in steps {
                w.write_u64(step.node_id);
                w.write_u8(u8::from(step.reverse));
            }
        }
        AllelePayload::NovelAssemblySeq {
            seq_vrs_digest,
            length_bp,
            ..
        } => {
            w.write_u8(3);
            w.write_raw(seq_vrs_digest);
            w.write_u32(*length_bp);
        }
        AllelePayload::StructuralClaim {
            claim,
            sv_cluster_id,
            length_bp,
        } => {
            w.write_u8(4);
            w.write_u8(*claim as u8);
            w.write_u64(*sv_cluster_id);
            w.write_i32(*length_bp);
        }
        AllelePayload::RepeatDiplotype {
            repeat_unit_counts,
            star_allele_tag,
        } => {
            w.write_u8(5);
            w.write_varint_u64(u64::try_from(repeat_unit_counts.len()).unwrap_or(u64::MAX));
            for &count in repeat_unit_counts {
                w.write_u16(count);
            }
            if let Some(tag) = star_allele_tag {
                w.write_u8(1);
                w.write_varint_u64(u64::try_from(tag.len()).unwrap_or(u64::MAX));
                w.write_raw(tag.as_bytes());
            } else {
                w.write_u8(0);
            }
        }
    }
}

fn write_be_u8(buf: &mut [u8; 16], offset: usize, val: u8) {
    if let Some(slot) = buf.get_mut(offset) {
        *slot = val;
    }
}

fn write_be_u16(buf: &mut [u8; 16], offset: usize, val: u16) {
    if let Some(dst) = buf.get_mut(offset..offset.saturating_add(2)) {
        dst.copy_from_slice(&val.to_be_bytes());
    }
}

fn write_be_u32(buf: &mut [u8; 16], offset: usize, val: u32) {
    if let Some(dst) = buf.get_mut(offset..offset.saturating_add(4)) {
        dst.copy_from_slice(&val.to_be_bytes());
    }
}

fn write_be_u64(buf: &mut [u8; 16], offset: usize, val: u64) {
    if let Some(dst) = buf.get_mut(offset..offset.saturating_add(8)) {
        dst.copy_from_slice(&val.to_be_bytes());
    }
}
