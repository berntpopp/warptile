//! Compact per-window Roaring Panel of Normals (`PoN`, `WPON\x01`) artifact builder and filter.
//!
//! Aggregates recurrent technical artifacts observed across $N$ normal callsets ($\ge k$ normals
//! and exceeding normal VAF / alt-read thresholds) into:
//! - an exact `BTreeSet<AlleleUid>` for allele-specific observations (so two normals carrying
//!   `A>G` at a locus NEVER mask a true somatic `A>T` mutation at the same coordinate), and
//! - compact per-window Roaring position bitmaps populated ONLY for position-only observations
//!   where `allele_uid` is `None`.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_codec::{Portable, RoaringBitmap as Bitmap};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AllelePayload, AlleleUid, ContigId, CoordSystemDigest, CoreError, GlobalSubjectId, LocusAnchor,
    WindowId, normalize_linear_allele,
};

/// Binary magic header for serialized [`PanelOfNormals`] blobs (`WPON\x01`).
pub const MAGIC_PON_V1: [u8; 8] = *b"WPON\x01\x00\x00\x00";

/// Computes a deterministic canonical [`AlleleUid`] from `(contig, pos_0based, ref_bases,
/// alt_bases)` for allele-exact `PoN` matching when callers omit an explicit binary `AlleleUid`.
#[must_use]
pub fn canonical_pon_allele_uid(
    contig: ContigId,
    pos_0based: u32,
    ref_bases: &str,
    alt_bases: &str,
) -> AlleleUid {
    let ref_u = ref_bases.trim().to_ascii_uppercase();
    let alt_u = alt_bases.trim().to_ascii_uppercase();
    let (norm_pos, norm_ref, norm_alt) =
        normalize_linear_allele(pos_0based, ref_u.as_bytes(), alt_u.as_bytes());
    let ref_len = u32::try_from(norm_ref.len()).unwrap_or(1);
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based: norm_pos,
        ref_len,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: norm_ref,
        alt_bases: norm_alt,
    };
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38"),
        &anchor,
        &payload,
    )
}

/// One normal-sample observation at a candidate somatic site.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NormalSiteObservation {
    /// Contig ID.
    pub contig: ContigId,
    /// 0-based genomic position.
    pub pos_0based: u32,
    /// Optional universal `AlleleUid` for allele-exact `PoN` masking.
    /// When `Some(_)`, flags ONLY that exact allele; when `None` and `ref_bases`/`alt_bases` are
    /// present, derives a canonical `AlleleUid` automatically; otherwise flags the genomic position.
    #[serde(default)]
    pub allele_uid: Option<AlleleUid>,
    /// Optional reference bases (enables allele-exact `PoN` matching without pre-computed UIDs).
    #[serde(default)]
    pub ref_bases: Option<String>,
    /// Optional alternate bases (enables allele-exact `PoN` matching without pre-computed UIDs).
    #[serde(default)]
    pub alt_bases: Option<String>,
    /// Normal subject ID (deduplicated per locus/allele).
    pub subject: GlobalSubjectId,
    /// Observed alternate allele fraction in this normal sample.
    pub normal_vaf: f64,
    /// Observed alternate read count in this normal sample.
    pub alt_reads: u32,
}

/// Configuration thresholds for constructing a [`PanelOfNormals`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PonBuildConfig {
    /// Minimum distinct normal samples exhibiting the artifact to flag the site (default `2`).
    pub min_normal_count: u32,
    /// Minimum normal VAF for an observation to count toward the `PoN` (default `0.01`).
    pub min_normal_vaf: f64,
    /// Minimum normal alternate supporting reads (default `2`).
    pub min_alt_reads: u32,
}

impl Default for PonBuildConfig {
    fn default() -> Self {
        Self {
            min_normal_count: 2,
            min_normal_vaf: 0.01,
            min_alt_reads: 2,
        }
    }
}

/// Compact per-window Roaring Panel of Normals (`WPON\x01`).
#[derive(Debug, Clone, Default)]
pub struct PanelOfNormals {
    /// Name of this `PoN` (e.g. `"DEFAULT"`, `"GRCh38_WGS_PoN"`).
    pub name: String,
    /// Number of normal samples used to build this `PoN`.
    pub normal_sample_count: u32,
    /// Per-window Roaring bitmaps of 16-bit window offsets (`0..65536`) flagged by position-only
    /// normal observations (`allele_uid == None`).
    position_only_windows: BTreeMap<WindowId, Bitmap>,
    /// Exact allele-UID artifact set populated from allele-specific normal observations.
    alleles: BTreeSet<AlleleUid>,
}

impl PanelOfNormals {
    /// Builds a [`PanelOfNormals`] from normal callset observations under `config`.
    ///
    /// Observations with `allele_uid: Some(uid)` contribute ONLY to the exact `alleles` set so
    /// different alleles at the same multiallelic position never mask one another. Observations
    /// with `allele_uid: None` contribute to `position_only_windows`.
    #[must_use]
    pub fn build(
        name: impl Into<String>,
        observations: &[NormalSiteObservation],
        config: PonBuildConfig,
    ) -> Self {
        let mut all_normals: BTreeSet<GlobalSubjectId> = BTreeSet::new();
        let mut by_pos_only: BTreeMap<(ContigId, u32), BTreeSet<GlobalSubjectId>> = BTreeMap::new();
        let mut by_allele: BTreeMap<AlleleUid, BTreeSet<GlobalSubjectId>> = BTreeMap::new();

        for obs in observations {
            all_normals.insert(obs.subject);
            if obs.normal_vaf < config.min_normal_vaf || obs.alt_reads < config.min_alt_reads {
                continue;
            }
            let bases_uid = match (obs.ref_bases.as_deref(), obs.alt_bases.as_deref()) {
                (Some(r), Some(a)) if !r.trim().is_empty() && !a.trim().is_empty() => {
                    Some(canonical_pon_allele_uid(obs.contig, obs.pos_0based, r, a))
                }
                _ => None,
            };
            match (obs.allele_uid, bases_uid) {
                (Some(uid), Some(b_uid)) => {
                    by_allele.entry(uid).or_default().insert(obs.subject);
                    if b_uid != uid {
                        by_allele.entry(b_uid).or_default().insert(obs.subject);
                    }
                }
                (Some(uid), None) => {
                    by_allele.entry(uid).or_default().insert(obs.subject);
                }
                (None, Some(b_uid)) => {
                    by_allele.entry(b_uid).or_default().insert(obs.subject);
                }
                (None, None) => {
                    by_pos_only
                        .entry((obs.contig, obs.pos_0based))
                        .or_default()
                        .insert(obs.subject);
                }
            }
        }

        let min_ct = usize::try_from(config.min_normal_count.max(1)).unwrap_or(1);
        let mut position_only_windows: BTreeMap<WindowId, Bitmap> = BTreeMap::new();
        for ((contig, pos), subjects) in by_pos_only {
            if subjects.len() >= min_ct {
                let (win, offset) = WindowId::from_linear_pos(contig, pos);
                position_only_windows
                    .entry(win)
                    .or_default()
                    .add(u32::from(offset.0));
            }
        }
        let mut alleles = BTreeSet::new();
        for (uid, subjects) in by_allele {
            if subjects.len() >= min_ct {
                alleles.insert(uid);
            }
        }
        Self {
            name: name.into(),
            normal_sample_count: u32::try_from(all_normals.len()).unwrap_or(u32::MAX),
            position_only_windows,
            alleles,
        }
    }

    /// Returns `true` if `(contig, pos_0based)` is flagged as a position-wide artifact in this `PoN`.
    #[must_use]
    pub fn contains_locus(&self, contig: ContigId, pos_0based: u32) -> bool {
        let (win, offset) = WindowId::from_linear_pos(contig, pos_0based);
        self.position_only_windows
            .get(&win)
            .is_some_and(|bm| bm.contains(u32::from(offset.0)))
    }

    /// Returns `true` if `allele_uid` matches the exact `PoN` allele set, OR if `(contig, pos)`
    /// was flagged by position-only normal observations.
    #[must_use]
    pub fn contains_variant(
        &self,
        contig: ContigId,
        pos_0based: u32,
        allele_uid: Option<&AlleleUid>,
    ) -> bool {
        if let Some(uid) = allele_uid
            && self.alleles.contains(uid)
        {
            return true;
        }
        self.contains_locus(contig, pos_0based)
    }

    /// Like [`Self::contains_variant`], deriving a canonical [`AlleleUid`] from `(ref_bases,
    /// alt_bases)` whenever `allele_uid` is `None` so allele-exact `PoN`s still match calls whose
    /// JSON input omitted an explicit binary `AlleleUid`.
    #[must_use]
    pub fn contains_variant_bases(
        &self,
        contig: ContigId,
        pos_0based: u32,
        ref_bases: &str,
        alt_bases: &str,
        allele_uid: Option<&AlleleUid>,
    ) -> bool {
        if let Some(uid) = allele_uid
            && self.alleles.contains(uid)
        {
            return true;
        }
        if !ref_bases.trim().is_empty() && !alt_bases.trim().is_empty() {
            let derived = canonical_pon_allele_uid(contig, pos_0based, ref_bases, alt_bases);
            if self.alleles.contains(&derived) {
                return true;
            }
        }
        self.contains_locus(contig, pos_0based)
    }

    /// Total number of position-wide flagged genomic positions across all windows.
    #[must_use]
    pub fn flagged_locus_count(&self) -> u64 {
        self.position_only_windows
            .values()
            .map(Bitmap::cardinality)
            .sum()
    }

    /// Total number of flagged exact allele UIDs.
    #[must_use]
    pub fn flagged_allele_count(&self) -> u64 {
        u64::try_from(self.alleles.len()).unwrap_or(u64::MAX)
    }

    /// Encodes the `PoN` into `WPON\x01` compact binary wire format (with portable Roaring bitmaps
    /// and trailing CRC32).
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on oversized payloads.
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::with_capacity(256);
        w.write_raw(&MAGIC_PON_V1);
        w.write_bytes_u32(self.name.as_bytes())?;
        w.write_u32(self.normal_sample_count);

        let win_ct = u32::try_from(self.position_only_windows.len()).map_err(|_| {
            CoreError::IntegerOverflow {
                context: "PoN window count",
            }
        })?;
        w.write_u32(win_ct);
        for (win, bm) in &self.position_only_windows {
            w.write_u16(win.contig.0);
            w.write_u32(win.window_idx);
            let mut copy = bm.clone();
            copy.run_optimize();
            let raw = copy.serialize::<Portable>();
            w.write_bytes_u32(&raw)?;
        }

        let allele_ct =
            u32::try_from(self.alleles.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "PoN allele count",
            })?;
        w.write_u32(allele_ct);
        for uid in &self.alleles {
            w.write_raw(&uid.to_bytes());
        }
        let crc = w.crc32();
        w.write_u32(crc);
        Ok(w.into_bytes())
    }

    /// Decodes a `WPON\x01` binary Panel of Normals, verifying magic, CRC32, and exact length.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], or [`CoreError::Codec`].
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        if bytes.len() < 16 {
            return Err(CoreError::WireEof {
                needed: 16,
                remaining: bytes.len(),
            });
        }
        let body_len = bytes.len() - 4;
        let (body, crc_slice) = bytes.split_at(body_len);
        let mut arr = [0_u8; 4];
        arr.copy_from_slice(crc_slice);
        let expected_crc = u32::from_le_bytes(arr);
        let actual_crc = crc32fast::hash(body);
        if actual_crc != expected_crc {
            return Err(CoreError::ChecksumMismatch {
                expected: expected_crc,
                actual: actual_crc,
            });
        }

        let mut cur = WireCursor::new(body);
        cur.expect_magic(MAGIC_PON_V1)?;
        let name = String::from_utf8(cur.read_bytes_u32()?.to_vec())
            .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in PoN name: {e}")))?;
        let normal_sample_count = cur.read_u32()?;
        let win_ct = cur.read_u32()?;
        let mut position_only_windows = BTreeMap::new();
        for _ in 0..win_ct {
            let contig = ContigId(cur.read_u16()?);
            let window_idx = cur.read_u32()?;
            let raw = cur.read_bytes_u32()?;
            let bm = Bitmap::try_deserialize::<Portable>(raw)
                .ok_or_else(|| CoreError::Codec("corrupt PoN Roaring bitmap".to_owned()))?;
            position_only_windows.insert(WindowId { contig, window_idx }, bm);
        }
        let allele_ct = cur.read_u32()?;
        let mut alleles = BTreeSet::new();
        for _ in 0..allele_ct {
            let raw = cur.read_array::<{ AlleleUid::WIRE_LEN }>()?;
            alleles.insert(AlleleUid::from_bytes(raw)?);
        }
        if cur.remaining() != 0 {
            return Err(CoreError::Codec(format!(
                "WPON payload has {} unparsed trailing bytes",
                cur.remaining()
            )));
        }
        Ok(Self {
            name,
            normal_sample_count,
            position_only_windows,
            alleles,
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use warptile_core::{
        AllelePayload, AlleleUid, ContigId, CoordSystemDigest, GlobalSubjectId, LocusAnchor,
    };

    use super::{NormalSiteObservation, PanelOfNormals, PonBuildConfig};

    #[test]
    fn pon_allele_exact_mode_does_not_mask_distinct_alt_at_same_position() {
        let cs = CoordSystemDigest::from_descriptor("GRCh38");
        let anchor = LocusAnchor::Linear {
            contig: ContigId(1),
            pos_0based: 1000,
            ref_len: 1,
        };
        let uid_alt_g = AlleleUid::compute(
            cs,
            &anchor,
            &AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"G".to_vec(),
            },
        );
        let uid_alt_t = AlleleUid::compute(
            cs,
            &anchor,
            &AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"T".to_vec(),
            },
        );
        let obs = vec![
            NormalSiteObservation {
                contig: ContigId(1),
                pos_0based: 1000,
                allele_uid: Some(uid_alt_g),
                ref_bases: None,
                alt_bases: None,
                subject: GlobalSubjectId(1),
                normal_vaf: 0.04,
                alt_reads: 4,
            },
            NormalSiteObservation {
                contig: ContigId(1),
                pos_0based: 1000,
                allele_uid: Some(uid_alt_g),
                ref_bases: None,
                alt_bases: None,
                subject: GlobalSubjectId(2),
                normal_vaf: 0.03,
                alt_reads: 3,
            },
        ];
        let pon = PanelOfNormals::build("ALLELE_EXACT", &obs, PonBuildConfig::default());
        assert!(pon.contains_variant(ContigId(1), 1000, Some(&uid_alt_g)));
        // Also matches when caller omits explicit AlleleUid and supplies ref/alt bases!
        assert!(pon.contains_variant_bases(ContigId(1), 1000, "A", "G", None));
        // Distinct allele A>T at the exact same position MUST NOT be masked!
        assert!(!pon.contains_variant(ContigId(1), 1000, Some(&uid_alt_t)));
        assert!(!pon.contains_variant_bases(ContigId(1), 1000, "A", "T", None));

        let wire = pon.encode_wire().unwrap();
        let decoded = PanelOfNormals::decode_wire(&wire).unwrap();
        assert!(decoded.contains_variant(ContigId(1), 1000, Some(&uid_alt_g)));
        assert!(!decoded.contains_variant(ContigId(1), 1000, Some(&uid_alt_t)));

        // Non-GRCh38 (CHM13) UID + bases-only mixed normal observations must accumulate recurrence!
        let cs_chm13 = CoordSystemDigest::from_descriptor("CHM13");
        let uid_chm13 = AlleleUid::compute(
            cs_chm13,
            &anchor,
            &AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"C".to_vec(),
            },
        );
        let mixed_obs = vec![
            NormalSiteObservation {
                contig: ContigId(1),
                pos_0based: 1000,
                allele_uid: Some(uid_chm13),
                ref_bases: Some("A".to_owned()),
                alt_bases: Some("C".to_owned()),
                subject: GlobalSubjectId(10),
                normal_vaf: 0.05,
                alt_reads: 4,
            },
            NormalSiteObservation {
                contig: ContigId(1),
                pos_0based: 1000,
                allele_uid: None,
                ref_bases: Some("A".to_owned()),
                alt_bases: Some("C".to_owned()),
                subject: GlobalSubjectId(11),
                normal_vaf: 0.04,
                alt_reads: 3,
            },
        ];
        let mixed_pon = PanelOfNormals::build("CHM13_MIXED", &mixed_obs, PonBuildConfig::default());
        assert!(mixed_pon.contains_variant_bases(ContigId(1), 1000, "A", "C", None));
        assert!(mixed_pon.contains_variant_bases(ContigId(1), 1000, "A", "C", Some(&uid_chm13)));
        assert!(!mixed_pon.contains_variant_bases(ContigId(1), 1000, "A", "T", None));
    }
}
