//! Compact per-window Roaring Panel of Normals (`PoN`, `WPON\x01`) artifact builder and filter.
//!
//! Aggregates recurrent technical artifacts observed across $N$ normal callsets ($\ge k$ normals
//! or exceeding normal VAF threshold) into a compact per-window Roaring position bitmap +
//! allele-UID set for microsecond `in_pon` masking during somatic filtering.

use std::collections::{BTreeMap, BTreeSet};

use croaring::{Bitmap, Portable};
use serde::{Deserialize, Serialize};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{AlleleUid, ContigId, CoreError, GlobalSubjectId, WindowId};

/// Binary magic header for serialized [`PanelOfNormals`] blobs (`WPON\x01`).
pub const MAGIC_PON_V1: [u8; 8] = *b"WPON\x01\x00\x00\x00";

/// One normal-sample observation at a candidate somatic site.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NormalSiteObservation {
    /// Contig ID.
    pub contig: ContigId,
    /// 0-based genomic position.
    pub pos_0based: u32,
    /// Optional universal `AlleleUid` for allele-exact `PoN` masking.
    pub allele_uid: Option<AlleleUid>,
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
    /// Per-window Roaring bitmaps of 16-bit window offsets (`0..65536`) flagged as `PoN` artifacts.
    windows: BTreeMap<WindowId, Bitmap>,
    /// Exact allele-UID artifact set for allele-specific masking.
    alleles: BTreeSet<AlleleUid>,
}

impl PanelOfNormals {
    /// Builds a [`PanelOfNormals`] from normal callset observations under `config`.
    #[must_use]
    pub fn build(
        name: impl Into<String>,
        observations: &[NormalSiteObservation],
        config: PonBuildConfig,
    ) -> Self {
        let mut all_normals: BTreeSet<GlobalSubjectId> = BTreeSet::new();
        let mut by_pos: BTreeMap<(ContigId, u32), BTreeSet<GlobalSubjectId>> = BTreeMap::new();
        let mut by_allele: BTreeMap<AlleleUid, BTreeSet<GlobalSubjectId>> = BTreeMap::new();

        for obs in observations {
            all_normals.insert(obs.subject);
            if obs.normal_vaf < config.min_normal_vaf || obs.alt_reads < config.min_alt_reads {
                continue;
            }
            by_pos
                .entry((obs.contig, obs.pos_0based))
                .or_default()
                .insert(obs.subject);
            if let Some(uid) = obs.allele_uid {
                by_allele.entry(uid).or_default().insert(obs.subject);
            }
        }

        let min_ct = usize::try_from(config.min_normal_count.max(1)).unwrap_or(1);
        let mut windows: BTreeMap<WindowId, Bitmap> = BTreeMap::new();
        for ((contig, pos), subjects) in by_pos {
            if subjects.len() >= min_ct {
                let (win, offset) = WindowId::from_linear_pos(contig, pos);
                windows.entry(win).or_default().add(u32::from(offset.0));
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
            windows,
            alleles,
        }
    }

    /// Returns `true` if `(contig, pos_0based)` is flagged as a recurrent artifact in this `PoN`.
    #[must_use]
    pub fn contains_locus(&self, contig: ContigId, pos_0based: u32) -> bool {
        let (win, offset) = WindowId::from_linear_pos(contig, pos_0based);
        self.windows
            .get(&win)
            .is_some_and(|bm| bm.contains(u32::from(offset.0)))
    }

    /// Returns `true` if `allele_uid` or its `(contig, pos_0based)` locus is flagged in this `PoN`.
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

    /// Total number of flagged genomic positions across all windows.
    #[must_use]
    pub fn flagged_locus_count(&self) -> u64 {
        self.windows.values().map(Bitmap::cardinality).sum()
    }

    /// Total number of flagged allele UIDs.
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

        let win_ct = u32::try_from(self.windows.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "PoN window count",
        })?;
        w.write_u32(win_ct);
        for (win, bm) in &self.windows {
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

    /// Decodes a `WPON\x01` binary Panel of Normals, verifying magic and CRC32.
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
        let mut windows = BTreeMap::new();
        for _ in 0..win_ct {
            let contig = ContigId(cur.read_u16()?);
            let window_idx = cur.read_u32()?;
            let raw = cur.read_bytes_u32()?;
            let bm = Bitmap::try_deserialize::<Portable>(raw)
                .ok_or_else(|| CoreError::Codec("corrupt PoN Roaring bitmap".to_owned()))?;
            windows.insert(WindowId { contig, window_idx }, bm);
        }
        let allele_ct = cur.read_u32()?;
        let mut alleles = BTreeSet::new();
        for _ in 0..allele_ct {
            let raw = cur.read_array::<{ AlleleUid::WIRE_LEN }>()?;
            alleles.insert(AlleleUid::from_bytes(raw)?);
        }
        Ok(Self {
            name,
            normal_sample_count,
            windows,
            alleles,
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use warptile_core::{ContigId, GlobalSubjectId};

    use super::{NormalSiteObservation, PanelOfNormals, PonBuildConfig};

    #[test]
    fn pon_flags_recurrent_artifacts_and_roundtrips_wpon_wire() {
        let obs = vec![
            // Site 1000 seen in 3 normals -> flagged!
            NormalSiteObservation {
                contig: ContigId(1),
                pos_0based: 1000,
                allele_uid: None,
                subject: GlobalSubjectId(1),
                normal_vaf: 0.04,
                alt_reads: 4,
            },
            NormalSiteObservation {
                contig: ContigId(1),
                pos_0based: 1000,
                allele_uid: None,
                subject: GlobalSubjectId(2),
                normal_vaf: 0.03,
                alt_reads: 3,
            },
            NormalSiteObservation {
                contig: ContigId(1),
                pos_0based: 1000,
                allele_uid: None,
                subject: GlobalSubjectId(3),
                normal_vaf: 0.05,
                alt_reads: 5,
            },
            // Site 2000 seen in only 1 normal -> NOT flagged.
            NormalSiteObservation {
                contig: ContigId(1),
                pos_0based: 2000,
                allele_uid: None,
                subject: GlobalSubjectId(1),
                normal_vaf: 0.02,
                alt_reads: 3,
            },
        ];
        let pon = PanelOfNormals::build("DEFAULT", &obs, PonBuildConfig::default());
        assert_eq!(pon.normal_sample_count, 3);
        assert!(pon.contains_locus(ContigId(1), 1000));
        assert!(!pon.contains_locus(ContigId(1), 2000));

        let wire = pon.encode_wire().unwrap();
        let decoded = PanelOfNormals::decode_wire(&wire).unwrap();
        assert_eq!(decoded.name, "DEFAULT");
        assert!(decoded.contains_locus(ContigId(1), 1000));
        assert!(!decoded.contains_locus(ContigId(1), 2000));
    }
}
