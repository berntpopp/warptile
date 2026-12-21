//! Direct PLINK 2 `.pgen` (mode `0x10` variable-width header + sparse `difflist` records),
//! `.pvar`, and `.psam` writer and verification reader without dense `N × M` materialization.

mod reader;

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use warptile_catalog::CarrierCall;
use warptile_core::wire::WireWriter;
use warptile_core::{CoreError, GlobalSubjectId, SexKaryotype};

pub use self::reader::{
    decode_pgen_variant_dosages, decode_pgen_variant_sparse, parse_pgen_header,
};

/// Official PLINK 2 `.pgen` 2-byte magic signature (`0x6c, 0x1b`).
pub const PGEN_MAGIC: [u8; 2] = [0x6c, 0x1b];
/// Official PLINK 2 `.pgen` mode `0x10` (variable-width header with explicit types & lengths).
pub const PGEN_MODE_VARIABLE: u8 = 0x10;
/// Number of variants indexed per `vblock_fpos` entry in `.pgen`.
pub const PGEN_VARIANTS_PER_BLOCK: usize = 65_536;
/// Number of sparse exception entries per `difflist` group in PLINK 2 `.pgen`.
pub const PGEN_DIFFLIST_GROUP_SIZE: usize = 64;

/// Two-bit PLINK 2 hardcall genotype code.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum PgenGenotype {
    /// Homozygous reference (`0/0`, dosage `0`).
    HomRef = 0,
    /// Heterozygous (`0/1`, dosage `1`).
    Het = 1,
    /// Homozygous alternate (`1/1`, dosage `2`).
    HomAlt = 2,
    /// Missing or uncallable (`./.`, dosage `None`).
    Missing = 3,
}

impl PgenGenotype {
    /// Converts a 2-bit code (`0..=3`) into a [`PgenGenotype`].
    #[must_use]
    pub const fn from_code(code: u8) -> Self {
        match code & 0x03 {
            0 => Self::HomRef,
            1 => Self::Het,
            2 => Self::HomAlt,
            _ => Self::Missing,
        }
    }

    /// Returns the numeric alternate dosage (`Some(0..=2)` or `None` for missing).
    #[must_use]
    pub const fn dosage(self) -> Option<u8> {
        match self {
            Self::HomRef => Some(0),
            Self::Het => Some(1),
            Self::HomAlt => Some(2),
            Self::Missing => None,
        }
    }

    /// Returns the PLINK 2 `difflist` `vrtype` (`4..=7`) using `self` as the majority genotype.
    #[must_use]
    pub const fn difflist_vrtype(self) -> u8 {
        4 + (self as u8)
    }
}

/// Companion `.psam` sample entry.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PgenSample {
    /// Sample identifier emitted in `#IID`.
    pub iid: String,
    /// Sex karyotype mapped to PLINK 2 `SEX` (`1`=male, `2`=female, `NA`=unknown).
    pub karyotype: SexKaryotype,
}

impl PgenSample {
    /// Creates a `.psam` sample entry.
    #[must_use]
    pub fn new(iid: impl Into<String>, karyotype: SexKaryotype) -> Self {
        Self {
            iid: iid.into(),
            karyotype,
        }
    }

    /// Formats the PLINK 2 `SEX` column value (`1`, `2`, or `NA`).
    #[must_use]
    pub const fn plink_sex(karyotype: SexKaryotype) -> &'static str {
        match karyotype {
            SexKaryotype::XY | SexKaryotype::XYY => "1",
            SexKaryotype::XX | SexKaryotype::XO => "2",
            SexKaryotype::XXY | SexKaryotype::Unknown => "NA",
        }
    }
}

/// Companion `.pvar` site metadata for one variant in a PLINK 2 fileset.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PgenSiteMeta {
    /// Contig name for `.pvar`.
    pub contig: String,
    /// 1-based genomic position for `.pvar`.
    pub pos_1based: u32,
    /// Variant identifier for `.pvar` (e.g., `"rs123"` or `"."`).
    pub id: String,
    /// Reference allele bases.
    pub ref_allele: String,
    /// Alternate allele bases.
    pub alt_allele: String,
}

impl PgenSiteMeta {
    /// Creates site metadata for one biallelic variant.
    #[must_use]
    pub fn new(
        contig: impl Into<String>,
        pos_1based: u32,
        id: impl Into<String>,
        ref_allele: impl Into<String>,
        alt_allele: impl Into<String>,
    ) -> Self {
        Self {
            contig: contig.into(),
            pos_1based,
            id: id.into(),
            ref_allele: ref_allele.into(),
            alt_allele: alt_allele.into(),
        }
    }
}

/// Sparse per-variant carrier lists written directly as a PLINK 2 `difflist` record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PgenVariantRecord {
    /// Site metadata emitted in `.pvar`.
    pub site: PgenSiteMeta,
    /// Majority genotype assumed for all samples omitted from the `difflist`.
    pub majority_genotype: PgenGenotype,
    /// 0-based sample indices carrying `HomRef` (only used when `majority_genotype != HomRef`).
    pub hom_ref_carriers: Vec<u32>,
    /// 0-based sample indices carrying `Het` (`0/1`).
    pub het_carriers: Vec<u32>,
    /// 0-based sample indices carrying `HomAlt` (`1/1`).
    pub hom_alt_carriers: Vec<u32>,
    /// 0-based sample indices that are missing or uncallable (`./.`).
    pub missing_or_uncallable: Vec<u32>,
}

impl PgenVariantRecord {
    /// Creates a standard hom-ref-majority (`vrtype = 4`) sparse variant record.
    #[must_use]
    pub const fn new(
        site: PgenSiteMeta,
        het_carriers: Vec<u32>,
        hom_alt_carriers: Vec<u32>,
        missing_or_uncallable: Vec<u32>,
    ) -> Self {
        Self {
            site,
            majority_genotype: PgenGenotype::HomRef,
            hom_ref_carriers: Vec::new(),
            het_carriers,
            hom_alt_carriers,
            missing_or_uncallable,
        }
    }

    /// Creates a hom-alt-majority (`vrtype = 6`) sparse variant record where `1/1` is the
    /// implicit background genotype.
    #[must_use]
    pub const fn hom_alt_majority(
        site: PgenSiteMeta,
        hom_ref_carriers: Vec<u32>,
        het_carriers: Vec<u32>,
        missing_or_uncallable: Vec<u32>,
    ) -> Self {
        Self {
            site,
            majority_genotype: PgenGenotype::HomAlt,
            hom_ref_carriers,
            het_carriers,
            hom_alt_carriers: Vec::new(),
            missing_or_uncallable,
        }
    }

    /// Builds a sparse [`PgenVariantRecord`] directly from Warptile [`CarrierCall`]s and a
    /// [`GlobalSubjectId`] -> 0-based `.psam` sample-index map.
    #[must_use]
    pub fn from_warptile_carriers(
        site: PgenSiteMeta,
        carriers: &[CarrierCall],
        missing_or_uncallable: Vec<u32>,
        subject_to_index: &BTreeMap<GlobalSubjectId, u32>,
    ) -> Self {
        let mut het_carriers = Vec::new();
        let mut hom_alt_carriers = Vec::new();
        for call in carriers {
            let Some(&idx) = subject_to_index.get(&call.subject) else {
                continue;
            };
            if call.hom || call.dosage >= 2 {
                hom_alt_carriers.push(idx);
            } else if call.dosage == 1 {
                het_carriers.push(idx);
            }
        }
        Self::new(site, het_carriers, hom_alt_carriers, missing_or_uncallable)
    }

    fn collect_sorted_exceptions(
        &self,
        sample_ct: u32,
    ) -> Result<Vec<(u32, PgenGenotype)>, CoreError> {
        let mut map: BTreeMap<u32, PgenGenotype> = BTreeMap::new();
        let sources = [
            (PgenGenotype::HomRef, &self.hom_ref_carriers),
            (PgenGenotype::Het, &self.het_carriers),
            (PgenGenotype::HomAlt, &self.hom_alt_carriers),
            (PgenGenotype::Missing, &self.missing_or_uncallable),
        ];
        for (geno, list) in sources {
            if geno == self.majority_genotype {
                continue;
            }
            for &sample_idx in list {
                if sample_idx >= sample_ct {
                    return Err(CoreError::Codec(format!(
                        "PGEN sample index {sample_idx} out of bounds for sample_ct {sample_ct}"
                    )));
                }
                map.insert(sample_idx, geno);
            }
        }
        Ok(map.into_iter().collect())
    }
}

/// Decoded header and variant index table of a PLINK 2 mode `0x10` `.pgen` file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PgenHeader {
    /// Number of variants (`M`).
    pub variant_ct: u32,
    /// Number of samples (`N`).
    pub sample_ct: u32,
    /// Raw byte 11 header flags.
    pub header_flags: u8,
    /// Byte width (`1..=4`) of each entry in the variant record length table.
    pub vrec_len_byte_ct: u8,
    /// Byte offsets for each 65,536-variant block.
    pub block_offsets: Vec<u64>,
    /// Per-variant 4-bit `vrtype` (`4..=7` for sparse `difflist`).
    pub variant_types: Vec<u8>,
    /// Per-variant encoded byte lengths.
    pub variant_lengths: Vec<u32>,
    /// Computed absolute file byte offset for every variant record.
    pub variant_offsets: Vec<u64>,
}

/// Writes a PLINK 2 mode `0x10` `.pgen` stream directly from sparse [`PgenVariantRecord`]s
/// without ever allocating a dense `N × M` genotype matrix.
///
/// # Errors
/// Returns [`CoreError::Codec`], [`CoreError::IntegerOverflow`], or [`CoreError::Storage`] on
/// out-of-range sample indices or I/O errors.
pub fn write_pgen<W: Write>(
    mut writer: W,
    sample_ct: u32,
    variants: &[PgenVariantRecord],
) -> Result<(), CoreError> {
    let variant_ct = u32::try_from(variants.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN variant_ct (u32)",
    })?;
    let mut encoded_records: Vec<(u8, Vec<u8>)> = Vec::with_capacity(variants.len());
    let mut max_len: u32 = 0;
    for var in variants {
        let vrtype = var.majority_genotype.difflist_vrtype();
        let exceptions = var.collect_sorted_exceptions(sample_ct)?;
        let payload = encode_difflist_record(sample_ct, &exceptions)?;
        let len = u32::try_from(payload.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "PGEN variant record length (u32)",
        })?;
        max_len = max_len.max(len);
        encoded_records.push((vrtype, payload));
    }

    let len_byte_ct = u32_byte_width(max_len);
    let header_flags = 0x40_u8 | len_byte_ct.saturating_sub(1);
    let block_ct = variants.len().div_ceil(PGEN_VARIANTS_PER_BLOCK);
    let vrtype_bytes_len = variants.len().div_ceil(2);
    let len_table_bytes =
        variants
            .len()
            .checked_mul(usize::from(len_byte_ct))
            .ok_or(CoreError::IntegerOverflow {
                context: "PGEN header length table",
            })?;
    let header_len = 12_u64
        .saturating_add(
            u64::try_from(block_ct)
                .unwrap_or(u64::MAX)
                .saturating_mul(8),
        )
        .saturating_add(u64::try_from(vrtype_bytes_len).unwrap_or(u64::MAX))
        .saturating_add(u64::try_from(len_table_bytes).unwrap_or(u64::MAX));

    let mut block_offsets = Vec::with_capacity(block_ct);
    let mut cursor_offset = header_len;
    for (idx, (_, payload)) in encoded_records.iter().enumerate() {
        if idx % PGEN_VARIANTS_PER_BLOCK == 0 {
            block_offsets.push(cursor_offset);
        }
        let step = u64::try_from(payload.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "PGEN record offset",
        })?;
        cursor_offset = cursor_offset
            .checked_add(step)
            .ok_or(CoreError::IntegerOverflow {
                context: "PGEN file byte offset",
            })?;
    }

    let mut hdr = WireWriter::with_capacity(usize::try_from(header_len).unwrap_or(1024));
    hdr.write_raw(&PGEN_MAGIC);
    hdr.write_u8(PGEN_MODE_VARIABLE);
    hdr.write_u32(variant_ct);
    hdr.write_u32(sample_ct);
    hdr.write_u8(header_flags);
    for offset in block_offsets {
        hdr.write_u64(offset);
    }
    let mut packed_vrtypes = vec![0_u8; vrtype_bytes_len];
    for (idx, &(vrtype, _)) in encoded_records.iter().enumerate() {
        if let Some(slot) = packed_vrtypes.get_mut(idx / 2) {
            if idx % 2 == 0 {
                *slot |= vrtype & 0x0F;
            } else {
                *slot |= (vrtype & 0x0F) << 4;
            }
        }
    }
    hdr.write_raw(&packed_vrtypes);
    for (_, payload) in &encoded_records {
        let len = u32::try_from(payload.len()).unwrap_or(u32::MAX);
        write_le_u32_n(&mut hdr, len, len_byte_ct);
    }

    writer
        .write_all(hdr.as_slice())
        .map_err(|e| CoreError::Storage(format!("write PGEN header: {e}")))?;
    for (_, payload) in &encoded_records {
        writer
            .write_all(payload)
            .map_err(|e| CoreError::Storage(format!("write PGEN record: {e}")))?;
    }
    Ok(())
}

/// Writes a companion PLINK 2 `.pvar` variant table.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O failure.
pub fn write_pvar<W: Write>(
    mut writer: W,
    variants: &[PgenVariantRecord],
) -> Result<(), CoreError> {
    writeln!(writer, "#CHROM\tPOS\tID\tREF\tALT")
        .map_err(|e| CoreError::Storage(format!("write .pvar header: {e}")))?;
    for var in variants {
        let id = if var.site.id.is_empty() {
            "."
        } else {
            var.site.id.as_str()
        };
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}",
            var.site.contig, var.site.pos_1based, id, var.site.ref_allele, var.site.alt_allele
        )
        .map_err(|e| CoreError::Storage(format!("write .pvar row: {e}")))?;
    }
    Ok(())
}

/// Writes a companion PLINK 2 `.psam` sample table.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O failure.
pub fn write_psam<W: Write>(mut writer: W, samples: &[PgenSample]) -> Result<(), CoreError> {
    writeln!(writer, "#IID\tSEX")
        .map_err(|e| CoreError::Storage(format!("write .psam header: {e}")))?;
    for sample in samples {
        writeln!(
            writer,
            "{}\t{}",
            sample.iid,
            PgenSample::plink_sex(sample.karyotype)
        )
        .map_err(|e| CoreError::Storage(format!("write .psam row: {e}")))?;
    }
    Ok(())
}

/// Writes a complete PLINK 2 fileset (`<prefix>.pgen`, `<prefix>.pvar`, `<prefix>.psam`).
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on file creation or encoding errors.
pub fn write_plink2_fileset(
    prefix: &Path,
    samples: &[PgenSample],
    variants: &[PgenVariantRecord],
) -> Result<(), CoreError> {
    let sample_ct = u32::try_from(samples.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN sample_ct (u32)",
    })?;
    let pgen_path = with_suffix(prefix, ".pgen");
    let pvar_path = with_suffix(prefix, ".pvar");
    let psam_path = with_suffix(prefix, ".psam");

    let mut pgen_w = BufWriter::new(
        File::create(&pgen_path)
            .map_err(|e| CoreError::Storage(format!("create {}: {e}", pgen_path.display())))?,
    );
    write_pgen(&mut pgen_w, sample_ct, variants)?;
    pgen_w
        .flush()
        .map_err(|e| CoreError::Storage(format!("flush .pgen: {e}")))?;

    let mut pvar_w = BufWriter::new(
        File::create(&pvar_path)
            .map_err(|e| CoreError::Storage(format!("create {}: {e}", pvar_path.display())))?,
    );
    write_pvar(&mut pvar_w, variants)?;
    pvar_w
        .flush()
        .map_err(|e| CoreError::Storage(format!("flush .pvar: {e}")))?;

    let mut psam_w = BufWriter::new(
        File::create(&psam_path)
            .map_err(|e| CoreError::Storage(format!("create {}: {e}", psam_path.display())))?,
    );
    write_psam(&mut psam_w, samples)?;
    psam_w
        .flush()
        .map_err(|e| CoreError::Storage(format!("flush .psam: {e}")))?;
    Ok(())
}

fn encode_difflist_record(
    sample_ct: u32,
    exceptions: &[(u32, PgenGenotype)],
) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    let exc_len = u64::try_from(exceptions.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN difflist count",
    })?;
    w.write_varint_u64(exc_len);
    if exceptions.is_empty() {
        return Ok(w.into_bytes());
    }

    let id_bytes = sample_id_byte_width(sample_ct);
    let chunks: Vec<&[(u32, PgenGenotype)]> = exceptions.chunks(PGEN_DIFFLIST_GROUP_SIZE).collect();
    for chunk in &chunks {
        let first_id = chunk.first().map_or(0, |&(id, _)| id);
        write_le_u32_n(&mut w, first_id, id_bytes);
    }

    let mut group_deltas: Vec<Vec<u8>> = Vec::with_capacity(chunks.len());
    for chunk in &chunks {
        let mut gw = WireWriter::new();
        let mut prev_id = chunk.first().map_or(0, |&(id, _)| id);
        for &(id, _) in chunk.iter().skip(1) {
            let delta = id.saturating_sub(prev_id);
            gw.write_varint_u64(u64::from(delta));
            prev_id = id;
        }
        group_deltas.push(gw.into_bytes());
    }

    for delta_buf in group_deltas
        .iter()
        .take(group_deltas.len().saturating_sub(1))
    {
        let len_u64 = u64::try_from(delta_buf.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "PGEN group delta length",
        })?;
        w.write_varint_u64(len_u64);
    }

    let mut packed_genos = vec![0_u8; exceptions.len().div_ceil(4)];
    for (idx, &(_, geno)) in exceptions.iter().enumerate() {
        if let Some(slot) = packed_genos.get_mut(idx / 4) {
            let shift = u32::try_from((idx % 4).saturating_mul(2)).unwrap_or(0);
            *slot |= (geno as u8) << shift;
        }
    }
    w.write_raw(&packed_genos);
    for delta_buf in &group_deltas {
        w.write_raw(delta_buf);
    }
    Ok(w.into_bytes())
}

pub(super) const fn sample_id_byte_width(sample_ct: u32) -> u8 {
    let max_id = sample_ct.saturating_sub(1);
    u32_byte_width(max_id)
}

const fn u32_byte_width(max_val: u32) -> u8 {
    if max_val <= 0xFF {
        1
    } else if max_val <= 0xFFFF {
        2
    } else if max_val <= 0xFF_FFFF {
        3
    } else {
        4
    }
}

fn write_le_u32_n(w: &mut WireWriter, val: u32, byte_ct: u8) {
    let bytes = val.to_le_bytes();
    let take = usize::from(byte_ct.clamp(1, 4));
    if let Some(slice) = bytes.get(..take) {
        w.write_raw(slice);
    }
}

fn with_suffix(prefix: &Path, suffix: &str) -> std::path::PathBuf {
    let mut os = prefix.as_os_str().to_os_string();
    os.push(suffix);
    std::path::PathBuf::from(os)
}
