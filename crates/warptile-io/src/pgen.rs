//! Direct PLINK 2 `.pgen` (mode `0x10` variable-width header + dense `vrtype = 0` / sparse
//! `vrtype = {4, 6, 7}` `difflist` records), `.pvar`, and `.psam` writer and bounded verification
//! reader.

mod encode;
mod reader;

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use warptile_catalog::CarrierCall;
use warptile_core::wire::WireWriter;
use warptile_core::{
    ContigPloidyKind, CoreError, GenotypeCall, GlobalSubjectId, ParIntervals, SexKaryotype,
    expected_ploidy,
};

use self::encode::{
    encode_pgen_variant_record, sample_id_byte_width, u32_byte_width, write_le_u32_n,
};
pub use self::reader::{
    decode_pgen_variant_dosages, decode_pgen_variant_sparse, parse_pgen_header,
};
use crate::contig::classify_contig_ploidy;

/// Official PLINK 2 `.pgen` 2-byte magic signature (`0x6c, 0x1b`).
pub const PGEN_MAGIC: [u8; 2] = [0x6c, 0x1b];
/// Official PLINK 2 `.pgen` mode `0x10` (variable-width header with explicit types & lengths).
pub const PGEN_MODE_VARIABLE: u8 = 0x10;
/// Number of variants indexed per `vblock_fpos` entry in `.pgen`.
pub const PGEN_VARIANTS_PER_BLOCK: usize = 65_536;
/// Number of sparse exception entries per `difflist` group in PLINK 2 `.pgen`.
pub const PGEN_DIFFLIST_GROUP_SIZE: usize = 64;
/// Maximum `variant_ct` permitted by C++ `pgenlib` (`kPglMaxVariantCt`).
pub const PGEN_MAX_VARIANT_CT: u32 = 0x7fff_fffd;
/// Maximum `sample_ct` permitted by C++ `pgenlib` (`kPglMaxSampleCt`).
pub const PGEN_MAX_SAMPLE_CT: u32 = 0x7fff_fffe;
/// C++ `pgenlib` `kPglMaxDifflistLenDivisor` (`L <= sample_ct / 8`).
pub(crate) const PGEN_MAX_DIFFLIST_DIVISOR: u32 = 8;

/// Two-bit PLINK 2 hardcall genotype code.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum PgenGenotype {
    /// Homozygous reference (`0/0` or haploid `0`, 2-bit code `00`).
    HomRef = 0,
    /// Heterozygous diploid (`0/1`, 2-bit code `01`).
    Het = 1,
    /// Homozygous alternate (`1/1`) or haploid alternate (`1`, 2-bit code `10`).
    HomAlt = 2,
    /// Missing or 0-ploidy uncallable (`./.` or `.`, 2-bit code `11`).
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

    /// Maps a [`GenotypeCall`] at `target_alt_1based` and optional `effective_ploidy` to its
    /// PLINK 2 2-bit genotype category.
    ///
    /// Per PLINK 2 specification, haploid ALT (`GT=1`, `effective_ploidy == Some(1)` or
    /// `gt.alleles.len() == 1`) encodes as [`Self::HomAlt`] (`10`), never [`Self::Het`] (`01`),
    /// and 0-ploidy (`XX`/`XO` on `chrY`) or missing calls encode as [`Self::Missing`] (`11`).
    #[must_use]
    pub fn from_genotype_call(
        gt: &GenotypeCall,
        target_alt_1based: u16,
        effective_ploidy: Option<u8>,
    ) -> Self {
        if effective_ploidy == Some(0) || gt.alleles.is_empty() {
            return Self::Missing;
        }
        if gt.alleles.iter().any(Option::is_none) {
            return Self::Missing;
        }
        let is_haploid = effective_ploidy == Some(1) || gt.alleles.len() == 1;
        let dosage = gt.alt_dosage_for(target_alt_1based);
        if is_haploid {
            if dosage >= 1 {
                Self::HomAlt
            } else if gt.is_hom_ref() {
                Self::HomRef
            } else {
                Self::Missing
            }
        } else if dosage >= 2 || gt.is_hom_alt(target_alt_1based) {
            Self::HomAlt
        } else if dosage == 1 {
            Self::Het
        } else {
            Self::HomRef
        }
    }

    /// Returns the numeric PLINK 2 hardcall dosage (`Some(0..=2)` or `None` for missing).
    #[must_use]
    pub const fn dosage(self) -> Option<u8> {
        match self {
            Self::HomRef => Some(0),
            Self::Het => Some(1),
            Self::HomAlt => Some(2),
            Self::Missing => None,
        }
    }

    /// Returns the valid PLINK 2 sparse `difflist` `vrtype` (`4`, `6`, or `7`) when `self` is a
    /// legal `difflist` background genotype, or `None` for [`Self::Het`] (`vrtype = 5` is reserved
    /// in PLINK 2 for zero-byte all-`HomRef` records and cannot carry a `difflist`).
    #[must_use]
    pub const fn difflist_vrtype(self) -> Option<u8> {
        match self {
            Self::HomRef => Some(4),
            Self::Het => None,
            Self::HomAlt => Some(6),
            Self::Missing => Some(7),
        }
    }
}

/// Sanitizes a `.psam` or `.pvar` TSV token by trimming outer whitespace/control bytes, replacing
/// interior ASCII whitespace or control characters with `'_'`, and substituting `fallback` when
/// empty.
#[must_use]
pub fn sanitize_plink_token(raw: &str, fallback: &str) -> String {
    let trimmed = raw.trim_matches(|c: char| c.is_ascii_whitespace() || c.is_ascii_control());
    if trimmed.is_empty() {
        return fallback.to_owned();
    }
    let mut out = String::with_capacity(trimmed.len());
    let mut prev_replaced = false;
    for ch in trimmed.chars() {
        if ch.is_ascii_whitespace() || ch.is_ascii_control() {
            if !prev_replaced {
                out.push('_');
                prev_replaced = true;
            }
        } else {
            out.push(ch);
            prev_replaced = false;
        }
    }
    if out.is_empty() {
        fallback.to_owned()
    } else {
        out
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

/// Sparse per-variant carrier lists written as a PLINK 2 `difflist` (`vrtype` `{4, 6, 7}`) or
/// dense `genovec` (`vrtype = 0`) record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PgenVariantRecord {
    /// Site metadata emitted in `.pvar`.
    pub site: PgenSiteMeta,
    /// Majority genotype assumed for all samples omitted from the exception lists.
    pub majority_genotype: PgenGenotype,
    /// 0-based sample indices carrying `HomRef` (used when `majority_genotype != HomRef`).
    pub hom_ref_carriers: Vec<u32>,
    /// 0-based sample indices carrying diploid `Het` (`0/1`).
    pub het_carriers: Vec<u32>,
    /// 0-based sample indices carrying `HomAlt` (`1/1`) or haploid ALT (`1`).
    pub hom_alt_carriers: Vec<u32>,
    /// 0-based sample indices that are missing (`./.`) or 0-ploidy uncallable (`XX` on `chrY`).
    pub missing_or_uncallable: Vec<u32>,
}

impl PgenVariantRecord {
    /// Creates a standard hom-ref-majority (`vrtype = 4` when sparse) variant record.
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

    /// Creates a hom-alt-majority (`vrtype = 6` when sparse) variant record where `1/1` is the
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

    /// Creates a missing-majority (`vrtype = 7` when sparse) variant record where `./.` is the
    /// implicit background genotype.
    #[must_use]
    pub const fn missing_majority(
        site: PgenSiteMeta,
        hom_ref_carriers: Vec<u32>,
        het_carriers: Vec<u32>,
        hom_alt_carriers: Vec<u32>,
    ) -> Self {
        Self {
            site,
            majority_genotype: PgenGenotype::Missing,
            hom_ref_carriers,
            het_carriers,
            hom_alt_carriers,
            missing_or_uncallable: Vec::new(),
        }
    }

    /// Builds a [`PgenVariantRecord`] directly from Warptile [`CarrierCall`]s and a
    /// [`GlobalSubjectId`] -> 0-based `.psam` sample-index map.
    ///
    /// Haploid ALT calls (`ploidy == 1 && dosage >= 1`, e.g. male non-PAR `chrX`/`chrY` or `chrM`)
    /// are encoded as [`PgenGenotype::HomAlt`] (`10`), and 0-ploidy or star-masked calls
    /// (`ploidy == 0 || star_dosage >= ploidy`) are encoded as [`PgenGenotype::Missing`] (`11`).
    #[must_use]
    pub fn from_warptile_carriers(
        site: PgenSiteMeta,
        carriers: &[CarrierCall],
        mut missing_or_uncallable: Vec<u32>,
        subject_to_index: &BTreeMap<GlobalSubjectId, u32>,
    ) -> Self {
        let mut het_carriers = Vec::new();
        let mut hom_alt_carriers = Vec::new();
        for call in carriers {
            let Some(&idx) = subject_to_index.get(&call.subject) else {
                continue;
            };
            if call.ploidy == 0 || call.star_dosage >= call.ploidy {
                missing_or_uncallable.push(idx);
            } else if (call.ploidy == 1 && call.dosage >= 1) || call.hom || call.dosage >= 2 {
                hom_alt_carriers.push(idx);
            } else if call.dosage == 1 {
                het_carriers.push(idx);
            }
        }
        Self::new(site, het_carriers, hom_alt_carriers, missing_or_uncallable)
    }

    /// Returns a copy of `self` with any 0-ploidy samples at this locus (e.g., `XX`/`XO` females
    /// on `chrY`) masked as [`PgenGenotype::Missing`] (`11`) rather than defaulting to `0/0`.
    #[must_use]
    pub fn with_zero_ploidy_masked(&self, samples: &[PgenSample], par: &ParIntervals) -> Self {
        let clean_contig = sanitize_plink_token(&self.site.contig, "chrUn");
        let kind = classify_contig_ploidy(&clean_contig);
        if kind != ContigPloidyKind::ChrY {
            return self.clone();
        }
        let pos_0based = self.site.pos_1based.saturating_sub(1);
        let mut zero_ploidy_ids = BTreeSet::new();
        for (idx, sample) in samples.iter().enumerate() {
            if matches!(sample.karyotype, SexKaryotype::XX | SexKaryotype::XO)
                && expected_ploidy(sample.karyotype, kind, pos_0based, par) == 0
                && let Ok(idx_u32) = u32::try_from(idx)
            {
                zero_ploidy_ids.insert(idx_u32);
            }
        }
        if zero_ploidy_ids.is_empty() {
            return self.clone();
        }
        let mut out = self.clone();
        out.hom_ref_carriers
            .retain(|id| !zero_ploidy_ids.contains(id));
        out.het_carriers.retain(|id| !zero_ploidy_ids.contains(id));
        out.hom_alt_carriers
            .retain(|id| !zero_ploidy_ids.contains(id));
        for id in zero_ploidy_ids {
            out.missing_or_uncallable.push(id);
        }
        out.missing_or_uncallable.sort_unstable();
        out.missing_or_uncallable.dedup();
        out
    }

    pub(super) fn collect_sorted_exceptions(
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
    /// Per-variant `vrtype` (`0` for dense 2-bit `genovec`, `4`/`6`/`7` for sparse `difflist`).
    pub variant_types: Vec<u8>,
    /// Per-variant encoded byte lengths.
    pub variant_lengths: Vec<u32>,
    /// Computed absolute file byte offset for every variant record.
    pub variant_offsets: Vec<u64>,
}

/// Writes a PLINK 2 mode `0x10` `.pgen` stream from [`PgenVariantRecord`]s.
///
/// # Errors
/// Returns [`CoreError::Codec`], [`CoreError::IntegerOverflow`], or [`CoreError::Storage`] on
/// out-of-range sample/variant counts or I/O errors.
pub fn write_pgen<W: Write>(
    mut writer: W,
    sample_ct: u32,
    variants: &[PgenVariantRecord],
) -> Result<(), CoreError> {
    if sample_ct > PGEN_MAX_SAMPLE_CT {
        return Err(CoreError::Codec(format!(
            "PGEN sample_ct {sample_ct} exceeds PGEN_MAX_SAMPLE_CT ({PGEN_MAX_SAMPLE_CT})"
        )));
    }
    let variant_ct = u32::try_from(variants.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN variant_ct (u32)",
    })?;
    if variant_ct > PGEN_MAX_VARIANT_CT {
        return Err(CoreError::Codec(format!(
            "PGEN variant_ct {variant_ct} exceeds PGEN_MAX_VARIANT_CT ({PGEN_MAX_VARIANT_CT})"
        )));
    }

    let mut encoded_records: Vec<(u8, Vec<u8>)> = Vec::with_capacity(variants.len());
    let mut max_len: u32 = 0;
    for var in variants {
        let (vrtype, payload) = encode_pgen_variant_record(sample_ct, var)?;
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

    // Per PLINK 2 spec (`PwcFinish`), each 65,536-variant block interleaves its packed vrtype
    // array followed by its variant record length array.
    for block in encoded_records.chunks(PGEN_VARIANTS_PER_BLOCK) {
        let mut packed_vrtypes = vec![0_u8; block.len().div_ceil(2)];
        for (local_idx, &(vrtype, _)) in block.iter().enumerate() {
            if let Some(slot) = packed_vrtypes.get_mut(local_idx / 2) {
                if local_idx % 2 == 0 {
                    *slot |= vrtype & 0x0F;
                } else {
                    *slot |= (vrtype & 0x0F) << 4;
                }
            }
        }
        hdr.write_raw(&packed_vrtypes);
        for (_, payload) in block {
            let len = u32::try_from(payload.len()).unwrap_or(u32::MAX);
            write_le_u32_n(&mut hdr, len, len_byte_ct);
        }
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

/// Writes a companion PLINK 2 `.pvar` variant table with sanitized TSV tokens.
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
        let chrom = sanitize_plink_token(&var.site.contig, "chrUn");
        let id = sanitize_plink_token(&var.site.id, ".");
        let ref_a = sanitize_plink_token(&var.site.ref_allele, "N");
        let alt_a = sanitize_plink_token(&var.site.alt_allele, ".");
        writeln!(
            writer,
            "{chrom}\t{}\t{id}\t{ref_a}\t{alt_a}",
            var.site.pos_1based.max(1)
        )
        .map_err(|e| CoreError::Storage(format!("write .pvar row: {e}")))?;
    }
    Ok(())
}

/// Writes a companion PLINK 2 `.psam` sample table with sanitized `#IID` tokens.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O failure.
pub fn write_psam<W: Write>(mut writer: W, samples: &[PgenSample]) -> Result<(), CoreError> {
    writeln!(writer, "#IID\tSEX")
        .map_err(|e| CoreError::Storage(format!("write .psam header: {e}")))?;
    for (idx, sample) in samples.iter().enumerate() {
        let fallback = format!("SAMPLE_{idx}");
        let iid = sanitize_plink_token(&sample.iid, &fallback);
        writeln!(writer, "{iid}\t{}", PgenSample::plink_sex(sample.karyotype))
            .map_err(|e| CoreError::Storage(format!("write .psam row: {e}")))?;
    }
    Ok(())
}

/// Writes a complete PLINK 2 fileset (`<prefix>.pgen`, `<prefix>.pvar`, `<prefix>.psam`),
/// automatically masking 0-ploidy `XX`/`XO` female samples on `chrY` as `Missing (11)`.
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
    let par = ParIntervals::grch38();
    let masked_variants: Vec<PgenVariantRecord> = variants
        .iter()
        .map(|v| v.with_zero_ploidy_masked(samples, &par))
        .collect();

    let pgen_path = with_suffix(prefix, ".pgen");
    let pvar_path = with_suffix(prefix, ".pvar");
    let psam_path = with_suffix(prefix, ".psam");

    let mut pgen_w = BufWriter::new(
        File::create(&pgen_path)
            .map_err(|e| CoreError::Storage(format!("create {}: {e}", pgen_path.display())))?,
    );
    write_pgen(&mut pgen_w, sample_ct, &masked_variants)?;
    pgen_w
        .flush()
        .map_err(|e| CoreError::Storage(format!("flush .pgen: {e}")))?;

    let mut pvar_w = BufWriter::new(
        File::create(&pvar_path)
            .map_err(|e| CoreError::Storage(format!("create {}: {e}", pvar_path.display())))?,
    );
    write_pvar(&mut pvar_w, &masked_variants)?;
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

fn with_suffix(prefix: &Path, suffix: &str) -> std::path::PathBuf {
    let mut os = prefix.as_os_str().to_os_string();
    os.push(suffix);
    std::path::PathBuf::from(os)
}
