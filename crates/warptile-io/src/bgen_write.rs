//! `BGEN v1.2` (`Layout = 2`, 8-bit unphased) binary stream writer supporting uncompressed (`0`),
//! UK Biobank `zlib` (`1`), and `Zstd` (`2`) SNP probability blocks.

use std::io::{Read, Write};
use std::path::Path;

use flate2::Compression as ZlibCompression;
use flate2::write::ZlibEncoder;
use warptile_capsule::WarpCapsuleData;
use warptile_core::wire::WireWriter;
use warptile_core::{
    CallabilityBand, ContigId, CoreError, GenotypeCall, MissingQuality, PartitionKind,
    PloidyException, RefBlockAttrs, ReferenceBlockInterval,
};
use warptile_stripe::encode_gp;

use crate::bgen::{
    BGEN_FLAG_LAYOUT_2, BGEN_FLAG_SAMPLE_IDS, BGEN_FLAG_ZLIB, BGEN_FLAG_ZSTD, BGEN_HEADER_LEN,
    BGEN_MAGIC, BGEN_MAX_BLOCK_BYTES, BgenGenotypeProb, BgenVariantRecord,
};
use crate::bgen_ingest::{ImputedAllele, MAX_IMPUTED_CALLS, make_imputed_record};

/// Compression codec for `BGEN v1.2` SNP probability blocks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BgenCompression {
    /// `CompressedSNPBlocks = 0` (uncompressed).
    None,
    /// `CompressedSNPBlocks = 1` (`zlib`, UK Biobank standard).
    Zlib,
    /// `CompressedSNPBlocks = 2` (Zstandard).
    Zstd,
}

impl BgenCompression {
    const fn flag_bits(self) -> u32 {
        match self {
            Self::None => 0,
            Self::Zlib => BGEN_FLAG_ZLIB,
            Self::Zstd => BGEN_FLAG_ZSTD,
        }
    }
}

/// Writes a spec-compliant `BGEN v1.2` (`Layout = 2`, 8-bit unphased probabilities) stream using
/// the requested `compression` (`None`, UK Biobank `Zlib`, or `Zstd`) and optional embedded sample
/// identifier block.
///
/// # Errors
/// Returns [`CoreError::Codec`], [`CoreError::IntegerOverflow`], or [`CoreError::Storage`] on
/// invalid inputs or I/O failure.
pub fn write_bgen_v12_with_compression<W: Write>(
    writer: &mut W,
    samples: &[String],
    variants: &[BgenVariantRecord],
    compression: BgenCompression,
    include_sample_ids: bool,
) -> Result<(), CoreError> {
    let n_samples = u32::try_from(samples.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "BGEN sample count",
    })?;
    let n_variants = u32::try_from(variants.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "BGEN variant count",
    })?;

    let sample_bytes = if include_sample_ids {
        let mut sb = WireWriter::new();
        sb.write_u32(0);
        sb.write_u32(n_samples);
        for sample in samples {
            write_str_u16(&mut sb, sample, "BGEN sample identifier")?;
        }
        let l_si = u32::try_from(sb.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "BGEN sample block length",
        })?;
        let mut bytes = sb.into_bytes();
        if let Some(prefix) = bytes.get_mut(0..4) {
            prefix.copy_from_slice(&l_si.to_le_bytes());
        }
        bytes
    } else {
        Vec::new()
    };

    let l_si = u32::try_from(sample_bytes.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "BGEN sample block length",
    })?;
    let offset = BGEN_HEADER_LEN
        .checked_add(l_si)
        .ok_or(CoreError::IntegerOverflow {
            context: "BGEN header offset",
        })?;
    let flags = BGEN_FLAG_LAYOUT_2
        | compression.flag_bits()
        | if include_sample_ids {
            BGEN_FLAG_SAMPLE_IDS
        } else {
            0
        };

    let mut header = WireWriter::with_capacity(24);
    header.write_u32(offset);
    header.write_u32(BGEN_HEADER_LEN);
    header.write_u32(n_variants);
    header.write_u32(n_samples);
    header.write_raw(&BGEN_MAGIC);
    header.write_u32(flags);

    write_all(writer, header.as_slice())?;
    if !sample_bytes.is_empty() {
        write_all(writer, &sample_bytes)?;
    }

    for variant in variants {
        if variant.calls.len() != samples.len() {
            return Err(CoreError::Codec(
                "BGEN variant call count does not match sample count".to_owned(),
            ));
        }
        if variant.alleles.len() != 2 {
            return Err(CoreError::Codec(
                "BGEN v1.2 writer requires biallelic variants (K=2)".to_owned(),
            ));
        }
        write_all(writer, &encode_variant_id_block(variant)?)?;
        write_all(
            writer,
            &encode_variant_prob_block(n_samples, variant, compression)?,
        )?;
    }
    Ok(())
}

fn encode_variant_id_block(variant: &BgenVariantRecord) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    write_str_u16(&mut w, &variant.variant_id, "BGEN variant_id")?;
    write_str_u16(&mut w, &variant.rsid, "BGEN rsid")?;
    write_str_u16(&mut w, &variant.chrom, "BGEN chrom")?;
    w.write_u32(variant.pos_1based);
    let k = u16::try_from(variant.alleles.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "BGEN K alleles",
    })?;
    w.write_u16(k);
    for allele in &variant.alleles {
        w.write_str_u32(allele)?;
    }
    Ok(w.into_bytes())
}

fn encode_variant_prob_block(
    n_samples: u32,
    variant: &BgenVariantRecord,
    compression: BgenCompression,
) -> Result<Vec<u8>, CoreError> {
    let (mut p_min, mut p_max) = (u8::MAX, 0_u8);
    for call in &variant.calls {
        let ploidy = call.ploidy();
        if ploidy > 2 {
            return Err(CoreError::Codec(
                "BGEN v1.2 writer supports ploidy 0..=2".to_owned(),
            ));
        }
        p_min = p_min.min(ploidy);
        p_max = p_max.max(ploidy);
    }
    if variant.calls.is_empty() {
        p_min = 0;
    }

    let mut plain = WireWriter::with_capacity(10 + variant.calls.len().saturating_mul(3));
    plain.write_u32(n_samples);
    plain.write_u16(2);
    plain.write_u8(p_min);
    plain.write_u8(p_max);
    for call in &variant.calls {
        plain.write_u8((call.ploidy() & 0x3F) | if call.is_missing() { 0x80 } else { 0 });
    }
    plain.write_u8(0); // phased = 0
    plain.write_u8(8); // B = 8 bits/prob

    for call in &variant.calls {
        match *call {
            BgenGenotypeProb::Diploid {
                p_hom_ref,
                p_het,
                p_hom_alt,
            } => {
                let [q0, q1, _] = encode_gp([p_hom_ref, p_het, p_hom_alt]).ok_or_else(|| {
                    CoreError::Codec("invalid diploid genotype probabilities".to_owned())
                })?;
                plain.write_raw(&[q0, q1]);
            }
            BgenGenotypeProb::Haploid { p_ref, p_alt } => {
                let [q0, _, _] = encode_gp([p_ref, p_alt, 0.0]).ok_or_else(|| {
                    CoreError::Codec("invalid haploid genotype probabilities".to_owned())
                })?;
                plain.write_u8(q0);
            }
            BgenGenotypeProb::Missing { ploidy: 0 } => {}
            BgenGenotypeProb::Missing { ploidy: 1 } => plain.write_u8(0),
            BgenGenotypeProb::Missing { ploidy: 2 } => plain.write_raw(&[0, 0]),
            BgenGenotypeProb::Missing { .. } => {
                return Err(CoreError::Codec(
                    "unsupported missing ploidy in BGEN v1.2".to_owned(),
                ));
            }
        }
    }

    let raw = plain.into_bytes();
    let d_len = u32::try_from(raw.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "BGEN uncompressed block",
    })?;
    if d_len > BGEN_MAX_BLOCK_BYTES {
        return Err(CoreError::Codec(
            "BGEN uncompressed block exceeds cap".to_owned(),
        ));
    }
    match compression {
        BgenCompression::None => {
            let mut out = WireWriter::with_capacity(4 + raw.len());
            out.write_u32(d_len);
            out.write_raw(&raw);
            Ok(out.into_bytes())
        }
        BgenCompression::Zlib => {
            let mut enc = ZlibEncoder::new(Vec::new(), ZlibCompression::default());
            enc.write_all(&raw)
                .map_err(|e| CoreError::Codec(format!("BGEN zlib compress failed: {e}")))?;
            let compressed = enc
                .finish()
                .map_err(|e| CoreError::Codec(format!("BGEN zlib finish failed: {e}")))?;
            frame_compressed(d_len, &compressed)
        }
        BgenCompression::Zstd => {
            let compressed = zstd::bulk::compress(&raw, 3)
                .map_err(|e| CoreError::Codec(format!("BGEN zstd compress failed: {e}")))?;
            frame_compressed(d_len, &compressed)
        }
    }
}

fn frame_compressed(d_len: u32, compressed: &[u8]) -> Result<Vec<u8>, CoreError> {
    let c_len = u32::try_from(compressed.len())
        .map_err(|_| CoreError::IntegerOverflow {
            context: "BGEN compressed block",
        })?
        .checked_add(4)
        .ok_or(CoreError::IntegerOverflow { context: "BGEN C" })?;
    let mut out = WireWriter::with_capacity(8 + compressed.len());
    out.write_u32(c_len);
    out.write_u32(d_len);
    out.write_raw(compressed);
    Ok(out.into_bytes())
}

fn write_str_u16(w: &mut WireWriter, text: &str, context: &'static str) -> Result<(), CoreError> {
    w.write_u16(u16::try_from(text.len()).map_err(|_| CoreError::IntegerOverflow { context })?);
    w.write_raw(text.as_bytes());
    Ok(())
}

fn write_all<W: Write>(writer: &mut W, bytes: &[u8]) -> Result<(), CoreError> {
    writer
        .write_all(bytes)
        .map_err(|e| CoreError::Storage(format!("BGEN write error: {e}")))
}

/// Normalizes UK Biobank leading-zero chromosomes (`01`..`09` -> `1`..`9`) and PLINK numeric
/// sex/mitochondrial codes (`23` -> `X`, `24` -> `Y`, `25`/`XY` -> `X`, `26` -> `MT`).
#[must_use]
pub(crate) fn normalize_imputed_chrom(raw: &str) -> &str {
    match raw.trim() {
        "01" => "1",
        "02" => "2",
        "03" => "3",
        "04" => "4",
        "05" => "5",
        "06" => "6",
        "07" => "7",
        "08" => "8",
        "09" => "9",
        "23" | "25" | "XY" | "xy" => "X",
        "24" => "Y",
        "26" => "MT",
        other => other,
    }
}

pub(crate) fn parse_sample_sex(raw: &str) -> warptile_core::SexKaryotype {
    match raw.trim() {
        "1" | "M" | "m" | "male" | "MALE" => warptile_core::SexKaryotype::XY,
        "2" | "F" | "f" | "female" | "FEMALE" => warptile_core::SexKaryotype::XX,
        _ => warptile_core::SexKaryotype::Unknown,
    }
}

/// Rounds a finite dosage-unit value in `0.0..=131_071.0` to `i32` without truncating `as` casts
/// (covers `2.0 * DOSAGE_UNITS = 65_536` and `2.0 * 16_384 = 32_768` exactly).
pub(crate) fn rounded_i32(value: f64) -> i32 {
    let mut rem = value.round().clamp(0.0, 131_071.0);
    let mut out = 0_i32;
    for shift in (0_u32..17).rev() {
        let bit = 1_i32 << shift;
        let step = f64::from(bit);
        if rem >= step {
            out |= bit;
            rem -= step;
        }
    }
    out
}

pub(crate) fn push_imputed_call(
    cap: &mut WarpCapsuleData,
    allele: &ImputedAllele,
    contig: ContigId,
    pos_0based: u32,
    partition: PartitionKind,
    gt: GenotypeCall,
    ploidy_override: Option<PloidyException>,
) {
    if partition == PartitionKind::GermlineDiploid && gt.is_called_ref_only() {
        let end_0based_excl = pos_0based.saturating_add(1);
        let attrs = RefBlockAttrs {
            missing: MissingQuality::of(None, None),
            ploidy: ploidy_override,
            sites_only: false,
            listed: false,
            phased: gt.phased,
            called_first: gt.is_written_first(0),
            one_copy: gt.one_copy(),
        };
        let band = CallabilityBand::from_call(None, None, 0);
        if let Some(prev) = cap.ref_blocks.last_mut()
            && prev.contig == contig
            && prev.band == band
            && prev.attrs == attrs
            && prev.end_0based_excl == pos_0based
        {
            prev.end_0based_excl = end_0based_excl;
            return;
        }
        cap.ref_blocks.push(ReferenceBlockInterval {
            contig,
            start_0based: pos_0based,
            end_0based_excl,
            band,
            min_dp: 0,
            min_gq: 0,
            attrs,
        });
        return;
    }
    cap.records
        .push(make_imputed_record(allele, partition, gt, ploidy_override));
}

pub(crate) fn check_bgen_header_budget(path: &Path) -> Result<(), CoreError> {
    let mut f = std::fs::File::open(path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
    let mut prefix = [0_u8; 16];
    if f.read_exact(&mut prefix).is_err() {
        return Ok(());
    }
    let m = u32::from_le_bytes([prefix[8], prefix[9], prefix[10], prefix[11]]);
    let n = u32::from_le_bytes([prefix[12], prefix[13], prefix[14], prefix[15]]);
    let total = u64::from(m).saturating_mul(u64::from(n));
    if total > MAX_IMPUTED_CALLS {
        return Err(CoreError::Codec(format!(
            "BGEN file {} declares {total} calls ({m} variants x {n} samples), exceeding the \
             in-memory cap of {MAX_IMPUTED_CALLS}; split by chromosome or region",
            path.display()
        )));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vcf_ingest::DOSAGE_UNITS;

    #[test]
    fn ds_2_0_produces_zero_residual_and_ukb_plink_chroms_normalize() {
        let unit_div = DOSAGE_UNITS / 2;
        let diff = (rounded_i32(2.0 * f64::from(unit_div)) - 2 * unit_div) * 2;
        assert_eq!(diff, 0, "confident hom-alt DS=2.0 must produce 0 residual");
        assert_eq!(normalize_imputed_chrom("01"), "1");
        assert_eq!(normalize_imputed_chrom("09"), "9");
        assert_eq!(normalize_imputed_chrom("23"), "X");
        assert_eq!(normalize_imputed_chrom("24"), "Y");
        assert_eq!(normalize_imputed_chrom("25"), "X");
        assert_eq!(normalize_imputed_chrom("XY"), "X");
        assert_eq!(normalize_imputed_chrom("26"), "MT");
    }
}
