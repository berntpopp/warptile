//! Open-standard `BGEN v1.2` (Layout 2, Zstd-compressed, 8-bit probability storage) writer and
//! OOM-hardened verification reader for imputed genotype probabilities (`GP`) and hardcall cohorts.

use std::io::{Read, Write};

use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_stripe::encode_gp;

/// Official BGEN v1.2 4-byte magic signature (`"bgen"`).
pub const BGEN_MAGIC: [u8; 4] = *b"bgen";
/// Fixed BGEN v1.2 header block length (`L_h = 20`, zero free-data bytes).
pub const BGEN_HEADER_LEN: u32 = 20;
/// Flag bits `0..=1`: `CompressedSNPBlocks = 2` (Zstandard).
pub const BGEN_FLAG_ZSTD: u32 = 2;
/// Flag bits `2..=5`: `Layout = 2` (BGEN v1.2).
pub const BGEN_FLAG_LAYOUT_2: u32 = 2 << 2;
/// Flag bit `31`: `SampleIdentifiers = 1` (sample identifier block present).
pub const BGEN_FLAG_SAMPLE_IDS: u32 = 1 << 31;
/// Combined BGEN v1.2 flags emitted by [`write_bgen_v12`] (`Layout = 2`, `Zstd`, `SampleIds`).
pub const BGEN_V12_ZSTD_FLAGS: u32 = BGEN_FLAG_ZSTD | BGEN_FLAG_LAYOUT_2 | BGEN_FLAG_SAMPLE_IDS;
/// Hard OOM cap on sample count accepted by [`read_bgen_v12`] (`16,777,216` samples).
pub const BGEN_MAX_SAMPLES: u32 = 16 * 1024 * 1024;
/// Hard OOM cap on variant count accepted by [`read_bgen_v12`] (`16,777,216` variants).
pub const BGEN_MAX_VARIANTS: u32 = 16 * 1024 * 1024;
/// Hard OOM cap on a single uncompressed Layout-2 probability block (`64 MiB`).
pub const BGEN_MAX_BLOCK_BYTES: u32 = 64 * 1024 * 1024;

const INIT_DECOMPRESS_CAP: usize = 1024 * 1024;
const BGEN_ZSTD_LEVEL: i32 = 3;

/// Per-sample genotype probability distribution for one biallelic BGEN v1.2 variant.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BgenGenotypeProb {
    /// Diploid genotype probabilities `[P(0/0), P(0/1), P(1/1)]`.
    Diploid {
        /// Probability of homozygous reference (`0/0`).
        p_hom_ref: f64,
        /// Probability of heterozygous (`0/1`).
        p_het: f64,
        /// Probability of homozygous alternate (`1/1`).
        p_hom_alt: f64,
    },
    /// Haploid genotype probabilities `[P(0), P(1)]`.
    Haploid {
        /// Probability of haploid reference (`0`).
        p_ref: f64,
        /// Probability of haploid alternate (`1`).
        p_alt: f64,
    },
    /// Missing or zero-ploidy call carrying its declared ploidy (`0`, `1`, or `2`).
    Missing {
        /// Ploidy stored in bits `0..=5` of the BGEN v1.2 ploidy byte.
        ploidy: u8,
    },
}

impl BgenGenotypeProb {
    /// Constructs a hardcall probability entry from `dosage` and `ploidy`.
    #[must_use]
    pub const fn from_hardcall(dosage: u8, ploidy: u8) -> Self {
        match (ploidy, dosage) {
            (1, 0) => Self::Haploid {
                p_ref: 1.0,
                p_alt: 0.0,
            },
            (1, _) => Self::Haploid {
                p_ref: 0.0,
                p_alt: 1.0,
            },
            (2, 0) => Self::Diploid {
                p_hom_ref: 1.0,
                p_het: 0.0,
                p_hom_alt: 0.0,
            },
            (2, 1) => Self::Diploid {
                p_hom_ref: 0.0,
                p_het: 1.0,
                p_hom_alt: 0.0,
            },
            (2, _) => Self::Diploid {
                p_hom_ref: 0.0,
                p_het: 0.0,
                p_hom_alt: 1.0,
            },
            (other, _) => Self::Missing {
                ploidy: if other > 63 { 63 } else { other },
            },
        }
    }

    /// Constructs a normalized diploid entry from `[P(0/0), P(0/1), P(1/1)]`.
    ///
    /// Invalid (non-finite, negative, or zero-sum) triples map to `Missing { ploidy: 2 }`.
    #[must_use]
    pub fn from_gp(gp: [f64; 3]) -> Self {
        let sum = gp[0] + gp[1] + gp[2];
        if !gp.iter().all(|v| v.is_finite() && *v >= 0.0) || !sum.is_finite() || sum <= 0.0 {
            return Self::Missing { ploidy: 2 };
        }
        Self::Diploid {
            p_hom_ref: gp[0] / sum,
            p_het: gp[1] / sum,
            p_hom_alt: gp[2] / sum,
        }
    }

    /// Returns the expected alternate allele dosage (`None` when missing).
    #[must_use]
    pub fn expected_dosage(self) -> Option<f64> {
        match self {
            Self::Diploid {
                p_het, p_hom_alt, ..
            } => Some(2.0_f64.mul_add(p_hom_alt, p_het)),
            Self::Haploid { p_alt, .. } => Some(p_alt),
            Self::Missing { .. } => None,
        }
    }

    /// Returns the declared ploidy of this call (`0`, `1`, or `2`).
    #[must_use]
    pub const fn ploidy(self) -> u8 {
        match self {
            Self::Diploid { .. } => 2,
            Self::Haploid { .. } => 1,
            Self::Missing { ploidy } => ploidy,
        }
    }

    /// Returns `true` if this call is missing.
    #[must_use]
    pub const fn is_missing(self) -> bool {
        matches!(self, Self::Missing { .. })
    }
}

/// Parsed BGEN v1.2 file header.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BgenHeader {
    /// Offset in bytes from byte 4 to the start of the first variant data block.
    pub offset: u32,
    /// Length of the header block (`L_h >= 20`).
    pub header_len: u32,
    /// Number of variant data blocks (`M`).
    pub n_variants: u32,
    /// Number of samples (`N`).
    pub n_samples: u32,
    /// Bit-packed BGEN header flags.
    pub flags: u32,
}

impl BgenHeader {
    /// Extracts `CompressedSNPBlocks` (bits `0..=1`: `0` = none, `1` = zlib, `2` = zstd).
    #[must_use]
    pub const fn compression_mode(self) -> u32 {
        self.flags & 0x03
    }

    /// Extracts `Layout` (bits `2..=5`: `2` for BGEN v1.2).
    #[must_use]
    pub const fn layout(self) -> u32 {
        (self.flags >> 2) & 0x0F
    }

    /// Extracts `SampleIdentifiers` (bit `31`).
    #[must_use]
    pub const fn has_sample_ids(self) -> bool {
        (self.flags & BGEN_FLAG_SAMPLE_IDS) != 0
    }
}

/// One variant record in a BGEN v1.2 file.
#[derive(Debug, Clone, PartialEq)]
pub struct BgenVariantRecord {
    /// Variant identifier (`vid`).
    pub variant_id: String,
    /// Reference SNP identifier (`rsid`).
    pub rsid: String,
    /// Chromosome / contig name.
    pub chrom: String,
    /// 1-based genomic position.
    pub pos_1based: u32,
    /// Allele strings (`alleles[0]` = REF, `alleles[1]` = ALT for biallelic sites).
    pub alleles: Vec<String>,
    /// Per-sample genotype probabilities (length must equal `samples.len()`).
    pub calls: Vec<BgenGenotypeProb>,
}

/// Decoded BGEN v1.2 file produced by [`read_bgen_v12`].
#[derive(Debug, Clone, PartialEq)]
pub struct BgenFile {
    /// Parsed header block.
    pub header: BgenHeader,
    /// Sample identifiers (empty if `SampleIdentifiers == 0`).
    pub samples: Vec<String>,
    /// Decoded variant records.
    pub variants: Vec<BgenVariantRecord>,
}

/// Writes a spec-compliant `BGEN v1.2` (`Layout = 2`, `CompressedSNPBlocks = 2` Zstd,
/// `SampleIdentifiers = 1`, `8`-bit unphased probabilities) stream to `writer`.
///
/// # Errors
/// Returns [`CoreError::Codec`], [`CoreError::IntegerOverflow`], or [`CoreError::Storage`]
/// if inputs violate BGEN v1.2 constraints or writing fails.
pub fn write_bgen_v12<W: Write>(
    writer: &mut W,
    samples: &[String],
    variants: &[BgenVariantRecord],
) -> Result<(), CoreError> {
    let n_samples = len_u32(samples.len(), "BGEN sample count")?;
    let n_variants = len_u32(variants.len(), "BGEN variant count")?;

    let mut sample_block = WireWriter::new();
    sample_block.write_u32(0);
    sample_block.write_u32(n_samples);
    for sample in samples {
        write_str_u16(&mut sample_block, sample, "BGEN sample identifier")?;
    }
    let l_si = len_u32(sample_block.len(), "BGEN sample block length")?;
    let mut sample_bytes = sample_block.into_bytes();
    if let Some(prefix) = sample_bytes.get_mut(0..4) {
        prefix.copy_from_slice(&l_si.to_le_bytes());
    }

    let offset = BGEN_HEADER_LEN
        .checked_add(l_si)
        .ok_or(CoreError::IntegerOverflow {
            context: "BGEN header offset",
        })?;
    let mut header = WireWriter::with_capacity(24);
    header.write_u32(offset);
    header.write_u32(BGEN_HEADER_LEN);
    header.write_u32(n_variants);
    header.write_u32(n_samples);
    header.write_raw(&BGEN_MAGIC);
    header.write_u32(BGEN_V12_ZSTD_FLAGS);

    write_all(writer, header.as_slice())?;
    write_all(writer, &sample_bytes)?;

    for variant in variants {
        ensure(
            variant.calls.len() == samples.len(),
            "BGEN variant call count does not match sample count",
        )?;
        ensure(
            variant.alleles.len() == 2,
            "BGEN v1.2 writer requires biallelic variants (K=2)",
        )?;
        write_all(writer, &encode_variant_id_block(variant)?)?;
        write_all(writer, &encode_variant_prob_block(n_samples, variant)?)?;
    }
    Ok(())
}

/// Reads and strictly validates a `BGEN v1.2` (`Layout = 2`, 8-bit unphased) byte buffer with
/// hard OOM caps on sample count, variant count, and per-variant decompressed payload size.
///
/// # Errors
/// Returns [`CoreError::Codec`], [`CoreError::WireEof`], or [`CoreError::IntegerOverflow`] on
/// malformed headers, truncated streams, unsupported modes, or cap violations.
pub fn read_bgen_v12(bytes: &[u8]) -> Result<BgenFile, CoreError> {
    let mut cur = WireCursor::new(bytes);
    let header = parse_header(&mut cur, bytes.len())?;
    let samples = if header.has_sample_ids() {
        parse_sample_block(&mut cur, header)?
    } else {
        Vec::new()
    };

    let data_start = 4usize
        .checked_add(to_usize(header.offset, "BGEN offset")?)
        .ok_or(CoreError::IntegerOverflow {
            context: "BGEN data start",
        })?;
    ensure(
        cur.position() <= data_start && data_start <= bytes.len(),
        "invalid BGEN variant data offset",
    )?;
    let _ = cur.read_slice(data_start.saturating_sub(cur.position()))?;

    let m_usize = to_usize(header.n_variants, "BGEN variant count")?;
    let mut variants = Vec::with_capacity(m_usize.min(cur.remaining() / 16));
    for _ in 0..m_usize {
        variants.push(parse_variant(&mut cur, header)?);
    }
    ensure(cur.is_eof(), "BGEN file contains trailing unread bytes")?;
    Ok(BgenFile {
        header,
        samples,
        variants,
    })
}

fn parse_header(cur: &mut WireCursor<'_>, total_len: usize) -> Result<BgenHeader, CoreError> {
    let offset = cur.read_u32()?;
    let header_len = cur.read_u32()?;
    ensure(
        header_len >= BGEN_HEADER_LEN && offset >= header_len,
        "invalid BGEN header_len or offset",
    )?;
    let n_variants = cur.read_u32()?;
    let n_samples = cur.read_u32()?;
    ensure(
        n_variants <= BGEN_MAX_VARIANTS,
        "BGEN variant count exceeds OOM cap",
    )?;
    ensure(
        n_samples <= BGEN_MAX_SAMPLES,
        "BGEN sample count exceeds OOM cap",
    )?;
    ensure(cur.read_array::<4>()? == BGEN_MAGIC, "invalid BGEN magic")?;
    let _ = cur.read_slice(to_usize(header_len - BGEN_HEADER_LEN, "BGEN free data")?)?;
    let flags = cur.read_u32()?;

    let header = BgenHeader {
        offset,
        header_len,
        n_variants,
        n_samples,
        flags,
    };
    ensure(header.layout() == 2, "unsupported BGEN layout (expected 2)")?;
    let comp = header.compression_mode();
    ensure(
        comp == 0 || comp == BGEN_FLAG_ZSTD,
        "unsupported BGEN compression mode",
    )?;
    let data_start =
        4usize
            .checked_add(to_usize(offset, "BGEN offset")?)
            .ok_or(CoreError::IntegerOverflow {
                context: "BGEN data start",
            })?;
    if data_start > total_len {
        return Err(CoreError::WireEof {
            needed: data_start,
            remaining: total_len,
        });
    }
    Ok(header)
}

fn parse_sample_block(
    cur: &mut WireCursor<'_>,
    header: BgenHeader,
) -> Result<Vec<String>, CoreError> {
    let l_si = cur.read_u32()?;
    ensure(l_si >= 8, "BGEN sample block L_SI < 8")?;
    let si_n = cur.read_u32()?;
    ensure(
        si_n == header.n_samples,
        "BGEN sample block N mismatches header",
    )?;
    let body = cur.read_slice(to_usize(l_si - 8, "BGEN sample block body")?)?;
    let mut body_cur = WireCursor::new(body);
    let n_usize = to_usize(si_n, "BGEN sample count")?;
    if n_usize
        .checked_mul(2)
        .is_none_or(|min_b| min_b > body_cur.remaining())
    {
        return Err(CoreError::WireEof {
            needed: n_usize.saturating_mul(2),
            remaining: body_cur.remaining(),
        });
    }
    let mut samples = Vec::with_capacity(n_usize);
    for _ in 0..n_usize {
        samples.push(read_str_u16(&mut body_cur)?);
    }
    ensure(body_cur.is_eof(), "BGEN sample block has trailing bytes")?;
    Ok(samples)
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
) -> Result<Vec<u8>, CoreError> {
    let (mut p_min, mut p_max) = (u8::MAX, 0u8);
    for call in &variant.calls {
        let ploidy = call.ploidy();
        ensure(ploidy <= 2, "BGEN v1.2 writer supports ploidy 0..=2")?;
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
                let [q0, q1, _] = encode_gp([p_hom_ref, p_het, p_hom_alt])
                    .ok_or_else(|| codec_err("invalid diploid genotype probabilities"))?;
                plain.write_raw(&[q0, q1]);
            }
            BgenGenotypeProb::Haploid { p_ref, p_alt } => {
                let [q0, _, _] = encode_gp([p_ref, p_alt, 0.0])
                    .ok_or_else(|| codec_err("invalid haploid genotype probabilities"))?;
                plain.write_u8(q0);
            }
            BgenGenotypeProb::Missing { ploidy: 0 } => {}
            BgenGenotypeProb::Missing { ploidy: 1 } => plain.write_u8(0),
            BgenGenotypeProb::Missing { ploidy: 2 } => plain.write_raw(&[0, 0]),
            BgenGenotypeProb::Missing { .. } => {
                return Err(codec_err("unsupported missing ploidy in BGEN v1.2"));
            }
        }
    }

    let raw = plain.into_bytes();
    let d_len = len_u32(raw.len(), "BGEN uncompressed block")?;
    ensure(
        d_len <= BGEN_MAX_BLOCK_BYTES,
        "BGEN uncompressed block exceeds cap",
    )?;
    let compressed = zstd::bulk::compress(&raw, BGEN_ZSTD_LEVEL)
        .map_err(|e| codec_err(format!("BGEN zstd compress failed: {e}")))?;
    let c_len = len_u32(compressed.len(), "BGEN compressed block")?
        .checked_add(4)
        .ok_or(CoreError::IntegerOverflow { context: "BGEN C" })?;

    let mut out = WireWriter::with_capacity(8 + compressed.len());
    out.write_u32(c_len);
    out.write_u32(d_len);
    out.write_raw(&compressed);
    Ok(out.into_bytes())
}

fn parse_variant(
    cur: &mut WireCursor<'_>,
    header: BgenHeader,
) -> Result<BgenVariantRecord, CoreError> {
    let variant_id = read_str_u16(cur)?;
    let rsid = read_str_u16(cur)?;
    let chrom = read_str_u16(cur)?;
    let pos_1based = cur.read_u32()?;
    let k_alleles = cur.read_u16()?;
    ensure(k_alleles >= 2, "BGEN variant has fewer than 2 alleles")?;
    let k_usize = usize::from(k_alleles);
    if k_usize
        .checked_mul(4)
        .is_none_or(|min_b| min_b > cur.remaining())
    {
        return Err(CoreError::WireEof {
            needed: k_usize.saturating_mul(4),
            remaining: cur.remaining(),
        });
    }
    let mut alleles = Vec::with_capacity(k_usize);
    for _ in 0..k_usize {
        alleles.push(cur.read_str_u32()?);
    }

    let c_len = cur.read_u32()?;
    let payload = if header.compression_mode() == BGEN_FLAG_ZSTD {
        ensure(c_len >= 4, "BGEN compressed block C < 4")?;
        let d_len = cur.read_u32()?;
        let compressed = cur.read_slice(to_usize(c_len - 4, "BGEN compressed length")?)?;
        decompress_bounded(compressed, d_len)?
    } else {
        ensure(
            c_len <= BGEN_MAX_BLOCK_BYTES,
            "BGEN uncompressed block exceeds cap",
        )?;
        cur.read_slice(to_usize(c_len, "BGEN uncompressed length")?)?
            .to_vec()
    };

    let calls = decode_prob_payload(&payload, header.n_samples, k_alleles)?;
    Ok(BgenVariantRecord {
        variant_id,
        rsid,
        chrom,
        pos_1based,
        alleles,
        calls,
    })
}

fn decode_prob_payload(
    payload: &[u8],
    expected_n: u32,
    expected_k: u16,
) -> Result<Vec<BgenGenotypeProb>, CoreError> {
    let mut cur = WireCursor::new(payload);
    let (block_n, block_k) = (cur.read_u32()?, cur.read_u16()?);
    ensure(
        block_n == expected_n && block_k == expected_k && block_k == 2,
        "BGEN probability block N/K mismatch or non-biallelic",
    )?;
    let (p_min, p_max) = (cur.read_u8()?, cur.read_u8()?);
    ensure(p_min <= p_max && p_max <= 63, "invalid BGEN ploidy bounds")?;
    let n_usize = to_usize(block_n, "BGEN block N")?;
    let ploidy_bytes = cur.read_slice(n_usize)?;
    ensure(
        cur.read_u8()? == 0 && cur.read_u8()? == 8,
        "unsupported BGEN phased or bits/prob (expected unphased 8-bit)",
    )?;

    let mut calls = Vec::with_capacity(n_usize);
    for &pbyte in ploidy_bytes {
        let is_missing = (pbyte & 0x80) != 0;
        let ploidy = pbyte & 0x3F;
        ensure(
            ploidy >= p_min && ploidy <= p_max,
            "BGEN sample ploidy outside declared bounds",
        )?;
        match ploidy {
            0 => calls.push(BgenGenotypeProb::Missing { ploidy: 0 }),
            1 => {
                let q0 = cur.read_u8()?;
                if is_missing {
                    calls.push(BgenGenotypeProb::Missing { ploidy: 1 });
                } else {
                    calls.push(BgenGenotypeProb::Haploid {
                        p_ref: f64::from(q0) / 255.0,
                        p_alt: f64::from(255u8.saturating_sub(q0)) / 255.0,
                    });
                }
            }
            2 => {
                let (q0, q1) = (cur.read_u8()?, cur.read_u8()?);
                if is_missing {
                    calls.push(BgenGenotypeProb::Missing { ploidy: 2 });
                } else {
                    let sum01 = u16::from(q0) + u16::from(q1);
                    ensure(sum01 <= 255, "BGEN diploid probabilities sum exceeds 255")?;
                    let q2 = u8::try_from(255u16 - sum01).unwrap_or(0);
                    calls.push(BgenGenotypeProb::Diploid {
                        p_hom_ref: f64::from(q0) / 255.0,
                        p_het: f64::from(q1) / 255.0,
                        p_hom_alt: f64::from(q2) / 255.0,
                    });
                }
            }
            _ => return Err(codec_err("unsupported BGEN biallelic ploidy > 2")),
        }
    }
    ensure(cur.is_eof(), "BGEN probability block has trailing bytes")?;
    Ok(calls)
}

fn decompress_bounded(compressed: &[u8], expected_len: u32) -> Result<Vec<u8>, CoreError> {
    ensure(
        expected_len <= BGEN_MAX_BLOCK_BYTES,
        "BGEN declared uncompressed length exceeds cap",
    )?;
    let expected_usize = to_usize(expected_len, "BGEN uncompressed length")?;
    let init_cap = compressed
        .len()
        .saturating_mul(4)
        .min(INIT_DECOMPRESS_CAP)
        .min(expected_usize);
    let decoder = zstd::stream::read::Decoder::new(compressed)
        .map_err(|e| codec_err(format!("BGEN zstd init failed: {e}")))?;
    let mut bounded = decoder.take(u64::from(expected_len).saturating_add(1));
    let mut out = Vec::with_capacity(init_cap);
    bounded
        .read_to_end(&mut out)
        .map_err(|e| codec_err(format!("BGEN zstd decompress failed: {e}")))?;
    ensure(
        out.len() == expected_usize,
        "BGEN decompressed length mismatch",
    )?;
    Ok(out)
}

fn ensure(cond: bool, msg: &str) -> Result<(), CoreError> {
    if cond {
        Ok(())
    } else {
        Err(CoreError::Codec(msg.to_owned()))
    }
}

fn codec_err(msg: impl Into<String>) -> CoreError {
    CoreError::Codec(msg.into())
}

fn write_str_u16(w: &mut WireWriter, text: &str, context: &'static str) -> Result<(), CoreError> {
    w.write_u16(u16::try_from(text.len()).map_err(|_| CoreError::IntegerOverflow { context })?);
    w.write_raw(text.as_bytes());
    Ok(())
}

fn read_str_u16(cur: &mut WireCursor<'_>) -> Result<String, CoreError> {
    let len = usize::from(cur.read_u16()?);
    std::str::from_utf8(cur.read_slice(len)?)
        .map(ToOwned::to_owned)
        .map_err(|e| codec_err(format!("invalid BGEN UTF-8 string: {e}")))
}

fn len_u32(len: usize, context: &'static str) -> Result<u32, CoreError> {
    u32::try_from(len).map_err(|_| CoreError::IntegerOverflow { context })
}

fn to_usize(val: u32, context: &'static str) -> Result<usize, CoreError> {
    usize::try_from(val).map_err(|_| CoreError::IntegerOverflow { context })
}

fn write_all<W: Write>(writer: &mut W, bytes: &[u8]) -> Result<(), CoreError> {
    writer
        .write_all(bytes)
        .map_err(|e| CoreError::Storage(format!("BGEN write error: {e}")))
}
