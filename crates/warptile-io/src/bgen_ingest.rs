//! UK Biobank `BGEN v1.2` (`zlib` / `Zstd` / uncompressed) writer, Oxford `.sample` parser,
//! sparse-residual `WDSG` [`DosageColumn`] builder, `MaCH` `INFO` (`R^2`) calculator, and Warptile
//! capsule/dosage ingestion bridge.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use warptile_capsule::{HeaderTemplateStore, WarpCapsuleData, WarpCapsuleWriter};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallsetId, CapsuleVariantRecord, CoreError,
    EnvelopeCryptor, FieldId, GenotypeCall, GlobalSubjectId, LocalSubjectId, LocusAnchor,
    SexKaryotype, SubjectStripeId, VariantClass, WindowId, normalize_linear_allele,
};
use warptile_stripe::{DosageColumn, DosageEntry, encode_ds, encode_gp};

use crate::bgen::{BgenGenotypeProb, BgenVariantRecord, read_bgen_v12};
pub use crate::bgen_write::{BgenCompression, write_bgen_v12_with_compression};
use crate::contig::ContigRegistry;
use crate::vcf_export::CohortVariantSite;
use crate::vcf_ingest::{
    AlleleDosages, DOSAGE_UNITS, IngestedCallset, VcfIngestOptions, ploidy_exception,
};

/// Default sparse-residual threshold (`|dosage - hardcall| < 0.01` takes 0 bytes in `WDSG`).
pub const DEFAULT_RESIDUAL_THRESHOLD: f64 = 0.01;

/// One sample parsed from an Oxford `.sample` file accompanying a BGEN v1.2 dataset.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BgenSample {
    /// Primary identifier (`ID_1`, or `ID_2` when `ID_1` is absent/placeholder).
    pub id: String,
    /// Parsed sex karyotype (`1` -> `XY`, `2` -> `XX`, otherwise `Unknown`).
    pub karyotype: SexKaryotype,
}

/// Per-variant imputation quality summary computed during BGEN / PGEN ingestion.
#[derive(Debug, Clone, PartialEq)]
pub struct VariantInfoSummary {
    /// Contig identifier.
    pub contig: warptile_core::ContigId,
    /// 0-based position of the normalized allele.
    pub pos_0based: u32,
    /// Canonical allele identifier.
    pub allele_uid: AlleleUid,
    /// Mean alternate allele frequency (`sum(d_i) / AN`).
    pub alt_freq: Option<f64>,
    /// `MaCH` / IMPUTE `INFO` (`R^2 = Var(d) / [2 * p * (1 - p)]`).
    pub mach_r2: Option<f64>,
    /// Number of uncertain calls whose residual exceeded [`DEFAULT_RESIDUAL_THRESHOLD`].
    pub residual_count: u64,
}

/// Output of ingesting an imputed BGEN v1.2 or PLINK 2 PGEN dataset into Warptile callsets,
/// site index entries, sparse-residual `WDOS` dosage differences, and `MaCH` `INFO` summaries.
pub struct ImputedIngestOutput {
    /// Per-sample ingested callsets carrying best-guess hardcall genotypes.
    pub callsets: Vec<IngestedCallset>,
    /// Per-sample sex karyotypes inferred from `.sample` / `.psam` / `.fam`.
    pub sample_karyotypes: Vec<SexKaryotype>,
    /// Deduplicated variant sites for `StoreMeta`.
    pub sites: Vec<CohortVariantSite>,
    /// Sparse-residual allele dosages ready for `WDOS` / `WDSG` storage.
    pub allele_dosages: Vec<AlleleDosages>,
    /// Per-variant `MaCH` `INFO` (`R^2`) and allele frequency summaries.
    pub variant_info: Vec<VariantInfoSummary>,
}

/// Parses an Oxford `.sample` file (`ID_1 ID_2 missing [sex]` header + `0 0 0 [D]` type line).
///
/// # Errors
/// Returns [`CoreError::Codec`] if the header or type row is missing or a row lacks an ID column.
pub fn parse_bgen_sample_file(text: &str) -> Result<Vec<BgenSample>, CoreError> {
    let mut lines = text.lines().map(str::trim).filter(|line| !line.is_empty());
    let header_line = lines
        .next()
        .ok_or_else(|| CoreError::Codec("empty Oxford .sample file".to_owned()))?;
    let cols: Vec<&str> = header_line.split_whitespace().collect();
    if cols.len() < 2 {
        return Err(CoreError::Codec(
            "Oxford .sample header must contain at least ID_1 and ID_2".to_owned(),
        ));
    }
    let sex_col = cols
        .iter()
        .position(|c| c.eq_ignore_ascii_case("sex") || c.eq_ignore_ascii_case("gender"));
    let _types_line = lines.next().ok_or_else(|| {
        CoreError::Codec("Oxford .sample file missing second column-type line".to_owned())
    })?;

    let mut out = Vec::new();
    for (idx, line) in lines.enumerate() {
        let fields: Vec<&str> = line.split_whitespace().collect();
        let id1 = fields.first().copied().unwrap_or("");
        let id2 = fields.get(1).copied().unwrap_or("");
        let id = if !id2.is_empty() && id2 != "0" && id2 != "NA" {
            id2
        } else if !id1.is_empty() {
            id1
        } else {
            return Err(CoreError::Codec(format!(
                "Oxford .sample row {} has empty sample ID",
                idx + 3
            )));
        };
        let karyotype = sex_col
            .and_then(|c| fields.get(c).copied())
            .map_or(SexKaryotype::Unknown, parse_sample_sex);
        out.push(BgenSample {
            id: id.to_owned(),
            karyotype,
        });
    }
    Ok(out)
}

/// Computes exact `MaCH` / IMPUTE `INFO` (`R^2 = Var(d) / [2 * p * (1 - p)]`) and mean
/// alternate allele frequency `p = sum(d_i) / AN` over non-missing calls.
///
/// Matches `plink2 --glm` / `REGENIE` and `warptile-catalog`'s `DosageSummary::new`. Returns
/// `(alt_freq, mach_r2)` where `mach_r2` is `None` for monomorphic sites or mixed-ploidy sites.
#[must_use]
pub fn mach_info_r2(dosages: &[Option<f64>], ploidies: &[u8]) -> (Option<f64>, Option<f64>) {
    let mut n = 0_u64;
    let mut an = 0_u64;
    let mut sum_d = 0.0_f64;
    let mut sum_d2 = 0.0_f64;
    for (idx, ds_opt) in dosages.iter().enumerate() {
        let Some(d) = ds_opt.filter(|v| v.is_finite()) else {
            continue;
        };
        let ploidy = ploidies.get(idx).copied().unwrap_or(2);
        if ploidy == 0 {
            continue;
        }
        n = n.saturating_add(1);
        an = an.saturating_add(u64::from(ploidy));
        sum_d += d;
        sum_d2 = d.mul_add(d, sum_d2);
    }
    if an == 0 {
        return (None, None);
    }
    let an_f = u64_to_f64(an);
    let p = sum_d / an_f;
    let r2 = if an == n.saturating_mul(2) && n > 0 {
        let n_f = u64_to_f64(n);
        let expected = 2.0 * p * (1.0 - p);
        let mean = sum_d / n_f;
        let var = mean.mul_add(-mean, sum_d2 / n_f).max(0.0);
        (expected > 0.0).then_some(var / expected)
    } else {
        None
    };
    (Some(p), r2)
}

/// Builds a sparse-residual `WDSG` [`DosageColumn`] from BGEN v1.2 variant records.
///
/// Well-imputed calls whose residual `|d_i - g_hard| < threshold` (default `0.01`) are omitted
/// (0 extra bytes beyond `.wtl` hardcall bitplanes).
///
/// # Errors
/// Returns [`CoreError::Codec`] if a variant exceeds stripe width or fails quantization.
pub fn bgen_to_dosage_column(
    window: WindowId,
    stripe: SubjectStripeId,
    field_id: FieldId,
    generation: u64,
    variants: &[BgenVariantRecord],
    threshold: f64,
) -> Result<DosageColumn, CoreError> {
    let mut col = DosageColumn::new(window, stripe, field_id, generation);
    for (v_idx, variant) in variants.iter().enumerate() {
        let allele_idx = u32::try_from(v_idx).map_err(|_| CoreError::IntegerOverflow {
            context: "WDSG allele_idx",
        })?;
        let mut entries = Vec::new();
        for (s_idx, &call) in variant.calls.iter().enumerate() {
            let local =
                LocalSubjectId(
                    u16::try_from(s_idx).map_err(|_| CoreError::IntegerOverflow {
                        context: "WDSG LocalSubjectId",
                    })?,
                );
            let Some(ds) = call.expected_dosage() else {
                continue;
            };
            let hard = f64::from(best_guess_hardcall(call).0);
            if (ds - hard).abs() < threshold {
                continue;
            }
            let gp_q255 = match call {
                BgenGenotypeProb::Diploid {
                    p_hom_ref,
                    p_het,
                    p_hom_alt,
                } => encode_gp([p_hom_ref, p_het, p_hom_alt]),
                _ => None,
            };
            entries.push(DosageEntry {
                local,
                ds_q100: encode_ds(ds),
                gp_q255,
            });
        }
        if !entries.is_empty() {
            col.insert_sparse(allele_idx, entries)?;
        }
    }
    Ok(col)
}

/// Reads a `BGEN v1.2` file (and optional companion Oxford `.sample` file) into Warptile
/// callsets, site index entries, sparse-residual `AlleleDosages`, and `MaCH` `INFO` (`R^2`)
/// summaries.
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on I/O, format, or sample mismatches.
pub fn ingest_bgen_file(
    bgen_path: &Path,
    sample_path: Option<&Path>,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<ImputedIngestOutput, CoreError> {
    let bytes = std::fs::read(bgen_path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", bgen_path.display())))?;
    let bgen = read_bgen_v12(&bytes)?;
    let (sample_names, sample_karyotypes) = resolve_bgen_samples(&bgen, bgen_path, sample_path)?;

    let header_text = synthetic_imputed_vcf_header(&bgen.variants);
    let (header_sha, _) = header_store.ingest_vcf_header(&header_text)?;

    let mut capsules = init_capsules(&sample_names, header_sha, options)?;
    let mut sites = Vec::with_capacity(bgen.variants.len());
    let mut allele_dosages = Vec::with_capacity(bgen.variants.len());
    let mut variant_info = Vec::with_capacity(bgen.variants.len());

    for variant in &bgen.variants {
        let (site, dosage, info) = ingest_bgen_variant(variant, options, contigs, &mut capsules)?;
        sites.push(site);
        allele_dosages.push(dosage);
        variant_info.push(info);
    }

    let callsets = seal_capsules(capsules, options, cryptor)?;
    Ok(ImputedIngestOutput {
        callsets,
        sample_karyotypes,
        sites,
        allele_dosages,
        variant_info,
    })
}

pub(crate) struct ImputedAllele {
    pub(crate) uid: AlleleUid,
    pub(crate) anchor: LocusAnchor,
    pub(crate) payload: AllelePayload,
    pub(crate) record_id: Option<String>,
}

pub(crate) fn make_imputed_record(
    allele: &ImputedAllele,
    partition: warptile_core::PartitionKind,
    gt: GenotypeCall,
    ploidy_override: Option<warptile_core::PloidyException>,
    called: bool,
) -> CapsuleVariantRecord {
    CapsuleVariantRecord {
        allele_uid: allele.uid,
        anchor: allele.anchor.clone(),
        payload: allele.payload.clone(),
        flags: AlleleFlags::empty(),
        partition,
        gt,
        ploidy_override,
        gq: if called { 99 } else { 0 },
        dp: if called { 30 } else { 0 },
        missing: warptile_core::MissingQuality::default(),
        qual: None,
        filter: Vec::new(),
        record_id: allele.record_id.clone(),
        source_alt_index: 1,
        alt_depth: None,
        local_alleles: None,
        somatic_vaf: None,
        heteroplasmy: None,
        m5mc: None,
        m5hmc: None,
        phase: warptile_core::PhaseInfo::default(),
        ext_tags: Vec::new(),
    }
}

fn ingest_bgen_variant(
    variant: &BgenVariantRecord,
    options: &VcfIngestOptions,
    contigs: &mut ContigRegistry,
    capsules: &mut [(String, WarpCapsuleData)],
) -> Result<(CohortVariantSite, AlleleDosages, VariantInfoSummary), CoreError> {
    if variant.alleles.len() != 2 {
        return Err(CoreError::Codec(format!(
            "BGEN variant {}:{} must be biallelic (got {} alleles)",
            variant.chrom,
            variant.pos_1based,
            variant.alleles.len()
        )));
    }
    let (contig, contig_kind, norm_pos, norm_ref, norm_alt, imputed_allele) =
        normalize_imputed_site(
            contigs,
            options.coord_system,
            &variant.chrom,
            variant.pos_1based,
            variant.alleles.first().map_or("", String::as_str),
            variant.alleles.get(1).map_or("", String::as_str),
            &variant.rsid,
        )?;
    let uid = imputed_allele.uid;
    let record_id = imputed_allele.record_id.clone();
    let (window, _) = WindowId::from_linear_pos(contig, norm_pos);

    let mut dosages_f64 = Vec::with_capacity(variant.calls.len());
    let mut ploidies = Vec::with_capacity(variant.calls.len());
    let mut diffs = Vec::new();
    let mut residual_count = 0_u64;

    for (s_idx, &call) in variant.calls.iter().enumerate() {
        let Some((_, cap)) = capsules.get_mut(s_idx) else {
            break;
        };
        let (hard_dosage, ploidy) = best_guess_hardcall(call);
        let ds_opt = call.expected_dosage();
        dosages_f64.push(ds_opt);
        ploidies.push(if ds_opt.is_some() { ploidy } else { 0 });

        let gt = bgen_genotype_call(ds_opt.is_some(), ploidy, hard_dosage);
        let ploidy_override = if ds_opt.is_some() {
            ploidy_exception(contig_kind, ploidy)?
        } else {
            None
        };
        if ds_opt.is_some() || ploidy > 0 {
            cap.records.push(make_imputed_record(
                &imputed_allele,
                options.partition,
                gt,
                ploidy_override,
                ds_opt.is_some(),
            ));
        }
        if let Some(ds) = ds_opt {
            record_dosage_diff(
                s_idx,
                ds,
                hard_dosage,
                ploidy,
                &mut residual_count,
                &mut diffs,
            );
        }
    }

    let (alt_freq, mach_r2) = mach_info_r2(&dosages_f64, &ploidies);
    Ok((
        CohortVariantSite {
            contig,
            pos_0based: norm_pos,
            record_id,
            ref_bases: norm_ref,
            alt_bases: norm_alt,
            allele_uid: uid,
            variant_class: VariantClass::Snv,
        },
        AlleleDosages {
            window,
            pos: norm_pos,
            allele: uid,
            is_thousandths: false,
            differences: diffs,
        },
        VariantInfoSummary {
            contig,
            pos_0based: norm_pos,
            allele_uid: uid,
            alt_freq,
            mach_r2,
            residual_count,
        },
    ))
}

type NormalizedSite = (
    warptile_core::ContigId,
    warptile_core::ContigPloidyKind,
    u32,
    Vec<u8>,
    Vec<u8>,
    ImputedAllele,
);

fn normalize_imputed_site(
    contigs: &mut ContigRegistry,
    coord: warptile_core::CoordSystemDigest,
    chrom: &str,
    pos_1based: u32,
    ref_s: &str,
    alt_s: &str,
    rsid: &str,
) -> Result<NormalizedSite, CoreError> {
    let contig = contigs.register(chrom)?;
    let contig_kind = contigs.ploidy_kind(contig);
    let (norm_pos, norm_ref, norm_alt) = normalize_linear_allele(
        pos_1based.saturating_sub(1),
        ref_s.as_bytes(),
        alt_s.as_bytes(),
    );
    let uid = AlleleUid::compute_linear(coord, contig, norm_pos, &norm_ref, &norm_alt);
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based: norm_pos,
        ref_len: u32::try_from(norm_ref.len()).unwrap_or(u32::MAX),
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: norm_ref.clone(),
        alt_bases: norm_alt.clone(),
    };
    let record_id = (!rsid.is_empty() && rsid != ".").then(|| rsid.to_owned());
    Ok((
        contig,
        contig_kind,
        norm_pos,
        norm_ref,
        norm_alt,
        ImputedAllele {
            uid,
            anchor,
            payload,
            record_id,
        },
    ))
}

fn bgen_genotype_call(called: bool, ploidy: u8, hard_dosage: u8) -> GenotypeCall {
    match (called, ploidy, hard_dosage) {
        (false, 1, _) => GenotypeCall::haploid(None),
        (false, _, _) => GenotypeCall::diploid(None, None, false),
        (true, 1, 0) => GenotypeCall::haploid(Some(0)),
        (true, 1, _) => GenotypeCall::haploid(Some(1)),
        (true, _, 0) => GenotypeCall::hom_ref(false),
        (true, _, 1) => GenotypeCall::diploid(Some(0), Some(1), false),
        (true, _, _) => GenotypeCall::diploid(Some(1), Some(1), false),
    }
}

fn record_dosage_diff(
    s_idx: usize,
    ds: f64,
    hard_dosage: u8,
    ploidy: u8,
    residual_count: &mut u64,
    diffs: &mut Vec<(u32, i32)>,
) {
    let hard_i = i32::from(hard_dosage);
    if (ds - f64::from(hard_i)).abs() >= DEFAULT_RESIDUAL_THRESHOLD {
        *residual_count = residual_count.saturating_add(1);
    }
    let step = i32::from(ploidy.max(1));
    let unit_div = DOSAGE_UNITS / step;
    let diff = (rounded_i32(ds * f64::from(unit_div)) - hard_i * unit_div) * step;
    if diff != 0 {
        let col = u32::try_from(s_idx).unwrap_or(u32::MAX);
        diffs.push((col, diff));
    }
}

pub(crate) fn best_guess_hardcall(call: BgenGenotypeProb) -> (u8, u8) {
    match call {
        BgenGenotypeProb::Diploid {
            p_hom_ref,
            p_het,
            p_hom_alt,
        } => {
            if p_hom_alt >= p_het && p_hom_alt >= p_hom_ref {
                (2, 2)
            } else if p_het >= p_hom_ref {
                (1, 2)
            } else {
                (0, 2)
            }
        }
        BgenGenotypeProb::Haploid { p_ref, p_alt } => (u8::from(p_alt > p_ref), 1),
        BgenGenotypeProb::Missing { ploidy } => (0, ploidy),
    }
}

fn resolve_bgen_samples(
    bgen: &crate::bgen::BgenFile,
    bgen_path: &Path,
    explicit_sample: Option<&Path>,
) -> Result<(Vec<String>, Vec<SexKaryotype>), CoreError> {
    let n = usize::try_from(bgen.header.n_samples).map_err(|_| CoreError::IntegerOverflow {
        context: "BGEN n_samples",
    })?;
    let companion = explicit_sample
        .map(Path::to_path_buf)
        .or_else(|| default_sample_path(bgen_path));
    if let Some(sample_file) = companion.filter(|p| p.exists()) {
        let text = std::fs::read_to_string(&sample_file)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", sample_file.display())))?;
        let parsed = parse_bgen_sample_file(&text)?;
        if parsed.len() != n {
            return Err(CoreError::Codec(format!(
                "Oxford .sample {} has {} samples, but BGEN header declares {n}",
                sample_file.display(),
                parsed.len()
            )));
        }
        let names = parsed.iter().map(|s| s.id.clone()).collect();
        let sexes = parsed.iter().map(|s| s.karyotype).collect();
        return Ok((names, sexes));
    }
    if !bgen.samples.is_empty() {
        return Ok((bgen.samples.clone(), vec![SexKaryotype::Unknown; n]));
    }
    let names = (0..n).map(|i| format!("SAMPLE_{i}")).collect();
    Ok((names, vec![SexKaryotype::Unknown; n]))
}

fn default_sample_path(bgen_path: &Path) -> Option<PathBuf> {
    let stem = bgen_path.file_stem()?;
    let mut name = stem.to_os_string();
    name.push(".sample");
    Some(bgen_path.with_file_name(name))
}

pub(crate) fn init_capsules(
    sample_names: &[String],
    header_sha: [u8; 32],
    options: &VcfIngestOptions,
) -> Result<Vec<(String, WarpCapsuleData)>, CoreError> {
    let mut out = Vec::with_capacity(sample_names.len());
    let mut next_sub = options.base_subject_id.0;
    for (idx, name) in sample_names.iter().enumerate() {
        let delta = u64::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
            context: "imputed sample index",
        })?;
        let cid = CallsetId(options.base_callset_id.0.saturating_add(delta));
        let sid = if let Some(&ov) = options.subject_overrides.get(name) {
            ov
        } else {
            let s = GlobalSubjectId(next_sub);
            next_sub = next_sub.saturating_add(1);
            s
        };
        let mut data = WarpCapsuleData::new(cid, sid, options.modality, options.mode);
        data.catalog_epoch = options.catalog_epoch;
        data.partition = options.partition;
        data.header_template_sha256 = header_sha;
        data.provenance.sample_name.clone_from(name);
        out.push((name.clone(), data));
    }
    Ok(out)
}

pub(crate) fn seal_capsules(
    capsules: Vec<(String, WarpCapsuleData)>,
    options: &VcfIngestOptions,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    let skip_caps = options.storage_profile.is_locus_only();
    let mut out = Vec::with_capacity(capsules.len());
    for (sample_name, data) in capsules {
        let header_template_sha256 = data.header_template_sha256;
        let provenance = data.provenance.clone();
        let capsule_bytes = if skip_caps {
            Vec::new()
        } else {
            WarpCapsuleWriter::write(&data, cryptor)?
        };
        out.push(IngestedCallset {
            sample_name,
            data,
            capsule_bytes,
            header_template_sha256,
            provenance,
        });
    }
    Ok(out)
}

fn synthetic_imputed_vcf_header(variants: &[BgenVariantRecord]) -> String {
    let mut contigs: BTreeSet<&str> = BTreeSet::new();
    for v in variants {
        contigs.insert(v.chrom.as_str());
    }
    let mut out = String::from("##fileformat=VCFv4.2\n");
    for c in contigs {
        out.push_str("##contig=<ID=");
        out.push_str(c);
        out.push_str(">\n");
    }
    out.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    out.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\n");
    out
}

pub(crate) fn parse_sample_sex(raw: &str) -> SexKaryotype {
    match raw.trim() {
        "1" | "M" | "m" | "male" | "MALE" => SexKaryotype::XY,
        "2" | "F" | "f" | "female" | "FEMALE" => SexKaryotype::XX,
        _ => SexKaryotype::Unknown,
    }
}

/// Rounds a finite dosage-unit value in `0.0..=2000.0` to `i32` without truncating `as` casts.
pub(crate) fn rounded_i32(value: f64) -> i32 {
    let mut rem = value.round().clamp(0.0, 32_767.0);
    let mut out = 0_i32;
    for shift in (0_u32..15).rev() {
        let bit = 1_i32 << shift;
        let step = f64::from(bit);
        if rem >= step {
            out |= bit;
            rem -= step;
        }
    }
    out
}

#[allow(clippy::cast_precision_loss)]
fn u64_to_f64(v: u64) -> f64 {
    v as f64
}
