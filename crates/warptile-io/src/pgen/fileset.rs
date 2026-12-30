//! PLINK 2 `.pvar`/`.bim` and `.psam`/`.fam` companion parsers, sparse-residual `WDSG`
//! [`DosageColumn`] builder, and end-to-end `.pgen` (`0x02`/`0x03`/`0x10`) Warptile ingestion.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use warptile_capsule::{HeaderTemplateStore, WarpCapsuleData};
use warptile_core::{
    AllelePayload, AlleleUid, CoreError, EnvelopeCryptor, FieldId, GenotypeCall, LocalSubjectId,
    LocusAnchor, ParIntervals, SexKaryotype, SubjectStripeId, VariantClass, WindowId,
    expected_ploidy, normalize_linear_allele,
};
use warptile_stripe::{DosageColumn, DosageEntry, encode_ds};

use super::dosage::dosage_to_hardcall;
use super::fixed::decode_pgen_variant_with_state;
use super::{PgenGenotype, PgenSample, PgenSiteMeta, parse_pgen_header};
use crate::bgen_ingest::{
    DEFAULT_RESIDUAL_THRESHOLD, ImputedAllele, ImputedIngestOutput, MAX_IMPUTED_CALLS,
    VariantInfoSummary, init_capsules, mach_info_r2, normalize_imputed_chrom, parse_sample_sex,
    rounded_i32, seal_capsules,
};
use crate::bgen_write::push_imputed_call;
use crate::contig::ContigRegistry;
use crate::vcf_export::CohortVariantSite;
use crate::vcf_ingest::{AlleleDosages, DOSAGE_UNITS, VcfIngestOptions, ploidy_exception};

/// Parses a PLINK 2 `.pvar` (headered `#CHROM POS ID REF ALT`) or PLINK 1 `.bim`
/// (`CHROM ID CM POS ALT REF`, headerless 6-column) variant table.
///
/// # Errors
/// Returns [`CoreError::Codec`] on malformed columns or non-numeric positions.
pub fn parse_pvar_or_bim(text: &str) -> Result<Vec<PgenSiteMeta>, CoreError> {
    let mut lines = text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty() && !line.starts_with("##"));
    let Some(first) = lines.next() else {
        return Ok(Vec::new());
    };
    if let Some(hdr) = first.strip_prefix('#') {
        let cols: Vec<&str> = hdr.split_whitespace().collect();
        let find = |name: &str| {
            cols.iter()
                .position(|c| c.eq_ignore_ascii_case(name))
                .ok_or_else(|| CoreError::Codec(format!(".pvar header missing column {name}")))
        };
        let (c_chr, c_pos, c_id, c_ref, c_alt) = (
            find("CHROM")?,
            find("POS")?,
            find("ID")?,
            find("REF")?,
            find("ALT")?,
        );
        let mut out = Vec::new();
        for (idx, line) in lines.enumerate() {
            let f: Vec<&str> = line.split_whitespace().collect();
            let get = |col: usize| {
                f.get(col).copied().ok_or_else(|| {
                    CoreError::Codec(format!(".pvar row {} missing column {col}", idx + 2))
                })
            };
            let pos: u32 = get(c_pos)?
                .parse()
                .map_err(|_| CoreError::Codec(format!(".pvar row {} invalid POS", idx + 2)))?;
            let ref_a = get(c_ref)?;
            let alt_a = get(c_alt)?;
            validate_biallelic_alleles(".pvar", idx + 2, ref_a, alt_a)?;
            out.push(PgenSiteMeta::new(
                get(c_chr)?,
                pos,
                get(c_id)?,
                ref_a,
                alt_a,
            ));
        }
        return Ok(out);
    }

    // Headerless PLINK 1 `.bim`: CHROM ID CM POS ALT REF
    let mut out = Vec::new();
    for (idx, line) in std::iter::once(first).chain(lines).enumerate() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() < 6 {
            return Err(CoreError::Codec(format!(
                ".bim row {} has fewer than 6 columns",
                idx + 1
            )));
        }
        let pos: u32 = f
            .get(3)
            .copied()
            .unwrap_or("")
            .parse()
            .map_err(|_| CoreError::Codec(format!(".bim row {} invalid POS", idx + 1)))?;
        let ref_a = f.get(5).copied().unwrap_or("");
        let alt_a = f.get(4).copied().unwrap_or("");
        validate_biallelic_alleles(".bim", idx + 1, ref_a, alt_a)?;
        out.push(PgenSiteMeta::new(
            f.first().copied().unwrap_or(""),
            pos,
            f.get(1).copied().unwrap_or("."),
            ref_a,
            alt_a,
        ));
    }
    Ok(out)
}

pub(crate) fn validate_biallelic_alleles(
    kind: &str,
    row: usize,
    ref_a: &str,
    alt_a: &str,
) -> Result<(), CoreError> {
    if ref_a.is_empty() || ref_a == "." || alt_a.is_empty() || alt_a == "." {
        return Err(CoreError::Codec(format!(
            "{kind} row {row} has missing REF/ALT allele ({ref_a:?}/{alt_a:?})"
        )));
    }
    if alt_a.contains(',') {
        return Err(CoreError::Codec(format!(
            "{kind} row {row} has multiallelic ALT {alt_a:?}; split with `bcftools norm -m -` \
             or `plink2 --max-alleles 2` before PGEN ingest"
        )));
    }
    Ok(())
}

/// Parses a PLINK 2 `.psam` (`#IID`/`#FID IID` headered) or PLINK 1 `.fam` (headerless 6-column)
/// sample table.
///
/// # Errors
/// Returns [`CoreError::Codec`] on missing `#IID` column or malformed rows.
pub fn parse_psam_or_fam(text: &str) -> Result<Vec<PgenSample>, CoreError> {
    let mut lines = text.lines().map(str::trim).filter(|line| !line.is_empty());
    let Some(first) = lines.next() else {
        return Ok(Vec::new());
    };
    if let Some(hdr) = first.strip_prefix('#') {
        let cols: Vec<&str> = hdr.split_whitespace().collect();
        let iid_col = cols
            .iter()
            .position(|c| c.eq_ignore_ascii_case("IID"))
            .ok_or_else(|| CoreError::Codec(".psam header missing IID column".to_owned()))?;
        let sex_col = cols.iter().position(|c| c.eq_ignore_ascii_case("SEX"));
        let mut out = Vec::new();
        for (idx, line) in lines.enumerate() {
            let f: Vec<&str> = line.split_whitespace().collect();
            let iid = f.get(iid_col).copied().ok_or_else(|| {
                CoreError::Codec(format!(".psam row {} missing IID column", idx + 2))
            })?;
            let sex = sex_col
                .and_then(|c| f.get(c).copied())
                .map_or(SexKaryotype::Unknown, parse_sample_sex);
            out.push(PgenSample::new(iid, sex));
        }
        return Ok(out);
    }

    // Headerless `.fam`: FID IID PAT MAT SEX PHENO
    let mut out = Vec::new();
    for (idx, line) in std::iter::once(first).chain(lines).enumerate() {
        let f: Vec<&str> = line.split_whitespace().collect();
        let iid = f
            .get(1)
            .copied()
            .ok_or_else(|| CoreError::Codec(format!(".fam row {} missing IID column", idx + 1)))?;
        let sex = f
            .get(4)
            .copied()
            .map_or(SexKaryotype::Unknown, parse_sample_sex);
        out.push(PgenSample::new(iid, sex));
    }
    Ok(out)
}

/// Builds a sparse-residual `WDSG` [`DosageColumn`] from decoded PGEN per-variant imputed dosages.
///
/// Well-imputed calls with `|d_i - g_hard| < threshold` take 0 bytes.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::IntegerOverflow`] if stripe limits are exceeded.
pub fn pgen_to_dosage_column(
    window: WindowId,
    stripe: SubjectStripeId,
    field_id: FieldId,
    generation: u64,
    variants: &[Vec<Option<f64>>],
    threshold: f64,
) -> Result<DosageColumn, CoreError> {
    let mut col = DosageColumn::new(window, stripe, field_id, generation);
    for (v_idx, row) in variants.iter().enumerate() {
        let allele_idx = u32::try_from(v_idx).map_err(|_| CoreError::IntegerOverflow {
            context: "WDSG allele_idx",
        })?;
        let mut entries = Vec::new();
        for (s_idx, &ds_opt) in row.iter().enumerate() {
            let Some(ds) = ds_opt.filter(|v| v.is_finite()) else {
                continue;
            };
            let hard = match dosage_to_hardcall(Some(ds)) {
                PgenGenotype::HomRef => 0.0,
                PgenGenotype::Het => 1.0,
                PgenGenotype::HomAlt => 2.0,
                PgenGenotype::Missing => continue,
            };
            if (ds - hard).abs() < threshold {
                continue;
            }
            let local =
                LocalSubjectId(
                    u16::try_from(s_idx).map_err(|_| CoreError::IntegerOverflow {
                        context: "WDSG LocalSubjectId",
                    })?,
                );
            entries.push(DosageEntry {
                local,
                ds_q100: encode_ds(ds),
                gp_q255: None,
            });
        }
        if !entries.is_empty() {
            col.insert_sparse(allele_idx, entries)?;
        }
    }
    Ok(col)
}

/// Reads a PLINK 2 `.pgen` (`0x02`/`0x03`/`0x10`) fileset (`.pgen` + `.pvar`/`.bim` +
/// `.psam`/`.fam`) into Warptile callsets, site index entries, sparse-residual `AlleleDosages`,
/// and `MaCH` `INFO` (`R^2`) summaries.
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on missing companion files, header/row
/// mismatches, or malformed records.
#[allow(clippy::too_many_arguments)]
pub fn ingest_pgen_fileset(
    pgen_path: &Path,
    options: &VcfIngestOptions,
    sex_overrides: Option<&BTreeMap<String, SexKaryotype>>,
    default_karyotype: SexKaryotype,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<ImputedIngestOutput, CoreError> {
    check_pgen_header_budget(pgen_path)?;
    let bytes = std::fs::read(pgen_path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", pgen_path.display())))?;
    let header = parse_pgen_header(&bytes)?;
    let total_calls = u64::from(header.variant_ct).saturating_mul(u64::from(header.sample_ct));
    if total_calls > MAX_IMPUTED_CALLS {
        return Err(CoreError::Codec(format!(
            "PGEN dataset declares {total_calls} calls ({} variants x {} samples), exceeding the \
             in-memory cap of {MAX_IMPUTED_CALLS}; split by chromosome or region",
            header.variant_ct, header.sample_ct
        )));
    }

    let pvar_path = find_companion(pgen_path, &[".pvar", ".bim"])?;
    let psam_path = find_companion(pgen_path, &[".psam", ".fam"])?;
    let pvar_text = std::fs::read_to_string(&pvar_path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", pvar_path.display())))?;
    let psam_text = std::fs::read_to_string(&psam_path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", psam_path.display())))?;

    let metas = parse_pvar_or_bim(&pvar_text)?;
    let samples = parse_psam_or_fam(&psam_text)?;
    let v_ct = usize::try_from(header.variant_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN variant_ct",
    })?;
    let s_ct = usize::try_from(header.sample_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN sample_ct",
    })?;
    if metas.len() != v_ct {
        return Err(CoreError::Codec(format!(
            "{} has {} variants, but .pgen header declares {v_ct}",
            pvar_path.display(),
            metas.len()
        )));
    }
    if samples.len() != s_ct {
        return Err(CoreError::Codec(format!(
            "{} has {} samples, but .pgen header declares {s_ct}",
            psam_path.display(),
            samples.len()
        )));
    }

    let sample_names: Vec<String> = samples.iter().map(|s| s.iid.clone()).collect();
    let sample_karyotypes: Vec<SexKaryotype> = samples
        .iter()
        .map(|s| {
            sex_overrides
                .and_then(|m| m.get(&s.iid).copied())
                .filter(|&k| k != SexKaryotype::Unknown)
                .unwrap_or(if s.karyotype == SexKaryotype::Unknown {
                    default_karyotype
                } else {
                    s.karyotype
                })
        })
        .collect();
    let header_text = synthetic_pgen_vcf_header(&metas);
    let (header_sha, _) = header_store.ingest_vcf_header(&header_text)?;

    let mut capsules = init_capsules(&sample_names, header_sha, options)?;
    let mut sites = Vec::with_capacity(v_ct);
    let mut allele_dosages = Vec::with_capacity(v_ct);
    let mut variant_info = Vec::with_capacity(v_ct);
    let par = ParIntervals::grch38();
    let mut prev_non_ld: Option<Vec<PgenGenotype>> = None;

    for (v_idx, meta) in metas.iter().enumerate() {
        let base_vt = header.variant_types.get(v_idx).copied().unwrap_or(0) & 0x07;
        let (hardcalls, dosages) =
            decode_pgen_variant_with_state(&bytes, &header, v_idx, prev_non_ld.as_deref())?;
        if base_vt != 2 && base_vt != 3 {
            prev_non_ld = Some(hardcalls.clone());
        }
        let (site, dosage, info) = ingest_pgen_variant(
            meta,
            &hardcalls,
            &dosages,
            &sample_karyotypes,
            &par,
            options,
            contigs,
            &mut capsules,
        )?;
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

#[allow(clippy::too_many_arguments)]
fn ingest_pgen_variant(
    meta: &PgenSiteMeta,
    hardcalls: &[PgenGenotype],
    dosages: &[Option<f64>],
    karyotypes: &[SexKaryotype],
    par: &ParIntervals,
    options: &VcfIngestOptions,
    contigs: &mut ContigRegistry,
    capsules: &mut [(String, WarpCapsuleData)],
) -> Result<(CohortVariantSite, AlleleDosages, VariantInfoSummary), CoreError> {
    let (site, imputed_allele, contig_kind) = build_pgen_site(meta, options, contigs)?;
    let (contig, norm_pos, uid) = (site.contig, site.pos_0based, site.allele_uid);
    let (window, _) = WindowId::from_linear_pos(contig, norm_pos);

    let mut eff_dosages = Vec::with_capacity(dosages.len());
    let mut ploidies = Vec::with_capacity(dosages.len());
    let mut diffs = Vec::new();
    let mut residual_count = 0_u64;

    for (s_idx, &ds_opt) in dosages.iter().enumerate() {
        let Some((_, cap)) = capsules.get_mut(s_idx) else {
            break;
        };
        let karyo = karyotypes
            .get(s_idx)
            .copied()
            .unwrap_or(SexKaryotype::Unknown);
        let exp_ploidy = expected_ploidy(karyo, contig_kind, norm_pos, par);
        if exp_ploidy == 0 {
            eff_dosages.push(None);
            ploidies.push(0);
            continue;
        }
        let raw_hc = hardcalls
            .get(s_idx)
            .copied()
            .unwrap_or(PgenGenotype::Missing);
        let (eff_ds, gt, hard_i) = resolve_pgen_sample_call(exp_ploidy, raw_hc, ds_opt);
        let called = gt.called_ploidy() > 0;
        eff_dosages.push(eff_ds);
        ploidies.push(if eff_ds.is_some() { exp_ploidy } else { 0 });
        let ploidy_override = if called {
            ploidy_exception(contig_kind, exp_ploidy)?
        } else {
            None
        };
        push_imputed_call(
            cap,
            &imputed_allele,
            contig,
            norm_pos,
            options.partition,
            gt,
            ploidy_override,
        );
        // Align with VCF `read_dosages`: only emit WDOS residuals for called genotypes.
        if called && let Some(ds) = eff_ds {
            record_pgen_residual(
                ds,
                hard_i,
                exp_ploidy,
                s_idx,
                &mut residual_count,
                &mut diffs,
            );
        }
    }

    let (alt_freq, mach_r2) = mach_info_r2(&eff_dosages, &ploidies);
    let dosage = AlleleDosages {
        window,
        pos: norm_pos,
        allele: uid,
        is_thousandths: false,
        differences: diffs,
    };
    let info = VariantInfoSummary {
        contig,
        pos_0based: norm_pos,
        allele_uid: uid,
        alt_freq,
        mach_r2,
        residual_count,
    };
    Ok((site, dosage, info))
}

pub(crate) fn build_pgen_site(
    meta: &PgenSiteMeta,
    options: &VcfIngestOptions,
    contigs: &mut ContigRegistry,
) -> Result<
    (
        CohortVariantSite,
        ImputedAllele,
        warptile_core::ContigPloidyKind,
    ),
    CoreError,
> {
    let contig = contigs.register(normalize_imputed_chrom(&meta.contig))?;
    let contig_kind = contigs.ploidy_kind(contig);
    let raw_pos = meta.pos_1based.saturating_sub(1);
    let (norm_pos, norm_ref, norm_alt) = normalize_linear_allele(
        raw_pos,
        meta.ref_allele.as_bytes(),
        meta.alt_allele.as_bytes(),
    );
    let uid =
        AlleleUid::compute_linear(options.coord_system, contig, norm_pos, &norm_ref, &norm_alt);
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based: norm_pos,
        ref_len: u32::try_from(norm_ref.len()).unwrap_or(u32::MAX),
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: norm_ref.clone(),
        alt_bases: norm_alt.clone(),
    };
    let record_id = (!meta.id.is_empty() && meta.id != ".").then(|| meta.id.clone());
    let allele = ImputedAllele {
        uid,
        anchor,
        payload,
        record_id: record_id.clone(),
    };
    let site = CohortVariantSite {
        contig,
        pos_0based: norm_pos,
        record_id,
        ref_bases: norm_ref,
        alt_bases: norm_alt,
        allele_uid: uid,
        variant_class: VariantClass::Snv,
        svlen: None,
    };
    Ok((site, allele, contig_kind))
}

pub(crate) fn record_pgen_residual(
    ds: f64,
    hard_i: i32,
    exp_ploidy: u8,
    s_idx: usize,
    residual_count: &mut u64,
    diffs: &mut Vec<(u32, i32)>,
) {
    if (ds - f64::from(hard_i)).abs() >= DEFAULT_RESIDUAL_THRESHOLD {
        *residual_count = residual_count.saturating_add(1);
    }
    let step = i32::from(exp_ploidy);
    let unit_div = DOSAGE_UNITS / step;
    let diff = (rounded_i32(ds * f64::from(unit_div)) - hard_i * unit_div) * step;
    if diff != 0 {
        diffs.push((u32::try_from(s_idx).unwrap_or(u32::MAX), diff));
    }
}

pub(crate) fn resolve_pgen_sample_call(
    exp_ploidy: u8,
    raw_hc: PgenGenotype,
    ds_opt: Option<f64>,
) -> (Option<f64>, GenotypeCall, i32) {
    if exp_ploidy == 1 {
        // Male/haploid het (0/1) on non-PAR chrX is invalid -> missing GT and missing dosage.
        if raw_hc == PgenGenotype::Het {
            return (None, GenotypeCall::haploid(None), 0);
        }
        // PLINK 2 encodes haploid dosages on the 0..2 scale; halve to 0..1.
        let ds_hap = ds_opt.map(|d| (d * 0.5).clamp(0.0, 1.0));
        // Preserve explicit PGEN Missing hardcall while retaining continuous dosage for MaCH R2.
        if raw_hc == PgenGenotype::Missing {
            return (ds_hap, GenotypeCall::haploid(None), 0);
        }
        let h = ds_hap.map(|d| u8::from(d >= 0.5));
        let gt = GenotypeCall::haploid(h.map(u16::from));
        return (ds_hap, gt, i32::from(h.unwrap_or(0)));
    }
    // Preserve explicit PGEN Missing hardcall while retaining continuous dosage for MaCH R2.
    if raw_hc == PgenGenotype::Missing {
        return (ds_opt, GenotypeCall::diploid(None, None, false), 0);
    }
    let hc = dosage_to_hardcall(ds_opt);
    let gt = match hc {
        PgenGenotype::HomRef => GenotypeCall::hom_ref(false),
        PgenGenotype::Het => GenotypeCall::diploid(Some(0), Some(1), false),
        PgenGenotype::HomAlt => GenotypeCall::diploid(Some(1), Some(1), false),
        PgenGenotype::Missing => GenotypeCall::diploid(None, None, false),
    };
    (ds_opt, gt, i32::from(hc.dosage().unwrap_or(0)))
}

fn check_pgen_header_budget(path: &Path) -> Result<(), CoreError> {
    use std::io::Read as _;
    let mut f = std::fs::File::open(path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
    let mut prefix = [0_u8; 11];
    if f.read_exact(&mut prefix).is_err() {
        return Ok(());
    }
    let v_ct = u32::from_le_bytes([prefix[3], prefix[4], prefix[5], prefix[6]]);
    let s_ct = u32::from_le_bytes([prefix[7], prefix[8], prefix[9], prefix[10]]);
    let total = u64::from(v_ct).saturating_mul(u64::from(s_ct));
    if total > MAX_IMPUTED_CALLS {
        return Err(CoreError::Codec(format!(
            "PGEN file {} declares {total} calls ({v_ct} variants x {s_ct} samples), exceeding the \
             in-memory cap of {MAX_IMPUTED_CALLS}; split by chromosome or region",
            path.display()
        )));
    }
    Ok(())
}

pub(crate) fn find_companion(pgen_path: &Path, suffixes: &[&str]) -> Result<PathBuf, CoreError> {
    let stem = pgen_path.file_stem().ok_or_else(|| {
        CoreError::Codec(format!(
            "cannot infer fileset stem from {}",
            pgen_path.display()
        ))
    })?;
    for suffix in suffixes {
        let mut name = stem.to_os_string();
        name.push(suffix);
        let candidate = pgen_path.with_file_name(name);
        if candidate.exists() {
            return Ok(candidate);
        }
    }
    Err(CoreError::NotFound(format!(
        "companion {} file beside {}",
        suffixes.join(" or "),
        pgen_path.display()
    )))
}

fn synthetic_pgen_vcf_header(metas: &[PgenSiteMeta]) -> String {
    let mut contigs: BTreeSet<&str> = BTreeSet::new();
    for m in metas {
        contigs.insert(normalize_imputed_chrom(m.contig.as_str()));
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
