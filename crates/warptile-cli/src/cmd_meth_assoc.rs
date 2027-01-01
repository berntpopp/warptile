//! `warptile meth assoc`: methylation-as-outcome FWL OLS (`beta` / `M-value ~ trait + covars`)
//! with HC3 robust standard errors, genomic inflation `lambda_GC`, and `.wtl` CpG-SNP masking.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::PathBuf;
use std::time::Instant;

use clap::{Args, ValueEnum};
use serde_json::{Value, json};
use warptile_analytics::{
    HaplotypeTrack, MethAssocOptions, MethAssocScale, MethModKind, MethRegion, MethSubjectCounts,
    run_meth_assoc,
};
use warptile_catalog::{LocusQuery, WalRecord, WarptileEngine, allele_linear_locus};
use warptile_core::{
    CapsuleDeltaEvent, ContigId, CoreError, GlobalSubjectId, VariantClass, WINDOW_SIZE_BP, WindowId,
};
use warptile_io::meth_v2::MethV2Site;

use super::{MethRegionReader, ModKindArg, parse_bed_regions};
use crate::args::StoreAccessArgs;
use crate::cmd_analytics::finish;
use crate::cmd_relatedness::write_file;
use crate::cmd_tr::parse_region_1based;
use crate::sample_lookup::SampleLookup;
use crate::store_open::{open_store_for_read, read_open_text};
use crate::subject_table::{SubjectTable, TableKind};
use crate::summary_tsv::decimal_text;

/// Outcome scale for `warptile meth assoc`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, ValueEnum)]
pub enum MethAssocScaleArg {
    /// Methylation proportion `beta = k / n` (default).
    #[default]
    Beta,
    /// Logit-like M-value `log2((k + 0.5) / (n - k + 0.5))`.
    MValue,
}

impl From<MethAssocScaleArg> for MethAssocScale {
    fn from(v: MethAssocScaleArg) -> Self {
        match v {
            MethAssocScaleArg::Beta => Self::Beta,
            MethAssocScaleArg::MValue => Self::MValue,
        }
    }
}

/// Arguments for `warptile meth assoc`.
#[derive(Debug, Args)]
pub struct MethAssocArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Phenotypes TSV (`sample\ttrait1[\ttrait2...]`).
    #[arg(long, value_name = "TSV")]
    pub phenotypes: PathBuf,
    /// Trait column name in `--phenotypes` (defaults to the first phenotype column).
    #[arg(long = "trait")]
    pub trait_name: Option<String>,
    /// Optional covariates TSV (`sample\tcovar1[\tcovar2...]`).
    #[arg(long, value_name = "TSV")]
    pub covariates: Option<PathBuf>,
    /// Comma-separated covariate column names to include from `--covariates`.
    #[arg(long, value_delimiter = ',')]
    pub covar_names: Vec<String>,
    /// Comma-separated covariate column names to treat as categorical indicators.
    #[arg(long, value_delimiter = ',')]
    pub categorical: Vec<String>,
    /// BED file of genomic regions to collapse and test (0-based half-open).
    #[arg(long, value_name = "BED")]
    pub regions: Option<PathBuf>,
    /// Fixed genomic window size in bp for collapsing `CpG`s inside `--region` / `--regions`.
    #[arg(long)]
    pub window_bp: Option<u32>,
    /// Single genomic region (`CHROM:START-END`, 1-based inclusive) to restrict testing.
    #[arg(long)]
    pub region: Option<String>,
    /// Test individual `CpG` sites instead of collapsing regions.
    #[arg(long)]
    pub site_level: bool,
    /// Outcome transformation (`beta` or `m-value`).
    #[arg(long, value_enum, default_value_t = MethAssocScaleArg::Beta)]
    pub scale: MethAssocScaleArg,
    /// Modification kind to test (`m5mc` or `m5hmc`).
    #[arg(long, value_enum, default_value_t = ModKindArg::M5mc)]
    pub mod_kind: ModKindArg,
    /// Minimum valid coverage per `CpG` site.
    #[arg(long, default_value_t = 5)]
    pub min_cov: u16,
    /// Minimum subjects with non-missing `(y, trait, covars)` to test a region/site.
    #[arg(long, default_value_t = 4)]
    pub min_subjects: usize,
    /// Mask `CpG` sites overlapping `.wtl` variants with cohort `AF >= cpg_snp_maf` (default `0.01`).
    #[arg(long, default_value_t = 0.01)]
    pub cpg_snp_maf: f64,
    /// Disable `.wtl` `CpG`-SNP masking.
    #[arg(long)]
    pub no_mask_cpg_snps: bool,
    /// TSV output file path (or `-` for stdout).
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
}

#[expect(
    clippy::too_many_lines,
    reason = "phenotypes/covariates + CpG-SNP masking + region/site FWL OLS + TSV output"
)]
pub(super) async fn run_assoc(args: &MethAssocArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (engine, mut meta, keyring) = open_store_for_read(&args.access).await?;
    meta.ensure_samples_loaded()?;
    let mut live_vec = engine.live_subjects(None)?;
    live_vec.sort_unstable();
    let lookup = SampleLookup::new(&meta, &live_vec);
    let live_set: BTreeSet<GlobalSubjectId> = live_vec.iter().copied().collect();

    // 1. Parse trait from `--phenotypes`.
    let pheno_text = read_open_text(&args.phenotypes)?;
    let pheno_table = SubjectTable::read(&pheno_text, &live_vec, &lookup, TableKind::Phenotypes)?;
    let pheno_nums = pheno_table.numbers()?;
    let trait_idx = if let Some(ref wanted) = args.trait_name {
        pheno_table
            .names
            .iter()
            .position(|n| n == wanted)
            .ok_or_else(|| {
                CoreError::NotFound(format!(
                    "--trait {wanted:?} not found in phenotypes (available: {})",
                    pheno_table.names.join(", ")
                ))
            })?
    } else {
        0
    };
    let trait_label = pheno_table
        .names
        .get(trait_idx)
        .cloned()
        .unwrap_or_else(|| "TRAIT".to_owned());
    let trait_col = pheno_nums
        .get(trait_idx)
        .ok_or_else(|| CoreError::Codec("phenotypes table has 0 columns".to_owned()))?;
    let mut trait_by_subject: BTreeMap<GlobalSubjectId, f64> = BTreeMap::new();
    for (&sid, val) in live_vec.iter().zip(trait_col) {
        if let Some(v) = val
            && v.is_finite()
        {
            trait_by_subject.insert(sid, *v);
        }
    }

    // 2. Parse optional covariates via `SubjectTable::covariates`.
    let mut covars_by_subject: BTreeMap<GlobalSubjectId, Vec<f64>> = BTreeMap::new();
    let mut n_covars = 0_usize;
    if let Some(ref cov_path) = args.covariates {
        let cov_text = read_open_text(cov_path)?;
        let selected = (!args.covar_names.is_empty()).then_some(args.covar_names.as_slice());
        let cov_table = SubjectTable::read(
            &cov_text,
            &live_vec,
            &lookup,
            TableKind::Covariates(selected),
        )?;
        let covs = cov_table.covariates(&args.categorical)?;
        n_covars = covs.len();
        for (sub_idx, &sid) in live_vec.iter().enumerate() {
            let mut row = Vec::with_capacity(n_covars);
            let mut all_ok = true;
            for c in &covs {
                if let Some(v) = c.values.get(sub_idx).copied().flatten()
                    && v.is_finite()
                {
                    row.push(v);
                } else {
                    all_ok = false;
                    break;
                }
            }
            if all_ok {
                covars_by_subject.insert(sid, row);
            }
        }
    }

    // 3. Build target genomic regions.
    let mut base_regions: Vec<(ContigId, MethRegion)> = Vec::new();
    if let Some(ref bed_path) = args.regions {
        base_regions.extend(parse_bed_regions(bed_path, &meta.contigs)?);
    }
    if let Some(ref spec) = args.region {
        let (cid, contig, start_0based, end_0based_excl) =
            parse_region_1based(spec, &meta.contigs)?;
        if end_0based_excl == u32::MAX {
            return Err(CoreError::Codec(format!(
                "meth assoc --region requires CHROM:START-END, got '{spec}'"
            )));
        }
        base_regions.push((
            cid,
            MethRegion {
                name: spec.clone(),
                contig,
                start_0based,
                end_0based_excl,
            },
        ));
    }
    if base_regions.is_empty() {
        return Err(CoreError::Codec(
            "meth assoc requires --regions <BED> and/or --region <CHROM:START-END>".to_owned(),
        ));
    }

    // Expand regions into fixed `--window-bp` bins when requested (and not `--site-level`).
    let test_regions: Vec<(ContigId, MethRegion)> = if let Some(wbp) = args.window_bp
        && !args.site_level
    {
        if wbp == 0 {
            return Err(CoreError::Codec("--window-bp must be > 0".to_owned()));
        }
        let mut binned = Vec::new();
        for (cid, reg) in &base_regions {
            let mut cur = reg.start_0based;
            while cur < reg.end_0based_excl {
                let end = cur.saturating_add(wbp).min(reg.end_0based_excl);
                binned.push((
                    *cid,
                    MethRegion {
                        name: format!("{}:{cur}-{end}", reg.contig),
                        contig: reg.contig.clone(),
                        start_0based: cur,
                        end_0based_excl: end,
                    },
                ));
                cur = end;
            }
        }
        binned
    } else {
        base_regions
    };

    // 4. Collect `.wtl` CpG-SNP masked positions per contig.
    let mask_enabled = !args.no_mask_cpg_snps && args.cpg_snp_maf >= 0.0;
    let mut masked_by_contig: BTreeMap<ContigId, BTreeSet<u32>> = BTreeMap::new();
    let mut masked_cpg_sites = 0_usize;
    if mask_enabled {
        for (cid, reg) in &test_regions {
            let entry = masked_by_contig.entry(*cid).or_default();
            collect_cpg_snp_mask(
                &engine,
                *cid,
                reg.start_0based,
                reg.end_0based_excl,
                args.cpg_snp_maf,
                entry,
            )?;
        }
    }

    // 5. Load methylation data (reusing open WMTHv2 readers across regions), mask CpG-SNPs,
    //    and assemble loci.
    let mod_kind: MethModKind = args.mod_kind.into();
    let mut meth_reader = MethRegionReader::open(&meta, &live_set)?;
    let mut loci: Vec<(String, String, u32, u32, Vec<MethSubjectCounts>)> = Vec::new();

    for (cid, reg) in &test_regions {
        let raw = meth_reader.read_region(
            *cid,
            &reg.contig,
            reg.start_0based,
            reg.end_0based_excl,
            mod_kind,
            &live_set,
            keyring.as_deref(),
        )?;
        let masked = masked_by_contig.get(cid);
        let pooled = pool_subject_sites(raw, args.min_cov, masked, &mut masked_cpg_sites);

        if args.site_level {
            let mut by_pos: BTreeMap<u32, Vec<MethSubjectCounts>> = BTreeMap::new();
            for (sid, sites) in pooled {
                for s in sites {
                    by_pos
                        .entry(s.pos_0based)
                        .or_default()
                        .push(MethSubjectCounts {
                            subject_id: sid,
                            n_cpg: 1,
                            valid_cov: u64::from(s.valid_cov),
                            mod_count: u64::from(s.mod_count),
                        });
                }
            }
            for (pos, obs) in by_pos {
                let end = pos.saturating_add(1);
                loci.push((
                    format!("{}:{pos}-{end}", reg.contig),
                    reg.contig.clone(),
                    pos,
                    end,
                    obs,
                ));
            }
        } else {
            let mut obs = Vec::with_capacity(pooled.len());
            for (sid, sites) in pooled {
                let mut n_sum = 0_u64;
                let mut k_sum = 0_u64;
                let mut n_cpg = 0_u32;
                for s in sites {
                    n_sum = n_sum.saturating_add(u64::from(s.valid_cov));
                    k_sum = k_sum.saturating_add(u64::from(s.mod_count));
                    n_cpg = n_cpg.saturating_add(1);
                }
                if n_cpg > 0 && n_sum > 0 {
                    obs.push(MethSubjectCounts {
                        subject_id: sid,
                        n_cpg,
                        valid_cov: n_sum,
                        mod_count: k_sum,
                    });
                }
            }
            loci.push((
                reg.name.clone(),
                reg.contig.clone(),
                reg.start_0based,
                reg.end_0based_excl,
                obs,
            ));
        }
    }

    let report = run_meth_assoc(
        &loci,
        &trait_by_subject,
        &covars_by_subject,
        n_covars,
        MethAssocOptions {
            scale: args.scale.into(),
            min_subjects: args.min_subjects,
        },
    );

    let mut tsv = String::from(
        "REGION\tCHROM\tSTART\tEND\tN_SUBJECTS\tMEAN_CPG\tMEAN_BETA\tEFFECT\tSE_HC3\tT_STAT\tP_VALUE\n",
    );
    for r in &report.rows {
        let _ = writeln!(
            tsv,
            "{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.4}\t{}\t{}\t{:.4}\t{:.4e}",
            r.name,
            r.contig,
            r.start_0based,
            r.end_0based_excl,
            r.n_subjects,
            r.mean_cpg,
            r.mean_beta,
            decimal_text(r.effect),
            decimal_text(r.se_hc3),
            r.t_stat,
            r.p_value,
        );
    }
    write_file(&args.out, &tsv)?;

    Ok(finish(
        json!({
            "trait": trait_label,
            "scale": MethAssocScale::from(args.scale).as_str(),
            "mode": if args.site_level { "site" } else { "region" },
            "tested": report.rows.len(),
            "lambda_gc": report.lambda_gc,
            "masked_cpg_sites": masked_cpg_sites,
            "cpg_snp_maf": if mask_enabled { Some(args.cpg_snp_maf) } else { None },
            "out": args.out.display().to_string(),
        }),
        started,
        engine.range_fetch_stats(),
    ))
}

/// Pools per-subject `CpG` sites (preferring `Combined`, else summing disjoint `hap1`/`hap2`/
/// `unassigned`), filtering by `min_cov` and excluding masked CpG-SNP positions.
fn pool_subject_sites(
    raw: BTreeMap<(GlobalSubjectId, HaplotypeTrack), Vec<MethV2Site>>,
    min_cov: u16,
    masked: Option<&BTreeSet<u32>>,
    masked_counter: &mut usize,
) -> BTreeMap<GlobalSubjectId, Vec<MethV2Site>> {
    let mut by_sub: BTreeMap<GlobalSubjectId, Vec<(HaplotypeTrack, Vec<MethV2Site>)>> =
        BTreeMap::new();
    for ((sid, hap), sites) in raw {
        by_sub.entry(sid).or_default().push((hap, sites));
    }
    let mut out = BTreeMap::new();
    let mut masked_positions_seen = BTreeSet::new();
    for (sid, tracks) in by_sub {
        let has_combined = tracks.iter().any(|(h, _)| *h == HaplotypeTrack::Unphased);
        let mut by_pos: BTreeMap<u32, (u32, u32)> = BTreeMap::new();
        for (hap, sites) in tracks {
            if has_combined && hap != HaplotypeTrack::Unphased {
                continue;
            }
            for s in sites {
                if masked.is_some_and(|m| m.contains(&s.pos_0based)) {
                    masked_positions_seen.insert(s.pos_0based);
                    continue;
                }
                let e = by_pos.entry(s.pos_0based).or_insert((0, 0));
                e.0 = e.0.saturating_add(u32::from(s.valid_cov));
                e.1 = e.1.saturating_add(u32::from(s.mod_count));
            }
        }
        let sites: Vec<MethV2Site> = by_pos
            .into_iter()
            .filter_map(|(pos, (n, k))| {
                let cov = u16::try_from(n).unwrap_or(u16::MAX);
                if cov < min_cov {
                    return None;
                }
                let mod_count = u16::try_from(k).unwrap_or(cov).min(cov);
                Some(MethV2Site {
                    pos_0based: pos,
                    valid_cov: cov,
                    mod_count,
                })
            })
            .collect();
        if !sites.is_empty() {
            out.insert(sid, sites);
        }
    }
    *masked_counter = masked_counter.saturating_add(masked_positions_seen.len());
    out
}

/// Scans `.wtl` Super-Tiles and live WAL in `[start_0based, end_0based_excl)` on `cid` and inserts
/// `CpG` positions `(pos, pos - 1)` overlapping any variant with cohort `AF >= min_af`.
fn collect_cpg_snp_mask(
    engine: &WarptileEngine,
    cid: ContigId,
    start_0based: u32,
    end_0based_excl: u32,
    min_af: f64,
    masked: &mut BTreeSet<u32>,
) -> Result<(), CoreError> {
    if start_0based >= end_0based_excl {
        return Ok(());
    }
    // A CpG at `pos` spans `[pos, pos + 1]`, so a SNP at `end_0based_excl` overlaps `end - 1`.
    let scan_end = end_0based_excl.saturating_add(1);
    let win_lo = start_0based / WINDOW_SIZE_BP;
    let win_hi = scan_end.saturating_sub(1) / WINDOW_SIZE_BP;
    let stripes = engine.known_stripes();
    let wal = engine.memwal().view();

    let mut candidate_loci: BTreeSet<(u32, warptile_core::AlleleUid)> = BTreeSet::new();
    for win_idx in win_lo..=win_hi {
        let window = WindowId {
            contig: cid,
            window_idx: win_idx,
        };
        let w_start = win_idx.saturating_mul(WINDOW_SIZE_BP).max(start_0based);
        let w_end = win_idx
            .saturating_mul(WINDOW_SIZE_BP)
            .saturating_add(WINDOW_SIZE_BP)
            .min(scan_end);
        for &stripe in &stripes {
            if let Some(view) = engine.load_super_tile_view(window, stripe)? {
                for (_, allele) in view.alleles_in_range(w_start, w_end)? {
                    candidate_loci.insert((allele.pos_0based, allele.uid));
                }
            }
            for entry in wal.entries(window, stripe) {
                if let WalRecord::CapsuleDelta {
                    event: CapsuleDeltaEvent::AlleleCountDelta { allele_uid, .. },
                    ..
                } = &entry.record
                    && let Some((_, pos, _)) = allele_linear_locus(allele_uid)
                    && pos >= w_start
                    && pos < w_end
                {
                    candidate_loci.insert((pos, *allele_uid));
                }
            }
        }
    }

    for (pos, uid) in candidate_loci {
        let q = LocusQuery::at(cid, pos, VariantClass::Snv).with_allele(uid);
        let res = engine.query_locus_an(&q)?;
        let af = if res.an.an_non_star > 0 {
            #[expect(clippy::cast_precision_loss, reason = "cohort allele counts")]
            {
                (res.ac as f64) / (res.an.an_non_star as f64)
            }
        } else {
            0.0
        };
        if af >= min_af {
            masked.insert(pos);
            if pos > 0 {
                masked.insert(pos.saturating_sub(1));
            }
        }
    }
    Ok(())
}
