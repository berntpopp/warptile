//! `warptile meth query` + `WMTH\x02` (`O(1)` seek) / legacy `WMTH\x01` region loaders and
//! 11-column `bedMethyl` export.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::io::BufRead as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use serde_json::{Value, json};
use warptile_analytics::{
    HaplotypeTrack, MethCatalog, MethModKind, MethQueryOptions, MethRegion, MethSampleTrack,
    MethSite,
};
use warptile_capsule::FileEnvelopeKeyring;
use warptile_core::{ContigId, CoreError, EnvelopeCryptor, GlobalSubjectId, SexKaryotype};
use warptile_io::meth_v2::{
    MethFileKind, MethV2ModKind, MethV2Reader, MethV2Site, decode_legacy_v1_payload,
    list_meth_files,
};

use super::{MethFormatArg, MethQueryArgs, from_v2_hap, meth_dir, shard_aad, to_v2_mod};
use crate::cmd_analytics::finish;
use crate::cmd_relatedness::{name_of, write_file};
use crate::cmd_tr::{open_buf_reader, open_sidecar, parse_region_1based};
use crate::sample_lookup::SampleLookup;
use crate::store_meta::StoreMeta;
use crate::store_open::open_store_for_read;

/// Reusable multi-region reader keeping `WMTH\x02` file handles & indexes open across regions.
pub(crate) struct MethRegionReader {
    v2: Vec<(GlobalSubjectId, MethV2Reader)>,
    v2_subjects: BTreeSet<GlobalSubjectId>,
    legacy: Vec<(PathBuf, MethFileKind)>,
}

impl MethRegionReader {
    /// Opens all `WMTH\x02` files for `live` subjects once and indexes any legacy `WMTH\x01` files.
    pub(crate) fn open(
        meta: &StoreMeta,
        live: &BTreeSet<GlobalSubjectId>,
    ) -> Result<Self, CoreError> {
        let dir = meth_dir(meta);
        let mut v2 = Vec::new();
        let mut v2_subjects = BTreeSet::new();
        let mut legacy = Vec::new();
        if dir.exists() {
            for (path, kind) in list_meth_files(&dir)? {
                match kind {
                    MethFileKind::V2Subject(sid) => {
                        if live.contains(&sid) {
                            v2.push((sid, MethV2Reader::open(&path)?));
                            v2_subjects.insert(sid);
                        }
                    }
                    MethFileKind::LegacyContigSubject(_, sid) => {
                        if live.contains(&sid) {
                            legacy.push((path, kind));
                        }
                    }
                    MethFileKind::LegacyContigOrSentinel(_) => {
                        legacy.push((path, kind));
                    }
                }
            }
        }
        Ok(Self {
            v2,
            v2_subjects,
            legacy,
        })
    }

    /// Reads `[start_0based, end_0based_excl)` on `contig` reusing already-open `WMTH\x02` readers.
    #[expect(
        clippy::too_many_arguments,
        reason = "internal v2 + legacy v1 region loader"
    )]
    pub(crate) fn read_region(
        &mut self,
        cid: ContigId,
        contig: &str,
        start_0based: u32,
        end_0based_excl: u32,
        mod_kind: MethModKind,
        live: &BTreeSet<GlobalSubjectId>,
        keyring: Option<&FileEnvelopeKeyring>,
    ) -> Result<BTreeMap<(GlobalSubjectId, HaplotypeTrack), Vec<MethV2Site>>, CoreError> {
        let mut out: BTreeMap<(GlobalSubjectId, HaplotypeTrack), Vec<MethV2Site>> = BTreeMap::new();
        let cryptor: Option<&dyn EnvelopeCryptor> = keyring.map(|k| k as &dyn EnvelopeCryptor);
        let target_mod = to_v2_mod(mod_kind);

        for (sid, reader) in &mut self.v2 {
            let blocks = reader.read_region(
                contig,
                start_0based,
                end_0based_excl,
                Some(target_mod),
                None,
                cryptor,
            )?;
            for ((_, hap), sites) in blocks {
                if !sites.is_empty() {
                    out.insert((*sid, from_v2_hap(hap)), sites);
                }
            }
        }
        for (path, kind) in &self.legacy {
            match *kind {
                MethFileKind::LegacyContigSubject(fcid, sid)
                    if fcid == cid && !self.v2_subjects.contains(&sid) =>
                {
                    merge_legacy_file_region(
                        path,
                        contig,
                        start_0based,
                        end_0based_excl,
                        target_mod,
                        live,
                        &self.v2_subjects,
                        keyring,
                        &mut out,
                    )?;
                }
                MethFileKind::LegacyContigOrSentinel(fcid) if fcid == cid => {
                    merge_legacy_file_region(
                        path,
                        contig,
                        start_0based,
                        end_0based_excl,
                        target_mod,
                        live,
                        &self.v2_subjects,
                        keyring,
                        &mut out,
                    )?;
                }
                _ => {}
            }
        }
        Ok(out)
    }
}

/// Loads methylation sites in `[start_0based, end_0based_excl)` on `contig` across `live` subjects
/// from both `WMTH\x02` (`O(1)` seek) and legacy `WMTH\x01` shards.
#[expect(
    clippy::too_many_arguments,
    reason = "internal v2 + legacy v1 region loader"
)]
pub(crate) fn load_region_v2_and_legacy(
    meta: &StoreMeta,
    cid: ContigId,
    contig: &str,
    start_0based: u32,
    end_0based_excl: u32,
    mod_kind: MethModKind,
    live: &BTreeSet<GlobalSubjectId>,
    keyring: Option<&FileEnvelopeKeyring>,
) -> Result<BTreeMap<(GlobalSubjectId, HaplotypeTrack), Vec<MethV2Site>>, CoreError> {
    let mut reader = MethRegionReader::open(meta, live)?;
    reader.read_region(
        cid,
        contig,
        start_0based,
        end_0based_excl,
        mod_kind,
        live,
        keyring,
    )
}

#[expect(clippy::too_many_arguments, reason = "internal legacy v1 fallback")]
fn merge_legacy_file_region(
    path: &Path,
    contig: &str,
    start_0based: u32,
    end_0based_excl: u32,
    target_mod: MethV2ModKind,
    live: &BTreeSet<GlobalSubjectId>,
    v2_subjects: &BTreeSet<GlobalSubjectId>,
    keyring: Option<&FileEnvelopeKeyring>,
    out: &mut BTreeMap<(GlobalSubjectId, HaplotypeTrack), Vec<MethV2Site>>,
) -> Result<(), CoreError> {
    let stored =
        fs::read(path).map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    let name = path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or_default();
    let plain = open_sidecar(&stored, &shard_aad(name), keyring)?;
    let decoded = decode_legacy_v1_payload(&plain)?;
    for (sid, tracks) in decoded {
        if !live.contains(&sid) || v2_subjects.contains(&sid) {
            continue;
        }
        for ((c, mk, hap), sites) in tracks {
            if c != contig || mk != target_mod {
                continue;
            }
            let filtered: Vec<MethV2Site> = sites
                .into_iter()
                .filter(|s| s.pos_0based >= start_0based && s.pos_0based < end_0based_excl)
                .collect();
            if !filtered.is_empty() {
                out.entry((sid, from_v2_hap(hap)))
                    .or_default()
                    .extend(filtered);
            }
        }
    }
    Ok(())
}

pub(crate) fn parse_bed_regions(
    bed_path: &Path,
    contigs: &warptile_io::ContigRegistry,
) -> Result<Vec<(ContigId, MethRegion)>, CoreError> {
    let mut reader = open_buf_reader(bed_path)?;
    let mut buf = String::new();
    let mut line_no = 0_usize;
    let mut regions = Vec::new();
    loop {
        buf.clear();
        if reader
            .read_line(&mut buf)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", bed_path.display())))?
            == 0
        {
            break;
        }
        line_no = line_no.saturating_add(1);
        let trimmed = buf.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') || trimmed.starts_with("track ") {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        let contig = cols
            .first()
            .copied()
            .ok_or_else(|| CoreError::Codec(format!("BED line {line_no}: missing chrom")))?;
        let cid = contigs.id_of(contig).ok_or_else(|| {
            CoreError::NotFound(format!("BED line {line_no}: unknown contig {contig:?}"))
        })?;
        let start_0based = cols
            .get(1)
            .and_then(|s| s.parse::<u32>().ok())
            .ok_or_else(|| CoreError::Codec(format!("BED line {line_no}: invalid start")))?;
        let end_0based_excl = cols
            .get(2)
            .and_then(|s| s.parse::<u32>().ok())
            .ok_or_else(|| CoreError::Codec(format!("BED line {line_no}: invalid end")))?;
        let canon = contigs.name_of(cid).unwrap_or(contig).to_owned();
        let name = cols.get(3).copied().filter(|s| !s.is_empty()).map_or_else(
            || format!("{canon}:{start_0based}-{end_0based_excl}"),
            ToOwned::to_owned,
        );
        regions.push((
            cid,
            MethRegion {
                name,
                contig: canon,
                start_0based,
                end_0based_excl,
            },
        ));
    }
    Ok(regions)
}

#[expect(
    clippy::too_many_lines,
    reason = "O(1) region query + TSV summary or 11-col bedMethyl export"
)]
pub(super) async fn run_query(args: &MethQueryArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (engine, mut meta, keyring) = open_store_for_read(&args.access).await?;
    meta.ensure_samples_loaded()?;
    let live_vec = engine.live_subjects(None)?;
    let lookup = SampleLookup::new(&meta, &live_vec);
    let live: BTreeSet<GlobalSubjectId> = live_vec.iter().copied().collect();
    let mut filter_sids: Option<BTreeSet<GlobalSubjectId>> = None;
    let samples = if args.samples.is_empty() {
        None
    } else {
        let mut set = BTreeSet::new();
        let mut sids = BTreeSet::new();
        for name in &args.samples {
            let sid = lookup
                .resolve(name)
                .map_err(CoreError::Codec)?
                .filter(|s| live.contains(s))
                .ok_or_else(|| {
                    CoreError::NotFound(format!("--samples: sample {name:?} is not in the store"))
                })?;
            sids.insert(sid);
            set.insert(name_of(&meta, sid));
        }
        filter_sids = Some(sids);
        Some(set)
    };

    let mut regions: Vec<(ContigId, MethRegion)> = Vec::new();
    if let Some(spec) = &args.region {
        let (cid, contig, start_0based, end_0based_excl) =
            parse_region_1based(spec, &meta.contigs)?;
        if end_0based_excl == u32::MAX {
            return Err(CoreError::Codec(format!(
                "meth query --region requires CHROM:START-END, got '{spec}'"
            )));
        }
        regions.push((
            cid,
            MethRegion {
                name: spec.clone(),
                contig,
                start_0based,
                end_0based_excl,
            },
        ));
    }
    if let Some(bed_path) = &args.bed {
        regions.extend(parse_bed_regions(bed_path, &meta.contigs)?);
    }

    let mod_kind: MethModKind = args.mod_kind.into();
    if args.format == MethFormatArg::Bedmethyl {
        let target_live = filter_sids.as_ref().unwrap_or(&live);
        let code = to_v2_mod(mod_kind).bedmethyl_code();
        let rgb = if mod_kind == MethModKind::M5mC {
            "255,0,0"
        } else {
            "0,0,255"
        };
        let mut out_text = String::new();
        let mut exported_sites = 0_usize;
        for (cid, region) in &regions {
            let tracks = load_region_v2_and_legacy(
                &meta,
                *cid,
                &region.contig,
                region.start_0based,
                region.end_0based_excl,
                mod_kind,
                target_live,
                keyring.as_deref(),
            )?;
            let mut by_pos: BTreeMap<u32, (u64, u64)> = BTreeMap::new();
            let mut by_sub: BTreeMap<GlobalSubjectId, Vec<(HaplotypeTrack, Vec<MethV2Site>)>> =
                BTreeMap::new();
            for ((sid, hap), sites) in tracks {
                by_sub.entry(sid).or_default().push((hap, sites));
            }
            for sub_tracks in by_sub.into_values() {
                let has_combined = sub_tracks
                    .iter()
                    .any(|(h, _)| *h == HaplotypeTrack::Unphased);
                for (hap, sites) in sub_tracks {
                    if has_combined && hap != HaplotypeTrack::Unphased {
                        continue;
                    }
                    for s in sites {
                        if s.valid_cov < args.min_cov {
                            continue;
                        }
                        let e = by_pos.entry(s.pos_0based).or_insert((0, 0));
                        e.0 = e.0.saturating_add(u64::from(s.valid_cov));
                        e.1 = e.1.saturating_add(u64::from(s.mod_count));
                    }
                }
            }
            for (pos, (n, k)) in by_pos {
                if n == 0 {
                    continue;
                }
                let score = n.min(1000);
                #[expect(clippy::cast_precision_loss, reason = "exact for coverage sums")]
                let pct = 100.0 * (k.min(n) as f64) / (n as f64);
                let end = pos.saturating_add(1);
                let _ = writeln!(
                    out_text,
                    "{}\t{pos}\t{end}\t{code}\t{score}\t.\t{pos}\t{end}\t{rgb}\t{n}\t{pct:.2}",
                    region.contig
                );
                exported_sites = exported_sites.saturating_add(1);
            }
        }
        write_file(&args.out, &out_text)?;
        return Ok(finish(
            json!({
                "format": "bedmethyl",
                "regions": regions.len(),
                "sites": exported_sites,
                "mod_kind": mod_kind.as_str(),
                "out": args.out.display().to_string(),
            }),
            started,
            engine.range_fetch_stats(),
        ));
    }

    let mut sex_bucket = BTreeMap::new();
    for &sid in &live {
        let bucket = match engine.subject_karyotype(sid).ok() {
            Some(SexKaryotype::XY | SexKaryotype::XYY | SexKaryotype::XO) => 1_u8,
            Some(SexKaryotype::XX | SexKaryotype::XXY) => 2_u8,
            _ => 0_u8,
        };
        sex_bucket.insert(sid, bucket);
    }
    let opts = MethQueryOptions {
        mod_kind,
        min_cov: args.min_cov,
        asm_threshold: args.asm_threshold,
        min_asm_cpg: args.min_asm_cpg,
        asm_max_p: args.asm_max_p,
        samples,
        live_subjects: Some(live.clone()),
        subject_sex_bucket: Some(sex_bucket),
        ..MethQueryOptions::default()
    };

    let mut rows = Vec::new();
    for (cid, region) in &regions {
        let raw = load_region_v2_and_legacy(
            &meta,
            *cid,
            &region.contig,
            region.start_0based,
            region.end_0based_excl,
            mod_kind,
            &live,
            keyring.as_deref(),
        )?;
        let mut cat = MethCatalog::new();
        for ((sid, hap), sites) in raw {
            let mut contigs_map = BTreeMap::new();
            contigs_map.insert(
                region.contig.clone(),
                sites
                    .into_iter()
                    .map(|s| MethSite {
                        pos_0based: s.pos_0based,
                        valid_cov: s.valid_cov,
                        mod_bps: s.mod_bps(),
                    })
                    .collect(),
            );
            cat.upsert_track(MethSampleTrack {
                subject_id: sid,
                sample_name: name_of(&meta, sid),
                mod_kind,
                haplotype: hap,
                contigs: contigs_map,
            });
        }
        rows.extend(cat.query_region(region, &opts));
    }

    let mut tsv = String::from(
        "REGION\tCHROM\tSTART\tEND\tMOD\tSAMPLE\tN_CPG\tMEAN_COV\tMOD_FRAC\tHAP1_FRAC\t\
         HAP2_FRAC\tHAP_DELTA\tASM_SHARED_CPG\tASM_P\tASM\tCOHORT_Z\n",
    );
    for r in &rows {
        let fmt_opt = |v: Option<f64>| v.map_or_else(|| ".".to_owned(), |x| format!("{x:.4}"));
        let asm_p = r
            .asm_p_value
            .map_or_else(|| ".".to_owned(), |p| format!("{p:.3e}"));
        let z = r
            .cohort_z_score
            .map_or_else(|| ".".to_owned(), |v| format!("{v:.2}"));
        let _ = writeln!(
            tsv,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.4}\t{}\t{}\t{}\t{}\t{asm_p}\t{}\t{z}",
            r.region_name,
            r.contig,
            r.start_0based,
            r.end_0based_excl,
            r.mod_kind.as_str(),
            r.sample_name,
            r.n_cpg,
            r.mean_cov,
            r.mod_frac,
            fmt_opt(r.hap1_frac),
            fmt_opt(r.hap2_frac),
            fmt_opt(r.hap_delta),
            r.asm_shared_cpg,
            if r.asm_flag { "yes" } else { "no" },
        );
    }
    write_file(&args.out, &tsv)?;
    let asm_hits = rows.iter().filter(|r| r.asm_flag).count();
    Ok(finish(
        json!({
            "regions": regions.len(),
            "rows": rows.len(),
            "asm_hits": asm_hits,
            "mod_kind": mod_kind.as_str(),
            "out": args.out.display().to_string(),
        }),
        started,
        engine.range_fetch_stats(),
    ))
}
