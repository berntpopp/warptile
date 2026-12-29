//! Runs VEP or vep-rs on the alleles of a store and reads what it writes, see `annotate --vep`.

use std::collections::BTreeSet;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write as _};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::Arc;
use std::time::Duration;

use serde_json::{Value, json};
use tempfile::NamedTempFile;
use warptile_catalog::allele_linear_locus;
use warptile_core::{AlleleUid, CoreError, WindowId};
use warptile_io::ContigRegistry;

use crate::annotation_input::{AlleleText, AnnotatedAllele, AnnotationInput};
use crate::annotation_layer::{AnnotationLayer, GeneEffect, LayerHeader, LayerWindow};
use crate::annotation_source::ImportPlan;
use crate::store_meta::StoreMeta;
use crate::store_sites::RegionSites;

#[path = "annotation_vep_cache.rs"]
pub(crate) mod cache;

/// Bytes of output that are read at a time.
const BUFFER_BYTES: usize = 1 << 18;

/// Maximum number of windows decoded at once while streaming an existing VEP layer into memory.
const RETAIN_WINDOW_BATCH: usize = 64;

/// A program with the options that say what it annotates and with which data. Those for input and
/// output are added.
#[derive(Debug, Clone)]
pub struct VepCommand {
    pub program: PathBuf,
    pub arguments: Vec<String>,
}

impl VepCommand {
    /// For the origin of a layer.
    pub fn describe(&self) -> Value {
        json!({ "program": self.program.to_string_lossy(), "arguments": self.arguments })
    }

    fn error(&self, message: &str) -> CoreError {
        CoreError::Storage(format!("{} {message}", self.program.display()))
    }

    /// Starts the program on all sites of the store (returning `Ok(None)` if the store has no
    /// sites to annotate).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the sites cannot be written or the program not be started.
    #[allow(dead_code)]
    pub fn start(
        &self,
        sites: &mut RegionSites<'_>,
        contigs: &ContigRegistry,
    ) -> Result<Option<RunningVep>, CoreError> {
        self.start_skipping(sites, contigs, &BTreeSet::new())
            .map(|(running, _)| running)
    }

    /// Starts the program on only the alleles NOT present in `already_annotated` (#42 incremental
    /// annotation), returning `(Option<RunningVep>, written_allele_count)`.
    ///
    /// When `written_allele_count == 0`, skips spawning the external VEP process entirely and
    /// returns `(None, 0)`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the sites cannot be written or the program not be started.
    #[allow(dead_code)]
    pub fn start_skipping(
        &self,
        sites: &mut RegionSites<'_>,
        contigs: &ContigRegistry,
        already_annotated: &BTreeSet<AlleleUid>,
    ) -> Result<(Option<RunningVep>, usize), CoreError> {
        let mut sent = BTreeSet::new();
        self.start_skipping_collecting(sites, contigs, already_annotated, &mut sent)
    }

    fn start_skipping_collecting(
        &self,
        sites: &mut RegionSites<'_>,
        contigs: &ContigRegistry,
        already_seen: &BTreeSet<AlleleUid>,
        newly_sent: &mut BTreeSet<AlleleUid>,
    ) -> Result<(Option<RunningVep>, usize), CoreError> {
        let io_err = |e| CoreError::Storage(format!("write the sites for VEP: {e}"));
        let input = tempfile::Builder::new().suffix(".vcf").tempfile();
        let input = input.map_err(io_err)?;
        let written = write_sites_filtered_collecting(
            sites,
            contigs,
            input.as_file(),
            already_seen,
            Some(newly_sent),
        )?;
        if written == 0 {
            return Ok((None, 0));
        }
        let mut command = Command::new(&self.program);
        command.args(&self.arguments).arg("--input_file");
        command.arg(input.path()).args([
            "--format",
            "vcf",
            "--vcf",
            "--output_file",
            "STDOUT",
            "--warning_file",
            "STDERR",
            "--no_stats",
        ]);
        command.stdin(Stdio::null()).stdout(Stdio::piped());
        let child = command.spawn();
        let child = child.map_err(|e| self.error(&format!("cannot be started: {e}")))?;
        Ok((
            Some(RunningVep {
                command: self.clone(),
                child,
                _input: input,
                seen_persist: None,
            }),
            written,
        ))
    }
}

/// Starts an incremental VEP run when a compatible layer already exists, replaying retained rows
/// into `input` and invoking VEP only on unannotated alleles (skipping VEP spawn if 0 remain).
///
/// # Errors
/// Returns storage or decoding errors when reading existing layers or starting VEP.
#[allow(clippy::too_many_arguments)]
pub fn start_incremental_vep(
    vep: Option<&VepCommand>,
    dir: &Path,
    name: &str,
    plan: &ImportPlan,
    meta: &mut StoreMeta,
    contigs: &ContigRegistry,
    input: &mut AnnotationInput,
    already_annotated: &mut BTreeSet<AlleleUid>,
    full_refresh: bool,
) -> Result<(Option<RunningVep>, Option<usize>), CoreError> {
    let Some(vep_cmd) = vep else {
        return Ok((None, None));
    };
    let mut skip_set = BTreeSet::new();
    if !full_refresh
        && let Some(mut existing) = AnnotationLayer::open(dir, name)?
        && is_incremental_vep_compatible(&existing.header, plan, vep_cmd)
    {
        retain_existing_vep_layer(&mut existing, input, already_annotated, &mut skip_set)?;
        skip_set.extend(cache::load_vep_seen(dir, name, vep_cmd));
        skip_set.extend(already_annotated.iter().copied());
    }
    let mut newly_sent = BTreeSet::new();
    let (mut child, sent) = vep_cmd.start_skipping_collecting(
        &mut meta.region_sites()?,
        contigs,
        &skip_set,
        &mut newly_sent,
    )?;
    if let Some(running) = &mut child {
        skip_set.extend(newly_sent);
        running.seen_persist = Some((dir.to_path_buf(), name.to_owned(), skip_set));
    }
    Ok((child, Some(sent)))
}

fn is_incremental_vep_compatible(
    existing: &LayerHeader,
    plan: &ImportPlan,
    vep: &VepCommand,
) -> bool {
    if existing.has_united_numbers || existing.ignores_rules {
        return false;
    }
    let existing_text_names: Vec<&str> = existing
        .text_fields
        .iter()
        .map(|f| f.name.as_str())
        .collect();
    let plan_text_names: Vec<&str> = plan.text_fields.iter().map(String::as_str).collect();
    let existing_rules: Vec<_> = (0..existing.fields.len())
        .map(|i| existing.rule(i))
        .collect();
    if existing.fields != plan.fields
        || existing_rules != plan.rules
        || existing_text_names != plan_text_names
    {
        return false;
    }
    let existing_tx = existing
        .origin
        .get("transcripts_with")
        .and_then(Value::as_str);
    if existing_tx != plan.transcripts_with.as_deref() {
        return false;
    }
    cache::vep_matches(&existing.origin, vep)
}

fn retain_existing_vep_layer(
    existing: &mut AnnotationLayer,
    input: &mut AnnotationInput,
    already_annotated: &mut BTreeSet<AlleleUid>,
    skip_set: &mut BTreeSet<AlleleUid>,
) -> Result<(), CoreError> {
    if let Some(arr) = existing
        .header
        .origin
        .get("annotator")
        .and_then(Value::as_array)
    {
        for v in arr {
            if let Some(s) = v.as_str() {
                input.versions.push(s.to_owned());
            }
        }
    }
    let window_ids: Vec<WindowId> = existing.windows().map(|(w, _)| w).collect();
    for batch in window_ids.chunks(RETAIN_WINDOW_BATCH) {
        let (Some(&first), Some(&last)) = (batch.first(), batch.last()) else {
            continue;
        };
        let windows = existing.load(first, last)?;
        let hdr = &existing.header;
        for (win_id, lw) in windows {
            let sites = lw.sites.sites()?;
            for (site_idx, (site, row_opt)) in sites.iter().zip(&lw.rows).enumerate() {
                if site.alt_bases != b"*" {
                    skip_set.insert(site.allele_uid);
                }
                let Some(row) = row_opt else {
                    continue;
                };
                already_annotated.insert(site.allele_uid);
                let allele = replay_retained_site(hdr, &lw, site, site_idx, row, input)?;
                input.windows.entry(win_id).or_default().push(allele);
                input.alleles = input.alleles.saturating_add(1);
            }
        }
    }
    Ok(())
}

fn replay_retained_site(
    hdr: &LayerHeader,
    lw: &LayerWindow,
    site: &warptile_io::CohortVariantSite,
    site_idx: usize,
    row: &[GeneEffect],
    input: &mut AnnotationInput,
) -> Result<AnnotatedAllele, CoreError> {
    let n_fields = hdr.fields.len();
    let n_texts = hdr.text_fields.len();
    let mut effects = Vec::with_capacity(row.len());
    for ge in row {
        let g_idx = usize::try_from(ge.gene).unwrap_or(usize::MAX);
        let e_idx = usize::try_from(ge.effect).unwrap_or(usize::MAX);
        let (Some(gene), Some(effect)) = (hdr.genes.get(g_idx), hdr.effects.get(e_idx)) else {
            continue;
        };
        effects.push(GeneEffect {
            gene: input.genes.index_of(gene.clone())?,
            effect: input.effects.index_of(effect.clone())?,
        });
    }
    let mut numbers = Vec::with_capacity(n_fields.saturating_mul(effects.len() + 1));
    if effects.is_empty() {
        for col in &lw.numbers {
            numbers.push(col.get(site_idx, None));
        }
    } else {
        // When gene rows exist, leave allele-level numbers as NaN so `NumberDraft::add`
        // preserves each gene's distinct score instead of overwriting all genes with max.
        numbers.extend(std::iter::repeat_n(f32::NAN, n_fields));
        for gene_pos in 0..effects.len() {
            for col in &lw.numbers {
                numbers.push(col.get(site_idx, Some(gene_pos)));
            }
        }
    }
    let mut texts = Vec::new();
    for field_idx in 0..n_texts {
        let dict = lw.text.dictionary(&hdr.text_fields, field_idx);
        for idx in lw.text.indices(field_idx, site_idx, None) {
            if let Some(val) = usize::try_from(idx).ok().and_then(|i| dict.get(i)) {
                texts.push(AlleleText {
                    field: field_idx,
                    gene: None,
                    value: Arc::clone(val),
                });
            }
        }
        for (gene_pos, ge) in effects.iter().enumerate() {
            for idx in lw.text.indices(field_idx, site_idx, Some(gene_pos)) {
                if let Some(val) = usize::try_from(idx).ok().and_then(|i| dict.get(i)) {
                    texts.push(AlleleText {
                        field: field_idx,
                        gene: Some(ge.gene),
                        value: Arc::clone(val),
                    });
                }
            }
        }
    }
    let span = site
        .alt_bases
        .starts_with(b"<")
        .then(|| allele_linear_locus(&site.allele_uid).map(|(_, _, span)| span))
        .flatten();
    Ok(AnnotatedAllele {
        pos_0based: site.pos_0based,
        ref_bases: site.ref_bases.clone(),
        alt_bases: site.alt_bases.clone(),
        span,
        effects,
        numbers,
        texts,
    })
}

/// A program that runs. It is stopped if nobody waits for its end.
pub struct RunningVep {
    command: VepCommand,
    child: Child,
    _input: NamedTempFile,
    /// `(annotations_dir, layer_name, seen_uids)` persisted after VEP exits cleanly.
    seen_persist: Option<(PathBuf, String, BTreeSet<AlleleUid>)>,
}

impl RunningVep {
    /// What stands for the path of a file in messages.
    pub fn name(&self) -> &Path {
        &self.command.program
    }

    /// The `VCF` that the program writes. To be called once.
    pub fn output(&mut self) -> Box<dyn BufRead + Send> {
        match self.child.stdout.take() {
            Some(output) => Box::new(BufReader::with_capacity(BUFFER_BYTES, output)),
            None => Box::new(std::io::empty()),
        }
    }

    /// The cause of an `error` in what was read: that of the program if it failed.
    pub fn explain(mut self, error: CoreError) -> CoreError {
        // Its output ends just before it does.
        for _ in 0..20 {
            match self.child.try_wait() {
                Ok(None) => std::thread::sleep(Duration::from_millis(10)),
                Ok(Some(status)) if !status.success() => {
                    return self.command.error(&format!("failed ({status})"));
                }
                _ => break,
            }
        }
        error
    }

    /// Waits for the end. What was read must not be used if there is an error.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the program failed.
    pub fn finish(mut self) -> Result<(), CoreError> {
        let status = self.child.wait();
        let status = status.map_err(|e| self.command.error(&format!("was lost: {e}")))?;
        if status.success() {
            if let Some((dir, name, seen)) = self.seen_persist.take() {
                cache::save_vep_seen(&dir, &name, &self.command, &seen)?;
            }
            Ok(())
        } else {
            Err(self.command.error(&format!("failed ({status})")))
        }
    }
}

impl Drop for RunningVep {
    fn drop(&mut self) {
        // Neither has an effect after the end, and there is nobody to tell of an error.
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

/// Writes a `VCF` with one line per unannotated allele, so that VEP cannot confuse the alleles of
/// a position and already-annotated alleles can be skipped during incremental refreshes (#42).
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) fn write_sites_filtered(
    sites: &mut RegionSites<'_>,
    contigs: &ContigRegistry,
    file: &File,
    already_annotated: &BTreeSet<AlleleUid>,
) -> Result<usize, CoreError> {
    write_sites_filtered_collecting(sites, contigs, file, already_annotated, None)
}

fn write_sites_filtered_collecting(
    sites: &mut RegionSites<'_>,
    contigs: &ContigRegistry,
    file: &File,
    already_seen: &BTreeSet<AlleleUid>,
    mut newly_sent: Option<&mut BTreeSet<AlleleUid>>,
) -> Result<usize, CoreError> {
    let io_err = |e| CoreError::Storage(format!("write the sites for VEP: {e}"));
    let mut out = BufWriter::new(file);
    let windows = sites.all_windows();
    out.write_all(b"##fileformat=VCFv4.2\n").map_err(io_err)?;
    let mut seen_contigs = BTreeSet::new();
    for window in &windows {
        if seen_contigs.insert(window.contig) {
            let name = contigs.name_or_fallback(window.contig);
            writeln!(out, "##contig=<ID={name}>").map_err(io_err)?;
        }
    }
    let header = "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End of the allele\">\n\
         ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of the allele\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    out.write_all(header.as_bytes()).map_err(io_err)?;
    let mut written = 0_usize;
    let need_alleles = !already_seen.is_empty() || newly_sent.is_some();
    for window in windows {
        let contig = contigs.name_or_fallback(window.contig);
        let block = sites.read(window, window)?.window(window)?;
        let alleles = if need_alleles {
            block.alleles()?
        } else {
            Vec::new()
        };
        for (idx, site) in block.labels()?.into_iter().enumerate() {
            // A deletion that began before has no effect of its own here.
            if site.alt_bases == b"*" {
                continue;
            }
            let uid = alleles.get(idx).copied();
            if !already_seen.is_empty() && uid.is_some_and(|u| already_seen.contains(&u)) {
                continue;
            }
            if let (Some(sent), Some(u)) = (newly_sent.as_deref_mut(), uid) {
                sent.insert(u);
            }
            let pos = u64::from(site.pos_0based).saturating_add(1);
            let bases = [site.ref_bases, site.alt_bases].map(String::from_utf8_lossy);
            let [reference, alt] = bases;
            write!(out, "{contig}\t{pos}\t.\t{reference}\t{alt}\t.\t.\t").map_err(io_err)?;
            let info = if let Some(span) = site.symbolic_span() {
                let kind = alt.trim_matches(['<', '>']);
                let kind = kind.split(':').next().unwrap_or(kind);
                let end = u64::from(site.pos_0based).saturating_add(span.into());
                format!("SVTYPE={kind};END={end}")
            } else if alt.contains(['[', ']']) {
                "SVTYPE=BND".to_owned()
            } else {
                ".".to_owned()
            };
            writeln!(out, "{info}").map_err(io_err)?;
            written = written.saturating_add(1);
        }
    }
    out.flush().map_err(io_err)?;
    Ok(written)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use warptile_core::{AllelePayload, ContigId, CoordSystemDigest, LocusAnchor, VariantClass};
    use warptile_io::CohortVariantSite;

    use super::*;

    #[test]
    fn incremental_vep_skips_already_annotated_alleles() {
        let coord = CoordSystemDigest::from_descriptor("GRCh38");
        let make_site = |pos: u32| {
            let uid = AlleleUid::compute(
                coord,
                &LocusAnchor::Linear {
                    contig: ContigId(1),
                    pos_0based: pos,
                    ref_len: 1,
                },
                &AllelePayload::LinearAlt {
                    ref_bases: b"A".to_vec(),
                    alt_bases: b"G".to_vec(),
                },
            );
            CohortVariantSite {
                contig: ContigId(1),
                pos_0based: pos,
                ref_bases: b"A".to_vec(),
                alt_bases: b"G".to_vec(),
                allele_uid: uid,
                variant_class: VariantClass::Snv,
                record_id: None,
            }
        };
        let s1 = make_site(100);
        let s2 = make_site(200);
        let all = vec![s1.clone(), s2.clone()];
        let contigs = ContigRegistry::grch38_default();
        let mut already = BTreeSet::new();
        already.insert(s1.allele_uid);

        let tmp = tempfile::NamedTempFile::new().unwrap();
        let mut region_sites = RegionSites::Loaded(&all);
        let written =
            write_sites_filtered(&mut region_sites, &contigs, tmp.as_file(), &already).unwrap();
        assert_eq!(written, 1);
        let text = std::fs::read_to_string(tmp.path()).unwrap();
        assert!(
            !text.contains("\t101\t"),
            "already-annotated allele must be skipped"
        );
        assert!(
            text.contains("\t201\t"),
            "unannotated allele must be written"
        );
    }
}
