//! Runs VEP or vep-rs on the alleles of a store and reads what it writes, see `annotate --vep`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write as _};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::time::Duration;

use serde_json::{Value, json};
use tempfile::NamedTempFile;
use tracing::warn;
use warptile_core::{AlleleUid, CoreError, WindowId};
use warptile_io::ContigRegistry;

use crate::annotation_input::AnnotationInput;
use crate::annotation_layer::AnnotationLayer;
use crate::annotation_source::ImportPlan;
use crate::store_meta::StoreMeta;
use crate::store_sites::RegionSites;

#[path = "annotation_vep_cache.rs"]
pub(crate) mod cache;
#[path = "annotation_vep_preflight.rs"]
pub(crate) mod preflight;

/// Bytes of output that are read at a time.
const BUFFER_BYTES: usize = 1 << 18;

/// Maximum number of existing `.wann` windows loaded per batch when filtering sites for VEP.
const SKIP_WINDOW_BATCH: usize = 64;

/// State returned by [`start_incremental_vep`] for streaming join and `.vep_seen` commit.
#[derive(Default)]
pub struct IncrementalVepStart {
    pub running: Option<RunningVep>,
    pub alleles_sent: Option<usize>,
    pub existing: Option<AnnotationLayer>,
    pub preserved_merged: preflight::PreservedMerged,
    pub prev_empty_seen: BTreeSet<AlleleUid>,
    pub sent_windows: BTreeSet<WindowId>,
}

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
        json!({
            "program": self.program.to_string_lossy(),
            "arguments": self.arguments,
            "parser_version": cache::VEP_PARSER_VERSION,
        })
    }

    fn error(&self, message: &str) -> CoreError {
        CoreError::Storage(format!("{} {message}", self.program.display()))
    }

    /// Starts the program on only the alleles absent from `existing` and `extra_skip`, recording
    /// every window that had at least one allele written into `sent_windows`.
    ///
    /// When 0 alleles remain to annotate, skips spawning the external VEP process entirely and
    /// returns `(None, 0)`.
    fn start_skipping_layer(
        &self,
        sites: &mut RegionSites<'_>,
        contigs: &ContigRegistry,
        existing: Option<&mut AnnotationLayer>,
        extra_skip: &BTreeSet<AlleleUid>,
        sent_windows: &mut BTreeSet<WindowId>,
    ) -> Result<(Option<RunningVep>, usize), CoreError> {
        let io_err = |e| CoreError::Storage(format!("write the sites for VEP: {e}"));
        let input = tempfile::Builder::new().suffix(".vcf").tempfile();
        let input = input.map_err(io_err)?;
        let mut watcher = Watcher::start(input.path());
        let written = write_sites_streaming(
            sites,
            contigs,
            input.as_file(),
            existing,
            extra_skip,
            sent_windows,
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
        // A watcher that already ended has nothing to read this.
        if let Some(pipe) = watcher.0.as_mut().and_then(|w| w.stdin.as_mut()) {
            let _ = writeln!(pipe, "{}", child.id());
        }
        Ok((
            Some(RunningVep {
                command: self.clone(),
                child,
                _watcher: watcher,
                _input: input,
            }),
            written,
        ))
    }
}

/// Validates VEP configuration and pre-flight inputs (<10ms before spooling), refuses silent
/// full-refresh when an existing VEP layer's config changed without `--force-full-refresh`, and
/// spawns VEP only on unannotated alleles while streaming existing windows in bounded RAM.
///
/// # Errors
/// Returns configuration, pre-flight, storage, or decoding errors.
#[allow(clippy::too_many_arguments)]
pub fn start_incremental_vep(
    vep: Option<&VepCommand>,
    dir: &Path,
    name: &str,
    plan: &ImportPlan,
    meta: &mut StoreMeta,
    contigs: &ContigRegistry,
    input: &mut AnnotationInput,
    full_refresh: bool,
    skip_preflight: bool,
) -> Result<IncrementalVepStart, CoreError> {
    cache::clear_pending_vep_seen(dir, name);
    let Some(vep_cmd) = vep else {
        return Ok(IncrementalVepStart::default());
    };
    let mut existing_layer = None;
    let mut preserved_merged = preflight::PreservedMerged::default();
    let mut prev_empty_seen = BTreeSet::new();
    if !full_refresh
        && let Some(existing) = AnnotationLayer::open(dir, name)?
        && existing.header.origin.get("vep").is_some()
    {
        if let Some(reason) = preflight::vep_incompatibility_reason(&existing.header, plan, vep_cmd)
        {
            return Err(CoreError::Codec(format!(
                "refusing silent full-refresh of annotation {name:?}: {reason}. \
                 Re-run with `--force-full-refresh` to rebuild all alleles from scratch."
            )));
        }
        preserved_merged = preflight::extract_preserved_merged(&existing.header, plan);
        seed_input_from_existing(&existing, input)?;
        prev_empty_seen = cache::load_vep_seen(dir, name, vep_cmd);
        existing_layer = Some(existing);
    }
    if !skip_preflight {
        preflight::preflight_validate_vep(vep_cmd)?;
    }
    let mut sent_windows = BTreeSet::new();
    let (child, sent) = vep_cmd.start_skipping_layer(
        &mut meta.region_sites()?,
        contigs,
        existing_layer.as_mut(),
        &prev_empty_seen,
        &mut sent_windows,
    )?;
    Ok(IncrementalVepStart {
        running: child,
        alleles_sent: Some(sent),
        existing: existing_layer,
        preserved_merged,
        prev_empty_seen,
        sent_windows,
    })
}

/// Pre-seeds `input.genes`, `input.effects`, and `input.versions` from `existing` so existing
/// `GeneEffect` indices stay valid without remapping while streaming windows.
fn seed_input_from_existing(
    existing: &AnnotationLayer,
    input: &mut AnnotationInput,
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
    for gene in &existing.header.genes {
        let _ = input.genes.index_of(gene.clone())?;
    }
    for effect in &existing.header.effects {
        let _ = input.effects.index_of(effect.clone())?;
    }
    Ok(())
}

/// A program that runs. It is stopped if nobody waits for its end.
pub struct RunningVep {
    command: VepCommand,
    child: Child,
    _watcher: Watcher,
    _input: NamedTempFile,
}

/// A shell that waits for the end of its input, which comes when this process ends in whatever way. If
/// that is before the watcher is dropped, such as after a signal, it stops the program and removes the sites.
struct Watcher(Option<Child>);

impl Watcher {
    fn start(sites: &Path) -> Self {
        let script = "trap '' HUP INT QUIT TERM; while read -r line; do pid=$line; done; \
                      [ -z \"$pid\" ] || kill \"$pid\"; rm -f -- \"$0\"";
        let mut shell = Command::new("sh");
        shell.args(["-c", script]).arg(sites).env_remove("pid");
        shell.stdin(Stdio::piped());
        shell.stdout(Stdio::null()).stderr(Stdio::null());
        let shell = shell.spawn();
        if let Err(e) = &shell {
            warn!("if this command is killed, the sites for VEP stay in the temporary folder: {e}");
        }
        Self(shell.ok())
    }
}

impl Drop for Watcher {
    fn drop(&mut self) {
        if let Some(shell) = &mut self.0 {
            // Not by closing its input: it would stop a process that no longer is the program.
            let _ = shell.kill();
            let _ = shell.wait();
        }
    }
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

/// Writes a `VCF` with `##contig` headers and one line per unannotated allele, streaming
/// `existing` in bounded [`SKIP_WINDOW_BATCH`]-window chunks so no whole-store `BTreeSet` of
/// already-annotated or sent UIDs is ever materialized in RAM.
pub(crate) fn write_sites_streaming(
    sites: &mut RegionSites<'_>,
    contigs: &ContigRegistry,
    file: &File,
    mut existing: Option<&mut AnnotationLayer>,
    extra_skip: &BTreeSet<AlleleUid>,
    sent_windows: &mut BTreeSet<WindowId>,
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
         ##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"Length of the allele\">\n\
         ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of the allele\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    out.write_all(header.as_bytes()).map_err(io_err)?;
    let mut written = 0_usize;
    let has_existing = existing.is_some();
    for chunk in windows.chunks(SKIP_WINDOW_BATCH) {
        let mut existing_uids: BTreeMap<WindowId, BTreeSet<AlleleUid>> = BTreeMap::new();
        if let Some(layer) = existing.as_deref_mut()
            && let (Some(&first), Some(&last)) = (chunk.first(), chunk.last())
        {
            for (win_id, lw) in layer.load(first, last)? {
                let uids: BTreeSet<AlleleUid> = lw.sites.alleles()?.into_iter().collect();
                existing_uids.insert(win_id, uids);
            }
        }
        for &window in chunk {
            let contig = contigs.name_or_fallback(window.contig);
            let block = sites.read(window, window)?.window(window)?;
            let win_skip = existing_uids.get(&window);
            let need_alleles = has_existing || !extra_skip.is_empty();
            let alleles = if need_alleles {
                block.alleles()?
            } else {
                Vec::new()
            };
            let mut wrote_in_window = false;
            for (idx, site) in block.labels()?.into_iter().enumerate() {
                // A deletion that began before has no effect of its own here.
                if site.alt_bases == b"*" {
                    continue;
                }
                if need_alleles
                    && let Some(&uid) = alleles.get(idx)
                    && (win_skip.is_some_and(|s| s.contains(&uid)) || extra_skip.contains(&uid))
                {
                    continue;
                }
                let pos = u64::from(site.pos_0based).saturating_add(1);
                let bases = [site.ref_bases, site.alt_bases].map(String::from_utf8_lossy);
                let [reference, alt] = bases;
                write!(out, "{contig}\t{pos}\t.\t{reference}\t{alt}\t.\t.\t").map_err(io_err)?;
                let info = if let Some(span) = site.symbolic_span() {
                    let kind = alt.trim_matches(['<', '>']);
                    let kind = kind.split(':').next().unwrap_or(kind);
                    let end = u64::from(site.pos_0based).saturating_add(span.into());
                    match site.svlen.filter(|&len| span <= 1 && len != 0) {
                        Some(len) => format!("SVTYPE={kind};END={end};SVLEN={len}"),
                        None => format!("SVTYPE={kind};END={end}"),
                    }
                } else if alt.contains(['[', ']']) {
                    "SVTYPE=BND".to_owned()
                } else {
                    ".".to_owned()
                };
                writeln!(out, "{info}").map_err(io_err)?;
                written = written.saturating_add(1);
                wrote_in_window = true;
            }
            if wrote_in_window {
                sent_windows.insert(window);
            }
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
                svlen: None,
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
        let mut sent_windows = BTreeSet::new();
        let written = write_sites_streaming(
            &mut region_sites,
            &contigs,
            tmp.as_file(),
            None,
            &already,
            &mut sent_windows,
        )
        .unwrap();
        assert_eq!(written, 1);
        assert_eq!(sent_windows.len(), 1);
        let text = std::fs::read_to_string(tmp.path()).unwrap();
        assert!(text.contains("##contig=<ID=chr1>\n"), "{text}");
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
