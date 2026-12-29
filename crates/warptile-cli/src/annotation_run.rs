//! Runs VEP or vep-rs on the alleles of a store and reads what it writes, see `annotate --vep`.

use std::collections::BTreeSet;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write as _};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::time::Duration;

use serde_json::{Value, json};
use tempfile::NamedTempFile;
use warptile_core::{AlleleUid, CoreError};
use warptile_io::ContigRegistry;

use crate::store_sites::RegionSites;

/// Bytes of output that are read at a time.
const BUFFER_BYTES: usize = 1 << 18;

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

    /// Starts the program on all sites of the store.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the sites cannot be written or the program not be started.
    pub fn start(
        &self,
        sites: &mut RegionSites<'_>,
        contigs: &ContigRegistry,
    ) -> Result<RunningVep, CoreError> {
        self.start_skipping(sites, contigs, &BTreeSet::new())
            .map(|(running, _)| running)
    }

    /// Starts the program on only the alleles NOT present in `already_annotated` (#42 incremental
    /// annotation), returning `(RunningVep, written_allele_count)`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the sites cannot be written or the program not be started.
    pub fn start_skipping(
        &self,
        sites: &mut RegionSites<'_>,
        contigs: &ContigRegistry,
        already_annotated: &BTreeSet<AlleleUid>,
    ) -> Result<(RunningVep, usize), CoreError> {
        let io_err = |e| CoreError::Storage(format!("write the sites for VEP: {e}"));
        let input = tempfile::Builder::new().suffix(".vcf").tempfile();
        let input = input.map_err(io_err)?;
        let written = write_sites_filtered(sites, contigs, input.as_file(), already_annotated)?;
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
            RunningVep {
                command: self.clone(),
                child,
                _input: input,
            },
            written,
        ))
    }
}

/// A program that runs. It is stopped if nobody waits for its end.
pub struct RunningVep {
    command: VepCommand,
    child: Child,
    _input: NamedTempFile,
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

/// Writes a `VCF` with one line per unannotated allele, so that VEP cannot confuse the alleles of
/// a position and already-annotated alleles can be skipped during incremental refreshes (#42).
pub(crate) fn write_sites_filtered(
    sites: &mut RegionSites<'_>,
    contigs: &ContigRegistry,
    file: &File,
    already_annotated: &BTreeSet<AlleleUid>,
) -> Result<usize, CoreError> {
    let io_err = |e| CoreError::Storage(format!("write the sites for VEP: {e}"));
    let mut out = BufWriter::new(file);
    let windows = sites.all_windows();
    let header = "##fileformat=VCFv4.2\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End of the allele\">\n\
         ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of the allele\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    out.write_all(header.as_bytes()).map_err(io_err)?;
    let mut written = 0_usize;
    for window in windows {
        let contig = contigs.name_or_fallback(window.contig);
        let block = sites.read(window, window)?.window(window)?;
        let alleles = if already_annotated.is_empty() {
            Vec::new()
        } else {
            block.alleles()?
        };
        for (idx, site) in block.labels()?.into_iter().enumerate() {
            // A deletion that began before has no effect of its own here.
            if site.alt_bases == b"*" {
                continue;
            }
            if !already_annotated.is_empty()
                && alleles
                    .get(idx)
                    .is_some_and(|uid| already_annotated.contains(uid))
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
