//! Disk-backed row spool for `warptile gene-test --gene-priors` keeping memory bounded to
//! 16 bytes per tested row while full TSV prefixes stream through a temporary file.

use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufRead as _, BufReader, BufWriter, Seek as _, SeekFrom, Write as _};
use std::path::Path;

use tracing::warn;
use warptile_core::CoreError;

use super::{BufferedGeneRow, GenePriors, compute_group_fdr};

/// Creates an unlinked temporary spool file in `dir` (normalizing `""` to `"."` and falling back
/// to the system temp dir for `/dev` or `/proc` targets) so large spools stay off `/tmp` (`#78`).
///
/// # Errors
/// Returns [`CoreError::Storage`] if temporary file creation fails.
pub fn spool_tempfile_in(dir: &Path, label: &str) -> Result<File, CoreError> {
    let target = if dir.as_os_str().is_empty() {
        Path::new(".")
    } else {
        dir
    };
    if target.starts_with("/dev") || target.starts_with("/proc") {
        return tempfile::tempfile().map_err(|e| CoreError::Storage(format!("{label}: {e}")));
    }
    tempfile::tempfile_in(target)
        .map_err(|e| CoreError::Storage(format!("{label} in {}: {e}", target.display())))
}

/// Creates an unlinked temporary spool file beside `output_path`, falling back to the system temp
/// dir for stdout (`-`), `/dev/...`, or `/proc/...` targets (`#78`).
///
/// # Errors
/// Returns [`CoreError::Storage`] if temporary file creation fails.
pub fn spool_tempfile_for_output(output_path: &Path, label: &str) -> Result<File, CoreError> {
    if crate::output::is_stdout(output_path)
        || output_path.starts_with("/dev")
        || output_path.starts_with("/proc")
    {
        return tempfile::tempfile().map_err(|e| CoreError::Storage(format!("{label}: {e}")));
    }
    let parent = output_path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    spool_tempfile_in(parent, label)
}

/// Compact per-row metadata kept in memory while rendered TSV prefixes reside in a temp file.
#[derive(Clone, Copy)]
struct CompactRow {
    group_id: u32,
    gene_key_id: u32,
    p_value: f64,
}

/// Disk-backed spool for `gene-test --gene-priors` keeping only 16 bytes per row in RAM.
pub struct GeneRowSpool {
    writer: BufWriter<File>,
    groups: Vec<(String, String, String)>,
    group_map: HashMap<(String, String, String), u32>,
    genes: Vec<(Option<u32>, String, String)>,
    gene_map: HashMap<(Option<u32>, String, String), u32>,
    rows: Vec<CompactRow>,
}

impl GeneRowSpool {
    /// Creates a new temp-file-backed row spool beside `output_path` (falling back to the system
    /// temp dir for stdout or `/dev` targets).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the temp file cannot be created.
    pub fn new(output_path: &Path) -> Result<Self, CoreError> {
        let file = spool_tempfile_for_output(output_path, "create gene-priors spool")?;
        Ok(Self {
            writer: BufWriter::new(file),
            groups: Vec::new(),
            group_map: HashMap::new(),
            genes: Vec::new(),
            gene_map: HashMap::new(),
            rows: Vec::new(),
        })
    }

    /// Appends a batch of rendered rows to the temp file and records compact metadata.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on write error or [`CoreError::IntegerOverflow`] past
    /// `u32::MAX` groups/genes.
    pub fn push_batch(&mut self, batch: Vec<BufferedGeneRow>) -> Result<(), CoreError> {
        for row in batch {
            self.writer
                .write_all(row.line.as_bytes())
                .and_then(|()| self.writer.write_all(b"\n"))
                .map_err(|e| CoreError::Storage(format!("write gene-priors spool: {e}")))?;
            let group_id = if let Some(&id) = self.group_map.get(&row.group) {
                id
            } else {
                let id =
                    u32::try_from(self.groups.len()).map_err(|_| CoreError::IntegerOverflow {
                        context: "gene-priors groups",
                    })?;
                self.groups.push(row.group.clone());
                self.group_map.insert(row.group, id);
                id
            };
            let gkey = (row.gene_id_index, row.gene_symbol, row.gene_id);
            let gene_key_id = if let Some(&id) = self.gene_map.get(&gkey) {
                id
            } else {
                let id =
                    u32::try_from(self.genes.len()).map_err(|_| CoreError::IntegerOverflow {
                        context: "gene-priors genes",
                    })?;
                self.genes.push(gkey.clone());
                self.gene_map.insert(gkey, id);
                id
            };
            self.rows.push(CompactRow {
                group_id,
                gene_key_id,
                p_value: row.p_value.unwrap_or(f64::NAN),
            });
        }
        Ok(())
    }

    /// Computes exact per-`(TRAIT, MASK, MAX_AF)` `PRIOR_W`, `Q_BH`, and `Q_WBH`, then streams
    /// spooled row prefixes from disk with appended FDR columns.
    ///
    /// # Errors
    /// Propagates weight overflow, spool read, or output write errors.
    pub fn write_with_fdr(
        self,
        write: &mut impl FnMut(&str) -> Result<(), CoreError>,
        priors: &GenePriors,
    ) -> Result<(), CoreError> {
        let mut by_group: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for (idx, row) in self.rows.iter().enumerate() {
            if row.p_value.is_finite() && (0.0..=1.0).contains(&row.p_value) {
                by_group.entry(row.group_id).or_default().push(idx);
            }
        }
        let mut adjusted: Vec<Option<(f64, f64, f64)>> = vec![None; self.rows.len()];
        let mut matched_prior_genes = 0_usize;
        let mut total_finite_rows = 0_usize;
        for (gid, indices) in by_group {
            let label = usize::try_from(gid)
                .ok()
                .and_then(|i| self.groups.get(i))
                .map_or_else(|| "group".to_owned(), |(t, m, a)| format!("{t}/{m}/{a}"));
            let mut items = Vec::with_capacity(indices.len());
            for &idx in &indices {
                let Some(row) = self.rows.get(idx) else {
                    continue;
                };
                let score = usize::try_from(row.gene_key_id)
                    .ok()
                    .and_then(|i| self.genes.get(i))
                    .and_then(|(g_idx, sym, id)| priors.score_of(*g_idx, sym, id));
                if score.is_some() {
                    matched_prior_genes = matched_prior_genes.saturating_add(1);
                }
                total_finite_rows = total_finite_rows.saturating_add(1);
                items.push((row.p_value, score));
            }
            let fdr = compute_group_fdr(&items, priors.power, priors.floor, &label)?;
            for (((&row_idx, &w), &bh), &wbh) in indices
                .iter()
                .zip(&fdr.weights)
                .zip(&fdr.q_bh)
                .zip(&fdr.q_wbh)
            {
                if let Some(slot) = adjusted.get_mut(row_idx) {
                    *slot = Some((w, bh, wbh));
                }
            }
        }
        if total_finite_rows > 0 && matched_prior_genes == 0 {
            warn!(
                "gene-priors ({}): 0 tested genes matched any prior score; all weights fell back to uniform",
                priors.source
            );
        }

        let mut file = self
            .writer
            .into_inner()
            .map_err(|e| CoreError::Storage(format!("flush gene-priors spool: {e}")))?;
        file.seek(SeekFrom::Start(0))
            .map_err(|e| CoreError::Storage(format!("rewind gene-priors spool: {e}")))?;
        let mut reader = BufReader::new(file);
        let mut line = String::new();
        let mut out_buf = String::new();
        for fdr in &adjusted {
            line.clear();
            let n = reader
                .read_line(&mut line)
                .map_err(|e| CoreError::Storage(format!("read gene-priors spool: {e}")))?;
            if n == 0 {
                return Err(CoreError::Storage(
                    "gene-priors spool ended unexpectedly".to_owned(),
                ));
            }
            let prefix = line.trim_end_matches(['\n', '\r']);
            out_buf.clear();
            out_buf.push_str(prefix);
            match fdr {
                Some((w, bh, wbh)) => {
                    let _ = writeln!(out_buf, "\t{w:.6}\t{bh:.6e}\t{wbh:.6e}");
                }
                None => out_buf.push_str("\tNA\tNA\tNA\n"),
            }
            write(&out_buf)?;
        }
        Ok(())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::path::Path;

    use super::{spool_tempfile_for_output, spool_tempfile_in};

    #[test]
    fn spool_tempfile_handles_empty_parent_stdout_dev_and_output_dir() {
        let dir = tempfile::tempdir().unwrap();
        assert!(spool_tempfile_in(dir.path(), "dir").is_ok());
        assert!(spool_tempfile_in(Path::new(""), "empty").is_ok());
        assert!(spool_tempfile_in(Path::new("/dev/null"), "dev").is_ok());
        assert!(spool_tempfile_for_output(Path::new("relative_only.tsv"), "rel").is_ok());
        assert!(spool_tempfile_for_output(Path::new("-"), "stdout").is_ok());
        assert!(spool_tempfile_for_output(Path::new("/dev/null"), "devnull").is_ok());
        assert!(spool_tempfile_for_output(&dir.path().join("out.tsv"), "out").is_ok());
    }
}
