//! Export destinations that never leave a truncated file behind and never hide a write error.
//!
//! A regular file is written to a temporary sibling and renamed over the target by
//! [`OutputFile::commit`]; dropping an uncommitted file removes the temporary and keeps whatever
//! was at the target. `-` streams to standard output, and an existing non-regular target (a pipe or
//! `/dev/full`) is written in place.

use std::fs::{self, File, OpenOptions};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use tempfile::{NamedTempFile, TempDir};
use warptile_core::CoreError;

const BUFFER_BYTES: usize = 1 << 20;

enum Target {
    Stdout(io::Stdout),
    InPlace(File),
    Temp(NamedTempFile),
}

impl Write for Target {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Stdout(w) => w.write(buf),
            Self::InPlace(w) => w.write(buf),
            Self::Temp(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Stdout(w) => w.flush(),
            Self::InPlace(w) => w.flush(),
            Self::Temp(w) => w.flush(),
        }
    }
}

/// Buffered export output; see the module documentation.
pub struct OutputFile {
    path: PathBuf,
    writer: BufWriter<Target>,
}

/// Returns `true` for the standard output marker `-`.
#[must_use]
pub fn is_stdout(path: &Path) -> bool {
    path.as_os_str() == "-"
}

fn fail(action: &str, path: &Path, e: &dyn std::fmt::Display) -> CoreError {
    CoreError::Storage(format!("{action} {}: {e}", path.display()))
}

fn parent_of(path: &Path) -> &Path {
    path.parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."))
}

fn temp_builder() -> tempfile::Builder<'static, 'static> {
    let mut builder = tempfile::Builder::new();
    builder.prefix(".warptile-export-");
    builder
}

impl OutputFile {
    /// Opens the destination for `path`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] when it cannot be created.
    pub fn create(path: &Path) -> Result<Self, CoreError> {
        if is_stdout(path) {
            return Ok(Self::new(path.to_owned(), Target::Stdout(io::stdout())));
        }
        // Rename over the file a symlink points to, not over the link.
        let path = fs::canonicalize(path).unwrap_or_else(|_| path.to_owned());
        let existing = fs::metadata(&path).ok();
        if existing.as_ref().is_some_and(fs::Metadata::is_dir) {
            return Err(fail("create", &path, &"is a directory"));
        }
        if existing.as_ref().is_some_and(|m| !m.is_file()) {
            let file = OpenOptions::new()
                .write(true)
                .open(&path)
                .map_err(|e| fail("open", &path, &e))?;
            return Ok(Self::new(path, Target::InPlace(file)));
        }
        let mut builder = temp_builder();
        if let Some(meta) = existing {
            builder.permissions(meta.permissions());
        } else {
            #[cfg(unix)]
            builder.permissions(std::os::unix::fs::PermissionsExt::from_mode(0o666));
        }
        let temp = builder
            .tempfile_in(parent_of(&path))
            .map_err(|e| fail("create temporary file for", &path, &e))?;
        Ok(Self::new(path, Target::Temp(temp)))
    }

    fn new(path: PathBuf, target: Target) -> Self {
        Self {
            path,
            writer: BufWriter::with_capacity(BUFFER_BYTES, target),
        }
    }

    /// Exporters report plain I/O errors, so the error itself has to name the file.
    fn named(&self, e: &io::Error) -> io::Error {
        io::Error::new(e.kind(), format!("{}: {e}", self.path.display()))
    }

    /// Flushes, syncs and publishes the output.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on any write, sync or rename failure.
    pub fn commit(self) -> Result<(), CoreError> {
        let path = self.path;
        let target = self
            .writer
            .into_inner()
            .map_err(|e| fail("write", &path, &e.error()))?;
        match target {
            Target::Stdout(mut w) => w.flush().map_err(|e| fail("write", &path, &e)),
            Target::InPlace(mut w) => w.flush().map_err(|e| fail("write", &path, &e)),
            Target::Temp(temp) => {
                temp.as_file()
                    .sync_all()
                    .map_err(|e| fail("sync", &path, &e))?;
                temp.persist(&path)
                    .map(|_| ())
                    .map_err(|e| fail("replace", &path, &e.error))
            }
        }
    }
}

impl Write for OutputFile {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.writer.write(buf).map_err(|e| self.named(&e))
    }

    fn flush(&mut self) -> io::Result<()> {
        self.writer.flush().map_err(|e| self.named(&e))
    }
}

/// Directory counterpart of [`OutputFile`] for exports that are a directory tree.
pub struct OutputDir {
    path: PathBuf,
    staging: TempDir,
}

impl OutputDir {
    /// Creates a staging directory next to `path`. An existing `path` must be an empty directory or
    /// contain `marker` (a previous export), so unrelated data is never replaced.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] when `path` holds something else or staging fails.
    pub fn create(path: &Path, marker: &str) -> Result<Self, CoreError> {
        if path.exists() && !path.join(marker).exists() {
            let empty = fs::read_dir(path)
                .map_err(|e| fail("replace", path, &e))?
                .next()
                .is_none();
            if !empty {
                return Err(fail(
                    "replace",
                    path,
                    &"directory exists and is not a previous export",
                ));
            }
        }
        let parent = parent_of(path);
        fs::create_dir_all(parent).map_err(|e| fail("create", parent, &e))?;
        let staging = temp_builder()
            .tempdir_in(parent)
            .map_err(|e| fail("create temporary directory for", path, &e))?;
        Ok(Self {
            path: path.to_owned(),
            staging,
        })
    }

    /// Directory to write the export into (created by the exporter).
    #[must_use]
    pub fn staged(&self) -> PathBuf {
        self.staging.path().join("new")
    }

    /// Moves the staged tree to its target.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] when a rename fails; the previous export is then restored.
    pub fn commit(self) -> Result<(), CoreError> {
        let old = self.staging.path().join("old");
        let had_previous = self.path.exists();
        if had_previous {
            fs::rename(&self.path, &old).map_err(|e| fail("replace", &self.path, &e))?;
        }
        if let Err(e) = fs::rename(self.staged(), &self.path) {
            if had_previous {
                fs::rename(&old, &self.path).map_err(|e| fail("restore", &self.path, &e))?;
            }
            return Err(fail("create", &self.path, &e));
        }
        Ok(())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn uncommitted_output_keeps_the_previous_file() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("out.vcf");
        fs::write(&path, "old").unwrap();
        let mut out = OutputFile::create(&path).unwrap();
        out.write_all(b"half").unwrap();
        drop(out);
        assert_eq!(fs::read(&path).unwrap(), b"old");
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);

        let mut out = OutputFile::create(&path).unwrap();
        out.write_all(b"new").unwrap();
        out.commit().unwrap();
        assert_eq!(fs::read(&path).unwrap(), b"new");
    }

    #[test]
    fn directory_output_refuses_unrelated_content() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("cohort.vcz");
        fs::create_dir(&path).unwrap();
        fs::write(path.join("notes.txt"), "keep").unwrap();
        assert!(OutputDir::create(&path, ".zgroup").is_err());
        assert_eq!(fs::read(path.join("notes.txt")).unwrap(), b"keep");
    }
}
