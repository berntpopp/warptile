//! Export destinations that never leave a truncated file behind and never hide a write error.
//!
//! A regular file is written to a temporary sibling and renamed over the target by
//! [`OutputFile::commit`]; dropping an uncommitted file removes the temporary and keeps whatever
//! was at the target. `-` streams to standard output, and an existing non-regular target (a pipe or
//! `/dev/full`) is written in place.

use std::fs::{self, File, OpenOptions};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{SyncSender, sync_channel};
use std::thread::{self, JoinHandle};

use tempfile::{NamedTempFile, TempDir};
use warptile_core::CoreError;
use warptile_io::{FileIndex, ParallelBgzf};

const BUFFER_BYTES: usize = 1 << 20;
/// Bytes after which the disk starts to store them. A kernel can otherwise keep gigabytes in memory
/// until [`OutputFile::commit`], which then has to wait for them.
const EARLY_SYNC_BYTES: usize = 64 << 20;

/// Stores a file while it is being written.
struct EarlySync {
    ask: SyncSender<()>,
    thread: JoinHandle<io::Result<()>>,
}

impl EarlySync {
    fn start(file: &File) -> io::Result<Self> {
        let file = file.try_clone()?;
        let (ask, asked) = sync_channel(1);
        let store = move || asked.iter().try_for_each(|()| file.sync_data());
        let thread = thread::Builder::new().spawn(store)?;
        Ok(Self { ask, thread })
    }

    /// Waits for the thread. The kernel reports an error only once, so that the caller of the last
    /// `sync_all` would not learn of one that is reported here.
    fn finish(self) -> io::Result<()> {
        drop(self.ask);
        let stopped = |_| io::Error::other("the thread that stores the file stopped");
        self.thread.join().map_err(stopped)?
    }
}

/// New file that takes the place of the target in the end.
struct TempOutput {
    file: NamedTempFile,
    /// Bytes since the last request to store them.
    unstored: usize,
    sync: Option<EarlySync>,
}

impl TempOutput {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let written = self.file.write(buf)?;
        self.unstored = self.unstored.saturating_add(written);
        if self.unstored >= EARLY_SYNC_BYTES {
            self.unstored = 0;
            let sync = match self.sync.take() {
                Some(sync) => sync,
                None => EarlySync::start(self.file.as_file())?,
            };
            // Nothing is lost if a request is still waiting: it is for the whole file.
            let _ = sync.ask.try_send(());
            self.sync = Some(sync);
        }
        Ok(written)
    }

    /// Waits until the disk has the content.
    fn store(&mut self, path: &Path) -> Result<(), CoreError> {
        let stored = self.sync.take().map_or(Ok(()), EarlySync::finish);
        stored
            .and_then(|()| self.file.as_file().sync_all())
            .map_err(|e| fail("sync", path, &e))
    }

    fn persist(mut self, path: &Path) -> Result<(), CoreError> {
        self.store(path)?;
        let persisted = self.file.persist(path);
        persisted.map_err(|e| fail("replace", path, &e.error))?;
        Ok(())
    }
}

enum Target {
    Stdout(io::Stdout),
    InPlace(File),
    Temp(TempOutput),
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
            Self::Temp(w) => w.file.flush(),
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

/// `path` with `suffix` after its last character.
#[must_use]
pub fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut os = path.as_os_str().to_os_string();
    os.push(suffix);
    PathBuf::from(os)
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
        let temp = TempOutput {
            file: temp,
            unstored: 0,
            sync: None,
        };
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
            Target::Temp(temp) => temp.persist(&path),
        }
    }

    /// Whether the output is a file that can have an index beside it.
    #[must_use]
    pub fn is_regular(&self) -> bool {
        matches!(self.writer.get_ref(), Target::Temp(_))
    }

    /// As [`Self::commit`] for a `VCF` or `BCF` that was created as `path`, and writes `index`
    /// beside it. Indexes of the file that it replaces are removed, since a reader would trust them.
    ///
    /// # Errors
    /// As [`Self::commit`].
    pub fn commit_indexed(
        mut self,
        path: &Path,
        index: Option<&FileIndex>,
    ) -> Result<Option<PathBuf>, CoreError> {
        self.flush()
            .map_err(|e| CoreError::Storage(format!("write {e}")))?;
        let Target::Temp(temp) = self.writer.get_mut() else {
            return self.commit().map(|()| None);
        };
        temp.store(&self.path)?;
        let index = match index {
            Some(index) => {
                let path = with_suffix(path, &format!(".{}", index.extension));
                let mut file = Self::create(&path)?;
                file.write_all(&index.bytes)
                    .and_then(|()| file.flush())
                    .map_err(|e| CoreError::Storage(format!("write {e}")))?;
                Some((path, file))
            }
            None => None,
        };
        for suffix in [".tbi", ".csi"] {
            let old = with_suffix(path, suffix);
            match fs::remove_file(&old) {
                Err(e) if e.kind() != io::ErrorKind::NotFound => {
                    return Err(fail("remove the old index", &old, &e));
                }
                _ => {}
            }
        }
        self.commit()?;
        let written = index.map(|(path, file)| file.commit().map(|()| path));
        written.transpose()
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

/// Table that is compressed as `BGZF` if its name ends in `.gz` or `.bgz`.
pub enum TableFile {
    Plain(OutputFile),
    Compressed(ParallelBgzf<OutputFile>),
}

impl TableFile {
    /// # Errors
    /// Same as [`OutputFile::create`].
    pub fn create(path: &Path) -> Result<Self, CoreError> {
        let file = OutputFile::create(path)?;
        Ok(if is_bgzf_name(path) {
            Self::Compressed(ParallelBgzf::fast(file))
        } else {
            Self::Plain(file)
        })
    }

    /// # Errors
    /// Same as [`OutputFile::commit`].
    pub fn commit(self) -> Result<(), CoreError> {
        let file = match self {
            Self::Plain(file) => file,
            Self::Compressed(file) => file
                .finish()
                .map_err(|e| CoreError::Storage(format!("write {e}")))?,
        };
        file.commit()
    }
}

impl Write for TableFile {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(w) => w.write(buf),
            Self::Compressed(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.flush(),
            Self::Compressed(w) => w.flush(),
        }
    }
}

/// Whether a file of this name is expected to be compressed.
#[must_use]
pub fn is_bgzf_name(path: &Path) -> bool {
    let extension = path.extension().and_then(|e| e.to_str());
    extension.is_some_and(|e| e.eq_ignore_ascii_case("gz") || e.eq_ignore_ascii_case("bgz"))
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
    fn an_index_never_belongs_to_an_older_file() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("out.vcf.gz");
        let (tbi, csi) = (with_suffix(&path, ".tbi"), with_suffix(&path, ".csi"));
        let index = FileIndex {
            extension: "tbi",
            bytes: b"new".to_vec(),
        };
        fs::write(&csi, "old").unwrap();
        let written = |index: Option<&FileIndex>| {
            let mut out = OutputFile::create(&path).unwrap();
            out.write_all(b"data").unwrap();
            out.commit_indexed(&path, index).unwrap()
        };
        assert_eq!(written(Some(&index)).as_ref(), Some(&tbi));
        assert_eq!(fs::read(&tbi).unwrap(), b"new");
        assert!(!csi.exists());
        assert_eq!(written(None), None);
        assert!(!tbi.exists());
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);
    }

    #[test]
    fn a_long_file_is_complete() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("long");
        let mut out = OutputFile::create(&path).unwrap();
        let block: Vec<u8> = (0..=u8::MAX).cycle().take(5 << 20).collect();
        for _ in 0..30 {
            out.write_all(&block).unwrap();
        }
        out.commit().unwrap();
        let read = fs::read(&path).unwrap();
        assert_eq!(read.len(), 30 * block.len());
        assert!(read.chunks(block.len()).all(|part| part == block));
    }

    #[test]
    fn the_name_decides_on_compression() {
        let dir = tempfile::tempdir().unwrap();
        for (name, compressed) in [("a.tsv", false), ("a.tsv.gz", true), ("a.BGZ", true)] {
            let path = dir.path().join(name);
            let mut out = TableFile::create(&path).unwrap();
            out.write_all(b"POS\tP\n1\t0.5\n").unwrap();
            out.commit().unwrap();
            let bytes = fs::read(&path).unwrap();
            assert_eq!(bytes.starts_with(&[0x1f, 0x8b]), compressed, "{name}");
            let mut text = String::new();
            let mut file = warptile_io::open_text(&path).unwrap();
            std::io::Read::read_to_string(&mut file, &mut text).unwrap();
            assert_eq!(text, "POS\tP\n1\t0.5\n");
        }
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
