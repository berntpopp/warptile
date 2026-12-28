//! The Parquet output of vep-rs as the table that `--tab` writes, which has the same columns.

use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

use arrow_array::cast::AsArray as _;
use arrow_array::types::{Float32Type, Float64Type, Int32Type, Int64Type};
use arrow_array::{Array, RecordBatch};
use arrow_schema::DataType;
use parquet::arrow::ProjectionMask;
use parquet::arrow::arrow_reader::{ParquetRecordBatchReader, ParquetRecordBatchReaderBuilder};
use serde::Deserialize;
use warptile_core::CoreError;
use warptile_io::open_text;

use crate::annotation_input::InputOptions;
use crate::annotation_vep::{CSQ_FIELDS, SITE_FIELDS};

/// Lists the files in the directory that vep-rs writes.
const MANIFEST: &str = "_vep_rs_manifest.json";

#[derive(Deserialize)]
struct Manifest {
    parts: Vec<Part>,
}

#[derive(Deserialize)]
struct Part {
    path: PathBuf,
}

fn error(path: &Path, message: &dyn std::fmt::Display) -> CoreError {
    CoreError::Codec(format!("{}: {message}", path.display()))
}

/// The files that make up the input `path`, which is a directory if vep-rs wrote Parquet.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors and [`CoreError::Codec`] for another directory.
pub fn parts_of(path: &Path) -> Result<Vec<PathBuf>, CoreError> {
    if !path.is_dir() {
        return Ok(vec![path.to_owned()]);
    }
    let manifest = path.join(MANIFEST);
    let text = std::fs::read(&manifest)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", manifest.display())))?;
    let manifest: Manifest = serde_json::from_slice(&text).map_err(|e| error(&manifest, &e))?;
    let parts = manifest.parts.into_iter();
    Ok(parts.map(|part| path.join(part.path)).collect())
}

/// Opens an annotation file, or the directory of vep-rs, as text.
///
/// # Errors
/// Same as [`parts_of`], and [`CoreError::Codec`] for damaged Parquet files.
pub fn open_annotations(
    path: &Path,
    options: InputOptions,
) -> Result<Box<dyn BufRead + Send>, CoreError> {
    if !path.is_dir() && !is_parquet(path)? {
        return open_text(path);
    }
    let mut parts = parts_of(path)?.into_iter();
    let first = parts.next();
    let first = first.ok_or_else(|| error(path, &"there are no Parquet files"))?;
    let mut table = Table {
        wanted: wanted(options),
        names: Vec::new(),
        parts,
        batches: None,
        text: Vec::new(),
        read: 0,
    };
    let batches = table.open(&first)?;
    table.text = format!("#{}\n", table.names.join("\t")).into_bytes();
    table.batches = Some((first, batches));
    Ok(Box::new(BufReader::with_capacity(1 << 18, table)))
}

fn is_parquet(path: &Path) -> Result<bool, CoreError> {
    let mut start = Vec::new();
    let file = File::open(path);
    file.and_then(|file| file.take(4).read_to_end(&mut start))
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    Ok(start == b"PAR1")
}

/// The columns that an import looks at, in lower case.
fn wanted(options: InputOptions) -> Vec<String> {
    let fixed = SITE_FIELDS.into_iter().chain(CSQ_FIELDS);
    let asked = options.fields.iter().chain(options.text_fields);
    let asked = asked.map(String::as_str).chain(options.transcript_flag);
    fixed.chain(asked).map(str::to_ascii_lowercase).collect()
}

/// Lines of text from the rows of some files.
struct Table {
    wanted: Vec<String>,
    /// The wanted columns that the first file has.
    names: Vec<String>,
    parts: std::vec::IntoIter<PathBuf>,
    /// The open file.
    batches: Option<(PathBuf, ParquetRecordBatchReader)>,
    text: Vec<u8>,
    /// How much of `text` was read.
    read: usize,
}

impl Table {
    /// Opens a file, which must have the same columns as those before.
    fn open(&mut self, path: &Path) -> Result<ParquetRecordBatchReader, CoreError> {
        let file = File::open(path);
        let file = file.map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
        let reader = ParquetRecordBatchReaderBuilder::try_new(file);
        let reader = reader.map_err(|e| error(path, &e))?;
        let columns = reader.schema().fields().iter().enumerate();
        let is_wanted = |name: &String| self.wanted.contains(&name.to_ascii_lowercase());
        let columns: Vec<(usize, String)> = columns
            .map(|(nth, column)| (nth, column.name().clone()))
            .filter(|(_, name)| is_wanted(name))
            .collect();
        let names: Vec<String> = columns.iter().map(|(_, name)| name.clone()).collect();
        if self.names.is_empty() {
            self.names = names;
        } else if self.names != names {
            return Err(error(path, &"other columns than in the first file"));
        }
        let columns = columns.into_iter().map(|(nth, _)| nth);
        let mask = ProjectionMask::roots(reader.parquet_schema(), columns);
        let reader = reader.with_projection(mask).with_batch_size(8192);
        reader.build().map_err(|e| error(path, &e))
    }

    /// Replaces the text by that of the next rows. It is empty at the end.
    fn advance(&mut self) -> Result<(), CoreError> {
        self.text.clear();
        self.read = 0;
        while self.text.is_empty() {
            let Some((path, batches)) = &mut self.batches else {
                let Some(next) = self.parts.next() else {
                    return Ok(());
                };
                let batches = self.open(&next)?;
                self.batches = Some((next, batches));
                continue;
            };
            match batches.next() {
                Some(batch) => {
                    let batch = batch.map_err(|e| error(path, &e))?;
                    let text = lines(&batch).map_err(|e| error(path, &e))?;
                    self.text = text.into_bytes();
                }
                None => self.batches = None,
            }
        }
        Ok(())
    }
}

impl Read for Table {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        if self.read >= self.text.len() {
            self.advance().map_err(std::io::Error::other)?;
        }
        let mut left = self.text.get(self.read..).unwrap_or_default();
        let read = left.read(out)?;
        self.read = self.read.saturating_add(read);
        Ok(read)
    }
}

/// The rows of `batch`, with a tab between the columns.
fn lines(batch: &RecordBatch) -> Result<String, String> {
    let mut out = String::new();
    for row in 0..batch.num_rows() {
        for (nth, column) in batch.columns().iter().enumerate() {
            if nth > 0 {
                out.push('\t');
            }
            write_cell(&mut out, column.as_ref(), row)?;
        }
        out.push('\n');
    }
    Ok(out)
}

fn write_text(out: &mut String, text: &str) {
    if text.contains(['\t', '\n', '\r']) {
        out.push_str(&text.replace(['\t', '\n', '\r'], " "));
    } else {
        out.push_str(text);
    }
}

/// Writes a value as `--tab` does; nothing if there is none.
fn write_cell(out: &mut String, column: &dyn Array, row: usize) -> Result<(), String> {
    if column.is_null(row) {
        return Ok(());
    }
    let written = match column.data_type() {
        DataType::Utf8 => {
            write_text(out, column.as_string::<i32>().value(row));
            Ok(())
        }
        DataType::Int32 => write!(out, "{}", column.as_primitive::<Int32Type>().value(row)),
        DataType::Int64 => write!(out, "{}", column.as_primitive::<Int64Type>().value(row)),
        // The shortest text that gives the same number again.
        DataType::Float32 => write!(out, "{}", column.as_primitive::<Float32Type>().value(row)),
        DataType::Float64 => write!(out, "{}", column.as_primitive::<Float64Type>().value(row)),
        DataType::Boolean => {
            // Flags such as `CANONICAL`.
            out.push_str(if column.as_boolean().value(row) {
                "YES"
            } else {
                ""
            });
            Ok(())
        }
        DataType::List(_) => {
            let list = column.as_list::<i32>().value(row);
            for nth in 0..list.len() {
                if nth > 0 {
                    out.push(',');
                }
                write_cell(out, list.as_ref(), nth)?;
            }
            Ok(())
        }
        // `start-end/total` of a position.
        DataType::Struct(_) => {
            let position = column.as_struct();
            for (name, before) in [("start", ""), ("end", "-"), ("total", "/")] {
                let part = position.column_by_name(name);
                let part = part.ok_or("a column has parts other than start, end and total")?;
                if !part.is_null(row) {
                    out.push_str(before);
                    write_cell(out, part.as_ref(), row)?;
                }
            }
            Ok(())
        }
        other => return Err(format!("columns of the type {other} are not supported")),
    };
    written.map_err(|e| e.to_string())
}
