//! Zero-copy `PyO3` Python bindings exposing the Arrow `PyCapsule` Interface (`__arrow_c_stream__`
//! and `__arrow_c_schema__`) plus `pyarrow.RecordBatchReader` interoperability, with
//! `#![forbid(unsafe_code)]` and full GIL release (`py.detach`) during Rust I/O and query scans.

use std::path::PathBuf;
use std::sync::Mutex;

use arrow_array::RecordBatchReader;
use arrow_array::ffi::FFI_ArrowSchema;
use arrow_array::ffi_stream::FFI_ArrowArrayStream;
use arrow_pyarrow::IntoPyArrow;
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyCapsule, PyDict};
use warptile_core::CoreError;

use crate::store::{OwnedBatchStream, ScanRequest, WarptileStoreHandle};

fn to_py_err(err: CoreError) -> PyErr {
    match err {
        CoreError::Codec(msg) | CoreError::InvalidAllele(msg) | CoreError::NotFound(msg) => {
            PyValueError::new_err(msg)
        }
        other => PyRuntimeError::new_err(other.to_string()),
    }
}

/// Zero-copy Arrow C Stream producer returned by [`WarptileStore::scan`] and
/// [`WarptileStore::scan_callset`].
///
/// Implements the standard Arrow `PyCapsule` Interface (`__arrow_c_stream__`, `__arrow_c_schema__`),
/// enabling zero-copy consumption by `polars.from_arrow(...)`, `duckdb.sql(...)`, and
/// `pyarrow.RecordBatchReader.from_stream(...)`.
#[pyclass(name = "ArrowScan")]
pub struct PyArrowScan {
    schema: arrow_schema::SchemaRef,
    stream: Mutex<Option<OwnedBatchStream>>,
}

impl PyArrowScan {
    fn new(stream: OwnedBatchStream) -> Self {
        let schema = stream.schema_ref();
        Self {
            schema,
            stream: Mutex::new(Some(stream)),
        }
    }

    fn take_stream(&self) -> PyResult<OwnedBatchStream> {
        let mut guard = self
            .stream
            .lock()
            .map_err(|_| PyRuntimeError::new_err("ArrowScan stream lock poisoned"))?;
        guard.take().ok_or_else(|| {
            PyRuntimeError::new_err("ArrowScan stream has already been consumed; call scan() again")
        })
    }
}

#[pymethods]
impl PyArrowScan {
    /// Column names in this Arrow projection.
    #[getter]
    fn columns(&self) -> Vec<String> {
        self.schema
            .fields()
            .iter()
            .map(|f| f.name().clone())
            .collect()
    }

    /// Exports the stream schema as an Arrow C Data Interface `PyCapsule` (`"arrow_schema"`).
    fn __arrow_c_schema__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyCapsule>> {
        let ffi_schema = FFI_ArrowSchema::try_from(self.schema.as_ref())
            .map_err(|e| PyRuntimeError::new_err(format!("FFI_ArrowSchema export: {e}")))?;
        PyCapsule::new_with_value(py, ffi_schema, c"arrow_schema")
    }

    /// Exports the batch stream zero-copy as an Arrow C Stream Interface `PyCapsule`
    /// (`"arrow_array_stream"`), directly consumable by Polars, `DuckDB`, and `PyArrow`.
    #[pyo3(signature = (requested_schema=None))]
    fn __arrow_c_stream__<'py>(
        &self,
        py: Python<'py>,
        requested_schema: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyCapsule>> {
        let _ = requested_schema;
        let reader: Box<dyn RecordBatchReader + Send> = Box::new(self.take_stream()?);
        let ffi_stream = FFI_ArrowArrayStream::new(reader);
        PyCapsule::new_with_value(py, ffi_stream, c"arrow_array_stream")
    }

    /// Converts this stream into a `pyarrow.RecordBatchReader` via `arrow-pyarrow`.
    fn to_pyarrow<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let reader: Box<dyn RecordBatchReader + Send> = Box::new(self.take_stream()?);
        reader.into_pyarrow(py)
    }
}

/// Handle to an opened Warptile genomic store.
#[pyclass(name = "WarptileStore")]
pub struct PyWarptileStore {
    handle: WarptileStoreHandle,
}

#[pymethods]
impl PyWarptileStore {
    /// Returns a dictionary describing the opened store's profile, sequence, and window counts.
    fn summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let s = py.detach(|| self.handle.summary()).map_err(to_py_err)?;
        let dict = PyDict::new(py);
        dict.set_item("store", s.store)?;
        dict.set_item("storage_profile", s.storage_profile)?;
        dict.set_item("coord_system", s.coord_system)?;
        dict.set_item("callset_count", s.callset_count)?;
        dict.set_item("window_count", s.window_count)?;
        dict.set_item("committed_seq", s.committed_seq)?;
        Ok(dict)
    }

    /// Scans cohort locus summaries (`contig`, `pos_0based`, `ref`, `alt`, `allele_uid`, `ac`,
    /// `an_non_star`, `af`, `star_ac`, `hom_alt`, `consequence`) lazily in `batch_size`-row
    /// chunks as a zero-copy Arrow C Stream (`ArrowScan`). Releases the Python GIL during scan
    /// setup.
    #[pyo3(signature = (region=None, *, fields=None, consequences=None, batch_size=8192))]
    fn scan(
        &self,
        py: Python<'_>,
        region: Option<String>,
        fields: Option<Vec<String>>,
        consequences: Option<Vec<String>>,
        batch_size: usize,
    ) -> PyResult<PyArrowScan> {
        let req = ScanRequest {
            region,
            fields: fields.unwrap_or_default(),
            consequences: consequences.unwrap_or_default(),
            batch_size,
        };
        let stream = py.detach(|| self.handle.scan(&req)).map_err(to_py_err)?;
        Ok(PyArrowScan::new(stream))
    }

    /// Scans a single `.warp` callset capsule lazily in `batch_size`-row chunks as a zero-copy
    /// Arrow C Stream (`ArrowScan`). Releases the Python GIL during capsule open and decode.
    #[pyo3(signature = (callset_id, *, fields=None, consequences=None, batch_size=8192))]
    fn scan_callset(
        &self,
        py: Python<'_>,
        callset_id: u64,
        fields: Option<Vec<String>>,
        consequences: Option<Vec<String>>,
        batch_size: usize,
    ) -> PyResult<PyArrowScan> {
        let req = ScanRequest {
            region: None,
            fields: fields.unwrap_or_default(),
            consequences: consequences.unwrap_or_default(),
            batch_size,
        };
        let stream = py
            .detach(|| self.handle.scan_callset(callset_id, &req))
            .map_err(to_py_err)?;
        Ok(PyArrowScan::new(stream))
    }
}

/// Opens an existing local Warptile store directory for zero-copy Arrow scanning.
///
/// Defaults to `plaintext=False` (auto-loading `warptile_meta/keyring.wkey` when present); fails
/// if `path` is not an existing store or if an explicit `keyring` file does not exist.
#[pyfunction]
#[pyo3(signature = (path, *, local_state_dir=None, keyring=None, plaintext=false))]
#[expect(
    clippy::needless_pass_by_value,
    reason = "PyO3 extracts owned PathBuf from Python str/os.PathLike"
)]
fn open(
    py: Python<'_>,
    path: PathBuf,
    local_state_dir: Option<PathBuf>,
    keyring: Option<PathBuf>,
    plaintext: bool,
) -> PyResult<PyWarptileStore> {
    let handle = py
        .detach(|| {
            WarptileStoreHandle::open(
                &path,
                local_state_dir.as_deref(),
                keyring.as_deref(),
                plaintext,
            )
        })
        .map_err(to_py_err)?;
    Ok(PyWarptileStore { handle })
}

/// Native Python module (`import warptile`).
#[pymodule]
fn warptile(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyWarptileStore>()?;
    m.add_class::<PyArrowScan>()?;
    m.add_function(wrap_pyfunction!(open, m)?)?;
    Ok(())
}
