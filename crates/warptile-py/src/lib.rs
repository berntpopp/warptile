//! Zero-copy Apache Arrow C Stream (`__arrow_c_stream__`) store scanner and optional `PyO3`
//! Python extension bindings for `Polars`, `DuckDB`, and `PyArrow`.
//!
//! All code in this crate is `#![forbid(unsafe_code)]`: the Arrow C Data / Stream `PyCapsule`
//! export uses `arrow-array`'s safe `FFI_ArrowArrayStream` + `PyO3`'s safe `PyCapsule::new`
//! and `arrow-pyarrow`'s `IntoPyArrow`.
#![forbid(unsafe_code)]

#[cfg(feature = "python")]
mod py_bindings;
mod store;

pub use self::store::{
    OwnedBatchStream, RegionSpec, ScanRequest, StoreSummary, WarptileStoreHandle,
    parse_arrow_column, parse_consequence_class, parse_region_spec,
};
