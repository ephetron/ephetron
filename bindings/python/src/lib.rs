//! Python bindings for Ephetron. Exposed to Python as `ephetron._core`.
//!
//! These are thin wrappers: all numerics live in the `ephetron` Rust crate.

// PyO3 extracts arguments into owned values, so pass-by-value is required.
#![allow(clippy::needless_pass_by_value)]

mod batch;
mod earth;
mod ephemeris;
mod houses;
mod riseset;
mod time;

use std::path::PathBuf;
use std::sync::Arc;

use ephetron::spk::{Segment, Spk, SpkError};
use pyo3::create_exception;
use pyo3::exceptions::{PyOSError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyBytes;

create_exception!(
    ephetron,
    KernelError,
    PyValueError,
    "A kernel is invalid, unsupported, or does not cover the request."
);

pub(crate) fn to_py_err(e: &SpkError) -> PyErr {
    match e {
        SpkError::Io(_) => PyOSError::new_err(e.to_string()),
        _ => KernelError::new_err(e.to_string()),
    }
}

/// One segment of an SPK kernel.
#[pyclass(name = "SpkSegment", module = "ephetron", frozen)]
struct PySegment {
    #[pyo3(get)]
    name: String,
    #[pyo3(get)]
    target: i32,
    #[pyo3(get)]
    center: i32,
    #[pyo3(get)]
    frame: i32,
    #[pyo3(get)]
    data_type: i32,
    #[pyo3(get)]
    start_et: f64,
    #[pyo3(get)]
    end_et: f64,
    #[pyo3(get)]
    supported: bool,
}

impl From<&Segment> for PySegment {
    fn from(s: &Segment) -> Self {
        PySegment {
            name: s.name().to_owned(),
            target: s.target(),
            center: s.center(),
            frame: s.frame(),
            data_type: s.data_type(),
            start_et: s.start_et(),
            end_et: s.end_et(),
            supported: s.is_supported(),
        }
    }
}

#[pymethods]
impl PySegment {
    fn __repr__(&self) -> String {
        format!(
            "SpkSegment(target={}, center={}, data_type={}, start_et={}, end_et={})",
            self.target, self.center, self.data_type, self.start_et, self.end_et
        )
    }
}

/// An SPK kernel loaded into memory.
#[pyclass(name = "SpkKernel", module = "ephetron", frozen)]
pub(crate) struct PySpk {
    pub(crate) inner: Arc<Spk>,
}

#[pymethods]
impl PySpk {
    #[new]
    fn new(path: PathBuf) -> PyResult<Self> {
        let inner = Spk::open(&path).map_err(|e| to_py_err(&e))?;
        Ok(PySpk {
            inner: Arc::new(inner),
        })
    }

    #[staticmethod]
    fn from_bytes(data: Vec<u8>) -> PyResult<Self> {
        let inner = Spk::from_bytes(data).map_err(|e| to_py_err(&e))?;
        Ok(PySpk {
            inner: Arc::new(inner),
        })
    }

    fn segments(&self) -> Vec<PySegment> {
        self.inner.segments().iter().map(PySegment::from).collect()
    }

    /// Position (km) and velocity (km/s) of `target` relative to `center`
    /// at `et`, TDB seconds past J2000.
    fn state(
        &self,
        py: Python<'_>,
        target: i32,
        center: i32,
        et: f64,
    ) -> PyResult<([f64; 3], [f64; 3])> {
        let st = py
            .detach(|| self.inner.state(target, center, et))
            .map_err(|e| to_py_err(&e))?;
        Ok((st.position, st.velocity))
    }

    /// The bytes of a new kernel with only `targets` (NAIF IDs; `None` for
    /// all) and the segments chaining them to the barycentre, over
    /// `start_et` to `end_et` (TDB seconds past J2000). Records are copied
    /// unchanged.
    #[pyo3(signature = (targets=None, start_et=f64::NEG_INFINITY, end_et=f64::INFINITY))]
    fn subset<'py>(
        &self,
        py: Python<'py>,
        targets: Option<Vec<i32>>,
        start_et: f64,
        end_et: f64,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let bytes = py
            .detach(|| self.inner.subset(targets.as_deref(), start_et, end_et))
            .map_err(|e| to_py_err(&e))?;
        Ok(PyBytes::new(py, &bytes))
    }
}

/// Native extension module. The public Python API lives in the `ephetron`
/// package, which wraps this module.
#[pymodule]
#[pyo3(name = "_core")]
fn core_module(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", ephetron::VERSION)?;
    m.add("KernelError", m.py().get_type::<KernelError>())?;
    m.add_class::<PySpk>()?;
    m.add_class::<PySegment>()?;
    time::register(m)?;
    earth::register(m)?;
    ephemeris::register(m)?;
    houses::register(m)?;
    riseset::register(m)?;
    Ok(())
}
