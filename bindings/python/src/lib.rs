//! Python bindings for Ephetron. Exposed to Python as `ephetron._core`.

use pyo3::prelude::*;

/// Native extension module. The public Python API lives in the `ephetron`
/// package, which wraps this module.
#[pymodule]
#[pyo3(name = "_core")]
fn core_module(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", ephetron::VERSION)?;
    Ok(())
}
