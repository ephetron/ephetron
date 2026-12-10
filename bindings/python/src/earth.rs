//! Bindings for `ephetron::earth`.

use ephetron::earth::NutationModel;
use ephetron::time::JulianDate;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::batch::{In, Out, run};
use crate::time::to_py_err;

pub fn nutation_model(name: &str) -> PyResult<NutationModel> {
    match name {
        "iau2000a" => Ok(NutationModel::Iau2000A),
        "iau2000b" => Ok(NutationModel::Iau2000B),
        _ => Err(PyValueError::new_err(format!(
            "nutation must be 'iau2000a' or 'iau2000b', got {name:?}"
        ))),
    }
}

/// Nutation in longitude and obliquity (radians) at TT dates.
#[pyfunction]
fn nutation<'py>(
    py: Python<'py>,
    jd1: In<'py>,
    jd2: In<'py>,
    model: &str,
) -> PyResult<(Out<'py>, Out<'py>)> {
    let model = nutation_model(model)?;
    let [a, b] = run(
        py,
        [&jd1, &jd2],
        |[a, b]| {
            let n = model.nutation(JulianDate::new(a, b)?);
            Ok([n.dpsi, n.deps])
        },
        to_py_err,
    )?;
    Ok((a, b))
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(nutation, m)?)?;
    Ok(())
}
