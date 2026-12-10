//! The `NumPy` batch pattern used by every vectorised function.
//!
//! The Python layer broadcasts the arguments and passes flat, contiguous
//! float64 arrays. Here the GIL is released, the core's element-wise batch
//! runner fills new output arrays, and errors name the failing element.

use ephetron::batch::{BatchError, try_map};
use numpy::{PyArray1, PyReadonlyArray1};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// Flat float64 input array.
pub type In<'py> = PyReadonlyArray1<'py, f64>;
/// Flat float64 output array.
pub type Out<'py> = Bound<'py, PyArray1<f64>>;

/// Runs `f` element-wise over the inputs with the GIL released.
///
/// `to_err` turns an element's error into a Python exception; for a batch of
/// more than one element the message is prefixed with the element's index.
pub fn run<'py, const N: usize, const M: usize, E>(
    py: Python<'py>,
    inputs: [&In<'py>; N],
    f: impl Fn([f64; N]) -> Result<[f64; M], E> + Sync,
    to_err: impl Fn(String, &E) -> PyErr,
) -> PyResult<[Out<'py>; M]>
where
    E: std::fmt::Display + Send,
{
    let slices: Vec<&[f64]> = inputs
        .iter()
        .map(|a| a.as_slice())
        .collect::<Result<_, _>>()
        .map_err(|_| PyValueError::new_err("internal error: batch inputs must be contiguous"))?;
    let len = slices.first().map_or(0, |s| s.len());
    if slices.iter().any(|s| s.len() != len) {
        return Err(PyValueError::new_err(
            "internal error: batch inputs differ in length",
        ));
    }
    let mut outs: [Vec<f64>; M] = std::array::from_fn(|_| vec![0.0; len]);
    let result = py.detach(|| {
        let ins: [&[f64]; N] = std::array::from_fn(|k| slices[k]);
        let refs: [&mut [f64]; M] = outs.each_mut().map(Vec::as_mut_slice);
        try_map(ins, refs, &f)
    });
    if let Err(BatchError { index, error }) = result {
        let msg = if len == 1 {
            error.to_string()
        } else {
            format!("element {index}: {error}")
        };
        return Err(to_err(msg, &error));
    }
    Ok(outs.map(|v| PyArray1::from_vec(py, v)))
}
