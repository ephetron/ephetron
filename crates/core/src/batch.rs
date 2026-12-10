//! Element-wise batch evaluation shared by every language binding.
//!
//! Bindings pass flat slices (one per input quantity) and receive flat
//! output slices. Every binding therefore reports errors the same way: the
//! first failing element's index together with its error.

use std::fmt;

/// An error raised by one element of a batch call.
#[derive(Debug, Clone, PartialEq)]
pub struct BatchError<E> {
    /// Index of the first element that failed.
    pub index: usize,
    /// The error raised by that element.
    pub error: E,
}

impl<E: fmt::Display> fmt::Display for BatchError<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "element {}: {}", self.index, self.error)
    }
}

impl<E: fmt::Debug + fmt::Display> std::error::Error for BatchError<E> {}

/// Evaluates `f` on each element of `N` equal-length input slices, writing
/// its `M` results to the output slices.
///
/// Stops at the first element for which `f` fails; outputs from that element
/// on are left unspecified.
///
/// # Errors
///
/// The first element's error, with its index.
///
/// # Panics
///
/// Panics if the slices do not all have the same length.
pub fn try_map<const N: usize, const M: usize, E>(
    inputs: [&[f64]; N],
    outputs: [&mut [f64]; M],
    f: impl Fn([f64; N]) -> Result<[f64; M], E>,
) -> Result<(), BatchError<E>> {
    let len = inputs
        .first()
        .map_or_else(|| outputs.first().map_or(0, |o| o.len()), |s| s.len());
    assert!(
        inputs.iter().all(|s| s.len() == len) && outputs.iter().all(|s| s.len() == len),
        "batch slices must all have the same length"
    );
    let mut outputs = outputs;
    for index in 0..len {
        let args: [f64; N] = std::array::from_fn(|k| inputs[k][index]);
        let res = f(args).map_err(|error| BatchError { index, error })?;
        for (out, value) in outputs.iter_mut().zip(res) {
            out[index] = value;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn maps_and_reports_first_failure() {
        let a = [1.0, 2.0, 3.0];
        let b = [10.0, 20.0, 30.0];
        let mut s = [0.0; 3];
        let mut d = [0.0; 3];
        try_map([&a, &b], [&mut s, &mut d], |[x, y]| {
            Ok::<_, ()>([x + y, y - x])
        })
        .unwrap();
        assert_eq!(s, [11.0, 22.0, 33.0]);
        assert_eq!(d, [9.0, 18.0, 27.0]);

        let err = try_map(
            [&a],
            [&mut s],
            |[x]| if x > 1.5 { Err("big") } else { Ok([x]) },
        )
        .unwrap_err();
        assert_eq!(
            err,
            BatchError {
                index: 1,
                error: "big"
            }
        );
        assert_eq!(err.to_string(), "element 1: big");
    }
}
