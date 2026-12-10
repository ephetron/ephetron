//! 3×3 rotation matrices.
//!
//! Derived from ERFA (BSD-3-Clause; see LICENSE-ERFA) routines `eraIr`,
//! `eraRx` and `eraRz`. A rotation by a positive angle is anticlockwise
//! looking from the positive end of the axis towards the origin (it rotates
//! the frame, not the vector).

/// A 3×3 matrix, row-major.
pub type Matrix3 = [[f64; 3]; 3];

/// The identity matrix.
pub const IDENTITY: Matrix3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// Rotates `r` about the x-axis by `phi` radians (`R_x(phi) · r`).
pub fn rx(phi: f64, r: &mut Matrix3) {
    let (s, c) = (phi.sin(), phi.cos());
    let a1: [f64; 3] = std::array::from_fn(|j| c * r[1][j] + s * r[2][j]);
    let a2: [f64; 3] = std::array::from_fn(|j| -s * r[1][j] + c * r[2][j]);
    r[1] = a1;
    r[2] = a2;
}

/// Rotates `r` about the z-axis by `psi` radians (`R_z(psi) · r`).
pub fn rz(psi: f64, r: &mut Matrix3) {
    let (s, c) = (psi.sin(), psi.cos());
    let a0: [f64; 3] = std::array::from_fn(|j| c * r[0][j] + s * r[1][j]);
    let a1: [f64; 3] = std::array::from_fn(|j| -s * r[0][j] + c * r[1][j]);
    r[0] = a0;
    r[1] = a1;
}
