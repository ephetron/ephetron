//! WebAssembly bindings for Ephetron, used by the npm package.
//!
//! This is the low-level layer, like the Python package's `_core`: flat
//! `Float64Array` inputs and outputs, names as strings. The public
//! JavaScript API (`ts/`) wraps it. All numerics live in the `ephetron`
//! crate.
//!
//! Errors are thrown as strings `"<Kind>\u{1f}<message>"`; the JavaScript
//! layer turns them into its error classes (`KernelError`, `TimeError`, …).
//! Batch functions return their outputs concatenated: output `k` of `n`
//! elements is at `[k·n, (k+1)·n)`.

// wasm-bindgen passes owned values from JavaScript.
#![allow(clippy::needless_pass_by_value)]

mod ephemeris;
mod time;

use std::fmt::Display;
use std::sync::Arc;

use ephetron::batch::{BatchError, try_map};
use ephetron::ephemeris::EphemerisError;
use ephetron::houses::{HouseError, HouseSystem, Houses, houses};
use ephetron::riseset::Refraction;
use ephetron::spk::{Spk, SpkError};
use ephetron::stars::Star;
use ephetron::time::{JulianDate, TimeError};
use wasm_bindgen::prelude::*;

/// Separates the error kind from the message in thrown strings.
const SEP: char = '\u{1f}';

/// An error thrown to JavaScript.
pub(crate) fn err(kind: &str, msg: impl Display) -> JsValue {
    JsValue::from_str(&format!("{kind}{SEP}{msg}"))
}

/// The JavaScript error class for each core error.
pub(crate) trait Kind {
    fn kind(&self) -> &'static str;
}

impl Kind for TimeError {
    fn kind(&self) -> &'static str {
        match self {
            TimeError::UtcBefore1960 { .. } | TimeError::UtcBeyondTable { .. } => "UtcRangeError",
            TimeError::DeltaTExtrapolated { .. } | TimeError::DeltaTOutOfTable { .. } => {
                "DeltaTRangeError"
            }
            TimeError::EopOutOfTable { .. } => "EopRangeError",
            _ => "TimeError",
        }
    }
}

impl Kind for SpkError {
    fn kind(&self) -> &'static str {
        "KernelError"
    }
}

impl Kind for HouseError {
    fn kind(&self) -> &'static str {
        match self {
            HouseError::PolarLatitude { .. } => "HouseError",
            _ => "RangeError",
        }
    }
}

impl Kind for EphemerisError {
    fn kind(&self) -> &'static str {
        match self {
            EphemerisError::Time(e) => e.kind(),
            EphemerisError::Kernel(e) => e.kind(),
            EphemerisError::Houses(e) => e.kind(),
            _ => "RangeError",
        }
    }
}

pub(crate) fn single<E: Kind + Display>(e: &E) -> JsValue {
    err(e.kind(), e)
}

/// Runs `f` element-wise over equal-length inputs and returns the `M`
/// outputs concatenated. Errors name the failing element when there is
/// more than one.
pub(crate) fn run<const N: usize, const M: usize, E: Kind + Display>(
    inputs: [&[f64]; N],
    f: impl Fn([f64; N]) -> Result<[f64; M], E>,
) -> Result<Vec<f64>, JsValue> {
    let len = inputs.first().map_or(0, |s| s.len());
    if inputs.iter().any(|s| s.len() != len) {
        return Err(err(
            "Error",
            "internal error: batch inputs differ in length",
        ));
    }
    let mut out = vec![0.0; M * len];
    let outputs: [&mut [f64]; M] = {
        let mut rest = out.as_mut_slice();
        std::array::from_fn(|_| {
            let (head, tail) = std::mem::take(&mut rest).split_at_mut(len);
            rest = tail;
            head
        })
    };
    try_map(inputs, outputs, f).map_err(|BatchError { index, error }| {
        if len == 1 {
            single(&error)
        } else {
            err(error.kind(), format!("element {index}: {error}"))
        }
    })?;
    Ok(out)
}

/// The library version.
#[wasm_bindgen]
#[must_use]
pub fn version() -> String {
    ephetron::VERSION.to_owned()
}

/// An SPK kernel held in WebAssembly memory.
#[wasm_bindgen]
pub struct CoreSpk {
    pub(crate) inner: Arc<Spk>,
}

#[wasm_bindgen]
impl CoreSpk {
    /// Parses kernel bytes (copied into WebAssembly memory).
    ///
    /// # Errors
    /// `KernelError` if the bytes are not a valid SPK kernel.
    #[wasm_bindgen(js_name = fromBytes)]
    pub fn from_bytes(bytes: Vec<u8>) -> Result<CoreSpk, JsValue> {
        Spk::from_bytes(bytes)
            .map(|s| CoreSpk { inner: Arc::new(s) })
            .map_err(|e| single(&e))
    }

    /// Segment names, in file order.
    #[must_use]
    #[wasm_bindgen(js_name = segmentNames)]
    pub fn segment_names(&self) -> Vec<String> {
        self.inner
            .segments()
            .iter()
            .map(|s| s.name().to_owned())
            .collect()
    }

    /// Per segment: target, center, frame, data type, start ET, end ET,
    /// supported (1 or 0).
    #[must_use]
    #[wasm_bindgen(js_name = segmentData)]
    pub fn segment_data(&self) -> Vec<f64> {
        self.inner
            .segments()
            .iter()
            .flat_map(|s| {
                [
                    f64::from(s.target()),
                    f64::from(s.center()),
                    f64::from(s.frame()),
                    f64::from(s.data_type()),
                    s.start_et(),
                    s.end_et(),
                    f64::from(u8::from(s.is_supported())),
                ]
            })
            .collect()
    }

    /// Position (km) and velocity (km/s) of `target` relative to `center`.
    ///
    /// # Errors
    /// `KernelError` if the kernel does not cover the request.
    pub fn state(&self, target: i32, center: i32, et: f64) -> Result<Vec<f64>, JsValue> {
        let s = self
            .inner
            .state(target, center, et)
            .map_err(|e| single(&e))?;
        Ok([s.position, s.velocity].concat())
    }

    /// Bytes of a subset kernel; see `Spk::subset`.
    ///
    /// # Errors
    /// `KernelError` if the subset cannot be made.
    pub fn subset(
        &self,
        targets: Option<Vec<i32>>,
        start_et: f64,
        end_et: f64,
    ) -> Result<Vec<u8>, JsValue> {
        self.inner
            .subset(targets.as_deref(), start_et, end_et)
            .map_err(|e| single(&e))
    }
}

/// Kernels collected for an `Ephemeris` (shared, not copied).
#[wasm_bindgen]
#[derive(Default)]
pub struct CoreKernelList {
    pub(crate) kernels: Vec<Arc<Spk>>,
}

#[wasm_bindgen]
impl CoreKernelList {
    /// An empty list.
    #[wasm_bindgen(constructor)]
    #[must_use]
    pub fn new() -> CoreKernelList {
        CoreKernelList::default()
    }

    /// Adds a kernel; later kernels take precedence.
    pub fn push(&mut self, kernel: &CoreSpk) {
        self.kernels.push(kernel.inner.clone());
    }
}

/// Spica's catalogue data: ra, dec, `pm_ra_cos_dec`, `pm_dec`, parallax,
/// radial velocity, epoch (JD).
#[wasm_bindgen]
#[must_use]
pub fn spica() -> Vec<f64> {
    let s = Star::spica();
    vec![
        s.ra,
        s.dec,
        s.pm_ra_cos_dec,
        s.pm_dec,
        s.parallax,
        s.radial_velocity,
        s.epoch_jd,
    ]
}

pub(crate) fn star(name: String, d: &[f64]) -> Result<Star, JsValue> {
    let [
        ra,
        dec,
        pm_ra_cos_dec,
        pm_dec,
        parallax,
        radial_velocity,
        epoch_jd,
    ] = d[..]
    else {
        return Err(err("Error", "internal error: star data needs 7 numbers"));
    };
    Ok(Star {
        name,
        ra,
        dec,
        pm_ra_cos_dec,
        pm_dec,
        parallax,
        radial_velocity,
        epoch_jd,
    })
}

/// Bennett refraction (radians) at apparent altitudes (radians).
///
/// # Errors
/// `RangeError` for altitudes below the formula's range.
#[wasm_bindgen]
pub fn refraction(
    apparent_altitude: &[f64],
    pressure_hpa: f64,
    temperature_c: f64,
) -> Result<Vec<f64>, JsValue> {
    let model = Refraction::Bennett {
        pressure_hpa,
        temperature_c,
    };
    run([apparent_altitude], |[h]| {
        Ok::<_, EphemerisError>([model.at_apparent_altitude(h)?])
    })
}

pub(crate) fn house_system(name: &str) -> Result<HouseSystem, JsValue> {
    HouseSystem::from_name(name).map_err(|e| err("RangeError", e))
}

/// Cusps 1–12, Ascendant, MC, ARMC, Vertex.
pub(crate) fn house_row(h: &Houses) -> [f64; 16] {
    let mut out = [0.0; 16];
    out[..12].copy_from_slice(&h.cusps);
    out[12] = h.ascendant;
    out[13] = h.midheaven;
    out[14] = h.armc;
    out[15] = h.vertex;
    out
}

/// Houses from ARMC, latitude and obliquity (radians): 16 outputs.
///
/// # Errors
/// `HouseError` where the system is undefined.
#[wasm_bindgen(js_name = housesFromArmc)]
pub fn houses_from_armc(
    armc: &[f64],
    latitude: &[f64],
    obliquity: &[f64],
    system: &str,
) -> Result<Vec<f64>, JsValue> {
    let sys = house_system(system)?;
    run([armc, latitude, obliquity], |[a, l, e]| {
        Ok::<_, HouseError>(house_row(&houses(a, l, e, sys)?))
    })
}

/// Nutation in longitude and obliquity (radians) at TT dates: 2 outputs.
///
/// # Errors
/// `RangeError` for an unknown model, `TimeError` for invalid dates.
#[wasm_bindgen]
pub fn nutation(jd1: &[f64], jd2: &[f64], model: &str) -> Result<Vec<f64>, JsValue> {
    let model = time::nutation_model(model)?;
    run([jd1, jd2], |[a, b]| {
        let n = model.nutation(JulianDate::new(a, b)?);
        Ok::<_, TimeError>([n.dpsi, n.deps])
    })
}
