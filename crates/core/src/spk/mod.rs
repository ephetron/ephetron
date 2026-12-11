//! Reading JPL planetary ephemerides from SPK kernel files.
//!
//! An SPK kernel (for example `de440s.bsp`) holds segments. Each segment gives
//! the position of one body (the *target*) relative to another (the
//! *center*) over a time span, as Chebyshev polynomial coefficients.
//!
//! Supported segment types: 2 (Chebyshev, position only; used by the JPL DE
//! series) and 3 (Chebyshev, position and velocity).
//!
//! Sources: NAIF, "SPK Required Reading" and "DAF Required Reading" (SPICE
//! Toolkit documentation).
//!
//! Times are TDB seconds past J2000 (JD 2451545.0 TDB). Positions are in
//! kilometres and velocities in kilometres per second, in the segment's
//! reference frame (frame 1, ICRF/J2000, for the DE series).

mod daf;
mod subset;

use std::fmt;
use std::path::Path;

use daf::Daf;

/// Largest number of Chebyshev coefficients per component that is supported.
const MAX_COEFFICIENTS: usize = 64;

/// Errors from reading or evaluating an SPK kernel.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SpkError {
    /// The file could not be read.
    Io(String),
    /// The file is not a valid SPK kernel, or is damaged.
    Format(String),
    /// The segment uses a data type this library does not evaluate.
    UnsupportedType {
        /// SPK data type number.
        data_type: i32,
    },
    /// The kernel has no segment for this target and center.
    NoSegment {
        /// NAIF ID of the target body.
        target: i32,
        /// NAIF ID of the center body.
        center: i32,
    },
    /// A subset of the kernel cannot be made as asked
    /// ([`Spk::subset`]).
    Subset(String),
    /// The kernel covers this target and center, but not at this time.
    OutOfRange {
        /// NAIF ID of the target body.
        target: i32,
        /// NAIF ID of the center body.
        center: i32,
        /// Requested time, TDB seconds past J2000.
        et: f64,
    },
}

impl fmt::Display for SpkError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SpkError::Io(msg) => write!(f, "cannot read kernel: {msg}"),
            SpkError::Format(msg) => write!(f, "invalid SPK kernel: {msg}"),
            SpkError::UnsupportedType { data_type } => {
                write!(f, "SPK data type {data_type} is not supported")
            }
            SpkError::NoSegment { target, center } => {
                write!(
                    f,
                    "kernel has no segment for target {target} relative to center {center}"
                )
            }
            SpkError::Subset(msg) => write!(f, "cannot subset the kernel: {msg}"),
            SpkError::OutOfRange { target, center, et } => write!(
                f,
                "time {et} s past J2000 TDB is outside the kernel's coverage \
                 for target {target} relative to center {center}"
            ),
        }
    }
}

impl std::error::Error for SpkError {}

/// Position and velocity of a target relative to a center.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct State {
    /// Position, kilometres.
    pub position: [f64; 3],
    /// Velocity, kilometres per second.
    pub velocity: [f64; 3],
}

/// Layout of a type 2 or type 3 segment, read from its trailing directory.
#[derive(Debug, Clone, Copy, PartialEq)]
struct ChebLayout {
    /// Start of the first record's interval, seconds past J2000.
    init: f64,
    /// Length of each record's interval, seconds.
    interval: f64,
    /// Words per record.
    record_len: usize,
    /// Number of records.
    records: usize,
    /// Coefficients per component.
    coefficients: usize,
    /// 3 for type 2 (position), 6 for type 3 (position and velocity).
    components: usize,
}

impl ChebLayout {
    /// Index of the record whose interval contains `et`. Times before the
    /// first record use it, and the last record also takes the segment's
    /// end time.
    fn record_index(&self, et: f64) -> usize {
        let raw = ((et - self.init) / self.interval).floor();
        #[allow(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            clippy::cast_precision_loss
        )]
        if raw <= 0.0 {
            0
        } else if raw >= self.records as f64 {
            self.records - 1
        } else {
            raw as usize
        }
    }
}

/// One segment of an SPK kernel.
#[derive(Debug, Clone, PartialEq)]
pub struct Segment {
    name: String,
    target: i32,
    center: i32,
    frame: i32,
    data_type: i32,
    start_et: f64,
    end_et: f64,
    start_addr: usize,
    layout: Option<ChebLayout>,
}

impl Segment {
    /// Segment name, as stored in the kernel.
    #[must_use]
    pub fn name(&self) -> &str {
        &self.name
    }
    /// NAIF ID of the target body.
    #[must_use]
    pub fn target(&self) -> i32 {
        self.target
    }
    /// NAIF ID of the center body.
    #[must_use]
    pub fn center(&self) -> i32 {
        self.center
    }
    /// NAIF ID of the reference frame (1 = ICRF/J2000).
    #[must_use]
    pub fn frame(&self) -> i32 {
        self.frame
    }
    /// SPK data type number.
    #[must_use]
    pub fn data_type(&self) -> i32 {
        self.data_type
    }
    /// Start of coverage, TDB seconds past J2000.
    #[must_use]
    pub fn start_et(&self) -> f64 {
        self.start_et
    }
    /// End of coverage, TDB seconds past J2000.
    #[must_use]
    pub fn end_et(&self) -> f64 {
        self.end_et
    }
    /// Whether this library can evaluate the segment.
    #[must_use]
    pub fn is_supported(&self) -> bool {
        self.layout.is_some()
    }
    fn covers(&self, et: f64) -> bool {
        self.start_et <= et && et <= self.end_et
    }
}

/// An SPK kernel loaded into memory.
#[derive(Debug, Clone)]
pub struct Spk {
    daf: Daf,
    segments: Vec<Segment>,
}

impl Spk {
    /// Reads and parses a kernel file.
    ///
    /// On targets without a filesystem (`wasm32-unknown-unknown`) this
    /// returns [`SpkError::Io`]; pass the kernel's bytes to
    /// [`Spk::from_bytes`] instead.
    ///
    /// # Errors
    /// Returns [`SpkError::Io`] if the file cannot be read and
    /// [`SpkError::Format`] if it is not a valid SPK kernel.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, SpkError> {
        let path = path.as_ref();
        let bytes =
            std::fs::read(path).map_err(|e| SpkError::Io(format!("{}: {e}", path.display())))?;
        Self::from_bytes(bytes)
    }

    /// Parses a kernel held in memory (for example, fetched by a web
    /// application).
    ///
    /// # Errors
    /// Returns [`SpkError::Format`] if the bytes are not a valid SPK kernel.
    pub fn from_bytes(bytes: Vec<u8>) -> Result<Self, SpkError> {
        let daf = Daf::parse(bytes)?;
        if daf.nd() != 2 || daf.ni() != 6 {
            return Err(SpkError::Format(format!(
                "not an SPK file (ND={}, NI={}; SPK uses ND=2, NI=6)",
                daf.nd(),
                daf.ni()
            )));
        }
        let segments = daf
            .summaries()?
            .into_iter()
            .map(|s| load_segment(&daf, s))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Spk { daf, segments })
    }

    /// All segments, in file order.
    #[must_use]
    pub fn segments(&self) -> &[Segment] {
        &self.segments
    }

    /// State of `target` relative to `center` at `et` (TDB seconds past
    /// J2000), from the segment for exactly that pair.
    ///
    /// When several segments cover the time, the one latest in the file is
    /// used, as the SPK conventions require.
    ///
    /// # Errors
    /// [`SpkError::NoSegment`] if the kernel has no segment for the pair,
    /// [`SpkError::OutOfRange`] if none covers `et`, and
    /// [`SpkError::UnsupportedType`] if the covering segment's type is not
    /// supported.
    pub fn state(&self, target: i32, center: i32, et: f64) -> Result<State, SpkError> {
        let mut pair_found = false;
        for seg in self.segments.iter().rev() {
            if seg.target != target || seg.center != center {
                continue;
            }
            pair_found = true;
            if seg.covers(et) {
                return self.evaluate(seg, et);
            }
        }
        if pair_found {
            Err(SpkError::OutOfRange { target, center, et })
        } else {
            Err(SpkError::NoSegment { target, center })
        }
    }

    /// Evaluates one segment at `et`, which must lie within its coverage.
    ///
    /// # Errors
    /// [`SpkError::OutOfRange`] if `et` is outside the segment, and
    /// [`SpkError::UnsupportedType`] if its type is not supported.
    pub fn evaluate(&self, seg: &Segment, et: f64) -> Result<State, SpkError> {
        if !seg.covers(et) {
            return Err(SpkError::OutOfRange {
                target: seg.target,
                center: seg.center,
                et,
            });
        }
        let Some(layout) = seg.layout else {
            return Err(SpkError::UnsupportedType {
                data_type: seg.data_type,
            });
        };
        Ok(self.evaluate_cheb(seg.start_addr, &layout, et))
    }

    fn evaluate_cheb(&self, start_addr: usize, layout: &ChebLayout, et: f64) -> State {
        let index = layout.record_index(et);
        let rec = start_addr + index * layout.record_len;
        let mid = self.daf.word(rec);
        let radius = self.daf.word(rec + 1);
        let s = (et - mid) / radius;

        // Chebyshev polynomials T_k(s) and their derivatives dT_k/ds.
        let n = layout.coefficients;
        let mut t = [0.0f64; MAX_COEFFICIENTS];
        let mut dt = [0.0f64; MAX_COEFFICIENTS];
        t[0] = 1.0;
        if n > 1 {
            t[1] = s;
            dt[1] = 1.0;
        }
        for k in 2..n {
            t[k] = 2.0 * s * t[k - 1] - t[k - 2];
            dt[k] = 2.0 * t[k - 1] + 2.0 * s * dt[k - 1] - dt[k - 2];
        }

        let coeffs = |component: usize| rec + 2 + component * n;
        let sum = |first: usize, basis: &[f64]| -> f64 {
            // Sum from the highest degree down, adding small terms first.
            (0..n)
                .rev()
                .map(|k| self.daf.word(first + k) * basis[k])
                .sum()
        };

        let mut state = State {
            position: [0.0; 3],
            velocity: [0.0; 3],
        };
        for i in 0..3 {
            state.position[i] = sum(coeffs(i), &t);
            state.velocity[i] = if layout.components == 6 {
                sum(coeffs(i + 3), &t)
            } else {
                sum(coeffs(i), &dt) / radius
            };
        }
        state
    }
}

/// Builds a [`Segment`] from its summary and validates its data area.
fn load_segment(daf: &Daf, s: daf::Summary) -> Result<Segment, SpkError> {
    let [start_et, end_et] = s.doubles[..] else {
        return Err(SpkError::Format("segment summary has wrong size".into()));
    };
    let [target, center, frame, data_type, start_addr, end_addr] = s.ints[..] else {
        return Err(SpkError::Format("segment summary has wrong size".into()));
    };
    let bad = |what: &str| {
        SpkError::Format(format!(
            "segment '{}' (target {target}, center {center}): {what}",
            s.name
        ))
    };
    let (Ok(start), Ok(end)) = (usize::try_from(start_addr), usize::try_from(end_addr)) else {
        return Err(bad("negative data address"));
    };
    if start == 0 || end < start || end > daf.word_count() {
        return Err(bad("data addresses outside the file"));
    }
    if !(start_et.is_finite() && end_et.is_finite() && start_et <= end_et) {
        return Err(bad("invalid coverage interval"));
    }

    let layout = match data_type {
        2 | 3 => Some(cheb_layout(daf, data_type, start, end).map_err(|m| bad(&m))?),
        _ => None,
    };
    if let Some(l) = layout {
        #[allow(clippy::cast_precision_loss)]
        let covered_end = l.init + l.interval * l.records as f64;
        // Allow for rounding in the stored directory values.
        let slack = 1e-6 * l.interval;
        if start_et < l.init - slack || end_et > covered_end + slack {
            return Err(bad("records do not cover the stated interval"));
        }
    }

    Ok(Segment {
        name: s.name,
        target,
        center,
        frame,
        data_type,
        start_et,
        end_et,
        start_addr: start,
        layout,
    })
}

/// Reads and checks the directory at the end of a type 2 or 3 segment:
/// INIT, INTLEN, RSIZE, N.
fn cheb_layout(daf: &Daf, data_type: i32, start: usize, end: usize) -> Result<ChebLayout, String> {
    if end - start + 1 < 4 {
        return Err("data area too small".into());
    }
    let init = daf.word(end - 3);
    let interval = daf.word(end - 2);
    let record_len = whole(daf.word(end - 1)).ok_or("invalid record size")?;
    let records = whole(daf.word(end)).ok_or("invalid record count")?;
    let components = if data_type == 2 { 3 } else { 6 };

    if !(init.is_finite() && interval.is_finite() && interval > 0.0) {
        return Err("invalid interval directory".into());
    }
    if records == 0 || record_len < 2 + components || (record_len - 2) % components != 0 {
        return Err("inconsistent record layout".into());
    }
    let coefficients = (record_len - 2) / components;
    if coefficients > MAX_COEFFICIENTS {
        return Err(format!(
            "{coefficients} coefficients per component; at most {MAX_COEFFICIENTS} are supported"
        ));
    }
    if records
        .checked_mul(record_len)
        .and_then(|w| w.checked_add(4))
        != Some(end - start + 1)
    {
        return Err("data area size does not match the record layout".into());
    }
    Ok(ChebLayout {
        init,
        interval,
        record_len,
        records,
        coefficients,
        components,
    })
}

/// Converts a non-negative whole number stored as a double into `usize`.
fn whole(x: f64) -> Option<usize> {
    if x.is_finite() && x >= 0.0 && x.fract() == 0.0 && x < 1e12 {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        Some(x as usize)
    } else {
        None
    }
}

#[cfg(test)]
mod tests;
