//! ΔT = TT − UT1: named, versioned models.
//!
//! The built-in model ([`DeltaTModel::Builtin`]) joins these sources:
//!
//! 1. **From 1962-01-01**: measured UT1 − UTC, sampled every 5 days and
//!    interpolated with 4-point Lagrange polynomials (within 1.6 ms of the
//!    daily values; 0.85 ms outside a few days of 1983–1989). To the last
//!    day of the IERS EOP 20 C04 series (IERS Earth Orientation Centre,
//!    Paris Observatory; Bizouard et al. 2019, J. Geod. 93, 621–633), about
//!    a month before the table was built, from C04; after it from the IERS Rapid Service/Prediction Centre at the US
//!    Naval Observatory (`finals2000A.all`, public domain): its latest
//!    observations, then its predictions. The two agree within 1 ms at the
//!    join (checked when the table is built). Values up to the last observation are
//!    [`DeltaTRegime::Observed`]; USNO's predictions, about a year ahead,
//!    are [`DeltaTRegime::Predicted`].
//! 2. **1955.0 to 1962-01-01**: the half-yearly values of the US Naval
//!    Observatory (`historic_deltat.data`, public domain; atomic time from
//!    1955.5), ending on the C04 value of 1962-01-01, interpolated with
//!    4-point Lagrange polynomials. [`DeltaTRegime::Observed`].
//! 3. **−720.0 to 1955.0**: the cubic spline of L. V. Morrison, F. R.
//!    Stephenson, C. Y. Hohenkerk & M. Zawilski, "Addendum 2020 to
//!    'Measurement of the Earth's rotation: 720 BC to AD 2015'", *Proc. R.
//!    Soc. A* 477: 20200776 (2021), Table S15 (CC BY 4.0), which updates
//!    F. R. Stephenson, L. V. Morrison & C. Y. Hohenkerk, *Proc. R. Soc. A*
//!    472: 20160404 (2016). The spline is 0.66 s below the USNO values at
//!    1955.0, so over 1954.0 to 1955.0 the two are blended with a weight
//!    rising linearly from 0 to 1. [`DeltaTRegime::Reconstructed`].
//! 4. **Outside these** ([`DeltaTRegime::Extrapolated`]):
//!    - before −720: the parabola of Stephenson et al. (2016), eq. 4.1,
//!      ΔT = −320.0 + 32.5 ((Y − 1825)/100)² s, offset by a constant so it
//!      meets the spline at −720 (−358.5 s). The offset is this library's
//!      convention; the paper gives the parabola as an overall fit.
//!    - after the last USNO prediction: ΔT = ΔT(end) + s·u + 0.00325·u² s,
//!      with u in Julian years after the last prediction, s the
//!      least-squares slope over the last ten years of samples, and the
//!      curvature that of the same parabola. A documented convention, not a
//!      forecast: the uncertainty grows to tens of seconds within a century.
//!
//! The year Y is the Julian epoch, Y = 2000.0 + (JD(TT) − 2451545.0) /
//! 365.25.
//!
//! [`DeltaTModel::EspenakMeeus2006`] is the set of polynomials published by
//! F. Espenak and J. Meeus with the *Five Millennium Canon of Solar
//! Eclipses* (NASA/TP-2006-214141), as given on NASA's eclipse web site
//! ("Polynomial Expressions for Delta T"), without the canon's lunar
//! correction term. It is offered to reproduce results of software that
//! uses it. Its values after 2005 were predictions and are already several
//! seconds off; they are reported as extrapolated.

use std::fmt;
use std::sync::Arc;

use super::TimeError;
use super::delta_t_data::{
    C04_LAST_MJD, CONTINUATION_SLOPE, HALF_YEARLY, HALF_YEARLY_OBSERVED_FROM, LAST_OBSERVED_MJD,
    SAMPLES, SPLINE, VERSION,
};
use super::julian::{J2000, JulianDate, MJD_ZERO, SECONDS_PER_DAY};

const DAYS_PER_JULIAN_YEAR: f64 = 365.25;

/// How a ΔT value was obtained.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DeltaTRegime {
    /// From observed UT1.
    Observed,
    /// From a published short-term prediction of UT1.
    Predicted,
    /// From a fit to historical observations.
    Reconstructed,
    /// Outside the data: a model continued beyond its sources.
    Extrapolated,
    /// From a value or table supplied by the user.
    UserSupplied,
}

impl DeltaTRegime {
    /// The regime's lower-case name, for example `"observed"`.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            DeltaTRegime::Observed => "observed",
            DeltaTRegime::Predicted => "predicted",
            DeltaTRegime::Reconstructed => "reconstructed",
            DeltaTRegime::Extrapolated => "extrapolated",
            DeltaTRegime::UserSupplied => "user-supplied",
        }
    }
}

impl fmt::Display for DeltaTRegime {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// A value of ΔT and how it was obtained.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DeltaT {
    /// TT − UT1 in seconds.
    pub seconds: f64,
    /// How the value was obtained.
    pub regime: DeltaTRegime,
}

/// Whether extrapolated ΔT values may be used.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DeltaTPolicy {
    /// Raise [`TimeError::DeltaTExtrapolated`].
    Strict,
    /// Use extrapolated values (the default); they are reported with
    /// [`DeltaTRegime::Extrapolated`].
    #[default]
    AllowExtrapolation,
}

/// A user-supplied ΔT table: values at increasing Julian epochs (years),
/// interpolated with 4-point Lagrange polynomials (linearly when there are
/// fewer than four points). Dates outside the table raise an error.
#[derive(Debug, Clone, PartialEq)]
pub struct DeltaTTable {
    years: Vec<f64>,
    seconds: Vec<f64>,
    name: String,
}

impl DeltaTTable {
    /// A table of ΔT `seconds` at Julian epochs `years`, named `name`.
    ///
    /// # Errors
    ///
    /// [`TimeError::InvalidInput`] unless there are at least two points,
    /// the lengths match, every value is finite and the years increase.
    pub fn new(years: Vec<f64>, seconds: Vec<f64>, name: String) -> Result<Self, TimeError> {
        let bad = |msg: &str| TimeError::InvalidInput(format!("ΔT table: {msg}"));
        if years.len() != seconds.len() {
            return Err(bad("years and values differ in length"));
        }
        if years.len() < 2 {
            return Err(bad("needs at least two points"));
        }
        if years.iter().chain(&seconds).any(|v| !v.is_finite()) {
            return Err(bad("values must be finite"));
        }
        if years.windows(2).any(|w| w[1] <= w[0]) {
            return Err(bad("years must increase"));
        }
        Ok(DeltaTTable {
            years,
            seconds,
            name,
        })
    }

    fn eval(&self, year: f64) -> Result<f64, TimeError> {
        let (first, last) = (self.years[0], self.years[self.years.len() - 1]);
        if !(first..=last).contains(&year) {
            return Err(TimeError::DeltaTOutOfTable { year, first, last });
        }
        Ok(lagrange(&self.years, &self.seconds, year))
    }
}

/// A model of ΔT.
#[derive(Debug, Clone, PartialEq, Default)]
#[non_exhaustive]
pub enum DeltaTModel {
    /// The built-in model: USNO observations and predictions, the Morrison
    /// et al. (2021) spline, and documented extrapolations.
    #[default]
    Builtin,
    /// Espenak & Meeus (2006) polynomials.
    EspenakMeeus2006,
    /// A user-supplied table.
    Table(Arc<DeltaTTable>),
    /// A constant value in seconds.
    Constant(f64),
}

impl DeltaTModel {
    /// The model's name, including its version for the built-in model.
    #[must_use]
    pub fn name(&self) -> String {
        match self {
            DeltaTModel::Builtin => format!("ephetron-{VERSION}"),
            DeltaTModel::EspenakMeeus2006 => "espenak-meeus-2006".to_owned(),
            DeltaTModel::Table(t) => format!("table {:?}", t.name),
            DeltaTModel::Constant(v) => format!("constant {v} s"),
        }
    }

    /// A one-line description with the sources.
    #[must_use]
    pub fn describe(&self) -> String {
        match self {
            DeltaTModel::Builtin => {
                let (last_mjd, _) = SAMPLES[SAMPLES.len() - 1];
                format!(
                    "{} (USNO finals2000A observed to MJD {LAST_OBSERVED_MJD}, predicted to MJD \
                     {last_mjd}; IERS EOP 20 C04 1962 to MJD {C04_LAST_MJD}; USNO historic values 1955 to \
                     1962; Morrison et al. 2021 spline -720 to 1955, blended into the USNO \
                     values over 1954 to 1955; Stephenson et al. 2016 parabola before -720; \
                     quadratic continuation after the predictions)",
                    self.name()
                )
            }
            DeltaTModel::EspenakMeeus2006 => {
                "espenak-meeus-2006 (Espenak & Meeus, Five Millennium Canon polynomials)".to_owned()
            }
            _ => self.name(),
        }
    }

    /// ΔT at the TT date `tt`.
    ///
    /// # Errors
    ///
    /// [`TimeError::DeltaTOutOfTable`] for a user table that does not cover
    /// the date. Extrapolated values are returned with their regime; the
    /// caller applies the policy (see [`DeltaTModel::eval_with_policy`]).
    pub fn eval(&self, tt: JulianDate) -> Result<DeltaT, TimeError> {
        let year = julian_epoch(tt);
        Ok(match self {
            DeltaTModel::Builtin => builtin(tt, year),
            DeltaTModel::EspenakMeeus2006 => espenak_meeus(year),
            DeltaTModel::Table(t) => DeltaT {
                seconds: t.eval(year)?,
                regime: DeltaTRegime::UserSupplied,
            },
            DeltaTModel::Constant(v) => DeltaT {
                seconds: *v,
                regime: DeltaTRegime::UserSupplied,
            },
        })
    }

    /// ΔT at the TT date `tt`, applying `policy` to extrapolated values.
    ///
    /// # Errors
    ///
    /// As [`DeltaTModel::eval`], and [`TimeError::DeltaTExtrapolated`] for
    /// an extrapolated value under [`DeltaTPolicy::Strict`].
    pub fn eval_with_policy(
        &self,
        tt: JulianDate,
        policy: DeltaTPolicy,
    ) -> Result<DeltaT, TimeError> {
        let dt = self.eval(tt)?;
        if dt.regime == DeltaTRegime::Extrapolated && policy == DeltaTPolicy::Strict {
            return Err(TimeError::DeltaTExtrapolated {
                year: julian_epoch(tt),
                model: self.name(),
            });
        }
        Ok(dt)
    }
}

/// The Julian epoch of a TT date: 2000.0 + (JD − 2451545.0) / 365.25.
#[must_use]
pub fn julian_epoch(tt: JulianDate) -> f64 {
    2000.0 + ((tt.jd1() - J2000) + tt.jd2()) / DAYS_PER_JULIAN_YEAR
}

/// Interpolation through the four points around `x` (or all points when
/// there are fewer than four). `xs` must increase and cover `x`.
fn lagrange(xs: &[f64], ys: &[f64], x: f64) -> f64 {
    let n = xs.len();
    let k = n.min(4);
    let i = xs
        .partition_point(|&v| v < x)
        .saturating_sub(k / 2)
        .min(n - k);
    let mut sum = 0.0;
    for a in i..i + k {
        let mut w = 1.0;
        for b in i..i + k {
            if a != b {
                w *= (x - xs[b]) / (xs[a] - xs[b]);
            }
        }
        sum += w * ys[a];
    }
    sum
}

/// The TT date (MJD) of a sample taken at 0h UT on `mjd`.
fn sample_tt(samples: &[(f64, f64)], i: usize) -> f64 {
    let (mjd, dt) = samples[i];
    mjd + dt / SECONDS_PER_DAY
}

/// 4-point Lagrange interpolation of `samples` at the TT date `x` (MJD),
/// which must lie within them.
fn interpolate(samples: &[(f64, f64)], x: f64) -> f64 {
    let n = samples.len();
    // First sample at or after x (binary search; samples increase).
    let (mut i, mut hi) = (0, n);
    while i < hi {
        let mid = i + (hi - i) / 2;
        if sample_tt(samples, mid) < x {
            i = mid + 1;
        } else {
            hi = mid;
        }
    }
    let lo = i.saturating_sub(2).min(n - 4);
    let xs: [f64; 4] = std::array::from_fn(|k| sample_tt(samples, lo + k));
    let ys: [f64; 4] = std::array::from_fn(|k| samples[lo + k].1);
    lagrange(&xs, &ys, x)
}

fn spline(year: f64) -> f64 {
    let i = SPLINE
        .partition_point(|r| r[0] <= year)
        .clamp(1, SPLINE.len())
        - 1;
    let [k0, k1, a0, a1, a2, a3] = SPLINE[i];
    let t = (year - k0) / (k1 - k0);
    a0 + t * (a1 + t * (a2 + t * a3))
}

/// Stephenson et al. (2016), eq. 4.1.
fn smh_parabola(year: f64) -> f64 {
    let tau = (year - 1825.0) / 100.0;
    -320.0 + 32.5 * tau * tau
}

fn builtin(tt: JulianDate, year: f64) -> DeltaT {
    let x = (tt.jd1() - MJD_ZERO) + tt.jd2();
    let n = SAMPLES.len();
    let (first, last) = (sample_tt(&SAMPLES, 0), sample_tt(&SAMPLES, n - 1));
    if x > last {
        let u = (x - last) / DAYS_PER_JULIAN_YEAR;
        let seconds = SAMPLES[n - 1].1 + CONTINUATION_SLOPE * u + 0.00325 * u * u;
        return DeltaT {
            seconds,
            regime: DeltaTRegime::Extrapolated,
        };
    }
    if x >= first {
        let seconds = interpolate(&SAMPLES, x);
        let regime = if x <= LAST_OBSERVED_MJD + seconds / SECONDS_PER_DAY {
            DeltaTRegime::Observed
        } else {
            DeltaTRegime::Predicted
        };
        return DeltaT { seconds, regime };
    }
    let observed_from = sample_tt(&HALF_YEARLY, HALF_YEARLY_OBSERVED_FROM);
    if x >= observed_from {
        return DeltaT {
            seconds: interpolate(&HALF_YEARLY, x),
            regime: DeltaTRegime::Observed,
        };
    }
    let blend_from = sample_tt(&HALF_YEARLY, 0);
    if x >= blend_from {
        let w = (x - blend_from) / (observed_from - blend_from);
        return DeltaT {
            seconds: (1.0 - w) * spline(year) + w * interpolate(&HALF_YEARLY, x),
            regime: DeltaTRegime::Reconstructed,
        };
    }
    let spline_start = SPLINE[0][0];
    if year < spline_start {
        let offset = spline(spline_start) - smh_parabola(spline_start);
        return DeltaT {
            seconds: smh_parabola(year) + offset,
            regime: DeltaTRegime::Extrapolated,
        };
    }
    DeltaT {
        seconds: spline(year),
        regime: DeltaTRegime::Reconstructed,
    }
}

/// Espenak & Meeus (2006), with `y` the Julian epoch.
fn espenak_meeus(y: f64) -> DeltaT {
    let long_term = |y: f64| {
        let u = (y - 1820.0) / 100.0;
        -20.0 + 32.0 * u * u
    };
    let poly = |t: f64, c: &[f64]| c.iter().rev().fold(0.0, |acc, &k| acc * t + k);
    let (seconds, regime) = if y < -500.0 {
        (long_term(y), DeltaTRegime::Extrapolated)
    } else if y < 500.0 {
        let c = [
            10583.6,
            -1014.41,
            33.78311,
            -5.952053,
            -0.1798452,
            0.022174192,
            0.0090316521,
        ];
        (poly(y / 100.0, &c), DeltaTRegime::Reconstructed)
    } else if y < 1600.0 {
        let c = [
            1574.2,
            -556.01,
            71.23472,
            0.319781,
            -0.8503463,
            -0.005050998,
            0.0083572073,
        ];
        (poly((y - 1000.0) / 100.0, &c), DeltaTRegime::Reconstructed)
    } else if y < 1700.0 {
        let t = y - 1600.0;
        (
            120.0 - 0.9808 * t - 0.01532 * t * t + t * t * t / 7129.0,
            DeltaTRegime::Reconstructed,
        )
    } else if y < 1800.0 {
        let t = y - 1700.0;
        let c = [8.83, 0.1603, -0.0059285, 0.00013336, -1.0 / 1174000.0];
        (poly(t, &c), DeltaTRegime::Reconstructed)
    } else if y < 1860.0 {
        let c = [
            13.72,
            -0.332447,
            0.0068612,
            0.0041116,
            -0.00037436,
            0.0000121272,
            -0.0000001699,
            0.000000000875,
        ];
        (poly(y - 1800.0, &c), DeltaTRegime::Reconstructed)
    } else if y < 1900.0 {
        let c = [
            7.62,
            0.5737,
            -0.251754,
            0.01680668,
            -0.0004473624,
            1.0 / 233174.0,
        ];
        (poly(y - 1860.0, &c), DeltaTRegime::Reconstructed)
    } else if y < 1920.0 {
        let c = [-2.79, 1.494119, -0.0598939, 0.0061966, -0.000197];
        (poly(y - 1900.0, &c), DeltaTRegime::Reconstructed)
    } else if y < 1941.0 {
        let c = [21.20, 0.84493, -0.076100, 0.0020936];
        (poly(y - 1920.0, &c), DeltaTRegime::Reconstructed)
    } else if y < 1961.0 {
        let c = [29.07, 0.407, -1.0 / 233.0, 1.0 / 2547.0];
        (poly(y - 1950.0, &c), DeltaTRegime::Reconstructed)
    } else if y < 1986.0 {
        let c = [45.45, 1.067, -1.0 / 260.0, -1.0 / 718.0];
        (poly(y - 1975.0, &c), DeltaTRegime::Reconstructed)
    } else if y < 2005.0 {
        let c = [
            63.86,
            0.3345,
            -0.060374,
            0.0017275,
            0.000651814,
            0.00002373599,
        ];
        (poly(y - 2000.0, &c), DeltaTRegime::Reconstructed)
    } else if y < 2050.0 {
        let c = [62.92, 0.32217, 0.005589];
        (poly(y - 2000.0, &c), DeltaTRegime::Extrapolated)
    } else if y < 2150.0 {
        (
            long_term(y) - 0.5628 * (2150.0 - y),
            DeltaTRegime::Extrapolated,
        )
    } else {
        (long_term(y), DeltaTRegime::Extrapolated)
    };
    DeltaT { seconds, regime }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tt_at_year(year: f64) -> JulianDate {
        JulianDate::new(J2000, (year - 2000.0) * DAYS_PER_JULIAN_YEAR).unwrap()
    }

    fn at(year: f64) -> DeltaT {
        DeltaTModel::Builtin.eval(tt_at_year(year)).unwrap()
    }

    #[test]
    fn spline_knots() {
        // Table S15: ΔT at each knot is a_0 of the row starting there.
        for row in &SPLINE[..SPLINE.len() - 1] {
            let year = row[0];
            if year < 1954.0 {
                let dt = at(year);
                assert!((dt.seconds - row[2]).abs() < 1e-9, "{year}: {}", dt.seconds);
                assert_eq!(dt.regime, DeltaTRegime::Reconstructed);
            }
        }
        // Continuity of the spline at the knots, within the coefficient
        // rounding (0.0005 s per coefficient).
        for w in SPLINE.windows(2) {
            let end = w[0][2] + w[0][3] + w[0][4] + w[0][5];
            assert!((end - w[1][2]).abs() < 0.003, "knot {}", w[1][0]);
        }
    }

    #[test]
    fn observed_values() {
        // The samples themselves are reproduced exactly (up to rounding).
        for &i in &[0, 1, 2, 1000, 3000, SAMPLES.len() - 1] {
            let x = sample_tt(&SAMPLES, i);
            let tt = JulianDate::new(MJD_ZERO, x).unwrap();
            let dt = DeltaTModel::Builtin.eval(tt).unwrap();
            assert!((dt.seconds - SAMPLES[i].1).abs() < 1e-9, "sample {i}");
        }
        // 2000-01-01: ΔT = 63.83 s (UT1 - UTC = 0.3554 s, TAI - UTC = 32 s).
        let dt = at(2000.0);
        assert!((dt.seconds - 63.829).abs() < 0.001, "{}", dt.seconds);
        assert_eq!(dt.regime, DeltaTRegime::Observed);
        // The USNO half-yearly values from 1955.0 are reproduced too.
        for (i, &(_, value)) in HALF_YEARLY
            .iter()
            .enumerate()
            .skip(HALF_YEARLY_OBSERVED_FROM)
        {
            let tt = JulianDate::new(MJD_ZERO, sample_tt(&HALF_YEARLY, i)).unwrap();
            let dt = DeltaTModel::Builtin.eval(tt).unwrap();
            assert!((dt.seconds - value).abs() < 1e-9, "half-year {i}");
            assert_eq!(dt.regime, DeltaTRegime::Observed);
        }
        // The half-yearly values end on the first 5-day sample.
        assert_eq!(HALF_YEARLY[HALF_YEARLY.len() - 1], SAMPLES[0]);
    }

    #[test]
    fn regimes_and_continuity() {
        assert_eq!(at(-1000.0).regime, DeltaTRegime::Extrapolated);
        assert_eq!(at(1500.0).regime, DeltaTRegime::Reconstructed);
        assert_eq!(at(1953.9).regime, DeltaTRegime::Reconstructed);
        assert_eq!(at(1954.5).regime, DeltaTRegime::Reconstructed);
        assert_eq!(at(1955.1).regime, DeltaTRegime::Observed);
        assert_eq!(at(1958.0).regime, DeltaTRegime::Observed);
        assert_eq!(at(1972.5).regime, DeltaTRegime::Observed);
        let last_obs = JulianDate::new(MJD_ZERO, LAST_OBSERVED_MJD).unwrap();
        assert_eq!(
            DeltaTModel::Builtin.eval(last_obs).unwrap().regime,
            DeltaTRegime::Observed
        );
        let pred = last_obs.add_days(30.0).unwrap();
        assert_eq!(
            DeltaTModel::Builtin.eval(pred).unwrap().regime,
            DeltaTRegime::Predicted
        );
        assert_eq!(at(2100.0).regime, DeltaTRegime::Extrapolated);

        // No jumps at the joins: −720, the blend's ends (1954.0, 1955.0),
        // 1962-01-01, the end of C04 (to finals2000A, inside the samples),
        // the last sample.
        let n = SAMPLES.len();
        let epoch = |x: f64| julian_epoch(JulianDate::new(MJD_ZERO, x).unwrap());
        let joins = [
            -720.0,
            epoch(sample_tt(&HALF_YEARLY, 0)),
            epoch(sample_tt(&HALF_YEARLY, HALF_YEARLY_OBSERVED_FROM)),
            epoch(sample_tt(&SAMPLES, 0)),
            epoch(C04_LAST_MJD + 1.0),
            epoch(sample_tt(&SAMPLES, n - 1)),
        ];
        for y in joins {
            let eps = 1e-6; // years: 30 s
            let jump = at(y + eps).seconds - at(y - eps).seconds;
            assert!(jump.abs() < 1e-3, "jump {jump} s at {y}");
        }
    }

    #[test]
    fn policy() {
        let tt = tt_at_year(2200.0);
        let err = DeltaTModel::Builtin
            .eval_with_policy(tt, DeltaTPolicy::Strict)
            .unwrap_err();
        assert!(matches!(err, TimeError::DeltaTExtrapolated { .. }));
        assert!(err.to_string().contains("ephetron-"), "{err}");
        let dt = DeltaTModel::Builtin
            .eval_with_policy(tt, DeltaTPolicy::AllowExtrapolation)
            .unwrap();
        assert_eq!(dt.regime, DeltaTRegime::Extrapolated);
        assert!(dt.seconds > 69.0 && dt.seconds < 200.0, "{}", dt.seconds);
    }

    #[test]
    fn espenak_meeus_values() {
        // Values from the polynomials' own definitions (NASA page): at the
        // reference epochs of each segment ΔT equals its constant term.
        let em = |y: f64| {
            DeltaTModel::EspenakMeeus2006
                .eval(tt_at_year(y))
                .unwrap()
                .seconds
        };
        for (y, v) in [
            (0.0, 10583.6),
            (1000.0, 1574.2),
            (1600.0, 120.0),
            (1700.0, 8.83),
            (1800.0, 13.72),
            (1860.0, 7.62),
            (1900.0, -2.79),
            (1920.0, 21.20),
            (1950.0, 29.07),
            (1975.0, 45.45),
            (2000.0, 63.86),
        ] {
            assert!((em(y) - v).abs() < 1e-9, "{y}: {}", em(y));
        }
        // At −500 the long-term formula gives −20 + 32 ((−500 − 1820)/100)²
        // = 17203.68; the next polynomial fits its table within 4 s.
        assert!((em(-500.0 - 1e-9) - 17203.68).abs() < 1e-6);
        assert!((em(-500.0) - 17203.68).abs() < 4.0, "{}", em(-500.0));
        assert_eq!(
            DeltaTModel::EspenakMeeus2006
                .eval(tt_at_year(2010.0))
                .unwrap()
                .regime,
            DeltaTRegime::Extrapolated
        );
    }

    #[test]
    fn user_tables() {
        let t = DeltaTTable::new(
            vec![2000.0, 2010.0, 2020.0],
            vec![64.0, 66.0, 69.0],
            "mine".into(),
        )
        .unwrap();
        let m = DeltaTModel::Table(Arc::new(t));
        let dt = m.eval(tt_at_year(2010.0)).unwrap();
        assert!((dt.seconds - 66.0).abs() < 1e-12);
        assert_eq!(dt.regime, DeltaTRegime::UserSupplied);
        assert!(matches!(
            m.eval(tt_at_year(2021.0)),
            Err(TimeError::DeltaTOutOfTable { .. })
        ));
        assert!(DeltaTTable::new(vec![1.0, 1.0], vec![0.0, 0.0], String::new()).is_err());
        assert!(DeltaTTable::new(vec![1.0], vec![0.0], String::new()).is_err());
        let c = DeltaTModel::Constant(70.0)
            .eval(tt_at_year(3000.0))
            .unwrap();
        assert_eq!((c.seconds, c.regime), (70.0, DeltaTRegime::UserSupplied));
    }
}
