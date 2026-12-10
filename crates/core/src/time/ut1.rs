//! UT1: Universal Time, the Earth's rotation angle expressed as time.
//!
//! Derived from ERFA (BSD-3-Clause; see LICENSE-ERFA) routines `eraUtcut1`,
//! `eraUt1utc`, `eraTaiut1`, `eraUt1tai`, `eraTtut1` and `eraUt1tt`.
//!
//! UT1 is not a uniform scale: it follows the Earth's rotation. It comes
//! either from ΔT = TT − UT1 (a [`DeltaTModel`]), or from UT1 − UTC
//! ("DUT1") as published by the IERS (IERS Conventions 2010, ch. 5), given
//! as a constant or as a table of daily values.

use std::sync::Arc;

use super::TimeError;
use super::delta_t::DeltaTModel;
use super::julian::SECONDS_PER_DAY;
use super::leap::LeapSecondTable;

/// Where UT1 comes from.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Ut1Source {
    /// UT1 = TT − ΔT.
    DeltaT(DeltaTModel),
    /// UT1 = UTC + a constant UT1 − UTC, in seconds.
    ///
    /// The value is applied exactly as given, in both directions, also
    /// next to a leap second (where the real UT1 − UTC jumps by 1 s). ERFA's
    /// `eraUt1utc` instead treats a value given for up to about three days
    /// after a leap second as the pre-leap value; this library does not
    /// guess. Use an [`EopTable`] for dates that span a leap second.
    Dut1(f64),
    /// UT1 = UTC + UT1 − UTC interpolated from a table.
    Eop(Arc<EopTable>),
}

impl Default for Ut1Source {
    fn default() -> Self {
        Ut1Source::DeltaT(DeltaTModel::Builtin)
    }
}

impl Ut1Source {
    /// A one-line description.
    #[must_use]
    pub fn describe(&self) -> String {
        match self {
            Ut1Source::DeltaT(m) => format!("TT - ΔT, ΔT model {}", m.describe()),
            Ut1Source::Dut1(v) => format!("UTC + constant UT1-UTC {v} s"),
            Ut1Source::Eop(t) => format!(
                "UTC + UT1-UTC from table {:?} (MJD {} to {})",
                t.name,
                t.mjd[0],
                t.mjd[t.mjd.len() - 1]
            ),
        }
    }
}

/// A table of UT1 − UTC at 0h UTC on given days, for example from the IERS
/// EOP C04 series or Bulletin A.
///
/// It is interpolated in UT1 − TAI, which unlike UT1 − UTC has no jumps at
/// leap seconds, with 4-point Lagrange polynomials (linearly when there are
/// fewer than four points), as the IERS recommends for daily values.
/// Interpolation does not restore the tidal variations shorter than a few
/// days (up to about 0.1 ms); see IERS Conventions 2010, §5.5.3.
#[derive(Debug, Clone, PartialEq)]
pub struct EopTable {
    mjd: Vec<f64>,
    dut1: Vec<f64>,
    name: String,
}

impl EopTable {
    /// A table of UT1 − UTC (`dut1`, seconds) at UTC dates `mjd`.
    ///
    /// # Errors
    ///
    /// [`TimeError::InvalidInput`] unless there are at least two points, the
    /// lengths match, all values are finite, the dates increase and none is
    /// before 1960 (when UTC began).
    pub fn new(mjd: Vec<f64>, dut1: Vec<f64>, name: String) -> Result<Self, TimeError> {
        let bad = |msg: &str| TimeError::InvalidInput(format!("EOP table: {msg}"));
        if mjd.len() != dut1.len() {
            return Err(bad("dates and values differ in length"));
        }
        if mjd.len() < 2 {
            return Err(bad("needs at least two points"));
        }
        if mjd.iter().chain(&dut1).any(|v| !v.is_finite()) {
            return Err(bad("values must be finite"));
        }
        if mjd.windows(2).any(|w| w[1] <= w[0]) {
            return Err(bad("dates must increase"));
        }
        #[allow(clippy::cast_precision_loss)]
        if mjd[0] < super::leap::UTC_START_MJD as f64 {
            return Err(bad("dates must not be before 1960-01-01 (MJD 36934)"));
        }
        Ok(EopTable { mjd, dut1, name })
    }

    /// UT1 − TAI in seconds at `tai_mjd` (TAI, as an MJD).
    pub(crate) fn ut1_minus_tai(
        &self,
        tai_mjd: f64,
        leap: &LeapSecondTable,
    ) -> Result<f64, TimeError> {
        // Table nodes in TAI: the UTC date plus TAI − UTC.
        let node = |i: usize| {
            let dat = leap.offset_at_mjd(self.mjd[i]);
            (self.mjd[i] + dat / SECONDS_PER_DAY, self.dut1[i] - dat)
        };
        let n = self.mjd.len();
        let (first, last) = (node(0).0, node(n - 1).0);
        if !(first..=last).contains(&tai_mjd) {
            return Err(TimeError::EopOutOfTable {
                mjd: tai_mjd,
                first,
                last,
            });
        }
        let k = n.min(4);
        let i = self
            .mjd
            .partition_point(|&m| m < tai_mjd)
            .saturating_sub(k / 2)
            .min(n - k);
        let pts: Vec<(f64, f64)> = (i..i + k).map(node).collect();
        let mut sum = 0.0;
        for (a, &(xa, ya)) in pts.iter().enumerate() {
            let mut w = 1.0;
            for (b, &(xb, _)) in pts.iter().enumerate() {
                if a != b {
                    w *= (tai_mjd - xb) / (xa - xb);
                }
            }
            sum += w * ya;
        }
        Ok(sum)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interpolates_across_a_leap_second() {
        // UT1 − UTC jumps by +1 s at the 2017-01-01 leap second; UT1 − TAI
        // does not, so interpolation is smooth.
        let leap = LeapSecondTable::builtin();
        let t = EopTable::new(
            vec![57_752.0, 57_753.0, 57_754.0, 57_755.0],
            vec![-0.40, -0.41, 0.58, 0.57],
            "test".into(),
        )
        .unwrap();
        // Nodes in UT1 − TAI: -36.40, -36.41, -36.42, -36.43.
        let mid = 57_753.5 + 36.0 / 86_400.0;
        let v = t.ut1_minus_tai(mid, &leap).unwrap();
        assert!((v - -36.415).abs() < 1e-6, "{v}");
        assert!(matches!(
            t.ut1_minus_tai(57_751.0, &leap),
            Err(TimeError::EopOutOfTable { .. })
        ));
        assert!(EopTable::new(vec![30_000.0, 30_001.0], vec![0.0, 0.0], String::new()).is_err());
        assert!(EopTable::new(vec![60_000.0, 60_000.0], vec![0.0, 0.0], String::new()).is_err());
    }
}
