//! A DE440s subset gives the same results as DE440s wherever it has data.
//!
//! Needs DE440s (see `ephetron::doc_kernel`); skipped without it, except in
//! CI, where `EPHETRON_REQUIRE_KERNELS=1` makes a missing kernel fail.

use std::sync::Arc;

use ephetron::time::JulianDate;
use ephetron::{Body, Corrections, Ephemeris, Frame, Scale, Spk, SpkError, Time, TimeScales};

/// 1900-01-01 and 2100-01-01 0h TDB, seconds past J2000.
const START_ET: f64 = (2_415_020.5 - 2_451_545.0) * 86_400.0;
const END_ET: f64 = (2_488_069.5 - 2_451_545.0) * 86_400.0;

/// The bodies `Ephemeris` reads for the Sun, Moon and planets (Mercury and
/// Venus are 199 and 299, chained through 1 and 2), and the Earth.
const WEB_BODIES: [i32; 12] = [10, 301, 199, 299, 4, 5, 6, 7, 8, 9, 399, 3];

fn kernels() -> Option<(Spk, Spk)> {
    let full = Spk::open(ephetron::doc_kernel()?).unwrap();
    let sub = Spk::from_bytes(full.subset(Some(&WEB_BODIES), START_ET, END_ET).unwrap()).unwrap();
    Some((full, sub))
}

#[test]
fn subset_states_equal_the_full_kernel() {
    let Some((full, sub)) = kernels() else { return };
    // All 14 segments of DE440s are needed; only the span is cut.
    assert_eq!(sub.segments().len(), 14);
    for s in sub.segments() {
        assert_eq!((s.start_et(), s.end_et()), (START_ET, END_ET));
        // Every 0h TDB in the span: DE records start at whole days from
        // the kernel's start (also 0h), so this hits every record
        // boundary; plus a scan at a step that falls inside records at many
        // phases.
        let day0 = full
            .segments()
            .iter()
            .find(|f| f.target() == s.target())
            .unwrap()
            .start_et();
        let first_day = ((START_ET - day0) / 86_400.0).ceil();
        let mut ets: Vec<f64> = Vec::new();
        let mut k = first_day;
        while day0 + k * 86_400.0 <= END_ET {
            ets.push(day0 + k * 86_400.0);
            k += 1.0;
        }
        let mut et = START_ET;
        while et <= END_ET {
            ets.push(et);
            et += 86_400.0 * 7.000_123;
        }
        ets.push(END_ET);
        for et in ets {
            assert_eq!(
                full.state(s.target(), s.center(), et),
                sub.state(s.target(), s.center(), et),
                "target {} at {et}",
                s.target()
            );
        }
    }
    assert!(matches!(
        sub.state(301, 3, START_ET - 1.0),
        Err(SpkError::OutOfRange { .. })
    ));
}

#[test]
fn subset_positions_equal_the_full_kernel() {
    let Some((full, sub)) = kernels() else { return };
    let eph = |k: Spk| Ephemeris::new(vec![Arc::new(k)], TimeScales::new());
    let (a, b) = (eph(full), eph(sub));
    // From 1900 plus a day (light-time reaches back a few hours for
    // Pluto) to 2100 minus a day, every 101.3 days.
    let mut jd = 2_415_021.5;
    while jd < 2_488_068.5 {
        let t = Time::new(Scale::Tt, JulianDate::new(jd, 0.0).unwrap());
        for body in Body::ALL {
            for frame in [Frame::TrueEclipticOfDate, Frame::Icrf] {
                let pa = a.position(body, t, Corrections::APPARENT, frame).unwrap();
                let pb = b.position(body, t, Corrections::APPARENT, frame).unwrap();
                assert_eq!(pa, pb, "{body} at JD {jd}");
            }
        }
        jd += 101.3;
    }
}
