//! Native results for test/native.test.mjs, which recomputes them through
//! the npm package and checks that WebAssembly agrees with the native core
//! within the cross-platform tolerance (docs/accuracy.md).
//!
//! Usage: `cargo run --release -p ephetron-wasm --example native_reference
//! -- DE440S OUTPUT.json`. npm test runs it (test/native.test.mjs).

use std::fmt::Write as _;
use std::sync::Arc;

use ephetron::ayanamsa::Ayanamsa;
use ephetron::time::tdb::tdb_minus_tt;
use ephetron::time::{Calendar, CalendarDate, DeltaTPolicy, JulianDate};
use ephetron::{
    Body, Center, Corrections, Ephemeris, Frame, HouseSystem, LunarPoint, NutationModel, Observer,
    RiseSetOptions, Scale, Spk, Star, Time, TimeScales,
};

/// JSON for a list of numbers (NaN as null).
fn nums(xs: &[f64]) -> String {
    let parts: Vec<String> = xs
        .iter()
        .map(|x| {
            if x.is_finite() {
                format!("{x:?}")
            } else {
                "null".to_owned()
            }
        })
        .collect();
    format!("[{}]", parts.join(","))
}

struct Out {
    json: String,
    first: bool,
}

impl Out {
    /// One case: what to compute (`args`, a JSON object body) and the
    /// native results by name.
    fn case(&mut self, kind: &str, args: &str, results: &[(&str, Vec<f64>)]) {
        let res: Vec<String> = results
            .iter()
            .map(|(k, v)| format!("\"{k}\":{}", nums(v)))
            .collect();
        let sep = if self.first { "" } else { ",\n" };
        self.first = false;
        let _ = write!(
            self.json,
            "{sep}{{\"kind\":\"{kind}\",{args},\"out\":{{{}}}}}",
            res.join(",")
        );
    }
}

fn tt(jd: f64) -> Time {
    Time::new(Scale::Tt, JulianDate::new(jd, 0.0).unwrap())
}

// One list of cases, read top to bottom.
#[allow(clippy::too_many_lines)]
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [kernel, output] = &args[..] else {
        eprintln!("usage: native_reference DE440S OUTPUT.json");
        std::process::exit(2);
    };
    let spk = Arc::new(Spk::open(kernel).unwrap());
    // Extrapolated ΔT allowed: the instants run to 2100 (the JavaScript
    // side uses `deltaTExtrapolation: true`).
    let eph = Ephemeris::new(
        vec![spk],
        TimeScales::new().with_delta_t_policy(DeltaTPolicy::AllowExtrapolation),
    );
    let ts = eph.time_scales();
    let mut out = Out {
        json: String::new(),
        first: true,
    };

    // 25 TT instants across 1900-2100 at odd times of day.
    let jds: Vec<f64> = (0..25)
        .map(|k| 2_415_021.5 + f64::from(k) * 2_922.25 + 0.123_456_789 * f64::from(k % 7))
        .collect();
    let times: Vec<Time> = jds.iter().map(|&j| tt(j)).collect();
    let tjson = |extra: &str| {
        let jd1: Vec<f64> = times.iter().map(|t| t.jd.jd1()).collect();
        let jd2: Vec<f64> = times.iter().map(|t| t.jd.jd2()).collect();
        format!("\"jd1\":{},\"jd2\":{}{extra}", nums(&jd1), nums(&jd2))
    };

    let corrections = [
        ("apparent", Corrections::APPARENT),
        ("astrometric", Corrections::ASTROMETRIC),
        ("geometric", Corrections::GEOMETRIC),
    ];
    for body in Body::ALL {
        for frame in Frame::ALL {
            for (cname, corr) in corrections {
                let p: Vec<_> = times
                    .iter()
                    .map(|&t| eph.position(body, t, corr, frame).unwrap())
                    .collect();
                out.case(
                    "position",
                    &tjson(&format!(
                        ",\"body\":\"{body}\",\"frame\":\"{}\",\"corrections\":\"{cname}\"",
                        frame.name()
                    )),
                    &position_results(&p),
                );
            }
        }
    }

    // The other centres, and the J2000 frames.
    let site = Observer {
        latitude: 0.9,
        longitude: -1.2,
        height: 350.0,
    };
    let centers = [
        ("geocentric", Center::Geocentric),
        ("topocentric", Center::Topocentric(site)),
        ("heliocentric", Center::Heliocentric),
        ("barycentric", Center::Barycentric),
    ];
    for (name, center) in centers {
        for body in Body::ALL.into_iter().chain([Body::Earth]) {
            let at_center = match center {
                Center::Heliocentric => body == Body::Sun,
                Center::Barycentric => false,
                _ => body == Body::Earth,
            };
            if at_center {
                continue;
            }
            for frame in Frame::J2000.into_iter().chain([Frame::TrueEclipticOfDate]) {
                let p: Vec<_> = times
                    .iter()
                    .map(|&t| {
                        eph.position_from(body, t, &center, Corrections::APPARENT, frame)
                            .unwrap()
                    })
                    .collect();
                out.case(
                    "positionFrom",
                    &tjson(&format!(
                        ",\"body\":\"{body}\",\"frame\":\"{}\",\"center\":\"{name}\",\
                         \"latitude\":{},\"longitude\":{},\"height\":{}",
                        frame.name(),
                        site.latitude,
                        site.longitude,
                        site.height
                    )),
                    &position_results(&p),
                );
            }
        }
    }

    let spica = Star::spica();
    for frame in Frame::ALL {
        let p: Vec<_> = times
            .iter()
            .map(|&t| {
                eph.star_position(&spica, t, Corrections::APPARENT, frame)
                    .unwrap()
            })
            .collect();
        out.case(
            "star",
            &tjson(&format!(",\"frame\":\"{}\"", frame.name())),
            &position_results(&p),
        );
    }

    for point in LunarPoint::ALL {
        for frame in [Frame::MeanEclipticOfDate, Frame::TrueEclipticOfDate] {
            let p: Vec<_> = times
                .iter()
                .map(|&t| eph.lunar_point(point, t, frame).unwrap())
                .collect();
            out.case(
                "lunarPoint",
                &tjson(&format!(
                    ",\"point\":\"{}\",\"frame\":\"{}\"",
                    point.name(),
                    frame.name()
                )),
                &position_results(&p),
            );
        }
    }

    for name in Ayanamsa::NAMES {
        let ay = Ayanamsa::from_name(name).unwrap();
        let v: Vec<_> = times
            .iter()
            .map(|&t| eph.ayanamsa(&ay, t).unwrap())
            .collect();
        out.case(
            "ayanamsa",
            &tjson(&format!(",\"name\":\"{name}\"")),
            &[
                ("mean", v.iter().map(|x| x.mean).collect()),
                ("trueEquinox", v.iter().map(|x| x.true_equinox).collect()),
            ],
        );
    }

    // Houses at five latitudes, every system.
    for system in HouseSystem::ALL {
        for lat_deg in [-60.0_f64, -23.5, 0.0, 28.61, 51.48] {
            let observer = Observer {
                latitude: lat_deg.to_radians(),
                longitude: 77.21_f64.to_radians(),
                height: 0.0,
            };
            let h: Vec<_> = times
                .iter()
                .map(|&t| eph.houses(t, &observer, system).unwrap())
                .collect();
            let mut results = vec![
                ("ascendant", h.iter().map(|x| x.ascendant).collect()),
                ("midheaven", h.iter().map(|x| x.midheaven).collect()),
                ("armc", h.iter().map(|x| x.armc).collect()),
                ("vertex", h.iter().map(|x| x.vertex).collect()),
            ];
            results.push(("cusps", h.iter().flat_map(|x| x.cusps).collect()));
            out.case(
                "houses",
                &tjson(&format!(
                    ",\"system\":\"{}\",\"latitude\":{:?},\"longitude\":{:?}",
                    system.name(),
                    observer.latitude,
                    observer.longitude
                )),
                &results,
            );
        }
    }

    let sites = [(51.4779, -0.0015), (-33.86, 151.21), (60.0, 25.0)];
    for body in [Body::Sun, Body::Moon, Body::Venus] {
        for (lat, lon) in sites {
            let observer = Observer {
                latitude: f64::to_radians(lat),
                longitude: f64::to_radians(lon),
                height: 120.0,
            };
            let h: Vec<_> = times
                .iter()
                .map(|&t| {
                    eph.horizontal(body, t, &observer, Corrections::APPARENT)
                        .unwrap()
                })
                .collect();
            out.case(
                "horizontal",
                &tjson(&format!(
                    ",\"body\":\"{body}\",\"latitude\":{:?},\"longitude\":{:?},\"height\":120",
                    observer.latitude, observer.longitude
                )),
                &[
                    ("azimuth", h.iter().map(|x| x.azimuth).collect()),
                    ("altitude", h.iter().map(|x| x.altitude).collect()),
                    ("distance", h.iter().map(|x| x.distance).collect()),
                ],
            );
            // Rise, transit and set on four days of 2024 (UTC).
            for (m, d) in [(1, 15), (4, 1), (6, 21), (10, 5)] {
                let start = ts.utc(CalendarDate::new(2024, m, d), 0, 0, 0.0).unwrap();
                let r = eph
                    .rise_transit_set(body, start, &observer, &RiseSetOptions::default())
                    .unwrap();
                let ev = |t: Option<Time>| {
                    t.map_or(vec![f64::NAN, f64::NAN], |t| vec![t.jd.jd1(), t.jd.jd2()])
                };
                out.case(
                    "riseTransitSet",
                    &format!(
                        "\"body\":\"{body}\",\"latitude\":{:?},\"longitude\":{:?},\"height\":120,\"start\":[{:?},{:?}]",
                        observer.latitude,
                        observer.longitude,
                        start.jd.jd1(),
                        start.jd.jd2()
                    ),
                    &[
                        ("rise", ev(r.rise)),
                        ("transit", ev(r.transit)),
                        ("set", ev(r.set)),
                        ("lowerTransit", ev(r.lower_transit)),
                        (
                            "flags",
                            vec![
                                f64::from(u8::from(r.always_above)),
                                f64::from(u8::from(r.always_below)),
                            ],
                        ),
                    ],
                );
            }
        }
    }

    let eot: Vec<f64> = times
        .iter()
        .map(|&t| eph.equation_of_time(t).unwrap())
        .collect();
    out.case("equationOfTime", &tjson(""), &[("value", eot)]);

    // Time scales at UTC instants 1972-2025.
    let utc: Vec<Time> = (0u8..20)
        .map(|k| {
            let date = CalendarDate::new(
                1972 + i64::from(k) * 2 + i64::from(k % 2),
                1 + k % 12,
                1 + k % 28,
            );
            ts.utc(date, k % 24, 17, 12.345).unwrap()
        })
        .collect();
    let ujd1: Vec<f64> = utc.iter().map(|t| t.jd.jd1()).collect();
    let ujd2: Vec<f64> = utc.iter().map(|t| t.jd.jd2()).collect();
    let uargs = format!("\"jd1\":{},\"jd2\":{}", nums(&ujd1), nums(&ujd2));
    let angle = |f: fn(&TimeScales, Time) -> Result<f64, _>| -> Vec<f64> {
        utc.iter().map(|&t| f(ts, t).unwrap()).collect()
    };
    out.case(
        "sidereal",
        &uargs,
        &[
            ("era", angle(TimeScales::earth_rotation_angle)),
            ("gmst", angle(TimeScales::gmst)),
            ("gast", angle(TimeScales::gast)),
            ("ee", angle(TimeScales::equation_of_equinoxes)),
            (
                "deltaT",
                utc.iter()
                    .map(|&t| ts.delta_t(t).unwrap().seconds)
                    .collect(),
            ),
        ],
    );
    for to in [Scale::Tai, Scale::Tt, Scale::Tdb, Scale::Ut1] {
        let c: Vec<Time> = utc.iter().map(|&t| ts.convert(t, to).unwrap()).collect();
        out.case(
            "convert",
            &format!("{uargs},\"to\":\"{}\"", to.name()),
            &[
                ("jd1", c.iter().map(|t| t.jd.jd1()).collect()),
                ("jd2", c.iter().map(|t| t.jd.jd2()).collect()),
            ],
        );
    }

    let nut = |m: NutationModel| -> Vec<(f64, f64)> {
        times
            .iter()
            .map(|t| {
                let n = m.nutation(t.jd);
                (n.dpsi, n.deps)
            })
            .collect()
    };
    for (name, m) in [
        ("iau2000a", NutationModel::Iau2000A),
        ("iau2000b", NutationModel::Iau2000B),
    ] {
        let n = nut(m);
        out.case(
            "nutation",
            &tjson(&format!(",\"model\":\"{name}\"")),
            &[
                ("dpsi", n.iter().map(|x| x.0).collect()),
                ("deps", n.iter().map(|x| x.1).collect()),
            ],
        );
    }
    out.case(
        "tdbMinusTt",
        &tjson(""),
        &[(
            "value",
            times
                .iter()
                .map(|t| tdb_minus_tt(t.jd, 0.3, 1.2, 5000.0, 2000.0))
                .collect(),
        )],
    );
    let cal: Vec<f64> = times
        .iter()
        .flat_map(|t| {
            let (d, s) = Calendar::default().from_julian_date(t.jd).unwrap();
            #[allow(clippy::cast_precision_loss)]
            [d.year as f64, f64::from(d.month), f64::from(d.day), s]
        })
        .collect();
    out.case("calendar", &tjson(""), &[("dateAndSeconds", cal)]);

    let json = format!(
        "{{\"version\":\"{}\",\"cases\":[\n{}\n]}}\n",
        ephetron::VERSION,
        out.json
    );
    std::fs::write(output, json).unwrap();
}

fn position_results(p: &[ephetron::Position]) -> Vec<(&'static str, Vec<f64>)> {
    vec![
        ("longitude", p.iter().map(|x| x.longitude).collect()),
        ("latitude", p.iter().map(|x| x.latitude).collect()),
        ("distance", p.iter().map(|x| x.distance).collect()),
        (
            "longitudeSpeed",
            p.iter().map(|x| x.longitude_speed).collect(),
        ),
        (
            "latitudeSpeed",
            p.iter().map(|x| x.latitude_speed).collect(),
        ),
        (
            "distanceSpeed",
            p.iter().map(|x| x.distance_speed).collect(),
        ),
    ]
}
