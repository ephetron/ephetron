//! The house regression fixture (`fixtures/regression/houses.csv`, written
//! by `tools/build_house_fixtures.py`): every system's cusps and angles on
//! a grid of sidereal times and latitudes, and where Placidus and Koch are
//! undefined. The Python and JavaScript tests read the same file.
//!
//! The fixture lives in the repository, not in the published crate; the
//! test is skipped where it is absent.

use std::path::Path;

use ephetron::houses::houses;
use ephetron::{HouseError, HouseSystem};

/// The values are this library's own; native builds reproduce them to a
/// few ulps, WebAssembly to within this.
const TOL: f64 = 1e-12;

fn diff(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(std::f64::consts::TAU);
    d.min(std::f64::consts::TAU - d)
}

#[test]
fn houses_match_the_regression_fixture() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/regression/houses.csv");
    let Ok(text) = std::fs::read_to_string(&path) else {
        eprintln!("skipped: {} not found", path.display());
        return;
    };
    let mut rows = 0;
    for line in text.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        assert_eq!(f.len(), 20, "{line}");
        let system = HouseSystem::from_name(f[0]).unwrap();
        let [armc, lat, eps] = [f[1], f[2], f[3]].map(|s| s.parse::<f64>().unwrap());
        let result = houses(armc, lat, eps, system);
        match f[4] {
            "polar" => assert!(
                matches!(result, Err(HouseError::PolarLatitude { .. })),
                "{line}: {result:?}"
            ),
            "ok" => {
                let h = result.unwrap_or_else(|e| panic!("{line}: {e}"));
                let ours = h
                    .cusps
                    .iter()
                    .chain([&h.ascendant, &h.midheaven, &h.vertex]);
                for (k, (&a, b)) in ours.zip(&f[5..]).enumerate() {
                    let b: f64 = b.parse().unwrap();
                    assert!(diff(a, b) <= TOL, "{line}: value {k}: {a} vs {b}");
                }
                assert_eq!(h.armc, armc);
            }
            s => panic!("unknown status {s}"),
        }
        rows += 1;
    }
    assert_eq!(rows, 672);
}
