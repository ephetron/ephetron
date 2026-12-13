//! The measured-ΔT fixture (`fixtures/delta_t/measured.csv`, written by
//! `tools/build_delta_t.py`): the built-in ΔT against IERS EOP 20 C04
//! (every 30 days from 1962, within 5 ms) and the USNO half-yearly values
//! (1955.0 to 1961.5, within 0.02 s). The Python and JavaScript tests read
//! the same file.
//!
//! The fixture lives in the repository, not in the published crate; the
//! test is skipped where it is absent.

use std::path::Path;

use ephetron::time::{DeltaTModel, DeltaTRegime, JulianDate};

const MJD_ZERO: f64 = 2_400_000.5;

#[test]
fn delta_t_matches_the_measured_values() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/delta_t/measured.csv");
    let Ok(text) = std::fs::read_to_string(&path) else {
        eprintln!("skipped: {} not found", path.display());
        return;
    };
    let (mut usno, mut c04) = (0, 0);
    for line in text.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        assert_eq!(f.len(), 5, "{line}");
        let [mjd_tt, measured, tol] = [f[2], f[3], f[4]].map(|s| s.parse::<f64>().unwrap());
        let tt = JulianDate::new(MJD_ZERO, mjd_tt).unwrap();
        let dt = DeltaTModel::Builtin.eval(tt).unwrap();
        assert!(
            (dt.seconds - measured).abs() <= tol,
            "{line}: {}",
            dt.seconds
        );
        assert!(
            matches!(dt.regime, DeltaTRegime::Observed | DeltaTRegime::Predicted),
            "{line}: {:?}",
            dt.regime
        );
        match f[0] {
            "usno" => usno += 1,
            "c04" => c04 += 1,
            s => panic!("unknown source {s}"),
        }
    }
    assert_eq!(usno, 14);
    assert!(c04 > 780, "{c04}");
}
