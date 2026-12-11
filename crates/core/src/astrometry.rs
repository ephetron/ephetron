//! Astrometric corrections: stellar aberration, gravitational deflection of
//! light, and the space motion of stars.
//!
//! Derived from ERFA (BSD-3-Clause; see LICENSE-ERFA) routines `eraAb`,
//! `eraLd`, `eraLdsun`, `eraPmpx`, `eraPdp`, `eraPxp`, `eraPm`, `eraPn`,
//! `eraS2c` and `eraC2s`, and the constants of `erfam.h`. Numeric literals
//! are written as in ERFA, to ease comparison.
//!
//! Sources: *Explanatory Supplement to the Astronomical Almanac*, 3rd ed.
//! (Urban & Seidelmann 2013), §7.2 (light-time, deflection, aberration);
//! G. H. Kaplan et al., *Astron. J.* 97, 1197 (1989); IERS Conventions 2010,
//! ch. 11 (light deflection).
//!
//! Vectors are Cartesian, in astronomical units (positions) and units of the
//! speed of light (velocities) unless stated otherwise.

/// A Cartesian 3-vector.
pub type Vector3 = [f64; 3];

/// The astronomical unit, kilometres (IAU 2012 Resolution B2).
pub const AU_KM: f64 = 149_597_870.7;
/// The speed of light, kilometres per second.
pub const C_KM_PER_S: f64 = 299_792.458;
/// Light time for one astronomical unit, seconds (ERFA `ERFA_AULT`).
pub const AU_LIGHT_TIME_S: f64 = AU_KM / C_KM_PER_S;
/// Schwarzschild radius of the Sun, au: 2GM☉/c² (ERFA `ERFA_SRS`).
pub const SUN_SCHWARZSCHILD_RADIUS_AU: f64 = 1.97412574336e-8;

/// Scalar product.
#[must_use]
pub fn dot(a: &Vector3, b: &Vector3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Vector product `a × b`.
#[must_use]
pub fn cross(a: &Vector3, b: &Vector3) -> Vector3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Length of a vector.
#[must_use]
pub fn norm(a: &Vector3) -> f64 {
    dot(a, a).sqrt()
}

/// A vector's length and its unit vector; a zero vector gives (0, zero).
#[must_use]
pub fn unit(a: &Vector3) -> (f64, Vector3) {
    let r = norm(a);
    if r == 0.0 {
        (0.0, [0.0; 3])
    } else {
        (r, [a[0] / r, a[1] / r, a[2] / r])
    }
}

/// `a − b`.
#[must_use]
pub fn sub(a: &Vector3, b: &Vector3) -> Vector3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `a + b`.
#[must_use]
pub fn add(a: &Vector3, b: &Vector3) -> Vector3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// `s · a`.
#[must_use]
pub fn scale(s: f64, a: &Vector3) -> Vector3 {
    [s * a[0], s * a[1], s * a[2]]
}

/// Matrix × vector.
#[must_use]
pub fn rotate(m: &crate::earth::Matrix3, v: &Vector3) -> Vector3 {
    std::array::from_fn(|i| m[i][0] * v[0] + m[i][1] * v[1] + m[i][2] * v[2])
}

/// Unit vector from spherical coordinates (longitude, latitude), radians.
#[must_use]
pub fn from_spherical(lon: f64, lat: f64) -> Vector3 {
    let (sl, cl) = lon.sin_cos();
    let (sb, cb) = lat.sin_cos();
    [cl * cb, sl * cb, sb]
}

/// Spherical coordinates (longitude in [0, 2π), latitude) of a vector,
/// radians. The zero vector gives (0, 0).
#[must_use]
pub fn to_spherical(p: &Vector3) -> (f64, f64) {
    let d2 = p[0] * p[0] + p[1] * p[1];
    let lon = if d2 == 0.0 { 0.0 } else { p[1].atan2(p[0]) };
    let lat = if p[2] == 0.0 {
        0.0
    } else {
        p[2].atan2(d2.sqrt())
    };
    (crate::earth::sidereal::normalize_0_2pi(lon), lat)
}

/// Applies stellar aberration (ERFA `eraAb`): the natural direction `pnat`
/// (unit vector) seen by an observer moving with barycentric velocity `v`
/// (units of c), at distance `s` (au) from the Sun; `bm1` is
/// `sqrt(1 − |v|²)`. Includes the relativistic terms and the Sun's
/// gravitational potential, to better than 1 µas. Returns a unit vector.
#[must_use]
pub fn aberration(pnat: &Vector3, v: &Vector3, s: f64, bm1: f64) -> Vector3 {
    let pdv = dot(pnat, v);
    let w1 = 1.0 + pdv / (1.0 + bm1);
    let w2 = SUN_SCHWARZSCHILD_RADIUS_AU / s;
    let mut p = [0.0; 3];
    let mut r2 = 0.0;
    for i in 0..3 {
        let w = pnat[i] * bm1 + w1 * v[i] + w2 * (v[i] - pdv * pnat[i]);
        p[i] = w;
        r2 += w * w;
    }
    let r = r2.sqrt();
    [p[0] / r, p[1] / r, p[2] / r]
}

/// Applies the gravitational deflection of light by one body (ERFA
/// `eraLd`).
///
/// `bm` is the deflecting body's mass in solar masses; `p` the direction
/// from observer to source, `q` from the body to the source and `e` from
/// the body to the observer (unit vectors); `em` the body–observer
/// distance (au); `dlim` limits the deflection near the body's centre
/// (radians²/2, phased in when `q·(q + e)` falls below it).
#[must_use]
pub fn deflection(bm: f64, p: &Vector3, q: &Vector3, e: &Vector3, em: f64, dlim: f64) -> Vector3 {
    let qpe = add(q, e);
    let qdqpe = dot(q, &qpe);
    let w = bm * SUN_SCHWARZSCHILD_RADIUS_AU / em / qdqpe.max(dlim);
    let eq = cross(e, q);
    let peq = cross(p, &eq);
    [p[0] + w * peq[0], p[1] + w * peq[1], p[2] + w * peq[2]]
}

/// Deflection of light from a source at infinity by the Sun (ERFA
/// `eraLdsun`): `p` is the direction to the source, `e` the direction from
/// the Sun to the observer, `em` their distance (au).
#[must_use]
pub fn deflection_by_sun(p: &Vector3, e: &Vector3, em: f64) -> Vector3 {
    let em2 = (em * em).max(1.0);
    let dlim = 1e-6 / em2;
    deflection(1.0, p, p, e, em, dlim)
}

/// Days per Julian year.
const DJY: f64 = 365.25;
/// Arcseconds to radians.
const DAS2R: f64 = 4.848136811095359935899141e-6;

/// The direction of a star at a later epoch, with proper motion, radial
/// velocity and parallax (ERFA `eraPmpx`).
///
/// `ra`, `dec`: catalogue position (radians); `pm_ra`: dα/dt (radians per
/// Julian year, not multiplied by cos δ); `pm_dec`: dδ/dt (radians per
/// year); `parallax`: arcseconds; `rv`: radial velocity (km/s, positive
/// receding); `years`: Julian years since the catalogue epoch (TDB);
/// `observer`: barycentric position of the observer (au). Returns the
/// coordinate direction (unit vector) from the observer.
#[must_use]
#[allow(clippy::too_many_arguments)]
pub fn star_direction(
    ra: f64,
    dec: f64,
    pm_ra: f64,
    pm_dec: f64,
    parallax: f64,
    rv: f64,
    years: f64,
    observer: &Vector3,
) -> Vector3 {
    // km/s to au per year.
    let vf = 86400.0 * DJY / (AU_KM * 1e3) * 1e3;
    // Light time for 1 au, Julian years.
    let aulty = AU_LIGHT_TIME_S / 86400.0 / DJY;
    let (sr, cr) = ra.sin_cos();
    let (sd, cd) = dec.sin_cos();
    let mut p = [cr * cd, sr * cd, sd];
    // Proper motion time interval, including the Rømer effect.
    let dt = years + dot(&p, observer) * aulty;
    let pxr = parallax * DAS2R;
    let w = vf * rv * pxr;
    let pdz = pm_dec * p[2];
    let pm = [
        -pm_ra * p[1] - pdz * cr + w * p[0],
        pm_ra * p[0] - pdz * sr + w * p[1],
        pm_dec * cd + w * p[2],
    ];
    for i in 0..3 {
        p[i] += dt * pm[i] - pxr * observer[i];
    }
    unit(&p).1
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: &Vector3, b: &Vector3, tol: f64) {
        for i in 0..3 {
            assert!((a[i] - b[i]).abs() < tol, "{a:?} vs {b:?}");
        }
    }

    #[test]
    fn erfa_ab() {
        // ERFA t_erfa_c.c, t_ab.
        let pnat = [
            -0.76321968546737951,
            -0.60869453983060384,
            -0.21676408580639883,
        ];
        let v = [
            2.1044018893653786e-5,
            -8.9108923304429319e-5,
            -3.8633714797716569e-5,
        ];
        let p = aberration(&pnat, &v, 0.99980921395708788, 0.99999999506209258);
        close(
            &p,
            &[
                -0.7631631094219556269,
                -0.6087553082505590832,
                -0.2167926269368471279,
            ],
            1e-12,
        );
    }

    #[test]
    fn erfa_ld() {
        // ERFA t_erfa_c.c, t_ld.
        let p = deflection(
            0.00028574,
            &[-0.763276255, -0.608633767, -0.216735543],
            &[-0.763276255, -0.608633767, -0.216735543],
            &[0.76700421, 0.605629598, 0.211937094],
            8.91276983,
            3e-10,
        );
        close(
            &p,
            &[
                -0.7632762548968159627,
                -0.6086337670823762701,
                -0.2167355431320546947,
            ],
            1e-12,
        );
    }

    #[test]
    fn erfa_ldsun() {
        // ERFA t_erfa_c.c, t_ldsun.
        let p = deflection_by_sun(
            &[-0.763276255, -0.608633767, -0.216735543],
            &[-0.973644023, -0.20925523, -0.0907169552],
            0.999809214,
        );
        close(
            &p,
            &[
                -0.7632762580731413169,
                -0.6086337635262647900,
                -0.2167355419322321302,
            ],
            1e-12,
        );
    }

    #[test]
    fn erfa_pmpx() {
        // ERFA t_erfa_c.c, t_pmpx.
        let p = star_direction(
            1.234,
            0.789,
            1e-5,
            -2e-5,
            1e-2,
            10.0,
            8.75,
            &[0.9, 0.4, 0.1],
        );
        close(
            &p,
            &[
                0.2328137623960308438,
                0.6651097085397855328,
                0.7095257765896359837,
            ],
            1e-12,
        );
    }

    #[test]
    fn spherical_round_trip() {
        let v = from_spherical(5.5, -0.3);
        let (lon, lat) = to_spherical(&v);
        assert!((lon - 5.5).abs() < 1e-15 && (lat + 0.3).abs() < 1e-15);
    }
}
