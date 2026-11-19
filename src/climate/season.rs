//! Insolation from latitude and axial tilt: its annual mean and its seasonal swing.

use std::f64::consts::PI;

fn legendre_p2(x: f64) -> f64 {
    0.5 * (3.0 * x * x - 1.0)
}

/// Annual mean insolation at `latitude` (radians), relative to the planet's mean: the
/// second-order Legendre fit of North (1975), exact enough for any tilt.
pub(super) fn mean_insolation(latitude: f64, tilt: f64) -> f64 {
    1.0 - 0.625 * legendre_p2(libm::cos(tilt)) * legendre_p2(libm::sin(latitude))
}

/// Daily mean insolation at `latitude` with the sun over `declination`, relative to the
/// planet's annual mean.
fn daily_insolation(latitude: f64, declination: f64) -> f64 {
    let cos_sunset = (-libm::tan(latitude) * libm::tan(declination)).clamp(-1.0, 1.0);
    let sunset = libm::acos(cos_sunset);
    4.0 / PI
        * (sunset * libm::sin(latitude) * libm::sin(declination)
            + libm::cos(latitude) * libm::cos(declination) * libm::sin(sunset))
}

/// Half the difference between the daily insolation at the two solstices.
pub(super) fn seasonal_swing(latitude: f64, tilt: f64) -> f64 {
    0.5 * (daily_insolation(latitude, tilt) - daily_insolation(latitude, -tilt)).abs()
}
