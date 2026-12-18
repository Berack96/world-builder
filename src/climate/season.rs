//! Insolation from latitude and axial tilt: its annual mean and its seasonal swing.

use std::f64::consts::PI;

fn legendre_p2(x: f64) -> f64 {
    0.5 * (3.0 * x * x - 1.0)
}

/// Annual mean insolation at `latitude` (radians) given `cos(tilt)`, relative to the planet's
/// mean: the second-order Legendre fit of North (1975), exact enough for any tilt.
pub(super) fn mean_insolation_cos_tilt(latitude: f64, cos_tilt: f64) -> f64 {
    1.0 - 0.625 * legendre_p2(cos_tilt) * legendre_p2(libm::sin(latitude))
}

/// Daily mean insolation at a latitude with the sun over a declination, from their sines and
/// cosines, relative to the planet's annual mean.
fn daily_insolation((sin_lat, cos_lat): (f64, f64), (sin_dec, cos_dec): (f64, f64)) -> f64 {
    let cos_sunset = (-(sin_lat * sin_dec) / (cos_lat * cos_dec)).clamp(-1.0, 1.0);
    // The sunset hour angle lies in [0, pi], where its sine is the positive root.
    let sin_sunset = libm::sqrt(1.0 - cos_sunset * cos_sunset);
    4.0 / PI * (libm::acos(cos_sunset) * sin_lat * sin_dec + cos_lat * cos_dec * sin_sunset)
}

/// Half the difference between the daily insolation at the two solstices, given
/// `(sin(tilt), cos(tilt))`.
pub(super) fn seasonal_swing_sincos(latitude: f64, (sin_tilt, cos_tilt): (f64, f64)) -> f64 {
    let lat = (libm::sin(latitude), libm::cos(latitude));
    0.5 * (daily_insolation(lat, (sin_tilt, cos_tilt))
        - daily_insolation(lat, (-sin_tilt, cos_tilt)))
    .abs()
}
