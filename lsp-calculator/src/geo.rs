//! Length of one degree on the WGS-84 ellipsoid, for DEMs in geographic coordinates.

use std::f64::consts::PI;

/// Degrees to radians.
const RAD: f64 = PI / 180.0;
/// First eccentricity of the WGS-84 ellipsoid.
const E: f64 = 0.08181919;

/// Length of one degree of longitude [m] at latitude `lat` [°] (via the reduced latitude).
pub fn get_degree_lon(lat: f64) -> f64 {
  let reduced_lat = ((lat * RAD).tan() * (1.0 - E * E).sqrt()).atan();

  111319.4908 * (reduced_lat).cos()
}

/// Length of one degree of latitude [m] at latitude `lat` [°] (cosine series).
pub fn get_degree_lat(lat: f64) -> f64 {
  111132.92 - 559.82 * (2.0 * lat * RAD).cos() + 1.175 * (4.0 * lat * RAD).cos()
}
