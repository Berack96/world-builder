//! Assignment of the latitudes, east and north to the cells of a graph.

use std::f32::consts::FRAC_PI_2;

use glam::{DVec3, Vec3};
use serde::{Deserialize, Serialize};

use super::{Tessellation, WorldGraph, dual};
use crate::{WorldgenError, par};

/// How latitude is assigned to the cells. Angles are in radians, positive to the north.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
pub enum Latitudes {
    /// Pole to pole, with the poles where the surface has them: `y = ±1` on a sphere, the two
    /// `y` borders of a flat map or ring, the rows `y = 0` (north) and `y = ±1` (south) of a torus.
    /// On a custom mesh, the `y` axis through a planet, the lowest and highest `y` of any other.
    #[default]
    Surface,
    /// Flat maps (also those that wrap east-west), rings and custom meshes that are not planets
    /// only: linear in `y` between the latitudes of the two borders. A pole is on the map only if a border is at ±pi/2.
    Range {
        /// Latitude of the lower `y` border, in `[-pi/2, pi/2]`.
        south: f32,
        /// Latitude of the upper `y` border, in `[-pi/2, pi/2]` and greater than `south`.
        north: f32,
    },
    /// Every cell at the same latitude, in `[-pi/2, pi/2]`: no poles and no climate bands. East
    /// and north stay those of [`Surface`](Self::Surface), except on a torus, where north is
    /// `+Y` everywhere.
    Constant(f32),
    /// Spheres and custom planets only: direction of the north pole from the center, of any length but zero.
    /// Latitude, east and north follow it. It moves the poles over the surface, unlike
    /// [`ClimateConfig::axial_tilt`](crate::ClimateConfig::axial_tilt), which tilts the planet
    /// towards its sun.
    PoleAxis(Vec3),
}

impl Latitudes {
    /// Checks the values, and that this mode applies to the surface: a `sphere`, a `torus` or one
    /// with borders.
    pub(super) fn validate(self, sphere: bool, torus: bool) -> Result<(), WorldgenError> {
        let in_range = |latitude: f32| (-FRAC_PI_2..=FRAC_PI_2).contains(&latitude);
        let reason = match self {
            Self::Range { .. } if sphere || torus => "a range needs a flat map or a ring",
            Self::Range { south, north }
                if !(in_range(south) && in_range(north) && south < north) =>
            {
                "a range must satisfy -pi/2 <= south < north <= pi/2"
            }
            Self::Constant(latitude) if !in_range(latitude) => {
                "a constant latitude must be in [-pi/2, pi/2]"
            }
            Self::PoleAxis(_) if !sphere => "a pole axis needs a sphere",
            Self::PoleAxis(axis) if !axis.is_finite() || axis == Vec3::ZERO => {
                "a pole axis must be finite and not zero"
            }
            _ => return Ok(()),
        };
        Err(WorldgenError::InvalidParameter {
            name: "latitudes",
            reason,
        })
    }

    pub(super) fn is_surface(&self) -> bool {
        *self == Self::Surface
    }
}

impl WorldGraph {
    /// Replaces the latitudes of a graph built with [`Latitudes::Surface`] by valid `latitudes`.
    pub(super) fn assign_latitudes(&mut self, latitudes: Latitudes) {
        self.latitudes = latitudes;
        match latitudes {
            Latitudes::Surface => {}
            Latitudes::Range { south, north } => {
                let (south, north) = (f64::from(south), f64::from(north));
                par::for_each_mut(&mut self.cell_latitude, |_, latitude| {
                    let t = 0.5 * (f64::from(*latitude) + 1.0);
                    *latitude = normalized(south + (north - south) * t);
                });
            }
            Latitudes::Constant(latitude) => {
                self.cell_latitude.fill(normalized(f64::from(latitude)));
                if is_torus(self.tessellation) {
                    self.cell_tangent_east.fill(Vec3::X);
                    self.cell_tangent_north.fill(Vec3::Y);
                }
            }
            Latitudes::PoleAxis(axis) => {
                let axis = axis.as_dvec3().normalize();
                let cells = par::map(self.cell_position.len(), |i| {
                    let normal = self.cell_normal[i].as_dvec3().normalize();
                    around_pole(
                        self.cell_position[i].as_dvec3().normalize_or_zero(),
                        normal,
                        axis,
                    )
                });
                for (i, (latitude, east, north)) in cells.into_iter().enumerate() {
                    self.cell_latitude[i] = latitude;
                    self.cell_tangent_east[i] = east;
                    self.cell_tangent_north[i] = north;
                }
            }
        }
    }
}

/// Latitude of the direction `p` with the north pole at `axis`, and east and north on a surface
/// with the unit `normal`.
pub(super) fn around_pole(p: DVec3, normal: DVec3, axis: DVec3) -> (f32, Vec3, Vec3) {
    let latitude = normalized(libm::atan2(axis.dot(p), axis.cross(p).length()));
    let east = axis.cross(normal);
    // On the poles every direction is east: any tangent will do.
    let east = if east.length_squared() < 1e-12 {
        dual::tangent_frame(normal).0
    } else {
        east.normalize()
    };
    (latitude, east.as_vec3(), normal.cross(east).as_vec3())
}

/// Radians to the `[-1, 1]` scale of [`WorldGraph::cell_latitude`].
fn normalized(radians: f64) -> f32 {
    (radians * core::f64::consts::FRAC_2_PI).clamp(-1.0, 1.0) as f32
}

pub(super) fn is_sphere(tessellation: Tessellation) -> bool {
    matches!(
        tessellation,
        Tessellation::GoldbergSphere { .. }
            | Tessellation::QuadSphere { .. }
            | Tessellation::VoronoiSphere { .. }
    )
}

pub(super) fn is_torus(tessellation: Tessellation) -> bool {
    matches!(
        tessellation,
        Tessellation::TorusHex { .. } | Tessellation::VoronoiTorus { .. }
    )
}
