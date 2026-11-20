//! Points where each cell samples coherent noise, seamless on every topology.

use core::f64::consts::PI;

use glam::Vec3;
use noise::NoiseFn;

use crate::{Tessellation, WorldGraph};

/// How the cells of a graph sample coherent noise.
pub(crate) enum NoiseDomain {
    /// In 3D at the embedded position: seamless on spheres, planes and rings.
    Embedded,
    /// In 4D on two circles, one per periodic axis of `[-a, a] x [-1, 1]`.
    Torus { a: f64 },
}

impl NoiseDomain {
    pub fn new(graph: &WorldGraph) -> Self {
        match graph.tessellation() {
            Tessellation::TorusHex { aspect_ratio, .. }
            | Tessellation::VoronoiTorus { aspect_ratio, .. } => Self::Torus {
                a: f64::from(aspect_ratio),
            },
            _ => Self::Embedded,
        }
    }

    /// `noise` at `position` scaled by `frequency`.
    pub fn get<N>(&self, noise: &N, position: Vec3, frequency: f64) -> f64
    where
        N: NoiseFn<f64, 3> + NoiseFn<f64, 4>,
    {
        match *self {
            Self::Embedded => noise.get((position.as_dvec3() * frequency).to_array()),
            Self::Torus { a } => {
                let (u, v) = (PI * f64::from(position.x) / a, PI * f64::from(position.y));
                let r = a / PI * frequency;
                noise.get([
                    r * libm::cos(u),
                    r * libm::sin(u),
                    frequency / PI * libm::cos(v),
                    frequency / PI * libm::sin(v),
                ])
            }
        }
    }
}
