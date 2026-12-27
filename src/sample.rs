//! Points where each cell samples coherent noise, seamless on every topology.

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use glam::{DVec3, Vec3};
use noise::NoiseFn;

use crate::{Tessellation, WorldGraph, par};

/// Lattice nodes per unit of the highest noise frequency: the noise varies little between two.
const NODES_PER_UNIT: f64 = 8.0;

/// How the cells of a graph sample coherent noise.
pub(crate) enum NoiseDomain {
    /// In 3D at the embedded position, on the unit sphere.
    Sphere,
    /// In 3D at the embedded position, on the plane `z = 0`.
    Plane,
    /// In 3D at the embedded position, on a ring.
    Ring,
    /// In 4D on two circles, one per periodic axis of `[-a, a] x [-1, 1]`.
    Torus { a: f64 },
    /// In 3D at the embedded position, on any surface.
    Mesh,
    /// In 3D on a circle for the periodic `x` axis of `[-a, a] x [-1, 1]` and a line for `y`.
    Wrap { a: f64 },
}

impl NoiseDomain {
    pub fn new(graph: &WorldGraph) -> Self {
        match graph.tessellation() {
            Tessellation::TorusHex { aspect_ratio, .. }
            | Tessellation::VoronoiTorus { aspect_ratio, .. } => Self::Torus {
                a: f64::from(aspect_ratio),
            },
            Tessellation::GoldbergSphere { .. }
            | Tessellation::QuadSphere { .. }
            | Tessellation::VoronoiSphere { .. } => Self::Sphere,
            Tessellation::PlanarHex { .. }
            | Tessellation::PlanarSquare { .. }
            | Tessellation::VoronoiPlane { .. } => Self::Plane,
            Tessellation::RingHex { .. } | Tessellation::VoronoiRing { .. } => Self::Ring,
            Tessellation::WrapHex { aspect_ratio, .. }
            | Tessellation::VoronoiWrap { aspect_ratio, .. } => Self::Wrap {
                a: f64::from(aspect_ratio),
            },
            Tessellation::Mesh => Self::Mesh,
        }
    }

    /// `noise` at `position` scaled by `frequency`.
    pub fn get<N>(&self, noise: &N, position: Vec3, frequency: f64) -> f64
    where
        N: NoiseFn<f64, 3> + NoiseFn<f64, 4>,
    {
        match *self {
            Self::Sphere | Self::Plane | Self::Ring | Self::Mesh => {
                noise.get((position.as_dvec3() * frequency).to_array())
            }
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
            Self::Wrap { a } => {
                let u = PI * f64::from(position.x) / a;
                let r = a / PI * frequency;
                noise.get([
                    r * libm::cos(u),
                    r * libm::sin(u),
                    frequency * f64::from(position.y),
                ])
            }
        }
    }

    /// `noise` at every cell scaled by `frequency`, where `highest` is the highest frequency
    /// the noise holds: interpolated from a lattice of nodes when it has fewer than half as many
    /// nodes as there are cells, sampled at each cell otherwise. Rings and custom
    /// meshes are always sampled.
    pub fn field<N>(&self, graph: &WorldGraph, noise: &N, frequency: f64, highest: f64) -> Vec<f32>
    where
        N: NoiseFn<f64, 3> + NoiseFn<f64, 4> + Sync,
    {
        let positions = graph.cell_position();
        let n = positions.len();
        let spacing = 1.0 / (NODES_PER_UNIT * frequency * highest);
        let direct = || par::map(n, |i| self.get(noise, positions[i], frequency) as f32);
        match *self {
            Self::Sphere => {
                // Equiangular cube map: each face is a grid of `m` steps of its angles.
                let m = (FRAC_PI_2 / spacing).ceil() as usize;
                let side = m + 1;
                if 2 * 6 * side * side > n {
                    return direct();
                }
                let step = FRAC_PI_2 / m as f64;
                let nodes = par::map(6 * side * side, |id| {
                    let (face, i, j) = (id / (side * side), id / side % side, id % side);
                    let s = libm::tan(-FRAC_PI_4 + step * i as f64);
                    let t = libm::tan(-FRAC_PI_4 + step * j as f64);
                    let q = cube_point(face, s, t).normalize();
                    noise.get((q * frequency).to_array()) as f32
                });
                par::map(n, |c| {
                    let p = positions[c].as_dvec3();
                    let a = p.abs().to_array();
                    let axis = if a[0] >= a[1] && a[0] >= a[2] {
                        0
                    } else if a[1] >= a[2] {
                        1
                    } else {
                        2
                    };
                    let face = 2 * axis + usize::from(p[axis] < 0.0);
                    let s = p[(axis + 1) % 3] / a[axis];
                    let t = p[(axis + 2) % 3] / a[axis];
                    let u = (atan_unit(s) + FRAC_PI_4) / step;
                    let v = (atan_unit(t) + FRAC_PI_4) / step;
                    let grid = &nodes[face * side * side..(face + 1) * side * side];
                    bilinear(grid, side, u, v, m, m, [false, false])
                })
            }
            Self::Plane => {
                let (min, max) = positions
                    .iter()
                    .fold((Vec3::INFINITY, Vec3::NEG_INFINITY), |(lo, hi), &p| {
                        (lo.min(p), hi.max(p))
                    });
                let (min, size) = (min.as_dvec3(), (max - min).as_dvec3());
                let (mu, mv) = (
                    ((size.x / spacing).ceil() as usize).max(1),
                    ((size.y / spacing).ceil() as usize).max(1),
                );
                if 2 * (mu + 1) * (mv + 1) > n {
                    return direct();
                }
                let (du, dv) = (size.x / mu as f64, size.y / mv as f64);
                let nodes = par::map((mu + 1) * (mv + 1), |id| {
                    let (i, j) = (id / (mv + 1), id % (mv + 1));
                    let q = DVec3::new(min.x + du * i as f64, min.y + dv * j as f64, 0.0);
                    noise.get((q * frequency).to_array()) as f32
                });
                par::map(n, |c| {
                    let p = positions[c].as_dvec3();
                    let (u, v) = ((p.x - min.x) / du, (p.y - min.y) / dv);
                    bilinear(&nodes, mv + 1, u, v, mu, mv, [false, false])
                })
            }
            Self::Torus { a } | Self::Wrap { a } => {
                let wrap_v = matches!(self, Self::Torus { .. });
                let (mu, mv) = (
                    ((2.0 * a / spacing).ceil() as usize).max(1),
                    ((2.0 / spacing).ceil() as usize).max(1),
                );
                let stride = mv + usize::from(!wrap_v);
                if 2 * mu * stride > n {
                    return direct();
                }
                let (du, dv) = (2.0 * a / mu as f64, 2.0 / mv as f64);
                let nodes = par::map(mu * stride, |id| {
                    let (i, j) = (id / stride, id % stride);
                    let q = Vec3::new(
                        (-a + du * i as f64) as f32,
                        (-1.0 + dv * j as f64) as f32,
                        0.0,
                    );
                    self.get(noise, q, frequency) as f32
                });
                par::map(n, |c| {
                    let p = positions[c].as_dvec3();
                    let (u, v) = ((p.x + a) / du, (p.y + 1.0) / dv);
                    bilinear(&nodes, stride, u, v, mu, mv, [true, wrap_v])
                })
            }
            Self::Ring | Self::Mesh => direct(),
        }
    }
}

/// Highest frequency `noise` holds: that of its last octave.
pub(crate) fn highest_frequency<T>(noise: &noise::Fbm<T>) -> f64 {
    noise.frequency * libm::pow(noise.lacunarity, noise.octaves.saturating_sub(1) as f64)
}

/// `atan(x)` for `x` in `[-1, 1]` within 1e-5: it only places a point in a cube-map cell.
fn atan_unit(x: f64) -> f64 {
    let x2 = x * x;
    x * (0.999_977_26
        + x2 * (-0.332_623_47
            + x2 * (0.193_543_46 + x2 * (-0.116_432_87 + x2 * (0.052_653_32 - 0.011_721_20 * x2)))))
}

/// Point of cube face `face` (axis `face / 2`, negative if odd) at face coordinates `s, t`.
fn cube_point(face: usize, s: f64, t: f64) -> DVec3 {
    let axis = face / 2;
    let mut q = [0.0; 3];
    q[axis] = if face % 2 == 1 { -1.0 } else { 1.0 };
    q[(axis + 1) % 3] = s;
    q[(axis + 2) % 3] = t;
    DVec3::from_array(q)
}

/// Bilinear interpolation at `(u, v)` of a grid of `mu x mv` steps stored by rows of `stride`
/// nodes; an axis holds one node per step and wraps where `wrap` is set, one more otherwise.
fn bilinear(
    nodes: &[f32],
    stride: usize,
    u: f64,
    v: f64,
    mu: usize,
    mv: usize,
    wrap: [bool; 2],
) -> f32 {
    let (i, j) = (
        (u.floor() as isize).clamp(0, mu as isize - 1) as usize,
        (v.floor() as isize).clamp(0, mv as isize - 1) as usize,
    );
    let (fu, fv) = ((u - i as f64) as f32, (v - j as f64) as f32);
    let i1 = if wrap[0] { (i + 1) % mu } else { i + 1 };
    let j1 = if wrap[1] { (j + 1) % mv } else { j + 1 };
    let at = |i: usize, j: usize| nodes[i * stride + j];
    let low = at(i, j) + fv * (at(i, j1) - at(i, j));
    let high = at(i1, j) + fv * (at(i1, j1) - at(i1, j));
    low + fu * (high - low)
}

#[cfg(test)]
mod tests {
    use noise::OpenSimplex;

    use super::*;

    #[test]
    fn lattice_follows_the_noise() {
        let noise = OpenSimplex::new(7);
        for tessellation in [
            Tessellation::GoldbergSphere {
                max_cells: 20_000,
                jitter: crate::DEFAULT_JITTER,
            },
            Tessellation::VoronoiTorus {
                max_cells: 20_000,
                aspect_ratio: 2.0,
            },
            Tessellation::VoronoiPlane {
                max_cells: 20_000,
                aspect_ratio: 2.0,
            },
            Tessellation::VoronoiWrap {
                max_cells: 20_000,
                aspect_ratio: 2.0,
            },
        ] {
            let graph = WorldGraph::new(tessellation, 1, None).unwrap();
            let domain = NoiseDomain::new(&graph);
            let field = domain.field(&graph, &noise, 1.0, 1.0);
            for (i, &value) in field.iter().enumerate() {
                let exact = domain.get(&noise, graph.cell_position()[i], 1.0) as f32;
                assert!((value - exact).abs() < 0.05, "{value} vs {exact}");
            }
        }
    }
}
