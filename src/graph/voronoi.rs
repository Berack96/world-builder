//! Generators of the free `Voronoi*` tessellations and their Delaunay triangulations, built
//! with `delaunator`.

use delaunator::Point;
use glam::DVec3;
use rand_core::SeedableRng;
use rand_pcg::Pcg64;

use super::{dual, goldberg};
use crate::WorldgenError;
use crate::seed::unit;

/// Generators of a `VoronoiSphere` and their counterclockwise Delaunay triangles, in Z-order:
/// a perturbed Fibonacci lattice of `count` points, relaxed `lloyd_iterations` times.
pub(super) fn sphere(
    count: usize,
    seed: u64,
    lloyd_iterations: u32,
) -> Result<(Vec<DVec3>, Vec<[u32; 3]>), WorldgenError> {
    let golden_angle = core::f64::consts::PI * (3.0 - libm::sqrt(5.0));
    // A quarter of the mean spacing keeps the perturbed points apart.
    let radius = 0.25 * libm::sqrt(4.0 * core::f64::consts::PI / count as f64);
    let mut rng = Pcg64::seed_from_u64(seed);
    let mut points: Vec<DVec3> = (0..count)
        .map(|k| {
            let y = 1.0 - (2 * k + 1) as f64 / count as f64;
            let r = libm::sqrt(1.0 - y * y);
            let angle = k as f64 * golden_angle;
            let p = DVec3::new(r * libm::cos(angle), y, r * libm::sin(angle));
            // Uniform offset in the unit disc, by rejection in the square.
            let (dx, dy) = loop {
                let (dx, dy) = (2.0 * unit(&mut rng) - 1.0, 2.0 * unit(&mut rng) - 1.0);
                if dx * dx + dy * dy <= 1.0 {
                    break (dx, dy);
                }
            };
            let (tangent, bitangent) = dual::tangent_frame(p);
            (p + radius * (dx * tangent + dy * bitangent)).normalize()
        })
        .collect();
    for _ in 0..lloyd_iterations {
        let triangles = sphere_delaunay(&points)?;
        dual::relax(&mut points, &triangles);
    }
    let triangles = sphere_delaunay(&points)?;
    Ok(goldberg::z_order(points, triangles))
}

/// Counterclockwise Delaunay triangles of points on the unit sphere: the planar triangulation
/// of their stereographic projection from point 0, closed by a fan from point 0 to its hull.
fn sphere_delaunay(points: &[DVec3]) -> Result<Vec<[u32; 3]>, WorldgenError> {
    let pole = points[0];
    // Seen from outside, the frame of the antipode keeps the triangles counterclockwise.
    let (tangent, bitangent) = dual::tangent_frame(-pole);
    let projected: Vec<Point> = points[1..]
        .iter()
        .map(|p| {
            let scale = 1.0 / (1.0 - p.dot(pole));
            Point {
                x: p.dot(tangent) * scale,
                y: p.dot(bitangent) * scale,
            }
        })
        .collect();
    let planar = delaunator::triangulate(&projected);
    let id = |i: usize| (i + 1) as u32;
    // delaunator's triangles and hull run clockwise with the y axis up.
    let mut triangles: Vec<[u32; 3]> = planar
        .triangles
        .as_chunks::<3>()
        .0
        .iter()
        .map(|&[a, b, c]| [id(a), id(c), id(b)])
        .collect();
    let hull = &planar.hull;
    triangles.extend((0..hull.len()).map(|k| [id(hull[k]), id(hull[(k + 1) % hull.len()]), 0]));
    // A closed triangulation has 2n - 4 triangles: none is missing nor repeated.
    if triangles.len() + 4 != 2 * points.len() {
        return Err(WorldgenError::DegenerateMesh(
            "the generators have no spherical triangulation",
        ));
    }
    Ok(triangles)
}
