//! Generators of the `GoldbergSphere`: subdivided icosahedron, jitter, Lloyd relaxation, a
//! pentagon on the north pole and Z-order.

use glam::DVec3;
use rand_core::{Rng, SeedableRng};
use rand_pcg::Pcg64;

use super::{dual, icosphere};

/// Generators and counterclockwise triangles of a `GoldbergSphere` with frequency `frequency`.
pub(super) fn generate(
    frequency: u32,
    jitter: f64,
    seed: u64,
    lloyd_iterations: u32,
) -> (Vec<DVec3>, Vec<[u32; 3]>) {
    let icosphere::Icosphere {
        mut points,
        triangles,
    } = icosphere::build(frequency);

    if jitter > 0.0 {
        jitter_points(&mut points, &triangles, jitter, seed);
    }
    for _ in 0..lloyd_iterations {
        let centers = dual::circumcenters(&points, &triangles);
        let polygons = dual::polygons(&points, &triangles, &centers);
        for (point, polygon) in points.iter_mut().zip(&polygons) {
            *point = dual::area_and_centroid(*point, polygon, &centers).1;
        }
    }
    // Point 0 is an icosahedron corner, so a pentagon.
    let north = points[0];
    for point in &mut points {
        *point = rotate_to_north(north, *point);
    }
    z_order(points, triangles)
}

/// Moves every point in its tangent plane by a uniform random offset in a disc of radius
/// `jitter` times the mean edge length, then back onto the sphere.
fn jitter_points(points: &mut [DVec3], triangles: &[[u32; 3]], jitter: f64, seed: u64) {
    let total: f64 = triangles
        .iter()
        .flat_map(|t| (0..3).map(move |k| (t[k], t[(k + 1) % 3])))
        .map(|(a, b)| dual::arc(points[a as usize], points[b as usize]))
        .sum();
    let radius = jitter * total / (3 * triangles.len()) as f64;

    let mut rng = Pcg64::seed_from_u64(seed);
    let mut unit = || (rng.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64);
    for point in points.iter_mut() {
        let angle = core::f64::consts::TAU * unit();
        let distance = radius * libm::sqrt(unit());
        let (tangent, bitangent) = dual::tangent_frame(*point);
        let offset = libm::cos(angle) * tangent + libm::sin(angle) * bitangent;
        *point = (*point + distance * offset).normalize();
    }
}

/// Rotation taking the unit vector `from` onto `+Y`, applied to `v` (Rodrigues, no trigonometry).
fn rotate_to_north(from: DVec3, v: DVec3) -> DVec3 {
    let cos = from.y;
    if cos < -1.0 + 1e-12 {
        return DVec3::new(v.x, -v.y, -v.z);
    }
    let axis = from.cross(DVec3::Y);
    v * cos + axis.cross(v) + axis * (axis.dot(v) / (1.0 + cos))
}

/// Renumbers the points along a Morton Z-order curve, so that close cells are close in memory.
fn z_order(points: Vec<DVec3>, triangles: Vec<[u32; 3]>) -> (Vec<DVec3>, Vec<[u32; 3]>) {
    let order = z_order_permutation(&points);
    let mut new_index = vec![0u32; points.len()];
    for (new, &old) in order.iter().enumerate() {
        new_index[old as usize] = new as u32;
    }
    let points = order.iter().map(|&old| points[old as usize]).collect();
    let triangles = triangles
        .into_iter()
        .map(|t| t.map(|v| new_index[v as usize]))
        .collect();
    (points, triangles)
}

/// Old index of each point once sorted along a Morton Z-order curve.
pub(super) fn z_order_permutation(points: &[DVec3]) -> Vec<u32> {
    let spread = |x: f64| {
        let mut v = (((x + 1.0) * 0.5).clamp(0.0, 1.0) * 1023.0) as u32;
        v = (v | (v << 16)) & 0x0300_00ff;
        v = (v | (v << 8)) & 0x0300_f00f;
        v = (v | (v << 4)) & 0x030c_30c3;
        (v | (v << 2)) & 0x0924_9249
    };
    let mut order: Vec<u32> = (0..points.len() as u32).collect();
    order.sort_by_key(|&i| {
        let p = points[i as usize];
        (spread(p.x) | (spread(p.y) << 1) | (spread(p.z) << 2), i)
    });
    order
}
