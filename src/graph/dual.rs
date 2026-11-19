//! Voronoi dual of a spherical Delaunay triangulation: circumcenters, cell polygons and
//! spherical areas and distances, in `f64`.

use glam::DVec3;

/// Geodesic distance between two unit vectors, accurate for close points.
pub(super) fn arc(a: DVec3, b: DVec3) -> f64 {
    libm::atan2(a.cross(b).length(), a.dot(b))
}

/// Area of the spherical triangle `a b c` (Van Oosterom-Strackee), negative if it is clockwise
/// seen from outside.
pub(super) fn triangle_area(a: DVec3, b: DVec3, c: DVec3) -> f64 {
    let det = a.dot(b.cross(c));
    2.0 * libm::atan2(det, 1.0 + a.dot(b) + b.dot(c) + c.dot(a))
}

/// Spherical circumcenter of each counterclockwise triangle.
pub(super) fn circumcenters(points: &[DVec3], triangles: &[[u32; 3]]) -> Vec<DVec3> {
    triangles
        .iter()
        .map(|&[a, b, c]| {
            let (a, b, c) = (points[a as usize], points[b as usize], points[c as usize]);
            (b - a).cross(c - a).normalize()
        })
        .collect()
}

/// Orthonormal basis of the plane tangent to the unit vector `n`, right-handed with `n`.
pub(super) fn tangent_frame(n: DVec3) -> (DVec3, DVec3) {
    let reference = if n.x.abs() > 0.9 { DVec3::Y } else { DVec3::X };
    let tangent = n.cross(reference).normalize();
    (tangent, n.cross(tangent))
}

/// Triangles around each point, ordered counterclockwise seen from outside: their
/// circumcenters are the corners of the point's Voronoi polygon.
pub(super) fn polygons(
    points: &[DVec3],
    triangles: &[[u32; 3]],
    centers: &[DVec3],
) -> Vec<Vec<u32>> {
    let mut polygons = vec![Vec::with_capacity(6); points.len()];
    for (t, triangle) in triangles.iter().enumerate() {
        for &vertex in triangle {
            polygons[vertex as usize].push(t as u32);
        }
    }
    for (point, polygon) in points.iter().zip(&mut polygons) {
        let (tangent, bitangent) = tangent_frame(*point);
        let angle = |t: u32| {
            let v = centers[t as usize] - *point;
            libm::atan2(v.dot(bitangent), v.dot(tangent))
        };
        polygon.sort_by(|&a, &b| angle(a).total_cmp(&angle(b)).then(a.cmp(&b)));
    }
    polygons
}

/// Area and area-weighted centroid (projected on the sphere) of the polygon of `point`.
pub(super) fn area_and_centroid(point: DVec3, polygon: &[u32], centers: &[DVec3]) -> (f64, DVec3) {
    let mut area = 0.0;
    let mut weighted = DVec3::ZERO;
    for k in 0..polygon.len() {
        let a = centers[polygon[k] as usize];
        let b = centers[polygon[(k + 1) % polygon.len()] as usize];
        let fan = triangle_area(point, a, b);
        area += fan;
        weighted += fan * (point + a + b);
    }
    (area, weighted.normalize())
}
