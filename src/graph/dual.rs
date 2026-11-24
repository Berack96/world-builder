//! Voronoi dual of a spherical Delaunay triangulation: circumcenters, cell polygons and
//! spherical areas and distances, in `f64`.

use glam::DVec3;

use crate::{WorldgenError, par};

/// Cells, polygons and edges of a spherical mesh.
pub(super) struct Mesh {
    pub points: Vec<DVec3>,
    pub corners: Vec<DVec3>,
    /// Corners of each cell polygon, counterclockwise seen from outside.
    pub polygons: Vec<Vec<u32>>,
    /// Undirected edges `[a, b, x, y]`: cells `a < b`, corners `x` and `y` of their shared side.
    pub edges: Vec<[u32; 4]>,
}

/// Voronoi dual of a spherical Delaunay triangulation with counterclockwise triangles.
pub(super) fn voronoi(points: Vec<DVec3>, triangles: &[[u32; 3]]) -> Result<Mesh, WorldgenError> {
    let corners = circumcenters(&points, triangles);
    let polygons = polygons(&points, triangles, &corners);

    // Delaunay: the far vertex of the opposite triangle lies outside the circumcircle of `t`.
    let delaunay = |t: u32, opposite: u32, a: u32, b: u32| {
        let far = triangles[opposite as usize]
            .into_iter()
            .find(|&v| v != a && v != b)
            .unwrap_or(a);
        let center = corners[t as usize];
        center.dot(points[far as usize]) <= center.dot(points[a as usize]) + 1e-12
    };

    // The half-edges of each point come from the triangles around it: `a -> b` is on the left
    // of the triangle where `b` follows `a`, and `b -> a` of the one where `b` precedes it.
    let mut edges = Vec::with_capacity(3 * triangles.len() / 2);
    let mut out: Vec<(u32, u32)> = Vec::new();
    for (a, fan) in polygons.iter().enumerate() {
        let a = a as u32;
        let around = |t: u32, step: usize| {
            let triangle = triangles[t as usize];
            let k = triangle.iter().position(|&v| v == a).unwrap_or(0);
            triangle[(k + step) % 3]
        };
        out.clear();
        out.extend(
            fan.iter()
                .map(|&t| (around(t, 1), t))
                .filter(|&(b, _)| a < b),
        );
        out.sort_unstable();
        for &(b, t) in &out {
            let opposite = fan.iter().copied().find(|&o| around(o, 2) == b).ok_or(
                WorldgenError::DegenerateMesh("an edge borders one triangle only"),
            )?;
            if !(delaunay(t, opposite, a, b) && delaunay(opposite, t, b, a)) {
                return Err(WorldgenError::DegenerateMesh(
                    "the triangulation is not Delaunay",
                ));
            }
            edges.push([a, b, t, opposite]);
        }
    }
    Ok(Mesh {
        points,
        corners,
        polygons,
        edges,
    })
}

/// Geodesic distance between two unit vectors, accurate for close points.
pub(super) fn arc(a: DVec3, b: DVec3) -> f64 {
    atan2(a.cross(b).length(), a.dot(b))
}

/// `libm::atan2`, by its Taylor series for small angles, where it is as exact and much faster.
fn atan2(y: f64, x: f64) -> f64 {
    if x > 0.0 && y.abs() < 0.01 * x {
        let t = y / x;
        let t2 = t * t;
        // The next term is below 1e-20 of the result.
        t * (1.0 - t2 * (1.0 / 3.0 - t2 * (1.0 / 5.0 - t2 * (1.0 / 7.0 - t2 / 9.0))))
    } else {
        libm::atan2(y, x)
    }
}

/// Area of the spherical triangle `a b c` (Van Oosterom-Strackee), negative if it is clockwise
/// seen from outside.
pub(super) fn triangle_area(a: DVec3, b: DVec3, c: DVec3) -> f64 {
    let det = a.dot(b.cross(c));
    2.0 * atan2(det, 1.0 + a.dot(b) + b.dot(c) + c.dot(a))
}

/// Whether [`triangle_area`] is positive, read from the sign of the determinant: away from 0
/// the angle has its sign, and close to it the angle itself decides, as it may round to 0.
pub(super) fn is_counterclockwise(a: DVec3, b: DVec3, c: DVec3) -> bool {
    let det = a.dot(b.cross(c));
    if det.abs() > 1e-200 {
        det > 0.0
    } else {
        triangle_area(a, b, c) > 0.0
    }
}

/// Spherical circumcenter of each counterclockwise triangle.
pub(super) fn circumcenters(points: &[DVec3], triangles: &[[u32; 3]]) -> Vec<DVec3> {
    par::map(triangles.len(), |t| {
        let [a, b, c] = triangles[t];
        let (a, b, c) = (points[a as usize], points[b as usize], points[c as usize]);
        (b - a).cross(c - a).normalize()
    })
}

/// Key in `[-2, 2]` that orders directions `(x, y)` like `atan2(y, x)`, with the same cut at
/// -pi, without trigonometry.
pub(super) fn pseudo_angle(y: f64, x: f64) -> f64 {
    let d = x / (x.abs() + y.abs());
    if y.is_sign_negative() {
        d - 1.0
    } else {
        1.0 - d
    }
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
    par::for_each_mut(&mut polygons, |i, polygon| {
        sort_around(points[i], polygon, centers);
    });
    polygons
}

/// Sorts the triangles around `point` counterclockwise seen from outside, by the angle of their
/// circumcenters and then by id.
fn sort_around(point: DVec3, polygon: &mut Vec<u32>, centers: &[DVec3]) {
    let (tangent, bitangent) = tangent_frame(point);
    let angle = |t: u32| {
        let v = centers[t as usize] - point;
        pseudo_angle(v.dot(bitangent), v.dot(tangent))
    };
    // Each angle computed once, not at every comparison.
    let mut keyed: Vec<(f64, u32)> = polygon.iter().map(|&t| (angle(t), t)).collect();
    keyed.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    polygon.clear();
    polygon.extend(keyed.iter().map(|&(_, t)| t));
}

/// One Lloyd iteration: moves each point to the centroid of its Voronoi polygon.
pub(super) fn relax(points: &mut [DVec3], triangles: &[[u32; 3]]) {
    let centers = circumcenters(points, triangles);
    // Triangles around each point, gathered by counting sort.
    let mut offsets = vec![0u32; points.len() + 1];
    for triangle in triangles {
        for &v in triangle {
            offsets[v as usize + 1] += 1;
        }
    }
    for k in 0..points.len() {
        offsets[k + 1] += offsets[k];
    }
    let mut fans = vec![0u32; offsets[points.len()] as usize];
    let mut next = offsets.clone();
    for (t, triangle) in triangles.iter().enumerate() {
        for &v in triangle {
            fans[next[v as usize] as usize] = t as u32;
            next[v as usize] += 1;
        }
    }
    par::for_each_mut(points, |i, point| {
        let mut polygon = fans[offsets[i] as usize..offsets[i + 1] as usize].to_vec();
        sort_around(*point, &mut polygon, &centers);
        *point = area_and_centroid(*point, &polygon, &centers).1;
    });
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
