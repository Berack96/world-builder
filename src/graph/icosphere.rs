//! Icosahedron subdivided at frequency `f` and projected on the unit sphere, in `f64` with
//! `libm` slerps so that every platform builds the same points.

use std::collections::BTreeMap;

use glam::DVec3;

use crate::par;

/// Generators and counterclockwise (seen from outside) triangles of the subdivided icosahedron.
pub(super) struct Icosphere {
    pub points: Vec<DVec3>,
    pub triangles: Vec<[u32; 3]>,
}

const CORNERS: [[f64; 3]; 12] = {
    const P: f64 = core::f64::consts::GOLDEN_RATIO;
    [
        [-1.0, P, 0.0],
        [1.0, P, 0.0],
        [-1.0, -P, 0.0],
        [1.0, -P, 0.0],
        [0.0, -1.0, P],
        [0.0, 1.0, P],
        [0.0, -1.0, -P],
        [0.0, 1.0, -P],
        [P, 0.0, -1.0],
        [P, 0.0, 1.0],
        [-P, 0.0, -1.0],
        [-P, 0.0, 1.0],
    ]
};

const FACES: [[u32; 3]; 20] = [
    [0, 11, 5],
    [0, 5, 1],
    [0, 1, 7],
    [0, 7, 10],
    [0, 10, 11],
    [1, 5, 9],
    [5, 11, 4],
    [11, 10, 2],
    [10, 7, 6],
    [7, 1, 8],
    [3, 9, 4],
    [3, 4, 2],
    [3, 2, 6],
    [3, 6, 8],
    [3, 8, 9],
    [4, 9, 5],
    [2, 4, 11],
    [6, 2, 10],
    [8, 6, 7],
    [9, 8, 1],
];

/// Spherical linear interpolation between the unit vectors `a` and `b`.
pub(super) fn slerp(a: DVec3, b: DVec3, t: f64) -> DVec3 {
    let angle = libm::atan2(a.cross(b).length(), a.dot(b));
    let sin = libm::sin(angle);
    ((libm::sin((1.0 - t) * angle) * a) + (libm::sin(t * angle) * b)) / sin
}

/// `10 * frequency^2 + 2` points: the 12 corners, the points inside the 30 edges, then the
/// points inside the 20 faces.
pub(super) fn build(frequency: u32) -> Icosphere {
    let f = frequency as usize;
    let mut points: Vec<DVec3> = CORNERS
        .iter()
        .map(|&c| DVec3::from(c).normalize())
        .collect();

    // Edge points are created once, from the lower corner to the higher one, and shared by
    // the two faces of the edge.
    let mut edges = BTreeMap::new();
    for face in FACES {
        for k in 0..3 {
            let (a, b) = (face[k], face[(k + 1) % 3]);
            edges.entry((a.min(b), a.max(b))).or_insert(0);
        }
    }
    for ((lo, hi), base) in edges.iter_mut() {
        *base = points.len();
        let (a, b) = (points[*lo as usize], points[*hi as usize]);
        for s in 1..f {
            points.push(slerp(a, b, s as f64 / f as f64));
        }
    }
    let edge_point = |u: u32, v: u32, s: usize| -> u32 {
        let base = edges[&(u.min(v), u.max(v))];
        let s = if u < v { s } else { f - s };
        (base + s - 1) as u32
    };

    let base_points = points.len();
    let per_face = f.saturating_sub(1) * f.saturating_sub(2) / 2;
    let face_results = par::map(FACES.len(), |face_idx| {
        let [a, b, c] = FACES[face_idx];
        let (pa, pb, pc) = (points[a as usize], points[b as usize], points[c as usize]);
        let mut face_points = Vec::with_capacity(per_face);
        let id_offset = base_points + face_idx * per_face;
        // grid[r][col]: r steps from `a`, `col` of them towards `c` and `r - col` towards `b`.
        let mut grid: Vec<Vec<u32>> = Vec::with_capacity(f + 1);
        for r in 0..=f {
            let t = r as f64 / f as f64;
            let (left, right) = (slerp(pa, pb, t), slerp(pa, pc, t));
            let row = (0..=r)
                .map(|col| match (r, col) {
                    (0, _) => a,
                    (r, 0) if r == f => b,
                    (r, col) if r == f && col == f => c,
                    (r, 0) => edge_point(a, b, r),
                    (r, col) if col == r => edge_point(a, c, r),
                    (r, col) if r == f => edge_point(b, c, col),
                    (r, col) => {
                        let id = (id_offset + face_points.len()) as u32;
                        face_points.push(slerp(left, right, col as f64 / r as f64));
                        id
                    }
                })
                .collect();
            grid.push(row);
        }
        let mut face_triangles = Vec::with_capacity(f * f);
        for r in 0..f {
            for col in 0..=r {
                face_triangles.push([grid[r][col], grid[r + 1][col], grid[r + 1][col + 1]]);
                if col < r {
                    face_triangles.push([grid[r][col], grid[r + 1][col + 1], grid[r][col + 1]]);
                }
            }
        }
        (face_points, face_triangles)
    });

    points.reserve(20 * per_face);
    let mut triangles = Vec::with_capacity(20 * f * f);
    for (face_points, face_triangles) in face_results {
        points.extend(face_points);
        triangles.extend(face_triangles);
    }

    Icosphere { points, triangles }
}
