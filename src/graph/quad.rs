//! Cells of the `QuadSphere`: a cube with `side x side` cells per face, projected on the unit
//! sphere with an equi-angular mapping.

use glam::DVec3;

use super::{dual, goldberg};
use crate::par;

/// Cells of a `QuadSphere` in Z-order, with the projected grid nodes as polygon corners.
pub(super) fn generate(side: u32) -> dual::Mesh {
    let s = u64::from(side);
    // Lattice coordinates in [0, 2s] on each axis: corners on even values, centers on odd ones.
    let tan_table: Vec<f64> = (0..=2 * s)
        .map(|c| libm::tan(core::f64::consts::FRAC_PI_4 * (c as f64 / s as f64 - 1.0)))
        .collect();
    let project = |c: [u64; 3]| DVec3::from(c.map(|k| tan_table[k as usize])).normalize();
    let key = |c: [u64; 3]| (c[0] / 2 * (s + 1) + c[1] / 2) * (s + 1) + c[2] / 2;
    let cells_count = 6 * (s * s) as usize;
    let face_cells = (s * s) as usize;
    let generated = par::map(cells_count, |idx| {
        let face_id = idx / face_cells;
        let rem = idx % face_cells;
        let axis = face_id / 2;
        let face = if face_id.is_multiple_of(2) { 0 } else { 2 * s };
        let i = (rem as u64) / s;
        let j = (rem as u64) % s;
        let at = |du: u64, dv: u64| {
            let mut c = [face; 3];
            c[(axis + 1) % 3] = 2 * i + du;
            c[(axis + 2) % 3] = 2 * j + dv;
            c
        };
        // Counterclockwise around +axis, so reversed on the face facing -axis.
        let mut corners = [at(0, 0), at(2, 0), at(2, 2), at(0, 2)].map(key);
        if face == 0 {
            corners.reverse();
        }
        (project(at(1, 1)), corners)
    });
    let mut centers = Vec::with_capacity(cells_count);
    let mut cell_corners = Vec::with_capacity(cells_count);
    for (center, corners) in generated {
        centers.push(center);
        cell_corners.push(corners);
    }

    let mut keys: Vec<u64> = cell_corners.iter().flatten().copied().collect();
    par::sort_unstable(&mut keys);
    keys.dedup();
    let corners = par::map(keys.len(), |idx| {
        let k = keys[idx];
        let (xy, z) = (k / (s + 1), k % (s + 1));
        project([xy / (s + 1) * 2, xy % (s + 1) * 2, z * 2])
    });
    let order = goldberg::z_order_permutation(&centers);
    let quad_verts = par::map(cells_count, |idx| {
        let old = order[idx] as usize;
        cell_corners[old].map(|k| keys.partition_point(|key| *key < k) as u32)
    });
    let polygon_offsets: Vec<u32> = (0..=cells_count).map(|i| (4 * i) as u32).collect();
    let mut polygon_vertices = Vec::with_capacity(4 * cells_count);
    for quad in &quad_verts {
        polygon_vertices.extend_from_slice(quad);
    }

    // Each side borders exactly two cells, adjacent once sorted.
    let mut sides: Vec<((u32, u32), u32)> = par::map(4 * cells_count, |idx| {
        let cell = idx / 4;
        let k = idx % 4;
        let quad = quad_verts[cell];
        let (x, y) = (quad[k], quad[(k + 1) % 4]);
        ((x.min(y), x.max(y)), cell as u32)
    });
    par::sort_unstable(&mut sides);
    let mut edges: Vec<[u32; 4]> = sides
        .as_chunks::<2>()
        .0
        .iter()
        .map(|[((x, y), a), (_, b)]| [*a, *b, *x, *y])
        .collect();
    par::sort_unstable(&mut edges);

    dual::Mesh {
        points: par::map(cells_count, |i| centers[order[i] as usize]),
        corners,
        polygon_offsets,
        polygon_vertices,
        edges,
    }
}
