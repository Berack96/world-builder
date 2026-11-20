//! Cells of the `QuadSphere`: a cube with `side x side` cells per face, projected on the unit
//! sphere with an equi-angular mapping.

use glam::DVec3;

use super::{dual, goldberg};

/// Cells of a `QuadSphere` in Z-order, with the projected grid nodes as polygon corners.
pub(super) fn generate(side: u32) -> dual::Mesh {
    let s = u64::from(side);
    // Lattice coordinates in [0, 2s] on each axis: corners on even values, centers on odd ones.
    let project = |c: [u64; 3]| {
        let angle = |c: u64| core::f64::consts::FRAC_PI_4 * (c as f64 / s as f64 - 1.0);
        DVec3::from(c.map(|c| libm::tan(angle(c)))).normalize()
    };
    let key = |c: [u64; 3]| (c[0] / 2 * (s + 1) + c[1] / 2) * (s + 1) + c[2] / 2;
    let cells_count = 6 * (s * s) as usize;
    let mut centers = Vec::with_capacity(cells_count);
    let mut cell_corners = Vec::with_capacity(cells_count);
    for axis in 0..3 {
        for face in [0, 2 * s] {
            for i in 0..s {
                for j in 0..s {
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
                    centers.push(project(at(1, 1)));
                    cell_corners.push(corners);
                }
            }
        }
    }

    let mut keys: Vec<u64> = cell_corners.iter().flatten().copied().collect();
    keys.sort_unstable();
    keys.dedup();
    let corners = keys
        .iter()
        .map(|&k| {
            let (xy, z) = (k / (s + 1), k % (s + 1));
            project([xy / (s + 1) * 2, xy % (s + 1) * 2, z * 2])
        })
        .collect();
    let order = goldberg::z_order_permutation(&centers);
    let polygons: Vec<Vec<u32>> = order
        .iter()
        .map(|&old| {
            cell_corners[old as usize]
                .iter()
                .map(|k| keys.partition_point(|key| key < k) as u32)
                .collect()
        })
        .collect();

    // Each side borders exactly two cells, adjacent once sorted.
    let mut sides: Vec<((u32, u32), u32)> = polygons
        .iter()
        .enumerate()
        .flat_map(|(cell, polygon)| {
            (0..4).map(move |k| {
                let (x, y) = (polygon[k], polygon[(k + 1) % 4]);
                ((x.min(y), x.max(y)), cell as u32)
            })
        })
        .collect();
    sides.sort_unstable();
    let mut edges: Vec<[u32; 4]> = sides
        .as_chunks::<2>()
        .0
        .iter()
        .map(|[((x, y), a), (_, b)]| [*a, *b, *x, *y])
        .collect();
    edges.sort_unstable();

    dual::Mesh {
        points: order.iter().map(|&old| centers[old as usize]).collect(),
        corners,
        polygons,
        edges,
    }
}
