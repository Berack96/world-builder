//! Margin classification from the relative motion of each pair of plates, and the cells
//! where each landform starts, chosen by the crust on the two sides of the margin.

use std::collections::BTreeMap;

use glam::DVec3;

use super::{BoundaryKind, Motion, TectonicsConfig};
use crate::{CellId, EdgeId, WorldGraph, par};

/// Landforms raised or lowered along margins, indexing [`Margins::sources`].
#[derive(Debug, Clone, Copy)]
pub(super) enum Feature {
    /// Continent against continent: a wide range on both sides.
    Collision = 0,
    /// Overriding side of a subduction: a volcanic arc or coastal range inland.
    Arc = 1,
    /// Subducting oceanic side: a trench along the margin.
    Trench = 2,
    /// Oceanic crust moving apart: a mid-ocean ridge.
    Ridge = 3,
    /// Continental crust moving apart: a rift valley.
    Rift = 4,
}

/// Per-cell margin kind and, per feature, the cells it starts from with its strength.
pub(super) struct Margins {
    pub cell_boundary: Vec<Option<BoundaryKind>>,
    pub sources: [Vec<(CellId, f32)>; 5],
}

/// Largest relative speed between two plates: unit Euler poles at a point of the unit sphere,
/// or unit velocities on flat topologies.
const MAX_RELATIVE_SPEED: f64 = 2.0;

/// Kind and strength of the margin between two plates, and whether plate `a` is the one that
/// subducts where both sides are oceanic (it dives faster towards the margin), judged once for
/// the whole pair from the centroids of its margin cells on each side, so that a jagged margin
/// keeps one character.
fn classify_pair(
    centroid_a: DVec3,
    centroid_b: DVec3,
    velocity_a: DVec3,
    velocity_b: DVec3,
    config: &TectonicsConfig,
) -> (BoundaryKind, f32, bool) {
    let towards_b = (centroid_b - centroid_a).normalize_or_zero();
    let a_subducts = velocity_a.dot(towards_b) >= -velocity_b.dot(towards_b);
    let relative = velocity_a - velocity_b;
    let speed = relative.length();
    let floor = f64::from(config.boundary_strength_floor);
    let strength = floor + (1.0 - floor) * (speed / MAX_RELATIVE_SPEED).clamp(0.0, 1.0);
    let threshold = f64::from(config.transform_threshold);
    let kind = if speed < 1e-9 {
        BoundaryKind::Transform
    } else {
        match relative.dot(towards_b) / speed {
            ratio if ratio > threshold => BoundaryKind::Convergent,
            ratio if ratio < -threshold => BoundaryKind::Divergent,
            _ => BoundaryKind::Transform,
        }
    };
    (kind, strength as f32, a_subducts)
}

pub(super) fn classify(
    graph: &WorldGraph,
    config: &TectonicsConfig,
    plate: &[u16],
    motion: &Motion,
    continental: &[bool],
) -> Margins {
    let n = graph.cell_count();
    let position = |c: CellId, e: EdgeId| match motion {
        Motion::Euler(_) => graph.cell_position()[c.0 as usize].as_dvec3(),
        // Seam-aware: the cell relative to the midpoint of the margin edge, in the plate frame.
        Motion::Planar(_) => {
            let i = c.0 as usize;
            let d = graph.edge_direction()[e.id()] * (-0.5 * graph.edge_distance()[e.id()]);
            // The torus flips its basis where north.y = -1: undo it, so a plate keeps one velocity.
            let frame = graph.cell_tangent_north()[i].y;
            DVec3::new(
                f64::from(d.dot(graph.cell_tangent_east()[i]) * frame),
                f64::from(d.dot(graph.cell_tangent_north()[i]) * frame),
                0.0,
            )
        }
    };
    let pair = |a: u16, b: u16| (a.min(b), a.max(b));

    // Find margin cells in parallel, then accumulate sums and classify only those cells.
    const CHUNK: usize = 8192;
    let margin_cells: Vec<u32> = par::map((n as usize).div_ceil(CHUNK), |c| {
        let start = c * CHUNK;
        let end = (start + CHUNK).min(n as usize);
        let mut found = Vec::new();
        for i in start..end {
            let p = plate[i];
            if graph
                .neighbors(CellId(i as u32))
                .any(|(_, j)| plate[j.0 as usize] != p)
            {
                found.push(i as u32);
            }
        }
        found
    })
    .into_iter()
    .flatten()
    .collect();

    // Sum of the margin cell positions on each side of every plate pair.
    // shortcut: one centroid per side, so two plates touching along disjoint stretches get one
    // classification for all of them; split by connected margin stretch if that shows.
    let mut sums: BTreeMap<(u16, u16), [DVec3; 2]> = BTreeMap::new();
    for &i in &margin_cells {
        let p = plate[i as usize];
        for (e, j) in graph.neighbors(CellId(i)) {
            let q = plate[j.0 as usize];
            if p != q {
                let side = usize::from(p > q);
                sums.entry(pair(p, q)).or_insert([DVec3::ZERO; 2])[side] += position(CellId(i), e);
            }
        }
    }
    let pairs: BTreeMap<(u16, u16), (BoundaryKind, f32, bool)> = sums
        .into_iter()
        .map(|((a, b), [sum_a, sum_b])| {
            let (ca, cb, va, vb) = match motion {
                Motion::Euler(poles) => {
                    let (ca, cb) = (sum_a.normalize_or_zero(), sum_b.normalize_or_zero());
                    (
                        ca,
                        cb,
                        poles[a as usize].cross(ca),
                        poles[b as usize].cross(cb),
                    )
                }
                // Sums, not centroids: only their difference, along the margin, is used.
                Motion::Planar(v) => (
                    sum_a,
                    sum_b,
                    v[a as usize].extend(0.0),
                    v[b as usize].extend(0.0),
                ),
            };
            ((a, b), classify_pair(ca, cb, va, vb, config))
        })
        .collect();

    let mut cell_boundary = vec![None; n as usize];
    let mut sources: [Vec<(CellId, f32)>; 5] = std::array::from_fn(|_| Vec::new());
    for &i in &margin_cells {
        let (p, cell) = (plate[i as usize], CellId(i));
        let mut cell_strength = [0.0f32; 5];
        for (_, j) in graph.neighbors(cell) {
            let q = plate[j.0 as usize];
            if p == q {
                continue;
            }
            let (kind, s, lower_subducts) = pairs[&pair(p, q)];
            cell_boundary[i as usize] = cell_boundary[i as usize].max(Some(kind));
            let (own, other) = (continental[i as usize], continental[j.0 as usize]);
            let feature = match kind {
                BoundaryKind::Transform => continue,
                BoundaryKind::Divergent if own => Feature::Rift,
                BoundaryKind::Divergent => Feature::Ridge,
                BoundaryKind::Convergent => match (own, other) {
                    (true, true) => Feature::Collision,
                    (true, false) => Feature::Arc,
                    (false, true) => Feature::Trench,
                    (false, false) if lower_subducts == (p < q) => Feature::Trench,
                    (false, false) => Feature::Arc,
                },
            };
            let slot = &mut cell_strength[feature as usize];
            *slot = slot.max(s);
        }
        for (f, &s) in cell_strength.iter().enumerate() {
            if s > 0.0 {
                sources[f].push((cell, s));
            }
        }
    }

    Margins {
        cell_boundary,
        sources,
    }
}
