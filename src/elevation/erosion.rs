//! Fluvial erosion: the stream power law with the relief itself as uplift, solved implicitly
//! along the drainage (Braun and Willett 2013), finds a branching drainage network; valleys
//! are then carved along it into the original relief, and sediment moved down it from the
//! steep ranges to the lowlands.

use bergraph::VertexId;
use bergraph::graph_visit::PriorityFlood;
use rand_core::{Rng, SeedableRng};
use rand_pcg::Pcg64;

use super::ElevationConfig;
use crate::progress::{BuildStep, ElevationStep, Progress};
use crate::{CellId, WorldGraph, par};

/// Uplift per iteration as a fraction of the original height. Only its ratio to the erosion
/// coefficient (1) shapes the steady state, which only gives the drainage network.
const UPLIFT_RATE: f32 = 0.01;
/// Time step of each iteration, in the units of the uplift rate: the implicit solve stays
/// stable at any step, so a longer one reaches the steady state in fewer iterations.
const TIME_STEP: f32 = 2.0;
/// Drained area, in mean cell areas, where valleys start.
const VALLEY_HEAD_AREA: f32 = 4.0;
/// Share of its original height a carved cell keeps at least.
const VALLEY_FLOOR: f32 = 0.3;
/// Share of the gap between load and capacity eroded or deposited at each cell.
const SEDIMENT_RATE: f32 = 0.5;
/// Exponent of the drained area in the stream power law.
const AREA_EXPONENT: f32 = 0.5;
/// No receiver.
const NONE: u32 = u32::MAX;

/// Erodes the land (cells above 0) of the normalized `elevation` towards the steady state of
/// uplift and stream power erosion, then carves into the original land a valley along that
/// drainage and moves sediment down it. Cells never sink below their receiver unless they
/// already were, so the coastline stays and no new depression appears.
pub(super) fn erode(
    graph: &WorldGraph,
    elevation: &mut [f32],
    config: &ElevationConfig,
    seed: u32,
    progress: &mut Progress,
) {
    let n = elevation.len();
    if config.erosion_iterations == 0 {
        return;
    }
    if !elevation.iter().any(|&h| h > 0.0) {
        // Nothing to erode: the steps still report, so their count holds.
        for iteration in 0..config.erosion_iterations {
            progress.step(BuildStep::Elevation(ElevationStep::Erosion(iteration)));
        }
        progress.step(BuildStep::Elevation(ElevationStep::Valleys));
        return;
    }
    let original = elevation.to_vec();
    let mut rng = Pcg64::seed_from_u64(u64::from(seed));
    // White noise on the uplift: the erosion amplifies it into branching valleys.
    let uplift: Vec<f32> = original
        .iter()
        .map(|&h| {
            let unit = (rng.next_u32() >> 8) as f32 / (1u32 << 24) as f32;
            let factor = 1.0 + config.erosion_uplift_noise * (2.0 * unit - 1.0);
            UPLIFT_RATE * h.max(0.0) * factor
        })
        .collect();
    let areas = graph.cell_area();
    let mean_area = areas.iter().map(|&a| f64::from(a)).sum::<f64>() / n as f64;
    let edges = graph.edge_distance();
    let mean_edge = edges.iter().map(|&d| f64::from(d)).sum::<f64>() / edges.len() as f64;

    // Receiver of each cell and its distance, in an order where receivers come first.
    let mut receiver = vec![(NONE, 0.0f32); n];
    let mut order: Vec<u32> = Vec::with_capacity(n);
    let mut donors = vec![0u32; n + 1];
    let (mut list, mut next, mut stack) = (Vec::new(), Vec::new(), Vec::new());
    // Land stays above 0 and only land has receivers, so only coastal sea can be a root.
    let land: Vec<u32> = (0..n as u32)
        .filter(|&i| elevation[i as usize] > 0.0)
        .collect();
    let coast: Vec<u32> = (0..n as u32)
        .filter(|&i| {
            elevation[i as usize] <= 0.0
                && graph
                    .neighbors(CellId(i))
                    .any(|(_, j)| elevation[j.0 as usize] > 0.0)
        })
        .collect();
    // Area of each cell in mean cell areas: what it drains on its own.
    let cell_units: Vec<f32> = areas
        .iter()
        .map(|&a| (f64::from(a) / mean_area) as f32)
        .collect();
    let mut drained = Vec::new();
    for iteration in 0..config.erosion_iterations {
        progress.step(BuildStep::Elevation(ElevationStep::Erosion(iteration)));
        if iteration == 0 {
            // A Priority-Flood drains the original depressions through their spill points,
            // over the land and the sea cells on the coast: the others flood nothing.
            let keep: Vec<bool> = (0..n)
                .map(|i| {
                    elevation[i] > 0.0
                        || graph
                            .neighbors(CellId(i as u32))
                            .any(|(_, j)| elevation[j.0 as usize] > 0.0)
                })
                .collect();
            let view = graph
                .topology()
                .filtered_view(|v, _| keep[v.id()], |_| true);
            let seeds = (0..n)
                .filter(|&i| keep[i] && elevation[i] <= 0.0)
                .map(VertexId::new);
            order.clear();
            for (v, flooded) in PriorityFlood
                .visit(&view, seeds, |v| f64::from(elevation[v.id()]))
                .expect("seeds are cells of the graph")
            {
                let i = v.id();
                order.push(i as u32);
                receiver[i] = flooded
                    .from
                    .map_or((NONE, 0.0), |u| (u.id() as u32, edge_to(graph, i, u.id())));
            }
        } else {
            // Every land cell now lies above its receiver, so its lowest neighbor is lower too.
            let heights = &*elevation;
            let lowest = par::map(land.len(), |k| {
                let (edge, j) = graph
                    .neighbors(CellId(land[k]))
                    .min_by(|a, b| {
                        heights[a.1.0 as usize]
                            .total_cmp(&heights[b.1.0 as usize])
                            .then(a.1.0.cmp(&b.1.0))
                    })
                    .expect("cells have neighbors");
                (j.0, edges[edge.id()])
            });
            for (&i, found) in land.iter().zip(lowest) {
                receiver[i as usize] = found;
            }
            let buffers = (&mut donors[..], &mut list, &mut next, &mut stack);
            receivers_first(&receiver, &land, &coast, buffers, &mut order);
        }
        drained.clone_from(&cell_units);
        for &i in order.iter().rev() {
            let (j, _) = receiver[i as usize];
            if j != NONE && elevation[i as usize] > 0.0 {
                drained[j as usize] += drained[i as usize];
            }
        }
        // Receivers first: each cell is solved against the new height of its receiver.
        for &i in &order {
            let i = i as usize;
            let (j, distance) = receiver[i];
            if j == NONE || elevation[i] <= 0.0 {
                continue;
            }
            let f =
                TIME_STEP * libm::powf(drained[i], AREA_EXPONENT) * (mean_edge as f32 / distance);
            let base = elevation[j as usize].max(0.0);
            // Strictly above the receiver, so the eroded order has no flats.
            elevation[i] =
                ((elevation[i] + TIME_STEP * uplift[i] + f * base) / (1.0 + f)).max(base + 1e-6);
        }
    }

    progress.step(BuildStep::Elevation(ElevationStep::Valleys));
    // Valleys deepen with the logarithm of the drained area and the square of the height, so
    // ranges are dissected and lowlands barely touched.
    elevation.copy_from_slice(&original);
    for &i in &order {
        let i = i as usize;
        if original[i] <= 0.0 || drained[i] <= VALLEY_HEAD_AREA {
            continue;
        }
        let depth = config.valley_depth
            * original[i]
            * original[i]
            * libm::logf(drained[i] / VALLEY_HEAD_AREA);
        let carved = (original[i] - depth).max(original[i] * VALLEY_FLOOR);
        let (j, _) = receiver[i];
        elevation[i] = if j == NONE {
            carved
        } else {
            carved.max(elevation[j as usize].min(original[i]))
        };
    }
    for _ in 0..config.sediment_passes {
        transport(
            &mut *elevation,
            &order,
            &receiver,
            &drained,
            &cell_units,
            mean_edge,
            config,
        );
    }
}

/// Moves sediment down the drainage, donors first: a cell whose load is below the capacity,
/// proportional to `sqrt(A)` times the slope to its receiver, erodes towards it; above, it
/// deposits the excess. Cells never rise above their lowest donor nor sink below their
/// receiver, lake outlets (cells with a lower donor) are left alone and sediment reaching a
/// depression stays there, so no depression appears or drains.
#[allow(clippy::too_many_arguments)]
fn transport(
    elevation: &mut [f32],
    order: &[u32],
    receiver: &[(u32, f32)],
    drained: &[f32],
    cell_units: &[f32],
    mean_edge: f64,
    config: &ElevationConfig,
) {
    let n = elevation.len();
    let mut load = vec![0.0f32; n];
    let mut lowest_donor = vec![f32::INFINITY; n];
    for &i in order.iter().rev() {
        let i = i as usize;
        let (j, distance) = receiver[i];
        if elevation[i] <= 0.0 || j == NONE {
            continue;
        }
        let j = j as usize;
        let below = elevation[j].max(0.0);
        let cells = cell_units[i];
        let mut q = load[i];
        if elevation[i] <= below {
            q = 0.0;
        } else if lowest_donor[i] >= elevation[i] {
            let slope = (elevation[i] - below) / distance * mean_edge as f32;
            let capacity = config.sediment_capacity * libm::sqrtf(drained[i]) * slope;
            if q < capacity {
                let eroded = (SEDIMENT_RATE * (capacity - q) / cells)
                    .min(elevation[i] - below - 1e-6)
                    .max(0.0);
                elevation[i] -= eroded;
                q += eroded * cells;
            } else {
                let deposited = (SEDIMENT_RATE * (q - capacity) / cells)
                    .min(lowest_donor[i] - 1e-6 - elevation[i])
                    .max(0.0);
                elevation[i] += deposited;
                q -= deposited * cells;
            }
        }
        lowest_donor[j] = lowest_donor[j].min(elevation[i]);
        load[j] += q;
    }
}

/// Length of the side from cell `i` to its neighbor `j`.
fn edge_to(graph: &WorldGraph, i: usize, j: usize) -> f32 {
    graph
        .neighbors(CellId(i as u32))
        .find(|&(_, k)| k.0 as usize == j)
        .map(|(edge, _)| graph.edge_distance()[edge.id()])
        .expect("the flood reaches a cell from a neighbor")
}

/// Cells of the receiver forest, each after its receiver: depth-first from the roots over the
/// donors, gathered by counting sort. Only `land` cells have receivers, and only `coast` cells
/// can be roots with donors.
fn receivers_first(
    receiver: &[(u32, f32)],
    land: &[u32],
    coast: &[u32],
    (donors, list, next, stack): (&mut [u32], &mut Vec<u32>, &mut Vec<u32>, &mut Vec<u32>),
    order: &mut Vec<u32>,
) {
    let n = receiver.len();
    donors.fill(0);
    for &i in land {
        let j = receiver[i as usize].0;
        if j != NONE {
            donors[j as usize + 1] += 1;
        }
    }
    for k in 0..n {
        donors[k + 1] += donors[k];
    }
    list.resize(donors[n] as usize, 0);
    next.clear();
    next.extend_from_slice(&donors[..n]);
    for &i in land {
        let j = receiver[i as usize].0;
        if j != NONE {
            list[next[j as usize] as usize] = i;
            next[j as usize] += 1;
        }
    }
    order.clear();
    stack.clear();
    // Roots without donors (the open sea) would only add idle cells to the order.
    stack.extend(coast.iter().copied().filter(|&i| {
        receiver[i as usize].0 == NONE && donors[i as usize] < donors[i as usize + 1]
    }));
    while let Some(c) = stack.pop() {
        order.push(c);
        let c = c as usize;
        stack.extend_from_slice(&list[donors[c] as usize..donors[c + 1] as usize]);
    }
}
