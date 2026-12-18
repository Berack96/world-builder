//! Priority-Flood from the ocean, and the water balance that turns each depression into an
//! overflowing lake, an endorheic lake or a spurious depression filled by the flood.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use bergraph::VertexId;
use bergraph::graph_visit::{PriorityFlood, PriorityFloodBuffers};

use super::{NONE, Water, sortable};
use crate::{CellId, WorldGraph, par};

/// Drainage of one pass: the flood and the lakes its water balance keeps.
pub(super) struct Drainage {
    /// Cell each cell drains to, the one that flooded it; [`NONE`] on the ocean and lakes
    /// with no outlet.
    pub(super) down: Vec<u32>,
    /// Lake of each cell, or [`NONE`].
    pub(super) lake: Vec<u32>,
    /// Water level of each lake.
    pub(super) lake_level: Vec<f32>,
    /// Cells on a river or a lake the river crosses.
    pub(super) visible: Vec<bool>,
    /// Spill cell and lowest elevation of each depression that is not a lake.
    pub(super) spurious: Vec<(u32, f32)>,
    /// Number of lakes with no outlet, numbered before the overflowing ones.
    pub(super) endorheic: usize,
}

/// What the water balance makes of a depression.
enum Fate {
    Spurious,
    Overflowing,
    Endorheic(Vec<u32>, f32),
}

/// Floods `elevation` from the ocean (the lowest cell, as a lake, when there is none) and
/// decides each depression by its water balance. Endorheic lakes become sinks and the flood is
/// repeated, since the cells around them now drain into them, until no new one appears. The
/// lakes with no outlet of `previous`, a drainage of nearly the same terrain, start as sinks.
pub(super) fn drain(
    graph: &WorldGraph,
    elevation: &[f32],
    water: &Water,
    previous: Option<&Drainage>,
) -> Drainage {
    let n = elevation.len();
    let mut lake = vec![NONE; n];
    let mut lake_level = Vec::new();
    if let Some(previous) = previous {
        for (l, p) in lake.iter_mut().zip(&previous.lake) {
            if (*p as usize) < previous.endorheic {
                *l = *p;
            }
        }
        lake_level.extend_from_slice(&previous.lake_level[..previous.endorheic]);
    } else if !water.is_ocean.contains(&true) {
        let lowest = (0..n as u32)
            .min_by(|&a, &b| {
                elevation[a as usize]
                    .total_cmp(&elevation[b as usize])
                    .then(a.cmp(&b))
            })
            .expect("the graph has cells");
        lake[lowest as usize] = 0;
        lake_level.push(elevation[lowest as usize]);
    }
    let mut queued = vec![false; n];
    let mut flood_buffers = PriorityFloodBuffers::default();
    loop {
        let surface = |i: usize| {
            if lake[i] == NONE {
                elevation[i]
            } else {
                lake_level[lake[i] as usize]
            }
        };
        // Ocean cells surrounded by seeds flood nothing, so the flood leaves them out.
        let is_seed = |i: usize| water.is_ocean[i] || lake[i] != NONE;
        let keep: Vec<bool> = par::map(n, |i| {
            !water.is_ocean[i]
                || graph
                    .neighbors(CellId(i as u32))
                    .any(|(_, j)| !is_seed(j.0 as usize))
        });
        let view = graph
            .topology()
            .filtered_view(|v, _| keep[v.id()], |_| true);
        let seeds = (0..n).filter(|&i| keep[i] && is_seed(i)).map(VertexId::new);
        let mut order = Vec::with_capacity(n / 2);
        let mut down = vec![NONE; n];
        let mut level = vec![0.0f32; n];
        PriorityFlood
            .visit_each_with(
                &mut flood_buffers,
                &view,
                seeds,
                |v| f64::from(surface(v.id())),
                |vertex, flooded| {
                    let i = vertex.id();
                    order.push(i as u32);
                    level[i] = flooded.level as f32;
                    down[i] = flooded.from.map_or(NONE, |v| v.id() as u32);
                },
            )
            .expect("seeds are cells of the graph");

        // Depressions: adjacent flooded cells at the same level, numbered in flood order, so
        // the first cell of each is its earliest flooded, the one draining out of it.
        let flooded = |i: usize| down[i] != NONE && level[i] > elevation[i];
        let mut depression = vec![NONE; n];
        let mut members: Vec<Vec<u32>> = Vec::new();
        for &start in &order {
            if !flooded(start as usize) || depression[start as usize] != NONE {
                continue;
            }
            let id = members.len() as u32;
            depression[start as usize] = id;
            let mut cells = vec![start];
            let mut next = 0;
            while let Some(&c) = cells.get(next) {
                next += 1;
                for (_, j) in graph.neighbors(CellId(c)) {
                    let j = j.0 as usize;
                    if depression[j] == NONE && flooded(j) && level[j] == level[c as usize] {
                        depression[j] = id;
                        cells.push(j as u32);
                    }
                }
            }
            members.push(cells);
        }

        let mut discharge: Vec<f32> = water.rain.clone();
        let mut visible = vec![false; n];
        let mut fates: Vec<Fate> = Vec::with_capacity(members.len());
        fates.resize_with(members.len(), || Fate::Spurious);
        for &c in order.iter().rev() {
            let c = c as usize;
            if water.is_ocean[c] {
                continue;
            }
            if discharge[c] >= water.threshold && elevation[c] >= water.min_source {
                visible[c] = true;
            }
            let id = depression[c];
            let mut out = discharge[c];
            let mut target = down[c];
            if id != NONE {
                let cells = &members[id as usize];
                if cells[0] as usize == c {
                    let evaporation: f32 =
                        cells.iter().map(|&i| water.evaporation[i as usize]).sum();
                    // A basin collecting less than a river's worth of water stays a filled plain.
                    let fate = if out < water.threshold {
                        Fate::Spurious
                    } else if out >= evaporation {
                        out -= evaporation;
                        visible[c] = true;
                        Fate::Overflowing
                    } else {
                        match endorheic(
                            graph,
                            elevation,
                            water,
                            &depression,
                            cells,
                            out,
                            &mut queued,
                        ) {
                            Some((lake_cells, lake_level)) => {
                                out = 0.0;
                                Fate::Endorheic(lake_cells, lake_level)
                            }
                            None => Fate::Spurious,
                        }
                    };
                    fates[id as usize] = fate;
                } else if depression[target as usize] != id {
                    // A second outlet at the same level: its water joins the first one.
                    target = cells[0];
                }
            }
            if target == NONE || water.is_ocean[target as usize] {
                continue;
            }
            let t = target as usize;
            discharge[t] += out;
            visible[t] |= visible[c];
        }

        let mut new_lakes = false;
        for fate in &mut fates {
            if let Fate::Endorheic(cells, level) = fate {
                for &i in cells.iter() {
                    lake[i as usize] = lake_level.len() as u32;
                }
                lake_level.push(*level);
                new_lakes = true;
            }
        }
        if new_lakes {
            continue;
        }
        let endorheic = lake_level.len();
        let mut spurious = Vec::new();
        for (cells, fate) in members.iter().zip(&fates) {
            if let Fate::Overflowing = fate {
                for &i in cells {
                    lake[i as usize] = lake_level.len() as u32;
                }
                lake_level.push(level[cells[0] as usize]);
            } else {
                let floor = cells
                    .iter()
                    .map(|&i| elevation[i as usize])
                    .fold(f32::INFINITY, f32::min);
                spurious.push((down[cells[0] as usize], floor));
            }
        }
        return Drainage {
            down,
            lake,
            lake_level,
            visible,
            spurious,
            endorheic,
        };
    }
}

/// Lake that the `inflow` of a depression sustains: filled from its lowest cell, in flood
/// order, while the evaporation over the lake stays below the inflow; `None` if even the
/// lowest cell evaporates more. Every cell reached below the final level is part of the lake.
fn endorheic(
    graph: &WorldGraph,
    elevation: &[f32],
    water: &Water,
    depression: &[u32],
    cells: &[u32],
    inflow: f32,
    queued: &mut [bool],
) -> Option<(Vec<u32>, f32)> {
    let id = depression[cells[0] as usize];
    let lowest = cells
        .iter()
        .copied()
        .min_by(|&a, &b| {
            elevation[a as usize]
                .total_cmp(&elevation[b as usize])
                .then(a.cmp(&b))
        })
        .expect("depressions are not empty");
    let mut heap = BinaryHeap::from([Reverse((sortable(elevation[lowest as usize]), lowest))]);
    let mut touched = vec![lowest];
    queued[lowest as usize] = true;
    let mut lake = Vec::new();
    let mut level = f32::NEG_INFINITY;
    let mut evaporation = 0.0;
    while let Some(Reverse((_, c))) = heap.pop() {
        let height = elevation[c as usize].max(level);
        if height > level && evaporation + water.evaporation[c as usize] > inflow {
            break;
        }
        level = height;
        evaporation += water.evaporation[c as usize];
        lake.push(c);
        for (_, j) in graph.neighbors(CellId(c)) {
            if depression[j.0 as usize] == id && !queued[j.0 as usize] {
                queued[j.0 as usize] = true;
                touched.push(j.0);
                let height = elevation[j.0 as usize].max(level);
                heap.push(Reverse((sortable(height), j.0)));
            }
        }
    }
    for i in touched {
        queued[i as usize] = false;
    }
    (!lake.is_empty()).then_some((lake, level))
}
