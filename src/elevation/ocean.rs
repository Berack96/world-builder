//! Ocean mask: cells below sea level connected, below sea level, to oceanic crust, in seas
//! large enough to be an ocean.

use crate::{CellId, Crust, TectonicsLayer, WorldGraph};

pub(super) fn ocean(
    graph: &WorldGraph,
    tectonics: &TectonicsLayer,
    elevation: &[f32],
    min_fraction: f32,
) -> Vec<bool> {
    let n = elevation.len();
    let areas = graph.cell_area();
    let edge = graph.cell_is_boundary();
    let mut sea = vec![u32::MAX; n];
    let mut sea_area: Vec<f32> = Vec::new();
    let mut open = Vec::new();
    let mut is_ocean_sea = Vec::new();
    let mut stack = Vec::new();
    for start in 0..n {
        if elevation[start] > 0.0 || sea[start] != u32::MAX {
            continue;
        }
        let id = sea_area.len() as u32;
        let (mut area, mut reaches_edge, mut has_oceanic) = (0.0f32, false, false);
        sea[start] = id;
        stack.push(start);
        while let Some(c) = stack.pop() {
            area += areas[c];
            reaches_edge |= edge[c];
            has_oceanic |= tectonics.crust(CellId(c as u32)) == Crust::Oceanic;
            for (_, j) in graph.neighbors(CellId(c as u32)) {
                let j = j.0 as usize;
                if elevation[j] <= 0.0 && sea[j] == u32::MAX {
                    sea[j] = id;
                    stack.push(j);
                }
            }
        }
        sea_area.push(area);
        open.push(reaches_edge);
        is_ocean_sea.push(has_oceanic);
    }
    let mut total = 0.0f32;
    let mut largest = 0.0f32;
    for (id, &a) in sea_area.iter().enumerate() {
        if is_ocean_sea[id] {
            total += a;
            largest = largest.max(a);
        }
    }
    let threshold = min_fraction * total;
    let keep: Vec<bool> = (0..sea_area.len())
        .map(|id| {
            is_ocean_sea[id] && (open[id] || sea_area[id] >= largest || sea_area[id] >= threshold)
        })
        .collect();
    sea.into_iter()
        .map(|id| id != u32::MAX && keep[id as usize])
        .collect()
}
