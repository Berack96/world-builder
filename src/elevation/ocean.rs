//! Ocean mask: cells below sea level connected, below sea level, to oceanic crust, in seas
//! large enough to be an ocean.

use bergraph::VertexId;
use bergraph::graph_visit::MultiSourceBfs;

use crate::{CellId, Crust, TectonicsLayer, WorldGraph};

pub(super) fn ocean(
    graph: &WorldGraph,
    tectonics: &TectonicsLayer,
    elevation: &[f32],
    min_fraction: f32,
) -> Vec<bool> {
    let submerged = graph
        .topology()
        .filtered_view(|v, _| elevation[v.id()] <= 0.0, |_| true);
    let sources = (0..graph.cell_count())
        .filter(|&i| elevation[i as usize] <= 0.0 && tectonics.crust(CellId(i)) == Crust::Oceanic)
        .map(|i| VertexId::new(i as usize));
    let mut ocean = vec![false; elevation.len()];
    for (vertex, _) in MultiSourceBfs
        .visit(&submerged, sources)
        .expect("sources are submerged cells of the graph")
    {
        ocean[vertex.id()] = true;
    }
    drop_small_seas(graph, &mut ocean, min_fraction);
    ocean
}

/// Leaves out of the ocean every connected sea below `min_fraction` of the sea area, except
/// the largest and those reaching the edge of the map, which go on beyond it, so enclosed
/// basins go to hydrology as depressions.
fn drop_small_seas(graph: &WorldGraph, ocean: &mut [bool], min_fraction: f32) {
    let areas = graph.cell_area();
    let edge = graph.cell_is_boundary();
    let mut sea = vec![u32::MAX; ocean.len()];
    let mut sea_area: Vec<f32> = Vec::new();
    let mut open = Vec::new();
    let mut stack = Vec::new();
    for start in 0..ocean.len() {
        if !ocean[start] || sea[start] != u32::MAX {
            continue;
        }
        let id = sea_area.len() as u32;
        let (mut area, mut reaches_edge) = (0.0, false);
        sea[start] = id;
        stack.push(start);
        while let Some(c) = stack.pop() {
            area += areas[c];
            reaches_edge |= edge[c];
            for (_, j) in graph.neighbors(CellId(c as u32)) {
                let j = j.0 as usize;
                if ocean[j] && sea[j] == u32::MAX {
                    sea[j] = id;
                    stack.push(j);
                }
            }
        }
        sea_area.push(area);
        open.push(reaches_edge);
    }
    let total: f32 = sea_area.iter().sum();
    let largest = sea_area.iter().copied().fold(0.0, f32::max);
    for (is_ocean, &id) in ocean.iter_mut().zip(&sea) {
        let id = id as usize;
        if *is_ocean && !open[id] && sea_area[id] < largest && sea_area[id] < min_fraction * total {
            *is_ocean = false;
        }
    }
}
