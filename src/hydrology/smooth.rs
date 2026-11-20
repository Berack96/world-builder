//! Smoothing of the lakes left after carving: their beds and the rivers and lakes around them
//! are lowered by an amount that fades with the distance from the lake.

use bergraph::VertexId;
use bergraph::graph_visit::MultiSourceDijkstra;

use super::NONE;
use super::flood::Drainage;
use crate::{CellId, WorldGraph};

/// Lowers each lake by `depth`, the rivers and lakes connected to it by `depth` fading to 0 at
/// `distance` from the lake, and the land next to them by the drop of one `distance` step,
/// `depth / steps`; land never goes below sea level.
pub(super) fn smooth(
    graph: &WorldGraph,
    elevation: &mut [f32],
    drainage: &Drainage,
    is_ocean: &[bool],
    (depth, distance, steps): (f32, f32, f32),
) {
    let network = |i: usize| !is_ocean[i] && (drainage.lake[i] != NONE || drainage.visible[i]);
    let view = graph
        .topology()
        .filtered_view(|v, _| network(v.id()), |_| true);
    let lakes = (0..elevation.len())
        .filter(|&i| drainage.lake[i] != NONE)
        .map(VertexId::new);
    let reached = MultiSourceDijkstra::new(f64::from(distance))
        .visit(&view, lakes, |e| {
            f64::from(graph.edge_distance()[e.key.id()])
        })
        .expect("lakes are cells of the network");
    let mut drop = vec![0.0f32; elevation.len()];
    for (vertex, at) in reached {
        let i = vertex.id();
        drop[i] = drop[i].max(depth * (1.0 - at.distance as f32 / distance));
        for (_, j) in graph.neighbors(CellId(i as u32)) {
            let j = j.0 as usize;
            if !network(j) && !is_ocean[j] {
                drop[j] = drop[j].max(depth / steps);
            }
        }
    }
    for (height, drop) in elevation.iter_mut().zip(drop) {
        *height = (*height - drop).max(height.min(0.0));
    }
}
