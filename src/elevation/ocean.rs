//! Ocean mask: cells below sea level connected, below sea level, to oceanic crust.

use bergraph::VertexId;
use bergraph::graph_visit::MultiSourceBfs;

use crate::{CellId, Crust, TectonicsLayer, WorldGraph};

pub(super) fn ocean(
    graph: &WorldGraph,
    tectonics: &TectonicsLayer,
    elevation: &[f32],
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
    ocean
}
