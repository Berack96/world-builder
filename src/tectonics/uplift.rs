//! Signed uplift: each landform decays with the geodesic distance from its margin cells,
//! measured inside their own plate.

use bergraph::VertexId;
use bergraph::graph_visit::MultiSourceDijkstra;

use super::TectonicsConfig;
use super::boundaries::Feature;
use crate::{CellId, WorldGraph};

fn gaussian(x: f64) -> f64 {
    libm::exp(-x * x)
}

/// Amplitude, profile over the distance and largest distance reached, per feature.
fn profile(feature: Feature, config: &TectonicsConfig) -> (f64, Box<dyn Fn(f64) -> f64>, f64) {
    let w = |width: f32| f64::from(width);
    match feature {
        Feature::Collision => {
            let width = w(config.collision_width);
            (1.0, Box::new(move |d| gaussian(d / width)), 3.0 * width)
        }
        Feature::Arc => {
            let (offset, width) = (w(config.arc_offset), w(config.arc_width));
            (
                0.7,
                Box::new(move |d| gaussian((d - offset) / width)),
                offset + 3.0 * width,
            )
        }
        Feature::Trench => {
            let width = w(config.trench_width);
            (-0.8, Box::new(move |d| gaussian(d / width)), 3.0 * width)
        }
        Feature::Ridge => {
            let width = w(config.ridge_width);
            (0.4, Box::new(move |d| libm::exp(-d / width)), 5.0 * width)
        }
        Feature::Rift => {
            let width = w(config.rift_width);
            (-0.4, Box::new(move |d| gaussian(d / width)), 3.0 * width)
        }
    }
}

pub(super) fn uplift(
    graph: &WorldGraph,
    config: &TectonicsConfig,
    plate: &[u16],
    sources: &[Vec<(CellId, f32)>; 5],
) -> Vec<f32> {
    let n = graph.cell_count() as usize;
    let mut uplift = vec![0.0f64; n];
    let view = graph
        .topology()
        .filtered_view(|_, _| true, |e| plate[e.from.id()] == plate[e.to.id()]);
    let features = [
        Feature::Collision,
        Feature::Arc,
        Feature::Trench,
        Feature::Ridge,
        Feature::Rift,
    ];
    let mut strength = vec![0.0f32; n];
    for feature in features {
        let cells = &sources[feature as usize];
        if cells.is_empty() {
            continue;
        }
        for &(cell, s) in cells {
            strength[cell.0 as usize] = s;
        }
        let (amplitude, shape, reach) = profile(feature, config);
        let reached = MultiSourceDijkstra::new(reach)
            .visit(
                &view,
                cells.iter().map(|&(c, _)| VertexId::new(c.0 as usize)),
                |e| f64::from(graph.edge_distance()[e.key.id()]),
            )
            .expect("margin cells are cells of the graph");
        for (vertex, at) in reached {
            let s = f64::from(strength[at.source.id()]);
            uplift[vertex.id()] += amplitude * s * shape(at.distance);
        }
    }
    let intensity = f64::from(config.uplift_intensity);
    uplift.iter().map(|&u| (u * intensity) as f32).collect()
}
