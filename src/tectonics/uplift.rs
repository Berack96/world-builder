//! Signed uplift: each landform decays with the geodesic distance from its margin cells,
//! measured inside their own plate.

use bergraph::VertexId;
use bergraph::graph_visit::MultiSourceDijkstra;

use super::TectonicsConfig;
use super::boundaries::Feature;
use crate::{CellId, WorldGraph, par};

#[inline]
fn gaussian(x: f64) -> f64 {
    libm::exp(-x * x)
}

#[derive(Clone, Copy)]
enum Shape {
    Gaussian { width: f64 },
    ShiftedGaussian { offset: f64, width: f64 },
    Exponential { width: f64 },
}

impl Shape {
    #[inline]
    fn eval(self, d: f64) -> f64 {
        match self {
            Self::Gaussian { width } => gaussian(d / width),
            Self::ShiftedGaussian { offset, width } => gaussian((d - offset) / width),
            Self::Exponential { width } => libm::exp(-d / width),
        }
    }
}

/// Amplitude, profile over the distance and largest distance reached, per feature.
fn profile(feature: Feature, config: &TectonicsConfig) -> (f64, Shape, f64) {
    let w = |width: f32| f64::from(width);
    match feature {
        Feature::Collision => {
            let width = w(config.collision_width);
            (1.0, Shape::Gaussian { width }, 3.0 * width)
        }
        Feature::Arc => {
            let (offset, width) = (w(config.arc_offset), w(config.arc_width));
            (
                0.7,
                Shape::ShiftedGaussian { offset, width },
                offset + 3.0 * width,
            )
        }
        Feature::Trench => {
            let width = w(config.trench_width);
            (-0.8, Shape::Gaussian { width }, 3.0 * width)
        }
        Feature::Ridge => {
            let width = w(config.ridge_width);
            (0.4, Shape::Exponential { width }, 5.0 * width)
        }
        Feature::Rift => {
            let width = w(config.rift_width);
            (-0.4, Shape::Gaussian { width }, 3.0 * width)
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
    // Each feature on its own, summed in feature order.
    let contributions = par::map(features.len(), |k| {
        let cells = &sources[features[k] as usize];
        if cells.is_empty() {
            return Vec::new();
        }
        let mut strength = vec![0.0f32; n];
        for &(cell, s) in cells {
            strength[cell.0 as usize] = s;
        }
        let (amplitude, shape, reach) = profile(features[k], config);
        MultiSourceDijkstra::new(reach)
            .visit(
                &view,
                cells.iter().map(|&(c, _)| VertexId::new(c.0 as usize)),
                |e| f64::from(graph.edge_distance()[e.key.id()]),
            )
            .expect("margin cells are cells of the graph")
            .into_iter()
            .map(|(vertex, at)| {
                let s = f64::from(strength[at.source.id()]);
                (vertex.id(), amplitude * s * shape.eval(at.distance))
            })
            .collect()
    });
    for (i, u) in contributions.into_iter().flatten() {
        uplift[i] += u;
    }
    let intensity = f64::from(config.uplift_intensity);
    uplift.iter().map(|&u| (u * intensity) as f32).collect()
}
