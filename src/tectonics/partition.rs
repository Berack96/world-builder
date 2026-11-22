//! Continental crust from noise and plates grown as a weighted, noise-warped Voronoi diagram.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use noise::{Fbm, MultiFractal, OpenSimplex};
use rand_core::Rng;
use rand_pcg::Pcg64;

use super::TectonicsConfig;
use crate::sample::NoiseDomain;
use crate::{CellId, WorldGraph, par, quantile, seed};

/// Lowest factor the warp noise may scale an edge cost by, so that it never vanishes.
const MIN_WARP_FACTOR: f64 = 0.05;

/// Noise value minus the threshold that leaves `continental_fraction` of the area above it.
pub(super) fn continentality(
    graph: &WorldGraph,
    config: &TectonicsConfig,
    rng: &mut Pcg64,
) -> Vec<f32> {
    let noise = Fbm::<OpenSimplex>::new(rng.next_u32())
        .set_octaves(config.continent_noise_octaves as usize)
        .set_frequency(f64::from(config.continent_noise_frequency));
    let domain = NoiseDomain::new(graph);
    let positions = graph.cell_position();
    let values = par::map(positions.len(), |i| {
        domain.get(&noise, positions[i], 1.0) as f32
    });
    // At a fraction of 1 the quantile is the lowest value, which `> 0` would leave oceanic.
    let threshold = if config.continental_fraction >= 1.0 {
        values.iter().copied().fold(f32::INFINITY, f32::min) - 1.0
    } else {
        quantile::area_quantile(
            &values,
            graph.cell_area(),
            1.0 - config.continental_fraction,
        )
    };
    values.iter().map(|&v| v - threshold).collect()
}

/// Heap entry ordered by lowest cost, then lowest cell.
struct Entry(f64, u32);

impl PartialEq for Entry {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Entry {}
impl PartialOrd for Entry {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Entry {
    fn cmp(&self, other: &Self) -> Ordering {
        other.0.total_cmp(&self.0).then(other.1.cmp(&self.1))
    }
}

/// Plate of each cell: Dijkstra from one random seed per plate, where crossing an edge costs
/// its length times a warp noise, divided by the growth weight `2^(u * variance)` of the plate.
pub(super) fn grow_plates(
    graph: &WorldGraph,
    config: &TectonicsConfig,
    rng: &mut Pcg64,
) -> Vec<u16> {
    let n = graph.cell_count() as usize;
    let mut plate = vec![u16::MAX; n];
    let mut cost = vec![f64::INFINITY; n];
    let mut heap = BinaryHeap::new();
    let mut seeds = 0;
    while seeds < config.plate_count {
        let cell = (rng.next_u64() % n as u64) as usize;
        if plate[cell] == u16::MAX {
            plate[cell] = seeds as u16;
            cost[cell] = 0.0;
            heap.push(Entry(0.0, cell as u32));
            seeds += 1;
        }
    }
    let weights: Vec<f64> = (0..config.plate_count)
        .map(|_| {
            libm::pow(
                2.0,
                (seed::unit(rng) * 2.0 - 1.0) * f64::from(config.plate_size_variance),
            )
        })
        .collect();

    let warp = OpenSimplex::new(rng.next_u32());
    let frequency = f64::from(config.boundary_warp_frequency);
    let strength = f64::from(config.boundary_warp_strength);
    let domain = NoiseDomain::new(graph);
    let warp_factor: Vec<f64> = graph
        .cell_position()
        .iter()
        .map(|&p| {
            let sample = domain.get(&warp, p, frequency);
            (1.0 + strength * sample).max(MIN_WARP_FACTOR)
        })
        .collect();

    while let Some(Entry(current, cell)) = heap.pop() {
        if current > cost[cell as usize] {
            continue;
        }
        let owner = plate[cell as usize];
        for (edge, next) in graph.neighbors(CellId(cell)) {
            let j = next.0 as usize;
            let step = f64::from(graph.edge_distance()[edge.id()]) * warp_factor[j]
                / weights[owner as usize];
            if current + step < cost[j] {
                cost[j] = current + step;
                plate[j] = owner;
                heap.push(Entry(cost[j], next.0));
            }
        }
    }
    plate
}
