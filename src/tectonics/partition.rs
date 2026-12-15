//! Continental crust from noise and plates grown as a weighted, noise-warped Voronoi diagram.

use noise::{Fbm, MultiFractal, OpenSimplex};
use rand_core::Rng;
use rand_pcg::Pcg64;

use super::TectonicsConfig;
use crate::sample::{NoiseDomain, highest_frequency};
use crate::{CellId, WorldGraph, par, quantile, seed};

/// Lowest factor the warp noise may scale an edge cost by, so that it never vanishes.
const MIN_WARP_FACTOR: f64 = 0.05;

/// Seed for the continental crust noise, drawn from `rng` before plate setup.
pub(super) fn continent_seed(rng: &mut Pcg64) -> u32 {
    rng.next_u32()
}

/// Noise value minus the threshold that leaves `continental_fraction` of the area above it.
pub(super) fn continentality(
    graph: &WorldGraph,
    config: &TectonicsConfig,
    noise_seed: u32,
) -> Vec<f32> {
    let noise = Fbm::<OpenSimplex>::new(noise_seed)
        .set_octaves(config.continent_noise_octaves as usize)
        .set_frequency(f64::from(config.continent_noise_frequency));
    let domain = NoiseDomain::new(graph);
    let mut values = domain.field(graph, &noise, 1.0, highest_frequency(&noise));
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
    par::for_each_mut(&mut values, |_, v| *v -= threshold);
    values
}

/// 4-ary min-heap ordered by lowest cost, then lowest cell.
struct MinHeap4 {
    data: Vec<(f64, u32)>,
}

impl MinHeap4 {
    fn with_capacity(cap: usize) -> Self {
        Self {
            data: Vec::with_capacity(cap),
        }
    }

    #[inline]
    fn less(a: (f64, u32), b: (f64, u32)) -> bool {
        a.0 < b.0 || (a.0 == b.0 && a.1 < b.1)
    }

    #[inline]
    fn push(&mut self, item: (f64, u32)) {
        let mut idx = self.data.len();
        self.data.push(item);
        while idx > 0 {
            let parent = (idx - 1) >> 2;
            let p = self.data[parent];
            if Self::less(item, p) {
                self.data[idx] = p;
                idx = parent;
            } else {
                break;
            }
        }
        self.data[idx] = item;
    }

    #[inline]
    fn pop(&mut self) -> Option<(f64, u32)> {
        let top = *self.data.first()?;
        let last = self.data.pop().expect("non-empty");
        let len = self.data.len();
        if len > 0 {
            let mut idx = 0;
            loop {
                let first = (idx << 2) + 1;
                if first >= len {
                    break;
                }
                let mut best = first;
                let end = (first + 4).min(len);
                for c in (first + 1)..end {
                    if Self::less(self.data[c], self.data[best]) {
                        best = c;
                    }
                }
                if Self::less(self.data[best], last) {
                    self.data[idx] = self.data[best];
                    idx = best;
                } else {
                    break;
                }
            }
            self.data[idx] = last;
        }
        Some(top)
    }
}

/// Random draws for [`grow_plates`], taken sequentially from `rng`.
pub(super) struct PlateSetup {
    seed_cells: Vec<u32>,
    weights: Vec<f64>,
    warp_seed: u32,
}

/// Draws the plate seed cells, growth weights and warp seed from `rng`.
pub(super) fn prepare_plates(
    graph: &WorldGraph,
    config: &TectonicsConfig,
    rng: &mut Pcg64,
) -> PlateSetup {
    let n = graph.cell_count() as usize;
    let mut seen = vec![false; n];
    let mut seed_cells = Vec::with_capacity(config.plate_count as usize);
    while seed_cells.len() < config.plate_count as usize {
        let cell = (rng.next_u64() % n as u64) as usize;
        if !seen[cell] {
            seen[cell] = true;
            seed_cells.push(cell as u32);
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
    let warp_seed = rng.next_u32();
    PlateSetup {
        seed_cells,
        weights,
        warp_seed,
    }
}

/// Plate of each cell: Dijkstra from one random seed per plate, where crossing an edge costs
/// its length times a warp noise, divided by the growth weight `2^(u * variance)` of the plate.
pub(super) fn grow_plates(
    graph: &WorldGraph,
    config: &TectonicsConfig,
    setup: PlateSetup,
) -> Vec<u16> {
    let n = graph.cell_count() as usize;
    let mut plate = vec![u16::MAX; n];
    let mut cost = vec![f64::INFINITY; n];
    let mut heap = MinHeap4::with_capacity(n / 8 + config.plate_count as usize);
    for (id, cell) in setup.seed_cells.into_iter().enumerate() {
        plate[cell as usize] = id as u16;
        cost[cell as usize] = 0.0;
        heap.push((0.0, cell));
    }
    let weights = setup.weights;

    let warp = OpenSimplex::new(setup.warp_seed);
    let frequency = f64::from(config.boundary_warp_frequency);
    let strength = f64::from(config.boundary_warp_strength);
    let domain = NoiseDomain::new(graph);
    let warp_raw = domain.field(graph, &warp, frequency, 1.0);
    let warp_factor: Vec<f64> = par::map(n, |i| {
        (1.0 + strength * f64::from(warp_raw[i])).max(MIN_WARP_FACTOR)
    });

    let edge_distance = graph.edge_distance();
    while let Some((current, cell)) = heap.pop() {
        if current > cost[cell as usize] {
            continue;
        }
        let owner = plate[cell as usize];
        let weight = weights[owner as usize];
        for (edge, next) in graph.neighbors(CellId(cell)) {
            let j = next.0 as usize;
            let step = f64::from(edge_distance[edge.id()]) * warp_factor[j] / weight;
            let next_cost = current + step;
            if next_cost < cost[j] {
                cost[j] = next_cost;
                plate[j] = owner;
                heap.push((next_cost, next.0));
            }
        }
    }
    plate
}
