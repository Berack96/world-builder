//! Raw elevation field: crust freeboard, uplift and fractal detail, then relaxation and the
//! extra detail on mountains and sea floors.

use bergraph::VertexId;
use bergraph::graph_visit::MultiSourceDijkstra;
use noise::{Fbm, MultiFractal, OpenSimplex};

use super::ElevationConfig;
use crate::sample::{NoiseDomain, highest_frequency};
use crate::{CellId, TectonicsLayer, WorldGraph, par, quantile};

fn smoothstep(edge0: f32, edge1: f32, x: f32) -> f32 {
    if edge1 <= edge0 {
        return if x > edge0 { 1.0 } else { 0.0 };
    }
    let t = ((x - edge0) / (edge1 - edge0)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// Freeboard sloping from oceanic to continental crust, plus uplift and active margin ranges,
/// plus fractal detail damped where the uplift is strong so that ranges keep their shape. The
/// ranges only raise cells above the sea level of the field without them, though relaxation
/// still spreads them onto part of the shelf.
pub(super) fn raw(
    graph: &WorldGraph,
    tectonics: &TectonicsLayer,
    config: &ElevationConfig,
    noise_seed: u32,
) -> Vec<f32> {
    let noise = Fbm::<OpenSimplex>::new(noise_seed)
        .set_octaves(config.noise_octaves as usize)
        .set_frequency(f64::from(config.noise_frequency))
        .set_persistence(f64::from(config.noise_persistence))
        .set_lacunarity(f64::from(config.noise_lacunarity));
    let shelf = config.shelf_width;
    let (detail, ranges) = par::join(
        || NoiseDomain::new(graph).field(graph, &noise, 1.0, highest_frequency(&noise)),
        || active_margin_ranges(graph, tectonics, config),
    );
    let (continentality, uplift) = (tectonics.cell_continentality(), tectonics.cell_uplift());
    let mut raw = par::map(continentality.len(), |i| {
        let base = config.continental_freeboard * smoothstep(-shelf, shelf, continentality[i]);
        let detail = detail[i];
        let weight = config.noise_weight / (1.0 + config.tectonic_dominance * uplift[i].abs());
        base + uplift[i] + weight * detail
    });
    let sea = quantile::area_quantile(&raw, graph.cell_area(), config.ocean_ratio);
    par::for_each_mut(&mut raw, |i, value| {
        if *value > sea {
            *value += ranges[i];
        }
    });
    raw
}

/// Gaussian ranges on the continental crust, centred `active_margin_distance` inland from the
/// oceanic cells its plate moves towards: the leading edge of a continent over subducting
/// ocean, like the Andes; trailing edges stay passive margins.
fn active_margin_ranges(
    graph: &WorldGraph,
    tectonics: &TectonicsLayer,
    config: &ElevationConfig,
) -> Vec<f32> {
    let n = graph.cell_count() as usize;
    if config.active_margin_height == 0.0 {
        return vec![0.0; n];
    }
    let continentality = tectonics.cell_continentality();
    let motion = |j: usize| {
        let plate = tectonics.cell_plate()[j] as usize;
        match tectonics.plate_euler_pole().get(plate) {
            Some(pole) => pole.cross(graph.cell_position()[j]).normalize_or_zero(),
            None => {
                let v = tectonics.plate_velocity()[plate];
                // The torus flips its basis where north.y = -1: the velocity is in the unflipped one.
                let (east, north) = (graph.cell_tangent_east()[j], graph.cell_tangent_north()[j]);
                (east * v.x + north * v.y) * north.y
            }
        }
    };
    const CHUNK: usize = 8192;
    let active: Vec<CellId> = par::map(n.div_ceil(CHUNK), |c| {
        let start = c * CHUNK;
        let end = (start + CHUNK).min(n);
        let mut found = Vec::new();
        for i in start..end {
            if continentality[i] <= 0.0
                && graph.neighbors(CellId(i as u32)).any(|(e, j)| {
                    let j = j.0 as usize;
                    let outward = -graph.edge_direction()[e.id()];
                    continentality[j] > 0.0
                        && motion(j).dot(outward) > config.active_margin_threshold
                })
            {
                found.push(CellId(i as u32));
            }
        }
        found
    })
    .into_iter()
    .flatten()
    .collect();
    let mut is_active = vec![false; n];
    for c in &active {
        is_active[c.0 as usize] = true;
    }
    // Only the continental cells within the reach of the Gaussian need a distance, over land.
    let reach = config.active_margin_distance + 4.0 * config.active_margin_width;
    let mut ranges = vec![0.0f32; n];
    let view = graph.topology().filtered_view(
        |v, _| continentality[v.id()] > 0.0 || is_active[v.id()],
        |_| true,
    );
    let edge_distance = graph.edge_distance();
    for (v, at) in MultiSourceDijkstra::new(f64::from(reach))
        .visit(
            &view,
            active.iter().map(|c| VertexId::new(c.0 as usize)),
            |e| f64::from(edge_distance[e.key.id()]),
        )
        .expect("active margins are cells of the graph")
    {
        let i = v.id();
        if continentality[i] > 0.0 {
            let x =
                (at.distance as f32 - config.active_margin_distance) / config.active_margin_width;
            ranges[i] = config.active_margin_height * libm::expf(-x * x);
        }
    }
    ranges
}

/// Moves each cell towards the mean of its neighbors, weighted by `l_ij / d_ij` (the finite
/// volume weight of the shared side).
pub(super) fn relax(graph: &WorldGraph, raw: &mut [f32], config: &ElevationConfig) {
    if config.relaxation_passes == 0 {
        return;
    }
    let shared = graph.edge_shared_length();
    let dist = graph.edge_distance();
    let strength = config.relaxation_strength;
    let mut buf_a = raw.to_vec();
    let mut buf_b = vec![0.0f32; raw.len()];
    for _ in 0..config.relaxation_passes {
        let src = &buf_a;
        par::for_each_mut(&mut buf_b, |i, slot| {
            let (mut sum, mut weights) = (0.0f32, 0.0f32);
            for (edge, j) in graph.neighbors(CellId(i as u32)) {
                let w = shared[edge.id()] / dist[edge.id()];
                sum += w * src[j.0 as usize];
                weights += w;
            }
            *slot = src[i] + strength * (sum / weights - src[i]);
        });
        std::mem::swap(&mut buf_a, &mut buf_b);
    }
    raw.copy_from_slice(&buf_a);
}

/// High-frequency noise on the highest and lowest `detail_extreme_fraction` of the area only:
/// plains and shelves stay smooth.
pub(super) fn add_extreme_detail(
    graph: &WorldGraph,
    raw: &mut [f32],
    config: &ElevationConfig,
    noise_seed: u32,
) {
    if config.detail_noise_weight == 0.0 {
        return;
    }
    let areas = graph.cell_area();
    let fraction = config.detail_extreme_fraction;
    let [mountain, floor] = quantile::area_quantiles(raw, areas, [1.0 - fraction, fraction]);
    let noise = OpenSimplex::new(noise_seed);
    let frequency = f64::from(config.detail_noise_frequency);
    let domain = NoiseDomain::new(graph);
    par::for_each_mut(raw, |i, value| {
        if *value < mountain && *value > floor {
            return;
        }
        let p = graph.cell_position()[i];
        *value += config.detail_noise_weight * domain.get(&noise, p, frequency) as f32;
    });
}
