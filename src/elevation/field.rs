//! Raw elevation field: crust freeboard, uplift and fractal detail, then relaxation and the
//! extra detail on mountains and sea floors.

use noise::{Fbm, MultiFractal, OpenSimplex};

use super::ElevationConfig;
use crate::placement::distance_from;
use crate::sample::NoiseDomain;
use crate::{CellId, TectonicsLayer, WorldGraph, quantile};

fn smoothstep(edge0: f32, edge1: f32, x: f32) -> f32 {
    if edge1 <= edge0 {
        return if x > edge0 { 1.0 } else { 0.0 };
    }
    let t = ((x - edge0) / (edge1 - edge0)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// Freeboard sloping from oceanic to continental crust, plus uplift and active margin ranges,
/// plus fractal detail damped where the uplift is strong so that ranges keep their shape. The
/// ranges only raise cells already above the sea level of the field without them, so they
/// leave the land area, and with it the sea level, as it was.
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
    let domain = NoiseDomain::new(graph);
    let mut raw: Vec<f32> = graph
        .cell_position()
        .iter()
        .zip(tectonics.cell_continentality())
        .zip(tectonics.cell_uplift())
        .map(|((&p, &continentality), &uplift)| {
            let base = config.continental_freeboard * smoothstep(-shelf, shelf, continentality);
            let detail = domain.get(&noise, p, 1.0) as f32;
            let weight = config.noise_weight / (1.0 + config.tectonic_dominance * uplift.abs());
            base + uplift + weight * detail
        })
        .collect();
    let sea = quantile::area_quantile(&raw, graph.cell_area(), config.ocean_ratio);
    for (value, range) in raw
        .iter_mut()
        .zip(active_margin_ranges(graph, tectonics, config))
    {
        if *value > sea {
            *value += range;
        }
    }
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
    let active: Vec<CellId> = (0..n)
        .filter(|&i| {
            continentality[i] <= 0.0
                && graph.neighbors(CellId(i as u32)).any(|(e, j)| {
                    let j = j.0 as usize;
                    let outward = -graph.edge_direction()[e.id()];
                    continentality[j] > 0.0
                        && motion(j).dot(outward) > config.active_margin_threshold
                })
        })
        .map(|i| CellId(i as u32))
        .collect();
    let distance = distance_from(graph, &active).expect("active margins are cells of the graph");
    (0..n)
        .map(|i| {
            if continentality[i] <= 0.0 {
                return 0.0;
            }
            let x = (distance[i] - config.active_margin_distance) / config.active_margin_width;
            config.active_margin_height * libm::expf(-x * x)
        })
        .collect()
}

/// Moves each cell towards the mean of its neighbors, weighted by `l_ij / d_ij` (the finite
/// volume weight of the shared side).
pub(super) fn relax(graph: &WorldGraph, raw: &mut [f32], config: &ElevationConfig) {
    let mut next = raw.to_vec();
    for _ in 0..config.relaxation_passes {
        for (i, value) in next.iter_mut().enumerate() {
            let (mut sum, mut weights) = (0.0f32, 0.0f32);
            for (edge, j) in graph.neighbors(CellId(i as u32)) {
                let w = graph.edge_shared_length()[edge.id()] / graph.edge_distance()[edge.id()];
                sum += w * raw[j.0 as usize];
                weights += w;
            }
            *value = raw[i] + config.relaxation_strength * (sum / weights - raw[i]);
        }
        raw.copy_from_slice(&next);
    }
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
    let mountain = quantile::area_quantile(raw, areas, 1.0 - config.detail_extreme_fraction);
    let floor = quantile::area_quantile(raw, areas, config.detail_extreme_fraction);
    let noise = OpenSimplex::new(noise_seed);
    let frequency = f64::from(config.detail_noise_frequency);
    let domain = NoiseDomain::new(graph);
    for (value, &p) in raw.iter_mut().zip(graph.cell_position()) {
        if *value < mountain && *value > floor {
            continue;
        }
        *value += config.detail_noise_weight * domain.get(&noise, p, frequency) as f32;
    }
}
