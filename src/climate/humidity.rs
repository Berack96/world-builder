//! Moisture cycle: air humidity carried by the wind across the cell sides, evaporation from
//! the ocean, rain over land, orographic rain on windward slopes and condensation of the
//! moisture the air can no longer hold.

use glam::Vec3;

use super::{ClimateConfig, Transport};
use crate::{CellId, WorldGraph, WorldgenError, par};

/// Gamma and floor of the moisture capacity curve over the normalized temperature, as in
/// worldengine's precipitation.
const CAPACITY_GAMMA: f32 = 1.25;
const CAPACITY_FLOOR: f32 = 0.2;

/// Per-cell humidity, precipitation and evaporation of the moisture cycle.
pub(super) struct Moisture {
    pub(super) humidity: Vec<f32>,
    pub(super) precipitation: Vec<f32>,
    pub(super) evaporation: Vec<f32>,
}

/// Steady moisture cycle. Ocean cells exchange moisture with the air towards its capacity;
/// over land the air loses it by rain over `rain_distance`, by orographic rain where the wind
/// climbs and by condensation above capacity, and takes `land_recycling` of that rain back.
/// Evaporation on land is the potential evaporation of open water there. `transport` carries
/// the air along `wind`.
#[allow(clippy::too_many_arguments)]
pub(super) fn moisture(
    graph: &WorldGraph,
    config: &ClimateConfig,
    temperature: &[f32],
    land_height: &[f32],
    is_ocean: &[bool],
    wind: &[Vec3],
    transport: &Transport,
    previous: Option<&[f32]>,
) -> Result<Moisture, WorldgenError> {
    let capacity = capacity(temperature);
    let rain = rain(graph, config, land_height, is_ocean, wind);
    let areas = graph.cell_area();
    let exchange = config.evaporation_rate;
    // The sweeps start from the previous humidity, if any: it is already close. Otherwise
    // the ocean starts at the balance it would reach with the same humidity flowing in.
    let guess = previous.map_or_else(
        || {
            (0..capacity.len())
                .map(|i| {
                    if !is_ocean[i] {
                        return 0.0;
                    }
                    let (incoming, outflow) = transport.fluxes(i);
                    let sink = outflow - incoming + areas[i] * (rain[i] + exchange);
                    let ceiling = 3.0 * capacity[i];
                    if sink > 0.0 {
                        (areas[i] * exchange * capacity[i] / sink).min(ceiling)
                    } else {
                        ceiling
                    }
                })
                .collect()
        },
        <[f32]>::to_vec,
    );
    let humidity = transport.advect(guess, |i, inflow, _, outflow| {
        let kept = if is_ocean[i] {
            1.0
        } else {
            1.0 - config.land_recycling
        };
        let sink = outflow + areas[i] * rain[i] * kept;
        let free = inflow / sink;
        if is_ocean[i] || free > capacity[i] {
            (inflow + areas[i] * exchange * capacity[i]) / (sink + areas[i] * exchange)
        } else {
            free
        }
    })?;
    Ok(balance(config, humidity, &rain, &capacity))
}

/// Precipitation and evaporation of `humidity`, computed cell by cell with the rain and
/// capacity of [`moisture`], for a humidity carried on another graph.
#[allow(clippy::too_many_arguments)]
pub(super) fn local(
    graph: &WorldGraph,
    config: &ClimateConfig,
    temperature: &[f32],
    land_height: &[f32],
    is_ocean: &[bool],
    wind: &[Vec3],
    humidity: Vec<f32>,
) -> Moisture {
    let rain = rain(graph, config, land_height, is_ocean, wind);
    balance(config, humidity, &rain, &capacity(temperature))
}

/// Moisture capacity of the air at each temperature, between the extremes of `temperature`.
fn capacity(temperature: &[f32]) -> Vec<f32> {
    let (low, high) = temperature
        .iter()
        .fold((f32::INFINITY, f32::NEG_INFINITY), |(lo, hi), &t| {
            (lo.min(t), hi.max(t))
        });
    par::map(temperature.len(), |i| {
        let t = temperature[i];
        let normalized = if high > low {
            (t - low) / (high - low)
        } else {
            1.0
        };
        libm::powf(normalized, CAPACITY_GAMMA) * (1.0 - CAPACITY_FLOOR) + CAPACITY_FLOOR
    })
}

/// Rate at which the air rains out its humidity: over `rain_distance`, plus the orographic
/// rain where the wind climbs over land.
fn rain(
    graph: &WorldGraph,
    config: &ClimateConfig,
    land_height: &[f32],
    is_ocean: &[bool],
    wind: &[Vec3],
) -> Vec<f32> {
    let areas = graph.cell_area();
    let edge_dir = graph.edge_direction();
    let shared = graph.edge_shared_length();
    let base_rain = 1.0 / config.rain_distance;
    par::map(is_ocean.len(), |i| {
        let mut rain = base_rain;
        if !is_ocean[i] {
            // Finite volume gradient of the relief, from the shared sides.
            let mut gradient = Vec3::ZERO;
            let hi = land_height[i];
            for (edge, j) in graph.neighbors(CellId(i as u32)) {
                gradient += edge_dir[edge.id()]
                    * (shared[edge.id()] * 0.5 * (land_height[j.0 as usize] - hi));
            }
            rain += config.rain_shadow_strength * wind[i].dot(gradient / areas[i]).max(0.0);
        }
        rain
    })
}

/// Precipitation and evaporation of `humidity`.
fn balance(config: &ClimateConfig, humidity: Vec<f32>, rain: &[f32], capacity: &[f32]) -> Moisture {
    let exchange = config.evaporation_rate;
    let precipitation = par::map(humidity.len(), |i| {
        rain[i] * humidity[i] + exchange * (humidity[i] - capacity[i]).max(0.0)
    });
    let evaporation = par::map(humidity.len(), |i| {
        exchange * (capacity[i] - humidity[i]).max(0.0)
    });
    Moisture {
        humidity,
        precipitation,
        evaporation,
    }
}
