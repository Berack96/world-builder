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
    let (low, high) = temperature
        .iter()
        .fold((f32::INFINITY, f32::NEG_INFINITY), |(lo, hi), &t| {
            (lo.min(t), hi.max(t))
        });
    let capacity: Vec<f32> = temperature
        .iter()
        .map(|&t| {
            let normalized = if high > low {
                (t - low) / (high - low)
            } else {
                1.0
            };
            libm::powf(normalized, CAPACITY_GAMMA) * (1.0 - CAPACITY_FLOOR) + CAPACITY_FLOOR
        })
        .collect();
    let areas = graph.cell_area();
    let rain = par::map(capacity.len(), |i| {
        let mut rain = 1.0 / config.rain_distance;
        if !is_ocean[i] {
            // Finite volume gradient of the relief, from the shared sides.
            let mut gradient = Vec3::ZERO;
            for (edge, j) in graph.neighbors(CellId(i as u32)) {
                gradient += graph.edge_direction()[edge.id()]
                    * (graph.edge_shared_length()[edge.id()]
                        * 0.5
                        * (land_height[j.0 as usize] - land_height[i]));
            }
            rain += config.rain_shadow_strength * wind[i].dot(gradient / areas[i]).max(0.0);
        }
        rain
    });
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
    let precipitation = (0..humidity.len())
        .map(|i| rain[i] * humidity[i] + exchange * (humidity[i] - capacity[i]).max(0.0))
        .collect();
    let evaporation = (0..humidity.len())
        .map(|i| exchange * (capacity[i] - humidity[i]).max(0.0))
        .collect();
    Ok(Moisture {
        humidity,
        precipitation,
        evaporation,
    })
}
