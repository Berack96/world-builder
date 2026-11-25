//! Temperature: latitude and noise at sea level, sea surface carried by the currents, coasts
//! moderated by the marine air the wind brings inland, lapse rate on land.

use noise::{Fbm, MultiFractal, OpenSimplex};

use super::{ClimateConfig, Transport};
use crate::sample::{NoiseDomain, highest_frequency};
use crate::{WorldGraph, WorldgenError, par};

/// Sea-level temperature of each cell from its latitude plus fractal noise, in °C.
pub(super) fn sea_level(
    graph: &WorldGraph,
    config: &ClimateConfig,
    latitude: &[f32],
    noise_seed: u32,
) -> Vec<f32> {
    let range = config.temperature_equator - config.temperature_pole;
    // Octaves past the fourth add hundredths of a degree.
    let noise = Fbm::<OpenSimplex>::new(noise_seed).set_octaves(4);
    let detail = NoiseDomain::new(graph).field(graph, &noise, 1.0, highest_frequency(&noise));
    par::map(latitude.len(), |i| {
        let detail = detail[i];
        config.temperature_pole
            + range * (libm::cosf(latitude[i]).clamp(0.0, 1.0) + config.temperature_noise * detail)
    })
}

/// Surface temperature of the water carried by `current`, in °C; land keeps its sea-level
/// temperature.
pub(super) fn water_temperatures(
    graph: &WorldGraph,
    config: &ClimateConfig,
    sea_level: &[f32],
    is_ocean: &[bool],
    current: &Transport,
) -> Result<Vec<f32>, WorldgenError> {
    let areas = graph.cell_area();
    // Temperature is carried, not accumulated: each cell mixes the water flowing in with the
    // local value, whatever the divergence of the flow.
    let mixing = 1.0 / config.current_mixing_distance;
    // The sweeps start from the local temperatures.
    current.advect(sea_level.to_vec(), |i, inflow, incoming, _| {
        if !is_ocean[i] {
            return sea_level[i];
        }
        let local = areas[i] * mixing;
        (inflow + local * sea_level[i]) / (incoming + local)
    })
}

/// Temperature of each cell, in °C, and the share of marine air over it, in `[0, 1]`, from the
/// water temperatures of [`water_temperatures`].
pub(super) fn temperatures(
    graph: &WorldGraph,
    config: &ClimateConfig,
    sea_level: &[f32],
    land_height: &[f32],
    is_ocean: &[bool],
    wind: &Transport,
    water: &[f32],
) -> Result<(Vec<f32>, Vec<f32>), WorldgenError> {
    let areas = graph.cell_area();

    // Share of marine air over each cell and the sea temperature it carries.
    let decay = 1.0 / config.rain_distance;
    let marine_air = |source: &(dyn Fn(usize) -> f32 + Sync)| {
        let guess = (0..areas.len())
            .map(|i| if is_ocean[i] { source(i) } else { 0.0 })
            .collect();
        wind.advect(guess, |i, inflow, incoming, _| {
            if is_ocean[i] {
                source(i)
            } else {
                inflow / (incoming + areas[i] * decay)
            }
        })
    };
    let (marine, marine_heat) = par::join(|| marine_air(&|_| 1.0), || marine_air(&|i| water[i]));
    let (marine, marine_heat) = (marine?, marine_heat?);

    let temperature = (0..sea_level.len())
        .map(|i| {
            if is_ocean[i] {
                return water[i];
            }
            let moderated = sea_level[i]
                + config.coastal_current_strength * (marine_heat[i] - marine[i] * sea_level[i]);
            moderated - config.elevation_lapse * land_height[i]
        })
        .collect();
    Ok((temperature, marine))
}
