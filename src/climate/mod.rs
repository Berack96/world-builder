//! Climate: insolation, prevailing winds, ocean currents, temperature and the moisture cycle
//! that gives precipitation and evaporation.

mod current;
mod humidity;
mod season;
mod temperature;
mod wind;

use std::f32::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_6};

use bergraph::graph_view::GraphView;
use glam::Vec3;
use rand_core::{Rng, SeedableRng};
use rand_pcg::Pcg64;
use serde::{Deserialize, Serialize};

use crate::tectonics::MAX_PARAMETER;
use crate::{CellId, ElevationLayer, WorldGraph, WorldgenError, seed};

/// Bound of the sweeps of [`advect`].
// shortcut: Gauss-Seidel in cell order needs about one sweep per cell crossed upstream; switch to
// an upwind ordering if benchmarks show it slow on large graphs.
const MAX_SWEEPS: usize = 10_000;

/// Upper bound of the distances: longer ones barely decay and the sweeps would not converge.
const MAX_DISTANCE: f32 = 10.0;

/// Parameters of the climate. Angles are in radians, distances in planet radii.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
#[serde(default)]
pub struct ClimateConfig {
    /// Axial tilt of the planet, in `[0, pi/2]`.
    pub axial_tilt: f32,
    /// Mean sea-level temperature at the equator, in °C.
    pub temperature_equator: f32,
    /// Mean sea-level temperature at the poles, in °C.
    pub temperature_pole: f32,
    /// Seasonal temperature swing per unit of seasonal insolation swing, as a fraction of the
    /// equator-to-pole range.
    pub seasonal_amplitude: f32,
    /// Share of the seasonal swing removed over open sea, and over land in proportion to the
    /// marine air reaching it, in `[0, 1]`.
    pub ocean_seasonal_damping: f32,
    /// Latitude of the boundary between the trade winds and the westerlies.
    pub trade_wind_boundary: f32,
    /// Latitude of the boundary between the westerlies and the polar easterlies.
    pub polar_wind_boundary: f32,
    /// How much the wind turns away from relief instead of crossing it (0: not at all).
    pub wind_terrain_deflection: f32,
    /// How much the wind turns towards warmer surface, per unit of land-sea temperature
    /// contrast (as a fraction of the equator-to-pole range) per planet radius.
    pub thermal_wind_strength: f32,
    /// Weight of the fractal noise on the sea-level temperature, as a fraction of the
    /// equator-to-pole range.
    pub temperature_noise: f32,
    /// Temperature lost by land when its elevation goes from 0 to 1, in °C.
    pub elevation_lapse: f32,
    /// Distance over which surface water carried by a current takes the local temperature.
    pub current_mixing_distance: f32,
    /// How much land is pulled towards the temperature of the sea air the wind brings, in
    /// `[0, 1]`.
    pub coastal_current_strength: f32,
    /// Distance over land in which the air rains out its moisture and loses its sea temperature.
    pub rain_distance: f32,
    /// Extra rain where the wind climbs, per unit of slope along the wind.
    pub rain_shadow_strength: f32,
    /// Rate, per planet radius of wind path, at which air over open water moves towards its
    /// moisture capacity.
    pub evaporation_rate: f32,
}

impl Default for ClimateConfig {
    fn default() -> Self {
        Self {
            axial_tilt: 0.4091,
            temperature_equator: 28.0,
            temperature_pole: -30.0,
            seasonal_amplitude: 0.25,
            ocean_seasonal_damping: 0.5,
            trade_wind_boundary: FRAC_PI_6,
            polar_wind_boundary: FRAC_PI_3,
            wind_terrain_deflection: 0.5,
            thermal_wind_strength: 0.3,
            temperature_noise: 0.08,
            elevation_lapse: 40.0,
            current_mixing_distance: 0.5,
            coastal_current_strength: 0.3,
            rain_distance: 0.3,
            rain_shadow_strength: 0.6,
            evaporation_rate: 10.0,
        }
    }
}

impl ClimateConfig {
    fn validate(&self) -> Result<(), WorldgenError> {
        let invalid = |name, reason| Err(WorldgenError::InvalidParameter { name, reason });
        if !(0.0..=FRAC_PI_2).contains(&self.axial_tilt) {
            return invalid("axial_tilt", "must be in [0, pi/2]");
        }
        if !(0.0 <= self.trade_wind_boundary
            && self.trade_wind_boundary <= self.polar_wind_boundary
            && self.polar_wind_boundary <= FRAC_PI_2)
        {
            return invalid(
                "trade_wind_boundary",
                "must satisfy 0 <= trade_wind_boundary <= polar_wind_boundary <= pi/2",
            );
        }
        let temperatures = [
            ("temperature_equator", self.temperature_equator),
            ("temperature_pole", self.temperature_pole),
        ];
        for (name, value) in temperatures {
            if !(-MAX_PARAMETER..=MAX_PARAMETER).contains(&value) {
                return invalid(name, "must be in [-1000, 1000]");
            }
        }
        let fractions = [
            ("temperature_noise", self.temperature_noise),
            ("coastal_current_strength", self.coastal_current_strength),
            ("ocean_seasonal_damping", self.ocean_seasonal_damping),
        ];
        for (name, value) in fractions {
            if !(0.0..=1.0).contains(&value) {
                return invalid(name, "must be in [0, 1]");
            }
        }
        let non_negative = [
            ("seasonal_amplitude", self.seasonal_amplitude),
            ("wind_terrain_deflection", self.wind_terrain_deflection),
            ("thermal_wind_strength", self.thermal_wind_strength),
            ("elevation_lapse", self.elevation_lapse),
            ("rain_shadow_strength", self.rain_shadow_strength),
            ("evaporation_rate", self.evaporation_rate),
        ];
        for (name, value) in non_negative {
            if !(0.0..=MAX_PARAMETER).contains(&value) {
                return invalid(name, "must be in [0, 1000]");
            }
        }
        let distances = [
            ("current_mixing_distance", self.current_mixing_distance),
            ("rain_distance", self.rain_distance),
        ];
        for (name, value) in distances {
            if !(0.001..=MAX_DISTANCE).contains(&value) {
                return invalid(name, "must be in [0.001, 10]");
            }
        }
        Ok(())
    }
}

/// Output of the climate stage, per cell.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ClimateLayer {
    cell_insolation: Vec<f32>,
    cell_seasonal_range: Vec<f32>,
    cell_wind: Vec<Vec3>,
    cell_current: Vec<Vec3>,
    cell_temperature: Vec<f32>,
    cell_humidity: Vec<f32>,
    cell_precipitation: Vec<f32>,
    cell_evaporation: Vec<f32>,
}

impl ClimateLayer {
    /// Generates the climate of `graph` from its `elevation`.
    ///
    /// # Errors
    ///
    /// [`WorldgenError::InvalidParameter`] if `config` is out of range or `elevation` was
    /// generated on another graph, [`WorldgenError::NotConverged`] if the advection of
    /// temperature or moisture does not settle.
    pub fn generate(
        graph: &WorldGraph,
        elevation: &ElevationLayer,
        config: &ClimateConfig,
        seed: u64,
    ) -> Result<Self, WorldgenError> {
        config.validate()?;
        if elevation.cell_elevation().len() != graph.cell_count() as usize {
            return Err(WorldgenError::InvalidParameter {
                name: "elevation",
                reason: "was generated on another graph",
            });
        }
        let latitude: Vec<f32> = graph
            .cell_latitude()
            .iter()
            .map(|&l| l * FRAC_PI_2)
            .collect();
        let tilt = f64::from(config.axial_tilt);
        let range = config.temperature_equator - config.temperature_pole;
        let cell_insolation = latitude
            .iter()
            .map(|&l| season::mean_insolation(f64::from(l), tilt) as f32)
            .collect();
        let land_height: Vec<f32> = elevation
            .cell_elevation()
            .iter()
            .map(|&e| e.max(0.0))
            .collect();
        let is_ocean = elevation.cell_is_ocean();
        let mut rng = Pcg64::seed_from_u64(seed::sub_seed(seed, seed::CLIMATE));
        let sea_level = temperature::sea_level(graph, config, &latitude, rng.next_u32());

        // One step, not a fixed point: the land-sea contrast comes from a first temperature
        // pass on the prevailing winds.
        let prevailing = wind::winds(graph, config, &latitude, &land_height);
        let cell_wind = if config.thermal_wind_strength > 0.0 && range != 0.0 {
            let first_current = current::currents(graph, &latitude, &prevailing, is_ocean);
            let (first, _) = temperature::temperatures(
                graph,
                config,
                &sea_level,
                &land_height,
                is_ocean,
                (&prevailing, &first_current),
            )?;
            let anomaly: Vec<f32> = (0..first.len())
                .map(|i| first[i] + config.elevation_lapse * land_height[i] - sea_level[i])
                .collect();
            wind::thermal(graph, config, &prevailing, &anomaly)
        } else {
            prevailing
        };

        let cell_current = current::currents(graph, &latitude, &cell_wind, is_ocean);
        let (cell_temperature, marine) = temperature::temperatures(
            graph,
            config,
            &sea_level,
            &land_height,
            is_ocean,
            (&cell_wind, &cell_current),
        )?;
        let cell_seasonal_range = (0..latitude.len())
            .map(|i| {
                config.seasonal_amplitude
                    * range.abs()
                    * season::seasonal_swing(f64::from(latitude[i]), tilt) as f32
                    * (1.0 - config.ocean_seasonal_damping * marine[i])
            })
            .collect();
        let moisture = humidity::moisture(
            graph,
            config,
            &cell_temperature,
            &land_height,
            is_ocean,
            &cell_wind,
        )?;
        Ok(Self {
            cell_insolation,
            cell_seasonal_range,
            cell_wind,
            cell_current,
            cell_temperature,
            cell_humidity: moisture.humidity,
            cell_precipitation: moisture.precipitation,
            cell_evaporation: moisture.evaporation,
        })
    }

    /// Annual mean insolation of each cell, relative to the planet's mean.
    pub fn cell_insolation(&self) -> &[f32] {
        &self.cell_insolation
    }

    /// Half the seasonal temperature swing of each cell, in °C.
    pub fn cell_seasonal_range(&self) -> &[f32] {
        &self.cell_seasonal_range
    }

    /// Unit wind direction of each cell, tangent to the surface.
    pub fn cell_wind(&self) -> &[Vec3] {
        &self.cell_wind
    }

    /// Surface current of each ocean cell, tangent and at most unit length; zero on land and
    /// inland depressions.
    pub fn cell_current(&self) -> &[Vec3] {
        &self.cell_current
    }

    /// Mean temperature of each cell, in °C.
    pub fn cell_temperature(&self) -> &[f32] {
        &self.cell_temperature
    }

    /// Moisture carried by the air over each cell, in units of the capacity of the warmest air.
    pub fn cell_humidity(&self) -> &[f32] {
        &self.cell_humidity
    }

    /// Precipitation of each cell, per unit area, in the units of
    /// [`cell_evaporation`](Self::cell_evaporation).
    pub fn cell_precipitation(&self) -> &[f32] {
        &self.cell_precipitation
    }

    /// Evaporation of each cell, per unit area: actual over the ocean, potential evaporation
    /// of open water elsewhere. Over the whole planet, precipitation equals ocean evaporation.
    pub fn cell_evaporation(&self) -> &[f32] {
        &self.cell_evaporation
    }
}

/// Steady state of a field carried by `velocity`, with upwind finite volumes: the flux from `i`
/// to `j` is `l_ij * max(0, v_i · û_ij)`. `update(i, inflow, incoming, outgoing)` returns the
/// value of cell `i` from the carried inflow `sum_j q_j F_ji` and the total fluxes in and out
/// of it; it must include a positive sink for the sweeps to converge.
///
/// # Errors
///
/// [`WorldgenError::NotConverged`] if the field has not settled after [`MAX_SWEEPS`] sweeps.
fn advect(
    graph: &WorldGraph,
    velocity: &[Vec3],
    mut update: impl FnMut(usize, f32, f32, f32) -> f32,
) -> Result<Vec<f32>, WorldgenError> {
    let edges = graph.topology().edges();
    let cell_count = graph.cell_count() as usize;
    let mut flux = vec![0.0f32; graph.edge_distance().len()];
    let mut outflow = vec![0.0f32; cell_count];
    for (i, out) in outflow.iter_mut().enumerate() {
        for (edge, _) in graph.neighbors(CellId(i as u32)) {
            let f = graph.edge_shared_length()[edge.id()]
                * velocity[i].dot(graph.edge_direction()[edge.id()]).max(0.0);
            flux[edge.id()] = f;
            *out += f;
        }
    }
    let mut value = vec![0.0f32; cell_count];
    for _ in 0..MAX_SWEEPS {
        let mut converged = true;
        for i in 0..cell_count {
            let (mut inflow, mut incoming) = (0.0, 0.0);
            for (edge, j) in graph.neighbors(CellId(i as u32)) {
                let twin = edges.twin(edge).expect("the graph is undirected");
                inflow += value[j.0 as usize] * flux[twin.id()];
                incoming += flux[twin.id()];
            }
            let next = update(i, inflow, incoming, outflow[i]);
            if (next - value[i]).abs() > 1e-5 * (1.0 + next.abs()) {
                converged = false;
            }
            value[i] = next;
        }
        if converged {
            return Ok(value);
        }
    }
    Err(WorldgenError::NotConverged("climate advection"))
}
