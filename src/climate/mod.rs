//! Climate: insolation, prevailing winds, ocean currents, temperature and the moisture cycle
//! that gives precipitation and evaporation.

mod current;
mod season;
mod wind;

use std::f32::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_6};

use glam::Vec3;
use serde::{Deserialize, Serialize};

use crate::tectonics::MAX_PARAMETER;
use crate::{ElevationLayer, WorldGraph, WorldgenError};

/// Parameters of the climate. Angles are in radians.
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
    /// Latitude of the boundary between the trade winds and the westerlies.
    pub trade_wind_boundary: f32,
    /// Latitude of the boundary between the westerlies and the polar easterlies.
    pub polar_wind_boundary: f32,
    /// How much the wind turns away from relief instead of crossing it (0: not at all).
    pub wind_terrain_deflection: f32,
}

impl Default for ClimateConfig {
    fn default() -> Self {
        Self {
            axial_tilt: 0.4091,
            temperature_equator: 28.0,
            temperature_pole: -30.0,
            seasonal_amplitude: 0.25,
            trade_wind_boundary: FRAC_PI_6,
            polar_wind_boundary: FRAC_PI_3,
            wind_terrain_deflection: 0.5,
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
        let non_negative = [
            ("seasonal_amplitude", self.seasonal_amplitude),
            ("wind_terrain_deflection", self.wind_terrain_deflection),
        ];
        for (name, value) in non_negative {
            if !(0.0..=MAX_PARAMETER).contains(&value) {
                return invalid(name, "must be in [0, 1000]");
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
}

impl ClimateLayer {
    /// Generates the climate of `graph` from its `elevation`.
    ///
    /// # Errors
    ///
    /// [`WorldgenError::InvalidParameter`] if `config` is out of range or `elevation` was
    /// generated on another graph.
    pub fn generate(
        graph: &WorldGraph,
        elevation: &ElevationLayer,
        config: &ClimateConfig,
        _seed: u64,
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
        let cell_seasonal_range = latitude
            .iter()
            .map(|&l| {
                config.seasonal_amplitude
                    * range.abs()
                    * season::seasonal_swing(f64::from(l), tilt) as f32
            })
            .collect();
        let land_height: Vec<f32> = elevation
            .cell_elevation()
            .iter()
            .map(|&e| e.max(0.0))
            .collect();
        let cell_wind = wind::winds(graph, config, &latitude, &land_height);
        let cell_current =
            current::currents(graph, &latitude, &cell_wind, elevation.cell_is_ocean());
        Ok(Self {
            cell_insolation,
            cell_seasonal_range,
            cell_wind,
            cell_current,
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
}
