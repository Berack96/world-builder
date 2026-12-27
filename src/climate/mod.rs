//! Climate: insolation, prevailing winds, ocean currents, temperature and the moisture cycle
//! that gives precipitation and evaporation.

mod coarse;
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

use crate::progress::{BuildStep, ClimateStep, Progress};
use crate::tectonics::MAX_PARAMETER;
use crate::{
    CellId, ElevationLayer, HydrologyLayer, Tessellation, WorldGraph, WorldgenError, par, seed,
};
use coarse::{Coarse, Weights};

/// Bound of the updates of [`Transport::advect`], in total, as a multiple of the cell count.
const MAX_SWEEPS: u64 = 2_000;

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
    /// Share of the rain over land that evaporates back into the air passing over it (soil,
    /// plants, rivers), in `[0, 0.95]`: it carries moisture further inland.
    pub land_recycling: f32,
    /// Rate, per planet radius of wind path, at which air over open water moves towards its
    /// moisture capacity.
    pub evaporation_rate: f32,
    /// Cells the winds, temperatures and moisture are solved on: a graph with at least twice
    /// as many solves them on a graph of the same tessellation with this many cells and
    /// interpolates them back, with the lapse rate, the orographic rain and the evaporation
    /// of its own relief. Faster on large graphs, less detailed. 0 or at least half the cells
    /// of the graph solves them on the graph itself; otherwise at least 1000. Custom meshes have
    /// no coarser version and are always solved on themselves.
    pub solver_cells: u32,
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
            // About the share of land rain that evapotranspiration returns to the air on Earth.
            land_recycling: 0.6,
            evaporation_rate: 10.0,
            solver_cells: 100_000,
        }
    }
}

impl ClimateConfig {
    pub(crate) fn validate(&self) -> Result<(), WorldgenError> {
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
        if !(0.0..=0.95).contains(&self.land_recycling) {
            return invalid("land_recycling", "must be in [0, 0.95]");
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
        if self.solver_cells != 0 && self.solver_cells < 1000 {
            return invalid("solver_cells", "must be 0 or at least 1000");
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
        Self::generate_with_solver(graph, elevation, config, seed, &mut Progress::none())
            .map(|(climate, _)| climate)
    }

    /// [`Self::generate`], also returning the solver [`Self::update_with_solver`] reuses, and
    /// reporting its four steps to `progress`.
    pub(crate) fn generate_with_solver(
        graph: &WorldGraph,
        elevation: &ElevationLayer,
        config: &ClimateConfig,
        seed: u64,
        progress: &mut Progress,
    ) -> Result<(Self, Solver), WorldgenError> {
        config.validate()?;
        if elevation.cell_elevation().len() != graph.cell_count() as usize {
            return Err(WorldgenError::InvalidParameter {
                name: "elevation",
                reason: "was generated on another graph",
            });
        }
        let land_height: Vec<f32> = elevation
            .cell_elevation()
            .iter()
            .map(|&e| e.max(0.0))
            .collect();
        let is_ocean = elevation.cell_is_ocean();
        if !coarse_solver(graph, config) {
            let (climate, air) =
                Self::solve(graph, &land_height, is_ocean, config, seed, progress)?;
            return Ok((climate, Solver::Fine(air)));
        }
        let coarse = Coarse::new(graph, config.solver_cells as usize)?;
        let coarse_height = coarse.restrict(graph, &land_height);
        let coarse_ocean = coarse.restrict_mask(graph, is_ocean);
        let (solved, _) = Self::solve(
            &coarse.graph,
            &coarse_height,
            &coarse_ocean,
            config,
            seed,
            progress,
        )?;
        let lapse = config.elevation_lapse;
        // Land temperatures go back to sea level, to take the lapse rate of the fine relief.
        let sea_level: Vec<f32> = (0..coarse_ocean.len())
            .map(|c| {
                let lapsed = if coarse_ocean[c] {
                    0.0
                } else {
                    lapse * coarse_height[c]
                };
                solved.cell_temperature[c] + lapsed
            })
            .collect();
        let by_kind = coarse.weights(graph, Some((&coarse_ocean[..], is_ocean)));
        let mut cell_temperature = by_kind.apply(&sea_level);
        par::for_each_mut(&mut cell_temperature, |i, t| *t -= lapse * land_height[i]);
        let normals = graph.cell_normal();
        let mut cell_wind = by_kind.apply(&solved.cell_wind);
        par::for_each_mut(&mut cell_wind, |i, w| {
            let normal = normals[i];
            *w = (*w - w.dot(normal) * normal).normalize_or_zero();
        });
        let mut cell_current = by_kind.apply(&solved.cell_current);
        par::for_each_mut(&mut cell_current, |i, c| {
            if is_ocean[i] {
                let normal = normals[i];
                *c -= c.dot(normal) * normal;
            } else {
                *c = Vec3::ZERO;
            }
        });
        let humidity = by_kind.apply(&solved.cell_humidity);
        let moisture = humidity::local(
            graph,
            config,
            &cell_temperature,
            &land_height,
            is_ocean,
            &cell_wind,
            humidity,
        );
        let climate = Self {
            cell_insolation: insolation(graph, config),
            cell_seasonal_range: by_kind.apply(&solved.cell_seasonal_range),
            cell_wind,
            cell_current,
            cell_temperature,
            cell_humidity: moisture.humidity,
            cell_precipitation: moisture.precipitation,
            cell_evaporation: moisture.evaporation,
        };
        Ok((climate, Solver::Coarse(Box::new(coarse), by_kind)))
    }

    /// Climate of `graph` with the relief `land_height` and the ocean `is_ocean`, and the air
    /// transport.
    fn solve(
        graph: &WorldGraph,
        land_height: &[f32],
        is_ocean: &[bool],
        config: &ClimateConfig,
        seed: u64,
        progress: &mut Progress,
    ) -> Result<(Self, Transport), WorldgenError> {
        let latitude: Vec<f32> = graph
            .cell_latitude()
            .iter()
            .map(|&l| l * FRAC_PI_2)
            .collect();
        let tilt = f64::from(config.axial_tilt);
        let range = config.temperature_equator - config.temperature_pole;
        let mut rng = Pcg64::seed_from_u64(seed::sub_seed(seed, seed::CLIMATE));
        let sea_level = temperature::sea_level(graph, config, &latitude, rng.next_u32());

        progress.step(BuildStep::Climate(ClimateStep::Winds));
        let prevailing = wind::winds(graph, config, &latitude, land_height);
        // Ocean currents follow the prevailing winds: the thermal turn of the air is left out.
        let cell_current = current::currents(graph, &latitude, &prevailing, is_ocean);
        // One step, not a fixed point: the land-sea contrast is that of the sea surface carried
        // by the currents, with land at its sea-level temperature.
        progress.step(BuildStep::Climate(ClimateStep::ThermalWinds));
        let water = Transport::new(graph, &cell_current);
        let water = temperature::water_temperatures(graph, config, &sea_level, is_ocean, &water)?;
        let cell_wind = if config.thermal_wind_strength > 0.0 && range != 0.0 {
            let anomaly: Vec<f32> = (0..water.len())
                .map(|i| {
                    if is_ocean[i] {
                        water[i] - sea_level[i]
                    } else {
                        0.0
                    }
                })
                .collect();
            wind::thermal(graph, config, &prevailing, &anomaly)
        } else {
            prevailing
        };
        progress.step(BuildStep::Climate(ClimateStep::Temperature));
        let air = Transport::new(graph, &cell_wind);
        let (cell_temperature, marine) = temperature::temperatures(
            graph,
            config,
            &sea_level,
            land_height,
            is_ocean,
            &air,
            &water,
        )?;
        let tilt_sc = (libm::sin(tilt), libm::cos(tilt));
        let cell_seasonal_range = par::map(latitude.len(), |i| {
            config.seasonal_amplitude
                * range.abs()
                * season::seasonal_swing_sincos(f64::from(latitude[i]), tilt_sc) as f32
                * (1.0 - config.ocean_seasonal_damping * marine[i])
        });
        progress.step(BuildStep::Climate(ClimateStep::Moisture));
        let moisture = humidity::moisture(
            graph,
            config,
            &cell_temperature,
            land_height,
            is_ocean,
            &cell_wind,
            &air,
            None,
        )?;
        let climate = Self {
            cell_insolation: insolation(graph, config),
            cell_seasonal_range,
            cell_wind,
            cell_current,
            cell_temperature,
            cell_humidity: moisture.humidity,
            cell_precipitation: moisture.precipitation,
            cell_evaporation: moisture.evaporation,
        };
        Ok((climate, air))
    }

    /// Updates the climate after `hydrology` reshaped the terrain of `elevation`: the lapse
    /// rate on the cells whose surface changed, and the moisture cycle with the lakes
    /// evaporating like the sea. Hydrology is not run again. Call it once, on the climate
    /// `hydrology` was generated from: the lapse rate is applied relative to `elevation`.
    ///
    /// # Errors
    ///
    /// [`WorldgenError::InvalidParameter`] if `config` is out of range or a layer was generated
    /// on another graph, [`WorldgenError::NotConverged`] if the moisture advection does not
    /// settle.
    pub fn update(
        &mut self,
        graph: &WorldGraph,
        elevation: &ElevationLayer,
        hydrology: &HydrologyLayer,
        config: &ClimateConfig,
    ) -> Result<(), WorldgenError> {
        self.update_with_solver(graph, elevation, hydrology, config, None)
    }

    /// [`Self::update`] with the solver [`Self::generate_with_solver`] returned, or a new one
    /// when `None`.
    pub(crate) fn update_with_solver(
        &mut self,
        graph: &WorldGraph,
        elevation: &ElevationLayer,
        hydrology: &HydrologyLayer,
        config: &ClimateConfig,
        solver: Option<&Solver>,
    ) -> Result<(), WorldgenError> {
        config.validate()?;
        let n = graph.cell_count() as usize;
        if self.cell_temperature.len() != n
            || elevation.cell_elevation().len() != n
            || hydrology.cell_water_level().len() != n
        {
            return Err(WorldgenError::InvalidParameter {
                name: "hydrology",
                reason: "the layers were generated on another graph",
            });
        }
        let is_ocean = elevation.cell_is_ocean();
        let water_level = hydrology.cell_water_level();
        let surface: Vec<f32> = par::map(n, |i| water_level[i].max(0.0));
        let elev_before = elevation.cell_elevation();
        let lapse = config.elevation_lapse;
        let temperature: Vec<f32> = par::map(n, |i| {
            if is_ocean[i] {
                self.cell_temperature[i]
            } else {
                self.cell_temperature[i] + lapse * (elev_before[i].max(0.0) - surface[i])
            }
        });
        let lakes = hydrology.cell_lake();
        let is_water: Vec<bool> = par::map(n, |i| is_ocean[i] || lakes[i].is_some());
        let built;
        let solver = match solver {
            Some(solver) => solver,
            None => {
                built = if coarse_solver(graph, config) {
                    let coarse = Coarse::new(graph, config.solver_cells as usize)?;
                    let ocean = coarse.restrict_mask(graph, is_ocean);
                    let by_kind = coarse.weights(graph, Some((&ocean, is_ocean)));
                    Solver::Coarse(Box::new(coarse), by_kind)
                } else {
                    Solver::Fine(Transport::new(graph, &self.cell_wind))
                };
                &built
            }
        };
        let moisture = match solver {
            Solver::Fine(air) => humidity::moisture(
                graph,
                config,
                &temperature,
                &surface,
                &is_water,
                &self.cell_wind,
                air,
                Some(&self.cell_humidity),
            )?,
            Solver::Coarse(coarse, by_kind) => {
                let water = coarse.restrict_mask(graph, &is_water);
                let normals = coarse.graph.cell_normal();
                let wind: Vec<Vec3> = coarse
                    .restrict(graph, &self.cell_wind)
                    .into_iter()
                    .enumerate()
                    .map(|(c, w)| (w - w.dot(normals[c]) * normals[c]).normalize_or_zero())
                    .collect();
                let carried = humidity::moisture(
                    &coarse.graph,
                    config,
                    &coarse.restrict(graph, &temperature),
                    &coarse.restrict(graph, &surface),
                    &water,
                    &wind,
                    &Transport::new(&coarse.graph, &wind),
                    Some(&coarse.restrict(graph, &self.cell_humidity)),
                )?;
                let humidity = by_kind.apply(&carried.humidity);
                humidity::local(
                    graph,
                    config,
                    &temperature,
                    &surface,
                    &is_water,
                    &self.cell_wind,
                    humidity,
                )
            }
        };
        self.cell_temperature = temperature;
        self.cell_humidity = moisture.humidity;
        self.cell_precipitation = moisture.precipitation;
        self.cell_evaporation = moisture.evaporation;
        Ok(())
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

/// What [`ClimateLayer::update_with_solver`] reuses from [`ClimateLayer::generate_with_solver`]:
/// the air transport of the graph, or the coarser graph the climate is solved on with the
/// weights that carry its values back, which keep land and ocean apart.
pub(crate) enum Solver {
    Fine(Transport),
    Coarse(Box<Coarse>, Weights),
}

/// Whether the climate of `graph` is solved on a coarser graph.
fn coarse_solver(graph: &WorldGraph, config: &ClimateConfig) -> bool {
    // Closer to the cell count, a second graph costs more than it saves.
    config.solver_cells != 0
        && graph.tessellation() != Tessellation::Mesh
        && u64::from(graph.cell_count()) >= 2 * u64::from(config.solver_cells)
}

/// Annual mean insolation of each cell, relative to the planet's mean.
fn insolation(graph: &WorldGraph, config: &ClimateConfig) -> Vec<f32> {
    let cos_tilt = libm::cos(f64::from(config.axial_tilt));
    par::map(graph.cell_count() as usize, |i| {
        let latitude = f64::from(graph.cell_latitude()[i] * FRAC_PI_2);
        season::mean_insolation_cos_tilt(latitude, cos_tilt) as f32
    })
}

/// Upwind finite volume transport by a velocity field: the flux from `i` to `j` is
/// `l_ij * max(0, v_i · û_ij)`. Built once per field, it serves every quantity the field carries.
pub(crate) struct Transport {
    incoming: Vec<f32>,
    outflow: Vec<f32>,
    /// Cells in upwind order.
    order: Vec<usize>,
    /// By rank: the neighbors sending flux into the cell, with that flux, in neighbor order.
    sources: Vec<(u32, f32)>,
    source_offsets: Vec<u32>,
    /// By rank: the ranks of the neighbors the cell sends flux to.
    targets: Vec<u32>,
    target_offsets: Vec<u32>,
    /// Relative change below which a cell does not wake its downwind neighbors.
    tolerance: f32,
}

impl Transport {
    /// Total fluxes into and out of cell `i`.
    pub(super) fn fluxes(&self, i: usize) -> (f32, f32) {
        (self.incoming[i], self.outflow[i])
    }

    pub(super) fn new(graph: &WorldGraph, velocity: &[Vec3]) -> Self {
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
        let influx = |edge| flux[edges.twin(edge).expect("the graph is undirected").id()];
        let incoming = par::map(cell_count, |i| {
            graph
                .neighbors(CellId(i as u32))
                .fold(0.0f32, |total, (edge, _)| total + influx(edge))
        });
        let order = upwind_order(graph, &flux);
        let mut rank = vec![0u32; cell_count];
        for (r, &i) in order.iter().enumerate() {
            rank[i] = r as u32;
        }
        // Zero fluxes add nothing to the inflow, so they are left out.
        let (mut sources, mut targets) = (Vec::new(), Vec::new());
        let mut source_offsets = Vec::with_capacity(cell_count + 1);
        let mut target_offsets = Vec::with_capacity(cell_count + 1);
        source_offsets.push(0);
        target_offsets.push(0);
        for &i in &order {
            for (edge, j) in graph.neighbors(CellId(i as u32)) {
                let f = influx(edge);
                if f != 0.0 {
                    sources.push((j.0, f));
                }
                if flux[edge.id()] > 0.0 {
                    targets.push(rank[j.0 as usize]);
                }
            }
            source_offsets.push(sources.len() as u32);
            target_offsets.push(targets.len() as u32);
        }
        Self {
            incoming,
            outflow,
            order,
            sources,
            source_offsets,
            targets,
            target_offsets,
            tolerance: 1e-5,
        }
    }

    /// Steady state of a carried field, sweeping from the guess `value`. `update(i, inflow,
    /// incoming, outgoing)` returns the value of cell `i` from the carried inflow `sum_j q_j F_ji`
    /// and the total fluxes in and out of it; it must include a positive sink for the sweeps to
    /// converge.
    ///
    /// # Errors
    ///
    /// [`WorldgenError::NotConverged`] if the field has not settled after, in total,
    /// [`MAX_SWEEPS`] times the cell count updates.
    pub(super) fn advect(
        &self,
        mut value: Vec<f32>,
        mut update: impl FnMut(usize, f32, f32, f32) -> f32,
    ) -> Result<Vec<f32>, WorldgenError> {
        // Gauss-Seidel sweeps in upwind order over the active cells only: a cell is recomputed
        // after an upstream cell changed, in this sweep if it comes later, in the next otherwise.
        // The slow modes (winds and currents looping around the planet) involve few cells.
        // The active ranks are bit sets, so a sweep skips 64 idle cells at once.
        let cell_count = self.order.len();
        let words = cell_count.div_ceil(64);
        let mut active = vec![u64::MAX; words];
        if !cell_count.is_multiple_of(64) {
            active[words - 1] = (1 << (cell_count % 64)) - 1;
        }
        let mut next_active = vec![0u64; words];
        // Value each cell last propagated downstream: steps below the tolerance add up there
        // until they exceed it, so no downstream cell keeps a value more than one step stale.
        let mut sent = value.clone();
        let mut budget = MAX_SWEEPS * cell_count as u64;
        let mut pending = cell_count;
        while pending > 0 {
            pending = 0;
            for w in 0..words {
                while active[w] != 0 {
                    let r = w * 64 + active[w].trailing_zeros() as usize;
                    active[w] &= active[w] - 1;
                    if budget == 0 {
                        return Err(WorldgenError::NotConverged("climate advection"));
                    }
                    budget -= 1;
                    let i = self.order[r];
                    let mut inflow = 0.0;
                    let sources =
                        self.source_offsets[r] as usize..self.source_offsets[r + 1] as usize;
                    for &(j, flux) in &self.sources[sources] {
                        inflow += value[j as usize] * flux;
                    }
                    let next = update(i, inflow, self.incoming[i], self.outflow[i]);
                    value[i] = next;
                    if (next - sent[i]).abs() <= self.tolerance * (1.0 + next.abs()) {
                        continue;
                    }
                    sent[i] = next;
                    let targets =
                        self.target_offsets[r] as usize..self.target_offsets[r + 1] as usize;
                    for &rj in &self.targets[targets] {
                        let (word, bit) = (rj as usize / 64, 1u64 << (rj % 64));
                        if rj as usize > r {
                            active[word] |= bit;
                        } else if next_active[word] & bit == 0 {
                            next_active[word] |= bit;
                            pending += 1;
                        }
                    }
                }
            }
            std::mem::swap(&mut active, &mut next_active);
        }
        Ok(value)
    }
}

/// Cells in reverse postorder of a depth-first search along the net flux: each comes after the
/// cells whose net flux flows into it, except where that flux closes a cycle. The search starts
/// from the cells nothing flows into, then from the rest by id, and follows the strongest
/// downwind flux last, so it lands right after its cell and a Gauss-Seidel sweep carries values
/// along whole streamlines.
fn upwind_order(graph: &WorldGraph, flux: &[f32]) -> Vec<usize> {
    let cell_count = graph.cell_count() as usize;
    let edges = graph.topology().edges();
    // Downwind neighbors of each cell by increasing net flux, ties in neighbor order. Only the
    // net flux of each side orders the cells: where the wind runs along a side both half-edges
    // carry a little, which would tie every such pair into a cycle.
    let mut down: Vec<(f32, u32)> = Vec::with_capacity(flux.len() / 2);
    let mut down_offsets = Vec::with_capacity(cell_count + 1);
    down_offsets.push(0);
    let mut upstream = vec![false; cell_count];
    for i in 0..cell_count {
        let start = down.len();
        for (edge, j) in graph.neighbors(CellId(i as u32)) {
            let twin = edges.twin(edge).expect("the graph is undirected");
            let net = flux[edge.id()] - flux[twin.id()];
            if net > 0.0 {
                upstream[j.0 as usize] = true;
                down.push((net, j.0));
            }
        }
        down[start..].sort_by(|a, b| a.0.total_cmp(&b.0));
        down_offsets.push(down.len());
    }

    let mut visited = vec![false; cell_count];
    let mut postorder = Vec::with_capacity(cell_count);
    // Cell and next downwind neighbor to follow.
    let mut stack: Vec<(usize, usize)> = Vec::new();
    let roots = (0..cell_count)
        .filter(|&i| !upstream[i])
        .chain(0..cell_count);
    for root in roots {
        if visited[root] {
            continue;
        }
        visited[root] = true;
        stack.push((root, down_offsets[root]));
        while let Some((cell, next)) = stack.last_mut() {
            if *next == down_offsets[*cell + 1] {
                postorder.push(*cell);
                stack.pop();
                continue;
            }
            let j = down[*next].1 as usize;
            *next += 1;
            if !visited[j] {
                visited[j] = true;
                stack.push((j, down_offsets[j]));
            }
        }
    }
    postorder.reverse();
    postorder
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DEFAULT_JITTER;

    #[test]
    fn active_sweeps_match_plain_gauss_seidel() {
        let tessellation = Tessellation::GoldbergSphere {
            max_cells: 2000,
            jitter: DEFAULT_JITTER,
        };
        let graph = WorldGraph::new(tessellation, 1, None).unwrap();
        let n = graph.cell_count() as usize;
        // Zonal winds looping around the planet, slowly drifting poleward, and a weak sink.
        let wind: Vec<Vec3> = (0..n)
            .map(|i| graph.cell_tangent_east()[i] + 0.2 * graph.cell_tangent_north()[i])
            .collect();
        let source = |i: usize| graph.cell_position()[i].x > 0.6;
        let update = |i: usize, inflow: f32, incoming: f32, _: f32| {
            if source(i) {
                1.0
            } else {
                inflow / (incoming + graph.cell_area()[i] * 0.5)
            }
        };
        let transport = Transport::new(&graph, &wind);
        let mut sorted = transport.order.clone();
        sorted.sort_unstable();
        assert!(sorted.iter().enumerate().all(|(r, &i)| r == i));
        let mut rank = vec![0; n];
        for (r, &i) in transport.order.iter().enumerate() {
            rank[i] = r;
        }

        let active = transport.advect(vec![0.0; n], update).unwrap();
        let mut plain = vec![0.0f32; n];
        for _ in 0..100_000 {
            let mut step = 0.0f32;
            for i in 0..n {
                let mut inflow = 0.0;
                let r = rank[i];
                let sources =
                    transport.source_offsets[r] as usize..transport.source_offsets[r + 1] as usize;
                for &(j, flux) in &transport.sources[sources] {
                    inflow += plain[j as usize] * flux;
                }
                let next = update(i, inflow, transport.incoming[i], transport.outflow[i]);
                step = step.max((next - plain[i]).abs());
                plain[i] = next;
            }
            if step < 1e-8 {
                break;
            }
        }
        let error = (0..n).fold(0.0f32, |e, i| e.max((active[i] - plain[i]).abs()));
        assert!(error < 8e-5, "error {error}");
    }
}
