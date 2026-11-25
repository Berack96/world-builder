//! Hydrology: depressions kept as lakes or filled by their water balance, drainage towards the
//! ocean, discharge, rivers and their Strahler order, lake arms straightened into rivers, and
//! outlets carved through spurious depressions.

mod carve;
mod chain;
mod flood;
mod flow;
mod smooth;

use bergraph::graph_visit::ConnectedComponents;
use serde::{Deserialize, Serialize};

use crate::progress::{BuildStep, HydrologyStep, Progress};
use crate::tectonics::MAX_PARAMETER;
use crate::{CellId, ClimateLayer, EdgeId, ElevationLayer, WorldGraph, WorldgenError};

/// No cell, lake or depression.
const NONE: u32 = u32::MAX;

/// Parameters of the hydrology. Elevations are in the units of
/// [`ElevationLayer::cell_elevation`], areas in planet radii squared.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
#[serde(default)]
pub struct HydrologyConfig {
    /// Discharge a cell needs to be a river, as the area draining into it at the mean
    /// precipitation over land, in units of the surface area divided by the square root of the
    /// cell count.
    pub river_threshold: f32,
    /// Elevation a river must rise at, so no river is born at sea level.
    pub river_source_min_elevation: f32,
    /// Discharge, as a fraction of `river_threshold`, down to which a river is traced upstream
    /// along its largest tributary, so it starts towards the high ground of its basin.
    pub river_head_fraction: f32,
    /// Mean evaporation of a lake surface over land, as a multiple of the mean precipitation
    /// over land: scales the climate's potential evaporation in the lake water balance.
    pub lake_evaporation_ratio: f32,
    /// Largest drop the outlet carving cuts into one cell.
    pub carve_max_drop: f32,
    /// How much the smoothing lowers the lakes left after carving.
    pub smoothing_depth: f32,
    /// Distance along rivers and lakes at which the smoothing fades out, as a multiple of the
    /// mean edge distance.
    pub smoothing_distance: f32,
}

impl Default for HydrologyConfig {
    fn default() -> Self {
        Self {
            // Leaves about 2% of the land as rivers.
            river_threshold: 0.28,
            river_source_min_elevation: 5.0 / 127.0,
            river_head_fraction: 0.25,
            lake_evaporation_ratio: 1.5,
            carve_max_drop: 5.0 / 127.0,
            smoothing_depth: 3.0 / 127.0,
            smoothing_distance: 3.0,
        }
    }
}

impl HydrologyConfig {
    pub(crate) fn validate(&self) -> Result<(), WorldgenError> {
        let invalid = |name, reason| Err(WorldgenError::InvalidParameter { name, reason });
        let elevations = [
            (
                "river_source_min_elevation",
                self.river_source_min_elevation,
            ),
            ("river_head_fraction", self.river_head_fraction),
            ("carve_max_drop", self.carve_max_drop),
            ("smoothing_depth", self.smoothing_depth),
        ];
        for (name, value) in elevations {
            if !(0.0..=1.0).contains(&value) {
                return invalid(name, "must be in [0, 1]");
            }
        }
        if !(0.001..=MAX_PARAMETER).contains(&self.smoothing_distance) {
            return invalid("smoothing_distance", "must be in [0.001, 1000]");
        }
        let non_negative = [
            ("river_threshold", self.river_threshold),
            ("lake_evaporation_ratio", self.lake_evaporation_ratio),
        ];
        for (name, value) in non_negative {
            if !(0.0..=MAX_PARAMETER).contains(&value) {
                return invalid(name, "must be in [0, 1000]");
            }
        }
        Ok(())
    }
}

/// Water budget of the drainage passes.
struct Water<'a> {
    is_ocean: &'a [bool],
    /// Precipitation over each cell, times its area; 0 on the ocean.
    rain: Vec<f32>,
    /// Evaporation of a lake over each cell, times its area.
    evaporation: Vec<f32>,
    threshold: f32,
    min_source: f32,
    head: f32,
}

/// Key of `value` whose unsigned order is the [`f32::total_cmp`] order.
fn sortable(value: f32) -> u32 {
    let bits = value.to_bits();
    if bits >> 31 == 1 {
        !bits
    } else {
        bits | 1 << 31
    }
}

/// Output of the hydrology stage, per cell.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HydrologyLayer {
    cell_elevation: Vec<f32>,
    cell_downstream: Vec<Option<EdgeId>>,
    cell_discharge: Vec<f32>,
    cell_is_river: Vec<bool>,
    cell_strahler: Vec<u8>,
    cell_lake: Vec<Option<u32>>,
    cell_water_level: Vec<f32>,
}

impl HydrologyLayer {
    /// Generates the hydrology of `graph` from its `elevation` and `climate`.
    ///
    /// # Errors
    ///
    /// [`WorldgenError::InvalidParameter`] if `config` is out of range or `elevation` or
    /// `climate` was generated on another graph.
    pub fn generate(
        graph: &WorldGraph,
        elevation: &ElevationLayer,
        climate: &ClimateLayer,
        config: &HydrologyConfig,
    ) -> Result<Self, WorldgenError> {
        Self::generate_with(graph, elevation, climate, config, &mut Progress::none())
    }

    /// [`Self::generate`], reporting its six steps to `progress`.
    pub(crate) fn generate_with(
        graph: &WorldGraph,
        elevation: &ElevationLayer,
        climate: &ClimateLayer,
        config: &HydrologyConfig,
        progress: &mut Progress,
    ) -> Result<Self, WorldgenError> {
        config.validate()?;
        let n = graph.cell_count() as usize;
        if elevation.cell_elevation().len() != n {
            return Err(WorldgenError::InvalidParameter {
                name: "elevation",
                reason: "was generated on another graph",
            });
        }
        if climate.cell_precipitation().len() != n {
            return Err(WorldgenError::InvalidParameter {
                name: "climate",
                reason: "was generated on another graph",
            });
        }
        let is_ocean = elevation.cell_is_ocean();
        let areas = graph.cell_area();
        let (mut land_area, mut land_rain, mut land_evaporation) = (0.0f64, 0.0f64, 0.0f64);
        for i in (0..n).filter(|&i| !is_ocean[i]) {
            land_area += f64::from(areas[i]);
            land_rain += f64::from(areas[i] * climate.cell_precipitation()[i]);
            land_evaporation += f64::from(areas[i] * climate.cell_evaporation()[i]);
        }
        let scale = if land_evaporation > 0.0 {
            (f64::from(config.lake_evaporation_ratio) * land_rain / land_evaporation) as f32
        } else {
            0.0
        };
        let mean_rain = if land_area > 0.0 {
            (land_rain / land_area) as f32
        } else {
            0.0
        };
        // The river share of the land stays about the same at every resolution: drainage
        // networks grow finer tributaries as cells get smaller.
        let surface: f32 = areas.iter().sum();
        let threshold = config.river_threshold * surface / libm::sqrtf(n as f32) * mean_rain;
        let water = Water {
            is_ocean,
            rain: (0..n)
                .map(|i| {
                    if is_ocean[i] {
                        0.0
                    } else {
                        areas[i] * climate.cell_precipitation()[i]
                    }
                })
                .collect(),
            evaporation: (0..n)
                .map(|i| areas[i] * scale * climate.cell_evaporation()[i])
                .collect(),
            threshold,
            min_source: config.river_source_min_elevation,
            head: config.river_head_fraction * threshold,
        };

        let mut cell_elevation = elevation.cell_elevation().to_vec();
        progress.step(BuildStep::Hydrology(HydrologyStep::Drainage(0)));
        let first = flood::drain(graph, &cell_elevation, &water, None);
        progress.step(BuildStep::Hydrology(HydrologyStep::Carving));
        carve::carve(&mut cell_elevation, &first, is_ocean, config.carve_max_drop);
        progress.step(BuildStep::Hydrology(HydrologyStep::Drainage(1)));
        let drainage = flood::drain(graph, &cell_elevation, &water, Some(&first));
        let edges = graph.edge_distance();
        let mean_edge = edges.iter().map(|&d| f64::from(d)).sum::<f64>() / edges.len() as f64;
        let smoothing = (
            config.smoothing_depth,
            config.smoothing_distance * mean_edge as f32,
            config.smoothing_distance,
        );
        progress.step(BuildStep::Hydrology(HydrologyStep::Smoothing));
        smooth::smooth(graph, &mut cell_elevation, &drainage, is_ocean, smoothing);
        progress.step(BuildStep::Hydrology(HydrologyStep::Drainage(2)));
        let mut drainage = flood::drain(graph, &cell_elevation, &water, Some(&drainage));
        progress.step(BuildStep::Hydrology(HydrologyStep::Network));
        chain::straighten(graph, &mut cell_elevation, &mut drainage, is_ocean);
        Ok(Self::finish(graph, cell_elevation, drainage, &water))
    }

    /// Fills what is left of the spurious depressions and computes the discharge, the rivers
    /// and their order on the final drainage.
    fn finish(
        graph: &WorldGraph,
        mut elevation: Vec<f32>,
        drainage: flood::Drainage,
        water: &Water,
    ) -> Self {
        let flood::Drainage {
            down,
            lake,
            lake_level,
            ..
        } = drainage;
        let order = flow::upstream_order(&down);
        let surface = |elevation: &[f32], i: usize| {
            if lake[i] == NONE {
                elevation[i]
            } else {
                lake_level[lake[i] as usize]
            }
        };
        for &c in order.iter().rev() {
            let (c, t) = (c as usize, down[c as usize]);
            if t != NONE && lake[c] == NONE && !water.is_ocean[c] {
                elevation[c] = elevation[c].max(surface(&elevation, t as usize));
            }
        }
        let net: Vec<f32> = (0..down.len())
            .map(|i| {
                if lake[i] == NONE {
                    water.rain[i]
                } else {
                    water.rain[i] - water.evaporation[i]
                }
            })
            .collect();
        let mut cell_discharge = flow::accumulate(&order, &down, &lake, &net);
        let visible = flow::visible(
            &order,
            &down,
            &cell_discharge,
            &elevation,
            &lake,
            water.is_ocean,
            (water.threshold, water.min_source, water.head),
        );
        for (i, d) in cell_discharge.iter_mut().enumerate() {
            *d = if water.is_ocean[i] { 0.0 } else { d.max(0.0) };
        }
        let cell_is_river: Vec<bool> = (0..down.len())
            .map(|i| visible[i] && lake[i] == NONE)
            .collect();
        let cell_strahler = flow::strahler(&order, &down, &cell_is_river);

        // Lakes renumbered as connected components, in order of their lowest cell id.
        let lakes = graph.topology().filtered_view(
            |v, _| lake[v.id()] != NONE,
            |e| lake[e.from.id()] == lake[e.to.id()],
        );
        let mut cell_lake = vec![None; down.len()];
        for (id, cells) in ConnectedComponents.visit(&lakes).into_iter().enumerate() {
            for v in cells {
                cell_lake[v.id()] = Some(id as u32);
            }
        }
        let cell_water_level = (0..down.len()).map(|i| surface(&elevation, i)).collect();
        let cell_downstream = (0..down.len())
            .map(|i| {
                let t = down[i];
                (t != NONE).then(|| {
                    graph
                        .neighbors(CellId(i as u32))
                        .find(|&(_, j)| j.0 == t)
                        .expect("cells drain to a neighbor")
                        .0
                })
            })
            .collect();
        Self {
            cell_elevation: elevation,
            cell_downstream,
            cell_discharge,
            cell_is_river,
            cell_strahler,
            cell_lake,
            cell_water_level,
        }
    }

    /// Elevation of each cell after hydrology, in the units of
    /// [`ElevationLayer::cell_elevation`]: spurious depressions are filled up to their outlet.
    pub fn cell_elevation(&self) -> &[f32] {
        &self.cell_elevation
    }

    /// Half-edge each cell drains through; `None` on the ocean and on lakes with no outlet.
    pub fn cell_downstream(&self) -> &[Option<EdgeId>] {
        &self.cell_downstream
    }

    /// Water flowing out of each land cell: the precipitation times the area of the cells that
    /// drain through it, minus the evaporation of the lakes upstream; 0 on the ocean.
    pub fn cell_discharge(&self) -> &[f32] {
        &self.cell_discharge
    }

    /// True for river cells: from the first cell whose discharge reaches the river threshold
    /// at the minimum source elevation, down to the mouth, lakes excluded.
    pub fn cell_is_river(&self) -> &[bool] {
        &self.cell_is_river
    }

    /// Strahler order of each river cell, 0 elsewhere.
    pub fn cell_strahler(&self) -> &[u8] {
        &self.cell_strahler
    }

    /// Lake of each cell, numbered from 0, or `None`.
    pub fn cell_lake(&self) -> &[Option<u32>] {
        &self.cell_lake
    }

    /// Water level of each lake cell, equal to [`cell_elevation`](Self::cell_elevation) on
    /// every other cell.
    pub fn cell_water_level(&self) -> &[f32] {
        &self.cell_water_level
    }
}

#[cfg(test)]
mod tests {
    use super::sortable;

    #[test]
    fn sortable_keys_follow_total_cmp() {
        let values = [
            f32::NEG_INFINITY,
            -2.0,
            -0.5,
            -0.0,
            0.0,
            1e-30,
            0.5,
            3.0,
            f32::INFINITY,
        ];
        for pair in values.windows(2) {
            assert!(sortable(pair[0]) < sortable(pair[1]));
        }
    }
}
