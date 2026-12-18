//! Geographic regions: land masses, oceans, mountain ranges, drainage basins and biome areas,
//! each a connected set of cells found by flood-fill, with its area and cell count.

use bergraph::graph_visit::ConnectedComponents;
use serde::{Deserialize, Serialize};

use crate::progress::{BuildStep, Progress, RegionStep};
use crate::{BiomeLayer, CellId, ElevationLayer, HydrologyLayer, WorldGraph, WorldgenError, par};

/// Dense identifier of a region within one kind, numbered in order of its lowest cell id.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct RegionId(pub u32);

/// Parameters of the region stage.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
#[serde(default)]
pub struct RegionConfig {
    /// Land elevation from which a cell belongs to a mountain range, as
    /// [`HydrologyLayer::cell_elevation`].
    pub mountain_elevation: f32,
}

impl Default for RegionConfig {
    /// Mountains from 0.7, as the default biome table.
    fn default() -> Self {
        Self {
            mountain_elevation: 0.7,
        }
    }
}

impl RegionConfig {
    pub(crate) fn validate(&self) -> Result<(), WorldgenError> {
        if !(0.0..=1.0).contains(&self.mountain_elevation) {
            return Err(WorldgenError::InvalidParameter {
                name: "mountain_elevation",
                reason: "must be in [0, 1]",
            });
        }
        Ok(())
    }
}

/// Regions of one kind: a partition of some of the cells.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Regions {
    cell_region: Vec<Option<RegionId>>,
    region_area: Vec<f32>,
    region_cell_count: Vec<u32>,
}

impl Regions {
    /// Regions from a key per cell: cells with the same key form one region, numbered in order
    /// of the first cell holding the key.
    fn from_keys(graph: &WorldGraph, keys: &[Option<u32>]) -> Self {
        let mut id_of_key = vec![u32::MAX; keys.len()];
        let mut area = Vec::new();
        let mut region_cell_count = Vec::new();
        let cell_region = keys
            .iter()
            .zip(graph.cell_area())
            .map(|(&key, &a)| {
                let key = key? as usize;
                if id_of_key[key] == u32::MAX {
                    id_of_key[key] = area.len() as u32;
                    area.push(0.0f64);
                    region_cell_count.push(0);
                }
                let id = id_of_key[key];
                area[id as usize] += f64::from(a);
                region_cell_count[id as usize] += 1;
                Some(RegionId(id))
            })
            .collect();
        Self {
            cell_region,
            region_area: area.into_iter().map(|a| a as f32).collect(),
            region_cell_count,
        }
    }

    /// Connected components of the cells where `keep` holds, joined across the edges where
    /// `same` holds.
    fn components(
        graph: &WorldGraph,
        keep: impl Fn(usize) -> bool,
        same: impl Fn(usize, usize) -> bool,
    ) -> Self {
        let view = graph
            .topology()
            .filtered_view(|v, _| keep(v.id()), |e| same(e.from.id(), e.to.id()));
        let keys: Vec<Option<u32>> = ConnectedComponents
            .labels(&view)
            .into_iter()
            .map(|first| first.map(|v| v.id() as u32))
            .collect();
        Self::from_keys(graph, &keys)
    }

    /// Region of each cell, or `None` for cells outside every region of this kind.
    pub fn cell_region(&self) -> &[Option<RegionId>] {
        &self.cell_region
    }

    /// Total area of each region, in the units of [`WorldGraph::cell_area`].
    pub fn region_area(&self) -> &[f32] {
        &self.region_area
    }

    /// Number of cells of each region.
    pub fn region_cell_count(&self) -> &[u32] {
        &self.region_cell_count
    }

    /// Number of regions.
    pub fn len(&self) -> usize {
        self.region_area.len()
    }

    /// True if there are no regions of this kind.
    pub fn is_empty(&self) -> bool {
        self.region_area.is_empty()
    }
}

/// Output of the region stage: one partition per kind of region.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RegionLayer {
    landmasses: Regions,
    oceans: Regions,
    mountain_ranges: Regions,
    drainage_basins: Regions,
    biome_areas: Regions,
}

impl RegionLayer {
    /// Groups the cells of `graph` into connected regions of each kind.
    ///
    /// # Errors
    ///
    /// [`WorldgenError::InvalidParameter`] if `config` is out of range or the layers were
    /// generated on another graph.
    pub fn generate(
        graph: &WorldGraph,
        elevation: &ElevationLayer,
        hydrology: &HydrologyLayer,
        biomes: &BiomeLayer,
        config: &RegionConfig,
    ) -> Result<Self, WorldgenError> {
        Self::generate_with(
            graph,
            elevation,
            hydrology,
            biomes,
            config,
            &mut Progress::none(),
        )
    }

    /// [`Self::generate`], reporting its four steps to `progress`.
    pub(crate) fn generate_with(
        graph: &WorldGraph,
        elevation: &ElevationLayer,
        hydrology: &HydrologyLayer,
        biomes: &BiomeLayer,
        config: &RegionConfig,
        progress: &mut Progress,
    ) -> Result<Self, WorldgenError> {
        config.validate()?;
        let n = graph.cell_count() as usize;
        if [
            elevation.cell_is_ocean().len(),
            hydrology.cell_elevation().len(),
            biomes.cell_biome().len(),
        ]
        .iter()
        .any(|&len| len != n)
        {
            return Err(WorldgenError::InvalidParameter {
                name: "layers",
                reason: "were generated on another graph",
            });
        }
        let ocean = elevation.cell_is_ocean();
        let height = hydrology.cell_elevation();
        let lake = hydrology.cell_lake();
        let biome = biomes.cell_biome();
        let mountain =
            |i: usize| !ocean[i] && lake[i].is_none() && height[i] >= config.mountain_elevation;
        progress.step(BuildStep::Regions(RegionStep::Masses));
        progress.step(BuildStep::Regions(RegionStep::Ranges));
        progress.step(BuildStep::Regions(RegionStep::Basins));
        progress.step(BuildStep::Regions(RegionStep::BiomeAreas));
        let ((landmasses, oceans), (mountain_ranges, (drainage_basins, biome_areas))) = par::join(
            || {
                par::join(
                    || Regions::components(graph, |i| !ocean[i], |_, _| true),
                    || Regions::components(graph, |i| ocean[i], |_, _| true),
                )
            },
            || {
                par::join(
                    || Regions::components(graph, mountain, |_, _| true),
                    || {
                        par::join(
                            || Regions::from_keys(graph, &outlets(graph, ocean, hydrology)),
                            || Regions::components(graph, |_| true, |i, j| biome[i] == biome[j]),
                        )
                    },
                )
            },
        );
        Ok(Self {
            landmasses,
            oceans,
            mountain_ranges,
            drainage_basins,
            biome_areas,
        })
    }

    /// Connected land, lakes included.
    pub fn landmasses(&self) -> &Regions {
        &self.landmasses
    }

    /// Connected ocean.
    pub fn oceans(&self) -> &Regions {
        &self.oceans
    }

    /// Connected land at or above [`RegionConfig::mountain_elevation`], lakes excluded.
    pub fn mountain_ranges(&self) -> &Regions {
        &self.mountain_ranges
    }

    /// Land draining to the same outlet: the last cell before the ocean, or a lake with no
    /// outlet.
    pub fn drainage_basins(&self) -> &Regions {
        &self.drainage_basins
    }

    /// Connected cells of the same biome, every cell included.
    pub fn biome_areas(&self) -> &Regions {
        &self.biome_areas
    }
}

/// Outlet of each land cell, `None` on the ocean, following
/// [`HydrologyLayer::cell_downstream`] until the ocean or a cell that drains nowhere.
fn outlets(graph: &WorldGraph, ocean: &[bool], hydrology: &HydrologyLayer) -> Vec<Option<u32>> {
    let n = ocean.len();
    let downstream = hydrology.cell_downstream();
    let down: Vec<Option<usize>> = par::map(n, |i| {
        let edge = downstream[i]?;
        let (_, j) = graph
            .neighbors(CellId(i as u32))
            .find(|&(e, _)| e == edge)
            .expect("cells drain through their own half-edges");
        Some(j.0 as usize).filter(|&j| !ocean[j])
    });
    // Every cell of a lake with no outlet drains nowhere: its lowest cell id stands for all.
    let lake = hydrology.cell_lake();
    let mut lake_first = Vec::new();
    for (i, l) in lake.iter().enumerate() {
        if let Some(l) = *l {
            if lake_first.len() <= l as usize {
                lake_first.resize(l as usize + 1, u32::MAX);
            }
            lake_first[l as usize] = lake_first[l as usize].min(i as u32);
        }
    }
    let mut outlet: Vec<Option<u32>> = vec![None; n];
    let mut path = Vec::new();
    for start in (0..n).filter(|&i| !ocean[i]) {
        let mut i = start;
        while outlet[i].is_none() {
            path.push(i);
            match down[i] {
                Some(j) => i = j,
                None => {
                    outlet[i] = Some(lake[i].map_or(i as u32, |l| lake_first[l as usize]));
                    break;
                }
            }
        }
        let root = outlet[i];
        for k in path.drain(..) {
            outlet[k] = root;
        }
    }
    outlet
}
