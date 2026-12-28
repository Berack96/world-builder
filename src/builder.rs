//! Builder that runs the whole pipeline, from the graph to the regions, in one call.

use serde::{Deserialize, Serialize};

use crate::progress::Progress;
use crate::{
    BiomeLayer, BuildEvent, BuildStage, BuildStep, CellMesh, ClimateLayer, ElevationLayer,
    HydrologyLayer, Latitudes, RegionLayer, TectonicsLayer, Tessellation, WorldGraph,
    WorldgenConfig, WorldgenError,
};

/// Complete output of the planet generation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GeneratedWorld {
    /// Seed the world was generated from.
    pub seed: u64,
    /// Cells, their adjacency and geometry.
    pub graph: WorldGraph,
    /// Plates, crust and uplift.
    pub tectonics: TectonicsLayer,
    /// Elevation and oceans, before hydrology.
    pub elevation: ElevationLayer,
    /// Climate, updated after hydrology.
    pub climate: ClimateLayer,
    /// Lakes, drainage and rivers.
    pub hydrology: HydrologyLayer,
    /// Biome of each cell.
    pub biomes: BiomeLayer,
    /// Land masses, oceans, mountain ranges, drainage basins and biome areas.
    pub regions: RegionLayer,
}

/// Generates a [`GeneratedWorld`] from a tessellation or a custom mesh, a seed and a [`WorldgenConfig`].
#[derive(Debug, Clone)]
pub struct PlanetBuilder {
    seed: u64,
    tessellation: Tessellation,
    /// Cells of the custom mesh, with [`Tessellation::Mesh`].
    mesh: Option<CellMesh>,
    latitudes: Latitudes,
    config: WorldgenConfig,
    lloyd_iterations: Option<u32>,
}

impl PlanetBuilder {
    /// Builder with the default configuration and Lloyd iterations.
    pub fn new(tessellation: Tessellation, seed: u64) -> Self {
        Self {
            seed,
            tessellation,
            mesh: None,
            latitudes: Latitudes::default(),
            config: WorldgenConfig::default(),
            lloyd_iterations: None,
        }
    }

    /// Builder on a custom `mesh`, as in [`WorldGraph::from_mesh`].
    pub fn from_mesh(mesh: CellMesh, seed: u64) -> Self {
        Self {
            mesh: Some(mesh),
            ..Self::new(Tessellation::Mesh, seed)
        }
    }

    /// Replaces the parameters of every stage.
    #[must_use]
    pub fn with_config(mut self, config: WorldgenConfig) -> Self {
        self.config = config;
        self
    }

    /// Sets how latitude is assigned to the cells, [`Latitudes::Surface`] by default.
    #[must_use]
    pub fn with_latitudes(mut self, latitudes: Latitudes) -> Self {
        self.latitudes = latitudes;
        self
    }

    /// Overrides the number of Lloyd relaxation iterations, as in [`WorldGraph::new`].
    /// Custom meshes are never relaxed.
    #[must_use]
    pub fn with_lloyd_relaxation(mut self, iterations: u32) -> Self {
        self.lloyd_iterations = Some(iterations);
        self
    }

    /// Builds the graph and runs every stage on it.
    ///
    /// # Errors
    ///
    /// [`WorldgenError::InvalidParameter`] for out-of-range parameters, checked before the graph
    /// is built where they do not depend on it, and any error of [`WorldGraph::new_with_latitudes`],
    /// [`WorldGraph::from_mesh`] or of a stage.
    pub fn build(self) -> Result<GeneratedWorld, WorldgenError> {
        self.build_with_progress(|_| {})
    }

    /// [`Self::build`], calling `on_event` as each step of each stage starts, in build order;
    /// each event carries the position and count of its stage and step.
    ///
    /// # Errors
    ///
    /// As [`Self::build`].
    pub fn build_with_progress(
        self,
        mut on_event: impl FnMut(BuildEvent),
    ) -> Result<GeneratedWorld, WorldgenError> {
        let Self {
            seed,
            tessellation,
            mesh,
            latitudes,
            config,
            lloyd_iterations,
        } = self;
        config.elevation.validate()?;
        config.climate.validate()?;
        config.hydrology.validate()?;
        config.biomes.validate()?;
        config.regions.validate()?;
        let mut progress = Progress::new(&mut on_event, BuildStage::Graph, 2);
        let graph = match mesh {
            Some(mesh) => WorldGraph::from_mesh_with(mesh, latitudes, &mut progress)?,
            None => WorldGraph::new_with(
                tessellation,
                latitudes,
                seed,
                lloyd_iterations,
                &mut progress,
            )?,
        };
        let tectonics = TectonicsLayer::generate_with(
            &graph,
            &config.tectonics,
            seed,
            &mut Progress::new(&mut on_event, BuildStage::Tectonics, 4),
        )?;
        let elevation = ElevationLayer::generate_with(
            &graph,
            &tectonics,
            &config.elevation,
            seed,
            &mut Progress::new(
                &mut on_event,
                BuildStage::Elevation,
                ElevationLayer::step_count(&config.elevation),
            ),
        )?;
        let (mut climate, solver) = ClimateLayer::generate_with_solver(
            &graph,
            &elevation,
            &config.climate,
            seed,
            &mut Progress::new(&mut on_event, BuildStage::Climate, 4),
        )?;
        let hydrology = HydrologyLayer::generate_with(
            &graph,
            &elevation,
            &climate,
            &config.hydrology,
            &mut Progress::new(&mut on_event, BuildStage::Hydrology, 5),
        )?;
        Progress::new(&mut on_event, BuildStage::ClimateUpdate, 1).step(BuildStep::ClimateUpdate);
        climate.update_with_solver(
            &graph,
            &elevation,
            &hydrology,
            &config.climate,
            Some(&solver),
        )?;
        Progress::new(&mut on_event, BuildStage::Biomes, 1).step(BuildStep::Biomes);
        let biomes =
            BiomeLayer::generate(&graph, &elevation, &climate, &hydrology, &config.biomes)?;
        let regions = RegionLayer::generate_with(
            &graph,
            &elevation,
            &hydrology,
            &biomes,
            &config.regions,
            &mut Progress::new(&mut on_event, BuildStage::Regions, 4),
        )?;
        Ok(GeneratedWorld {
            seed,
            graph,
            tectonics,
            elevation,
            climate,
            hydrology,
            biomes,
            regions,
        })
    }
}
