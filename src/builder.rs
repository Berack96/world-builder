//! Builder that runs the whole pipeline, from the graph to the regions, in one call.

use serde::{Deserialize, Serialize};

use crate::{
    BiomeLayer, ClimateLayer, ElevationLayer, HydrologyLayer, RegionLayer, TectonicsLayer,
    Tessellation, WorldGraph, WorldgenConfig, WorldgenError,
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

/// Generates a [`GeneratedWorld`] from a tessellation, a seed and a [`WorldgenConfig`].
#[derive(Debug, Clone)]
pub struct PlanetBuilder {
    seed: u64,
    tessellation: Tessellation,
    config: WorldgenConfig,
    lloyd_iterations: Option<u32>,
}

impl PlanetBuilder {
    /// Builder with the default configuration and Lloyd iterations.
    pub fn new(tessellation: Tessellation, seed: u64) -> Self {
        Self {
            seed,
            tessellation,
            config: WorldgenConfig::default(),
            lloyd_iterations: None,
        }
    }

    /// Replaces the parameters of every stage.
    #[must_use]
    pub fn with_config(mut self, config: WorldgenConfig) -> Self {
        self.config = config;
        self
    }

    /// Overrides the number of Lloyd relaxation iterations, as in [`WorldGraph::new`].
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
    /// is built where they do not depend on it, and any error of [`WorldGraph::new`] or of a
    /// stage.
    pub fn build(self) -> Result<GeneratedWorld, WorldgenError> {
        let Self {
            seed,
            tessellation,
            config,
            lloyd_iterations,
        } = self;
        config.elevation.validate()?;
        config.climate.validate()?;
        config.hydrology.validate()?;
        config.biomes.validate()?;
        config.regions.validate()?;
        let graph = WorldGraph::new(tessellation, seed, lloyd_iterations)?;
        let tectonics = TectonicsLayer::generate(&graph, &config.tectonics, seed)?;
        let elevation = ElevationLayer::generate(&graph, &tectonics, &config.elevation, seed)?;
        let (mut climate, air) =
            ClimateLayer::generate_with_air(&graph, &elevation, &config.climate, seed)?;
        let hydrology = HydrologyLayer::generate(&graph, &elevation, &climate, &config.hydrology)?;
        climate.update_with_air(&graph, &elevation, &hydrology, &config.climate, Some(&air))?;
        let biomes =
            BiomeLayer::generate(&graph, &elevation, &climate, &hydrology, &config.biomes)?;
        let regions =
            RegionLayer::generate(&graph, &elevation, &hydrology, &biomes, &config.regions)?;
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
