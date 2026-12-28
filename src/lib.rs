//! Deterministic generation of planets and worlds on regular, jittered and Voronoi
//! topologies, independent of any rendering or game engine.

mod biome;
mod builder;
mod climate;
mod config;
mod elevation;
mod error;
mod graph;
mod hydrology;
mod par;
pub mod placement;
mod progress;
mod quantile;
mod region;
mod sample;
mod seed;
mod tectonics;

pub use biome::{Biome, BiomeConfig, BiomeLayer, Surface};
pub use builder::{GeneratedWorld, PlanetBuilder};
pub use climate::{ClimateConfig, ClimateLayer};
pub use config::{WorldPreset, WorldgenConfig};
pub use elevation::{ElevationConfig, ElevationLayer};
pub use error::WorldgenError;
pub use graph::{CellId, CellMesh, DEFAULT_JITTER, EdgeId, Latitudes, Tessellation, WorldGraph};
pub use hydrology::{HydrologyConfig, HydrologyLayer};
pub use progress::{
    BuildEvent, BuildStage, BuildStep, ClimateStep, ElevationStep, GraphStep, HydrologyStep,
    RegionStep, TectonicsStep,
};
pub use region::{RegionConfig, RegionId, RegionLayer, Regions};
pub use tectonics::{BoundaryKind, Crust, TectonicsConfig, TectonicsLayer};

/// Version of the world generation pipeline.
/// Increment this whenever a change can alter the generated world for the same seed,
/// tessellation, and config.
pub const PIPELINE_VERSION: u32 = 1;
