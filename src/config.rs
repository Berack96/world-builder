use serde::{Deserialize, Serialize};

use crate::{
    BiomeConfig, ClimateConfig, ElevationConfig, HydrologyConfig, RegionConfig, TectonicsConfig,
};

/// Parameters of the generation stages, with sensible defaults; consumers load it from any
/// format through `serde`, the library reads no files.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
#[serde(default)]
pub struct WorldgenConfig {
    /// Plate tectonics.
    pub tectonics: TectonicsConfig,
    /// Elevation field and sea level.
    pub elevation: ElevationConfig,
    /// Climate, winds and currents.
    pub climate: ClimateConfig,
    /// Lakes, drainage and rivers.
    pub hydrology: HydrologyConfig,
    /// Biome table and smoothing.
    pub biomes: BiomeConfig,
    /// Region segmentation.
    pub regions: RegionConfig,
}
