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

/// Shape of the land, as a starting [`WorldgenConfig`] whose fields can still be changed.
/// Continents come from noise, so the shapes are likely, not exact.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[non_exhaustive]
pub enum WorldPreset {
    /// The defaults: 30% land in four to six continents and some islands.
    Continents,
    /// 30% land, nearly all of it in one continent.
    Supercontinent,
    /// 15% land: one large island and islets.
    IslandContinent,
    /// 15% land in dozens of islands and a few small landmasses.
    Archipelago,
    /// 70% land in one mass, with inland seas.
    MostlyLand,
}

impl WorldgenConfig {
    /// Configuration of `preset`: continent noise scale, crust share and sea level.
    pub fn preset(preset: WorldPreset) -> Self {
        let mut config = Self::default();
        let (frequency, octaves, ocean_ratio, continental_fraction) = match preset {
            WorldPreset::Continents => return config,
            WorldPreset::Supercontinent => (0.4, 3, 0.7, 0.35),
            WorldPreset::IslandContinent => (0.5, 3, 0.85, 0.15),
            WorldPreset::Archipelago => (6.0, 2, 0.85, 0.2),
            WorldPreset::MostlyLand => (1.2, 4, 0.3, 0.7),
        };
        config.tectonics.continent_noise_frequency = frequency;
        config.tectonics.continent_noise_octaves = octaves;
        config.tectonics.continental_fraction = continental_fraction;
        config.elevation.ocean_ratio = ocean_ratio;
        config
    }
}
