//! Each preset gives the land shape it names.

use world_builder::{DEFAULT_JITTER, PlanetBuilder, Tessellation, WorldPreset, WorldgenConfig};

/// Land share of the surface, landmasses holding 5% of the land or more, smaller ones of at
/// least 3 cells, and the largest one's share of the land.
fn land(preset: WorldPreset) -> (f32, usize, usize, f32) {
    let tessellation = Tessellation::GoldbergSphere {
        max_cells: 16000,
        jitter: DEFAULT_JITTER,
    };
    let world = PlanetBuilder::new(tessellation, 1)
        .with_config(WorldgenConfig::preset(preset))
        .build()
        .unwrap();
    let masses = world.regions.landmasses();
    let land: f32 = masses.region_area().iter().sum();
    let surface: f32 = world.graph.cell_area().iter().sum();
    let sizes = masses.region_area().iter().zip(masses.region_cell_count());
    let large = sizes.clone().filter(|&(&a, _)| a >= 0.05 * land).count();
    let small = sizes.filter(|&(&a, &n)| a < 0.05 * land && n >= 3).count();
    let largest = masses.region_area().iter().copied().fold(0.0, f32::max);
    (land / surface, large, small, largest / land)
}

#[test]
fn presets_shape_the_land() {
    let (share, large, _, _) = land(WorldPreset::Continents);
    assert!((0.28..0.33).contains(&share) && large >= 3);
    let (share, _, _, largest) = land(WorldPreset::Supercontinent);
    assert!((0.28..0.33).contains(&share) && largest > 0.8);
    let (share, _, _, largest) = land(WorldPreset::IslandContinent);
    assert!((0.13..0.17).contains(&share) && largest > 0.6);
    let (share, _, small, largest) = land(WorldPreset::Archipelago);
    assert!((0.13..0.17).contains(&share) && small >= 30 && largest < 0.3);
    let (share, _, _, largest) = land(WorldPreset::MostlyLand);
    assert!(share > 0.65 && largest > 0.9);
}

#[test]
fn presets_keep_every_other_default() {
    let mut config = WorldgenConfig::preset(WorldPreset::Archipelago);
    assert_ne!(config, WorldgenConfig::default());
    config.tectonics = WorldgenConfig::default().tectonics;
    config.elevation = WorldgenConfig::default().elevation;
    assert_eq!(config, WorldgenConfig::default());
    assert_eq!(
        WorldgenConfig::preset(WorldPreset::Continents),
        WorldgenConfig::default()
    );
}
