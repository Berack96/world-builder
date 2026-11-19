//! Elevation field, sea level and ocean mask.

use world_builder::{
    CellId, Crust, DEFAULT_JITTER, ElevationConfig, ElevationLayer, TectonicsConfig,
    TectonicsLayer, Tessellation, WorldGraph, WorldgenConfig, WorldgenError,
};

fn world(seed: u64, config: &ElevationConfig) -> (WorldGraph, TectonicsLayer, ElevationLayer) {
    let tessellation = Tessellation::GoldbergSphere {
        max_cells: 5000,
        jitter: DEFAULT_JITTER,
    };
    let graph = WorldGraph::new(tessellation, seed, None).unwrap();
    let tectonics = TectonicsLayer::generate(&graph, &TectonicsConfig::default(), seed).unwrap();
    let elevation = ElevationLayer::generate(&graph, &tectonics, config, seed).unwrap();
    (graph, tectonics, elevation)
}

#[test]
fn sea_level_leaves_the_configured_ocean_area() {
    for ocean_ratio in [0.3, 0.7] {
        let config = with(|c: &mut ElevationConfig| c.ocean_ratio = ocean_ratio);
        let (graph, _, elevation) = world(4, &config);
        let areas = graph.cell_area();
        let total: f32 = areas.iter().sum();
        let submerged: f32 = (0..areas.len())
            .filter(|&i| elevation.cell_elevation()[i] <= 0.0)
            .map(|i| areas[i])
            .sum();
        let largest_cell = areas.iter().copied().fold(0.0, f32::max);
        assert!((submerged / total - ocean_ratio).abs() <= largest_cell / total);
    }
}

#[test]
fn elevation_is_normalized_around_sea_level() {
    let (_, _, elevation) = world(9, &ElevationConfig::default());
    let e = elevation.cell_elevation();
    assert!(e.iter().all(|&v| (-1.0..=1.0).contains(&v)));
    assert!(e.contains(&1.0) && e.contains(&-1.0));
}

#[test]
fn ocean_is_submerged_and_reaches_oceanic_crust() {
    let (graph, tectonics, elevation) = world(2, &ElevationConfig::default());
    let e = elevation.cell_elevation();
    let ocean = elevation.cell_is_ocean();
    for i in 0..graph.cell_count() as usize {
        if ocean[i] {
            assert!(e[i] <= 0.0);
        }
        if e[i] <= 0.0 && tectonics.crust(CellId(i as u32)) == Crust::Oceanic {
            assert!(ocean[i]);
        }
        // An ocean cell's submerged neighbors are ocean too.
        if ocean[i] {
            for (_, j) in graph.neighbors(CellId(i as u32)) {
                assert!(e[j.0 as usize] > 0.0 || ocean[j.0 as usize]);
            }
        }
    }
}

#[test]
fn same_seed_same_elevation() {
    let config = ElevationConfig::default();
    assert_eq!(
        world(5, &config).2.cell_elevation(),
        world(5, &config).2.cell_elevation()
    );
    assert_ne!(
        world(5, &config).2.cell_elevation(),
        world(6, &config).2.cell_elevation()
    );
}

#[test]
fn invalid_config_is_rejected() {
    let tessellation = Tessellation::GoldbergSphere {
        max_cells: 500,
        jitter: 0.0,
    };
    let graph = WorldGraph::new(tessellation, 0, None).unwrap();
    let tectonics = TectonicsLayer::generate(&graph, &TectonicsConfig::default(), 0).unwrap();
    for config in [
        with(|c: &mut ElevationConfig| c.ocean_ratio = -0.1),
        with(|c: &mut ElevationConfig| c.ocean_ratio = 0.0),
        with(|c: &mut ElevationConfig| c.continental_freeboard = 3e38),
        with(|c: &mut ElevationConfig| c.noise_lacunarity = 1e3),
        with(|c: &mut ElevationConfig| c.outlier_clip_fraction = 0.5),
        with(|c: &mut ElevationConfig| c.noise_octaves = 0),
        with(|c: &mut ElevationConfig| c.noise_weight = f32::INFINITY),
    ] {
        assert!(matches!(
            ElevationLayer::generate(&graph, &tectonics, &config, 0),
            Err(WorldgenError::InvalidParameter { .. })
        ));
    }
}

#[test]
fn tectonics_of_another_graph_is_rejected() {
    let small = WorldGraph::new(
        Tessellation::GoldbergSphere {
            max_cells: 500,
            jitter: 0.0,
        },
        0,
        None,
    )
    .unwrap();
    let large = WorldGraph::new(
        Tessellation::GoldbergSphere {
            max_cells: 2000,
            jitter: 0.0,
        },
        0,
        None,
    )
    .unwrap();
    let tectonics = TectonicsLayer::generate(&small, &TectonicsConfig::default(), 0).unwrap();
    assert!(matches!(
        ElevationLayer::generate(&large, &tectonics, &ElevationConfig::default(), 0),
        Err(WorldgenError::InvalidParameter {
            name: "tectonics",
            ..
        })
    ));
}

#[test]
fn partial_config_keeps_the_other_defaults() {
    let config: WorldgenConfig =
        serde_json::from_str(r#"{ "elevation": { "ocean_ratio": 0.5 } }"#).unwrap();
    assert_eq!(config.elevation.ocean_ratio, 0.5);
    assert_eq!(
        config.elevation.noise_octaves,
        ElevationConfig::default().noise_octaves
    );
    assert_eq!(config.tectonics, TectonicsConfig::default());
}

fn with<T: Default>(change: impl FnOnce(&mut T)) -> T {
    let mut value = T::default();
    change(&mut value);
    value
}
