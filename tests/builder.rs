//! The builder runs the same pipeline as the stages called one by one.

use world_builder::{
    BiomeLayer, ClimateLayer, DEFAULT_JITTER, ElevationLayer, GeneratedWorld, HydrologyLayer,
    PlanetBuilder, RegionLayer, TectonicsLayer, Tessellation, WorldGraph, WorldgenConfig,
    WorldgenError,
};

const TESSELLATION: Tessellation = Tessellation::GoldbergSphere {
    max_cells: 2000,
    jitter: DEFAULT_JITTER,
};

#[test]
fn builder_matches_the_stages_one_by_one() {
    let seed = 7;
    let config = WorldgenConfig::default();
    let world = PlanetBuilder::new(TESSELLATION, seed)
        .with_config(config.clone())
        .with_lloyd_relaxation(2)
        .build()
        .unwrap();

    let graph = WorldGraph::new(TESSELLATION, seed, Some(2)).unwrap();
    let tectonics = TectonicsLayer::generate(&graph, &config.tectonics, seed).unwrap();
    let elevation = ElevationLayer::generate(&graph, &tectonics, &config.elevation, seed).unwrap();
    let mut climate = ClimateLayer::generate(&graph, &elevation, &config.climate, seed).unwrap();
    let hydrology =
        HydrologyLayer::generate(&graph, &elevation, &climate, &config.hydrology).unwrap();
    climate
        .update(&graph, &elevation, &hydrology, &config.climate)
        .unwrap();
    let biomes =
        BiomeLayer::generate(&graph, &elevation, &climate, &hydrology, &config.biomes).unwrap();
    let regions =
        RegionLayer::generate(&graph, &elevation, &hydrology, &biomes, &config.regions).unwrap();
    let expected = GeneratedWorld {
        seed,
        graph,
        tectonics,
        elevation,
        climate,
        hydrology,
        biomes,
        regions,
    };
    assert_eq!(
        serde_json::to_string(&world).unwrap(),
        serde_json::to_string(&expected).unwrap()
    );
}

#[test]
fn builder_rejects_invalid_parameters() {
    let mut config = WorldgenConfig::default();
    config.hydrology.carve_max_drop = 2.0;
    let result = PlanetBuilder::new(TESSELLATION, 1)
        .with_config(config)
        .build();
    assert!(matches!(
        result,
        Err(WorldgenError::InvalidParameter {
            name: "carve_max_drop",
            ..
        })
    ));
}

#[test]
fn builder_and_world_are_send() {
    fn send<T: Send>() {}
    send::<PlanetBuilder>();
    send::<GeneratedWorld>();
}
