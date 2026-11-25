//! The builder runs the same pipeline as the stages called one by one.

use world_builder::{
    BiomeLayer, BuildEvent, BuildStage, BuildStep, ClimateLayer, DEFAULT_JITTER, ElevationLayer,
    ElevationStep, GeneratedWorld, HydrologyLayer, PlanetBuilder, RegionLayer, TectonicsLayer,
    Tessellation, WorldGraph, WorldgenConfig, WorldgenError,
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
fn progress_counts_every_step_in_order_without_changing_the_world() {
    for erosion_iterations in [0, 3] {
        let mut config = WorldgenConfig::default();
        config.elevation.erosion_iterations = erosion_iterations;
        let builder = PlanetBuilder::new(TESSELLATION, 3).with_config(config);
        let mut events: Vec<BuildEvent> = Vec::new();
        let world = builder
            .clone()
            .build_with_progress(|event| events.push(event))
            .unwrap();
        assert_eq!(
            serde_json::to_string(&world).unwrap(),
            serde_json::to_string(&builder.build().unwrap()).unwrap()
        );
        let mut stage_index = 0;
        for (k, event) in events.iter().enumerate() {
            assert_eq!(event.stage_count, 8);
            if event.step_index == 1 {
                stage_index += 1;
            } else {
                assert_eq!(event.step_index, events[k - 1].step_index + 1);
                assert_eq!(event.stage, events[k - 1].stage);
            }
            assert_eq!(event.stage_index, stage_index);
            let last = events.get(k + 1).is_none_or(|next| next.step_index == 1);
            assert_eq!(last, event.step_index == event.step_count);
        }
        assert_eq!(stage_index, 8);
        assert_eq!(events.last().unwrap().stage, BuildStage::Regions);
        let erosion_steps = events
            .iter()
            .filter(|e| matches!(e.step, BuildStep::Elevation(ElevationStep::Erosion(_))))
            .count();
        assert_eq!(erosion_steps, erosion_iterations as usize);
    }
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
