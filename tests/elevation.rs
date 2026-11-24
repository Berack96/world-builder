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
    let unaltered = with(|c: &mut ElevationConfig| c.erosion_iterations = 0);
    let (_, _, elevation) = world(9, &unaltered);
    let e = elevation.cell_elevation();
    assert!(e.iter().all(|&v| (-1.0..=1.0).contains(&v)));
    assert!(e.contains(&1.0) && e.contains(&-1.0));
}

#[test]
fn ocean_is_submerged_and_reaches_oceanic_crust() {
    let every_sea = with(|c: &mut ElevationConfig| c.min_ocean_fraction = 0.0);
    let (graph, tectonics, elevation) = world(2, &every_sea);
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
fn small_enclosed_seas_are_not_ocean() {
    let every_sea = with(|c: &mut ElevationConfig| c.min_ocean_fraction = 0.0);
    let config = ElevationConfig::default();
    let mut dropped = 0;
    for seed in 1..=6 {
        let (graph, _, all) = world(seed, &every_sea);
        let (_, _, elevation) = world(seed, &config);
        let ocean = elevation.cell_is_ocean();
        let areas = graph.cell_area();
        let mut seen = vec![false; ocean.len()];
        let mut seas = Vec::new();
        for start in (0..ocean.len()).filter(|&i| ocean[i]) {
            if seen[start] {
                continue;
            }
            seen[start] = true;
            let (mut stack, mut area) = (vec![start], 0.0);
            while let Some(c) = stack.pop() {
                area += areas[c];
                for (_, j) in graph.neighbors(CellId(c as u32)) {
                    let j = j.0 as usize;
                    if ocean[j] && !seen[j] {
                        seen[j] = true;
                        stack.push(j);
                    }
                }
            }
            seas.push(area);
        }
        let total: f32 = seas.iter().sum();
        assert!(seas.iter().all(|&a| a >= config.min_ocean_fraction * total));
        let before = all.cell_is_ocean();
        assert!((0..ocean.len()).all(|i| !ocean[i] || before[i]));
        dropped += (0..ocean.len()).filter(|&i| before[i] && !ocean[i]).count();
    }
    assert!(dropped > 0);
}

#[test]
fn seas_reaching_the_edge_of_a_plane_stay_ocean() {
    let tessellation = Tessellation::PlanarHex {
        max_cells: 5000,
        aspect_ratio: 2.0,
        jitter: DEFAULT_JITTER,
    };
    let every_sea = with(|c: &mut ElevationConfig| c.min_ocean_fraction = 0.0);
    let mut edge_cells = 0;
    for seed in 1..=6 {
        let graph = WorldGraph::new(tessellation, seed, None).unwrap();
        let tectonics =
            TectonicsLayer::generate(&graph, &TectonicsConfig::default(), seed).unwrap();
        let all = ElevationLayer::generate(&graph, &tectonics, &every_sea, seed).unwrap();
        let ocean = ElevationLayer::generate(&graph, &tectonics, &ElevationConfig::default(), seed)
            .unwrap();
        let (all, ocean) = (all.cell_is_ocean(), ocean.cell_is_ocean());
        for i in (0..all.len()).filter(|&i| all[i] && graph.cell_is_boundary()[i]) {
            assert!(
                ocean[i],
                "seed {seed}: sea cell {i} on the edge left out of the ocean"
            );
            edge_cells += 1;
        }
    }
    assert!(edge_cells > 0);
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
fn active_margins_raise_the_continental_edge() {
    let flat = with(|c: &mut ElevationConfig| c.active_margin_height = 0.0);
    let mut raised = 0;
    for seed in [1, 2, 3] {
        let (graph, tectonics, without) = world(seed, &flat);
        let (_, _, with_ranges) = world(seed, &ElevationConfig::default());
        let oceanic: Vec<CellId> = (0..graph.cell_count())
            .map(CellId)
            .filter(|&c| tectonics.crust(c) == Crust::Oceanic)
            .collect();
        let distance = world_builder::placement::distance_from(&graph, &oceanic).unwrap();
        let edge: Vec<usize> = (0..distance.len())
            .filter(|&i| distance[i] > 0.0 && distance[i] < 0.08)
            .collect();
        let mean = |layer: &ElevationLayer| {
            edge.iter().map(|&i| layer.cell_elevation()[i]).sum::<f32>() / edge.len() as f32
        };
        raised += usize::from(mean(&with_ranges) > mean(&without));
    }
    assert_eq!(raised, 3);
}

#[test]
fn erosion_keeps_the_coast() {
    let unaltered = with(|c: &mut ElevationConfig| c.erosion_iterations = 0);
    for seed in [1, 2] {
        let (_, _, before) = world(seed, &unaltered);
        let (_, _, after) = world(seed, &ElevationConfig::default());
        assert_eq!(before.cell_is_ocean(), after.cell_is_ocean());
        let (before, after) = (before.cell_elevation(), after.cell_elevation());
        assert!((0..before.len()).all(|i| (after[i] > 0.0) == (before[i] > 0.0)));
        assert!((0..before.len()).any(|i| after[i] < before[i]));
        assert!((0..before.len()).any(|i| after[i] > before[i]));
    }
}

#[test]
fn erosion_adds_no_depressions() {
    let unaltered = with(|c: &mut ElevationConfig| c.erosion_iterations = 0);
    let (graph, _, before) = world(3, &unaltered);
    let (_, _, after) = world(3, &ElevationConfig::default());
    let drains = |height: &[f32], i: usize| {
        graph
            .neighbors(CellId(i as u32))
            .any(|(_, j)| height[j.0 as usize] <= height[i])
    };
    let (before, after) = (before.cell_elevation(), after.cell_elevation());
    for i in (0..before.len()).filter(|&i| before[i] > 0.0 && drains(before, i)) {
        assert!(drains(after, i), "cell {i} became a depression");
    }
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
        with(|c: &mut ElevationConfig| c.active_margin_width = 0.0),
        with(|c: &mut ElevationConfig| c.active_margin_threshold = 1.5),
        with(|c: &mut ElevationConfig| c.active_margin_height = -0.1),
        with(|c: &mut ElevationConfig| c.erosion_uplift_noise = 1.5),
        with(|c: &mut ElevationConfig| c.min_ocean_fraction = 1.5),
        with(|c: &mut ElevationConfig| c.erosion_iterations = 5000),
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
