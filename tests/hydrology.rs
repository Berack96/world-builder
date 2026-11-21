//! Drainage, lakes, rivers and their Strahler order.

use world_builder::{
    ClimateConfig, ClimateLayer, DEFAULT_JITTER, ElevationConfig, ElevationLayer, HydrologyConfig,
    HydrologyLayer, TectonicsConfig, TectonicsLayer, Tessellation, WorldGraph, WorldgenError,
};

fn world(seed: u64, config: &HydrologyConfig) -> (WorldGraph, ElevationLayer, HydrologyLayer) {
    let tessellation = Tessellation::GoldbergSphere {
        max_cells: 5000,
        jitter: DEFAULT_JITTER,
    };
    let graph = WorldGraph::new(tessellation, seed, None).unwrap();
    let tectonics = TectonicsLayer::generate(&graph, &TectonicsConfig::default(), seed).unwrap();
    let elevation =
        ElevationLayer::generate(&graph, &tectonics, &ElevationConfig::default(), seed).unwrap();
    let climate =
        ClimateLayer::generate(&graph, &elevation, &ClimateConfig::default(), seed).unwrap();
    let hydrology = HydrologyLayer::generate(&graph, &elevation, &climate, config).unwrap();
    (graph, elevation, hydrology)
}

/// Lower river threshold than the default, for denser networks on small worlds.
fn dense() -> HydrologyConfig {
    let mut config = HydrologyConfig::default();
    config.river_threshold = 0.03;
    config
}

/// Cell each cell drains to.
fn downstream(graph: &WorldGraph, hydrology: &HydrologyLayer) -> Vec<Option<usize>> {
    hydrology
        .cell_downstream()
        .iter()
        .enumerate()
        .map(|(i, edge)| {
            edge.map(|e| {
                let j = graph
                    .neighbors(world_builder::CellId(i as u32))
                    .find(|&(n, _)| n == e)
                    .expect("drains through one of its own half-edges")
                    .1;
                j.0 as usize
            })
        })
        .collect()
}

#[test]
fn hydrology_is_deterministic() {
    let config = HydrologyConfig::default();
    let (_, _, a) = world(7, &config);
    let (_, _, b) = world(7, &config);
    assert_eq!(a.cell_elevation(), b.cell_elevation());
    assert_eq!(a.cell_downstream(), b.cell_downstream());
    assert_eq!(a.cell_discharge(), b.cell_discharge());
    assert_eq!(a.cell_lake(), b.cell_lake());
    assert_eq!(a.cell_water_level(), b.cell_water_level());
    assert_eq!(a.cell_strahler(), b.cell_strahler());
}

#[test]
fn every_land_cell_drains_to_the_ocean_or_a_lake() {
    for seed in [1, 2, 3] {
        let (graph, elevation, hydrology) = world(seed, &HydrologyConfig::default());
        let down = downstream(&graph, &hydrology);
        let ocean = elevation.cell_is_ocean();
        for start in 0..down.len() {
            let mut cell = start;
            for _ in 0..=down.len() {
                match down[cell] {
                    Some(next) => cell = next,
                    None => break,
                }
            }
            assert!(down[cell].is_none(), "cell {start} drains in a cycle");
            assert!(ocean[cell] || hydrology.cell_lake()[cell].is_some());
            if elevation.cell_elevation()[start] >= 0.0 {
                assert!(
                    hydrology.cell_elevation()[start] >= 0.0,
                    "carved below sea level"
                );
            }
            if ocean[start] {
                assert_eq!(
                    hydrology.cell_elevation()[start],
                    elevation.cell_elevation()[start]
                );
                assert_eq!(down[start], None);
                assert_eq!(hydrology.cell_discharge()[start], 0.0);
            }
        }
    }
}

#[test]
fn rivers_descend() {
    let (graph, elevation, hydrology) = world(4, &dense());
    let down = downstream(&graph, &hydrology);
    let level = hydrology.cell_water_level();
    let rivers = hydrology.cell_is_river();
    assert!(rivers.iter().filter(|&&r| r).count() > 20);
    for i in (0..down.len()).filter(|&i| rivers[i]) {
        assert!(hydrology.cell_lake()[i].is_none());
        let j = down[i].expect("rivers reach the ocean or a lake");
        assert!(level[j] <= hydrology.cell_elevation()[i]);
        if !elevation.cell_is_ocean()[j] && hydrology.cell_lake()[j].is_none() {
            assert!(hydrology.cell_discharge()[j] >= hydrology.cell_discharge()[i]);
        }
    }
}

#[test]
fn river_heads_climb_their_largest_tributary() {
    let mut untraced = HydrologyConfig::default();
    untraced.river_head_fraction = 1.0;
    let (graph, _, short) = world(4, &untraced);
    let (_, _, long) = world(4, &HydrologyConfig::default());
    let down = downstream(&graph, &long);
    let (short, long) = (short.cell_is_river(), long.cell_is_river());
    assert!((0..short.len()).all(|i| !short[i] || long[i]));
    let added: Vec<usize> = (0..long.len()).filter(|&i| long[i] && !short[i]).collect();
    assert!(!added.is_empty());
    for i in added {
        let mut cell = i;
        while !short[cell] {
            cell = down[cell].expect("a traced head drains into its river");
        }
    }
}

#[test]
fn lake_water_levels_are_consistent() {
    let mut lakes = 0;
    for seed in [1, 2, 3, 4] {
        let (graph, elevation, hydrology) = world(seed, &HydrologyConfig::default());
        let lake = hydrology.cell_lake();
        let level = hydrology.cell_water_level();
        let count = lake.iter().flatten().max().map_or(0, |&l| l as usize + 1);
        lakes += count;
        let mut lake_level = vec![None; count];
        for i in 0..lake.len() {
            let Some(l) = lake[i] else {
                assert_eq!(level[i], hydrology.cell_elevation()[i]);
                continue;
            };
            assert!(!elevation.cell_is_ocean()[i]);
            assert!(hydrology.cell_elevation()[i] <= level[i]);
            assert_eq!(*lake_level[l as usize].get_or_insert(level[i]), level[i]);
            for (_, j) in graph.neighbors(world_builder::CellId(i as u32)) {
                if let Some(m) = lake[j.0 as usize] {
                    assert!(m == l || level[j.0 as usize] != level[i]);
                }
            }
        }
        assert!(lake_level.iter().all(Option::is_some));
    }
    assert!(lakes > 0);
}

#[test]
fn strahler_orders_are_valid() {
    let (graph, _, hydrology) = world(5, &dense());
    let down = downstream(&graph, &hydrology);
    let rivers = hydrology.cell_is_river();
    let order = hydrology.cell_strahler();
    let mut inflows: Vec<Vec<u8>> = vec![Vec::new(); down.len()];
    for i in 0..down.len() {
        assert_eq!(order[i] > 0, rivers[i]);
        if let Some(j) = down[i]
            && rivers[i]
            && rivers[j]
        {
            inflows[j].push(order[i]);
        }
    }
    assert!(order.iter().any(|&o| o >= 2));
    for i in (0..down.len()).filter(|&i| rivers[i]) {
        let highest = inflows[i].iter().copied().max().unwrap_or(0);
        let meet = inflows[i].iter().filter(|&&o| o == highest).count() >= 2;
        let expected = match (highest, meet) {
            (0, _) => 1,
            (h, true) => h + 1,
            (h, false) => h,
        };
        assert_eq!(order[i], expected);
    }
}

#[test]
fn rejects_out_of_range_parameters() {
    let tessellation = Tessellation::GoldbergSphere {
        max_cells: 500,
        jitter: 0.0,
    };
    let graph = WorldGraph::new(tessellation, 1, None).unwrap();
    let tectonics = TectonicsLayer::generate(&graph, &TectonicsConfig::default(), 1).unwrap();
    let elevation =
        ElevationLayer::generate(&graph, &tectonics, &ElevationConfig::default(), 1).unwrap();
    let climate = ClimateLayer::generate(&graph, &elevation, &ClimateConfig::default(), 1).unwrap();
    let cases: [fn(&mut HydrologyConfig); 8] = [
        |c| c.carve_max_drop = 1.5,
        |c| c.smoothing_depth = -0.1,
        |c| c.smoothing_distance = 0.0,
        |c| c.river_threshold = -1.0,
        |c| c.river_source_min_elevation = 2.0,
        |c| c.river_head_fraction = 1.5,
        |c| c.lake_evaporation_ratio = f32::NAN,
        |c| c.river_threshold = 1e9,
    ];
    for case in cases {
        let mut config = HydrologyConfig::default();
        case(&mut config);
        let result = HydrologyLayer::generate(&graph, &elevation, &climate, &config);
        assert!(matches!(
            result,
            Err(WorldgenError::InvalidParameter { .. })
        ));
    }
}

#[test]
fn the_climate_follows_the_new_terrain_and_lakes() {
    let seed = 3;
    let tessellation = Tessellation::GoldbergSphere {
        max_cells: 20000,
        jitter: DEFAULT_JITTER,
    };
    let graph = WorldGraph::new(tessellation, seed, None).unwrap();
    let tectonics = TectonicsLayer::generate(&graph, &TectonicsConfig::default(), seed).unwrap();
    let elevation =
        ElevationLayer::generate(&graph, &tectonics, &ElevationConfig::default(), seed).unwrap();
    let config = ClimateConfig::default();
    let before = ClimateLayer::generate(&graph, &elevation, &config, seed).unwrap();
    let hydrology =
        HydrologyLayer::generate(&graph, &elevation, &before, &HydrologyConfig::default()).unwrap();
    let mut after = before.clone();
    after
        .update(&graph, &elevation, &hydrology, &config)
        .unwrap();

    let level = hydrology.cell_water_level();
    let mut changed = 0;
    for (i, &new) in level.iter().enumerate() {
        let old = elevation.cell_elevation()[i].max(0.0);
        let new = new.max(0.0);
        let warming = after.cell_temperature()[i] - before.cell_temperature()[i];
        if old == new {
            assert_eq!(warming, 0.0);
        } else {
            changed += 1;
            assert!((warming - config.elevation_lapse * (old - new)).abs() < 1e-3);
        }
    }
    assert!(changed > 0);
    assert_ne!(after.cell_precipitation(), before.cell_precipitation());
}

#[test]
fn lakes_grow_as_lake_evaporation_drops() {
    for seed in 1..=6 {
        let mut previous = 0;
        for ratio in [1.5, 1.0, 0.5] {
            let mut config = HydrologyConfig::default();
            config.lake_evaporation_ratio = ratio;
            let (_, _, hydrology) = world(seed, &config);
            let lakes = hydrology.cell_lake().iter().filter(|l| l.is_some()).count();
            assert!(
                lakes >= previous,
                "seed {seed}: {lakes} lake cells at {ratio}, {previous} before"
            );
            previous = lakes;
        }
    }
}

#[test]
fn lake_outlets_carry_a_river() {
    for seed in 1..=6 {
        let (graph, _, hydrology) = world(seed, &HydrologyConfig::default());
        let down = downstream(&graph, &hydrology);
        let lake = hydrology.cell_lake();
        for i in (0..lake.len()).filter(|&i| lake[i].is_some()) {
            if let Some(j) = down[i].filter(|&j| lake[j] != lake[i] && lake[j].is_none()) {
                assert!(
                    hydrology.cell_is_river()[j],
                    "seed {seed}: lake outlet {i} -> {j}"
                );
            }
        }
    }
}
