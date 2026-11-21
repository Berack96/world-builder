//! Biome classification, tie-break and smoothing.

use world_builder::{
    Biome, BiomeConfig, BiomeLayer, CellId, ClimateConfig, ClimateLayer, DEFAULT_JITTER,
    ElevationConfig, ElevationLayer, HydrologyConfig, HydrologyLayer, Surface, TectonicsConfig,
    TectonicsLayer, Tessellation, WorldGraph, WorldgenError,
};

struct World {
    graph: WorldGraph,
    elevation: ElevationLayer,
    climate: ClimateLayer,
    hydrology: HydrologyLayer,
}

fn world(seed: u64, tessellation: Tessellation) -> World {
    let graph = WorldGraph::new(tessellation, seed, None).unwrap();
    let tectonics = TectonicsLayer::generate(&graph, &TectonicsConfig::default(), seed).unwrap();
    let elevation =
        ElevationLayer::generate(&graph, &tectonics, &ElevationConfig::default(), seed).unwrap();
    let climate =
        ClimateLayer::generate(&graph, &elevation, &ClimateConfig::default(), seed).unwrap();
    let hydrology =
        HydrologyLayer::generate(&graph, &elevation, &climate, &HydrologyConfig::default())
            .unwrap();
    World {
        graph,
        elevation,
        climate,
        hydrology,
    }
}

fn sphere(seed: u64) -> World {
    world(
        seed,
        Tessellation::GoldbergSphere {
            max_cells: 5000,
            jitter: DEFAULT_JITTER,
        },
    )
}

fn biomes(world: &World, config: &BiomeConfig) -> Result<BiomeLayer, WorldgenError> {
    BiomeLayer::generate(
        &world.graph,
        &world.elevation,
        &world.climate,
        &world.hydrology,
        config,
    )
}

fn unsmoothed() -> BiomeConfig {
    let mut config = BiomeConfig::default();
    config.smoothing = false;
    config
}

fn surface(world: &World, i: usize) -> Surface {
    if world.elevation.cell_is_ocean()[i] {
        Surface::Ocean
    } else if world.hydrology.cell_lake()[i].is_some() {
        Surface::Lake
    } else {
        Surface::Land
    }
}

fn fits(biome: &Biome, cell: Surface) -> bool {
    biome.surface == Surface::Any || biome.surface == cell
}

#[test]
fn every_cell_lies_in_its_biome() {
    let config = unsmoothed();
    for seed in [1, 2] {
        let world = sphere(seed);
        let layer = biomes(&world, &config).unwrap();
        for (i, &b) in layer.cell_biome().iter().enumerate() {
            let biome = &config.biomes[usize::from(b)];
            let values = [
                world.climate.cell_temperature()[i],
                world.climate.cell_humidity()[i],
                world.hydrology.cell_elevation()[i],
            ];
            let ranges = [biome.temperature, biome.humidity, biome.elevation];
            assert!(fits(biome, surface(&world, i)));
            assert!(
                ranges
                    .iter()
                    .zip(values)
                    .all(|(r, v)| r[0] <= v && v <= r[1])
            );
        }
    }
}

#[test]
fn the_default_table_covers_every_topology() {
    let tessellations = [
        Tessellation::PlanarHex {
            max_cells: 3000,
            aspect_ratio: 2.0,
            jitter: DEFAULT_JITTER,
        },
        Tessellation::TorusHex {
            max_cells: 3000,
            aspect_ratio: 2.0,
            jitter: DEFAULT_JITTER,
        },
        Tessellation::RingHex {
            max_cells: 3000,
            width_ratio: 0.2,
            overshoot: 0.1,
            jitter: DEFAULT_JITTER,
        },
        Tessellation::QuadSphere { max_cells: 3000 },
    ];
    for tessellation in tessellations {
        let layer = biomes(&world(3, tessellation), &BiomeConfig::default()).unwrap();
        // Several biomes, not a single one everywhere.
        let mut seen = layer.cell_biome().to_vec();
        seen.sort_unstable();
        seen.dedup();
        assert!(seen.len() >= 5, "{tessellation:?}: {seen:?}");
    }
}

#[test]
fn ties_go_to_the_closest_temperature_centre() {
    let world = sphere(4);
    let any = |name: &str, temperature| Biome {
        name: name.to_string(),
        surface: Surface::Any,
        temperature,
        humidity: [-1000.0, 1000.0],
        elevation: [-1000.0, 1000.0],
    };
    let mut config = unsmoothed();
    // Centres 0 and -50: the cold one wins below -25.
    config.biomes = vec![any("wide", [-100.0, 100.0]), any("cold", [-100.0, 0.0])];
    let layer = biomes(&world, &config).unwrap();
    for (i, &b) in layer.cell_biome().iter().enumerate() {
        let t = world.climate.cell_temperature()[i];
        let expected = if (t + 50.0).abs() < t.abs() { 1 } else { 0 };
        assert_eq!(b, expected, "temperature {t}");
    }
    assert!(layer.cell_biome().contains(&0) && layer.cell_biome().contains(&1));
}

#[test]
fn smoothing_is_stable() {
    let config = BiomeConfig::default();
    for seed in [1, 2, 3] {
        let world = sphere(seed);
        let before = biomes(&world, &unsmoothed()).unwrap();
        let after = biomes(&world, &config).unwrap();
        assert_ne!(before.cell_biome(), after.cell_biome());
        let biome = after.cell_biome();
        for i in 0..biome.len() {
            let neighbors: Vec<u16> = world
                .graph
                .neighbors(CellId(i as u32))
                .map(|(_, j)| biome[j.0 as usize])
                .collect();
            assert!(fits(
                &config.biomes[usize::from(biome[i])],
                surface(&world, i)
            ));
            for &b in &neighbors {
                let count = neighbors.iter().filter(|&&x| x == b).count();
                let fits = fits(&config.biomes[usize::from(b)], surface(&world, i));
                assert!(
                    b == biome[i] || 2 * count <= neighbors.len() || !fits,
                    "seed {seed}: cell {i} is still mostly surrounded by biome {b}"
                );
            }
        }
    }
}

#[test]
fn same_world_same_biomes() {
    let world = sphere(5);
    let config = BiomeConfig::default();
    assert_eq!(
        biomes(&world, &config).unwrap().cell_biome(),
        biomes(&world, &config).unwrap().cell_biome()
    );
}

#[test]
fn invalid_tables_are_rejected() {
    let world = sphere(6);
    let mut empty = BiomeConfig::default();
    empty.biomes.clear();
    let mut reversed = BiomeConfig::default();
    reversed.biomes[0].temperature = [10.0, -10.0];
    let mut not_finite = BiomeConfig::default();
    not_finite.biomes[0].humidity = [0.0, f32::NAN];
    let mut hole = BiomeConfig::default();
    hole.biomes.retain(|b| b.surface != Surface::Ocean);
    for config in [empty, reversed, not_finite, hole] {
        assert!(matches!(
            biomes(&world, &config),
            Err(WorldgenError::InvalidParameter { name: "biomes", .. })
        ));
    }
}
