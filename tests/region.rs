//! Region segmentation: connected, maximal regions with their area and cell count.

use world_builder::{
    CellId, DEFAULT_JITTER, GeneratedWorld, PlanetBuilder, RegionConfig, RegionLayer, Regions,
    Tessellation, WorldgenConfig, WorldgenError,
};

fn world(tessellation: Tessellation) -> GeneratedWorld {
    PlanetBuilder::new(tessellation, 1).build().unwrap()
}

fn sphere() -> GeneratedWorld {
    world(Tessellation::GoldbergSphere {
        max_cells: 5000,
        jitter: DEFAULT_JITTER,
    })
}

/// Cell each cell drains to.
fn downstream(world: &GeneratedWorld, i: usize) -> Option<usize> {
    let edge = world.hydrology.cell_downstream()[i]?;
    world
        .graph
        .neighbors(CellId(i as u32))
        .find(|&(e, _)| e == edge)
        .map(|(_, j)| j.0 as usize)
}

/// Checks that each region is connected, that `joined` neighbors share a region, that ids follow
/// the lowest cell id, and that areas and counts add up.
fn check(world: &GeneratedWorld, regions: &Regions, joined: impl Fn(usize, usize) -> bool) {
    let graph = &world.graph;
    let cell_region = regions.cell_region();
    let mut area = vec![0.0f64; regions.len()];
    let mut count = vec![0u32; regions.len()];
    let mut next_id = 0;
    for (i, region) in cell_region.iter().enumerate() {
        let Some(r) = region else { continue };
        let r = r.0 as usize;
        assert!(r <= next_id, "ids follow the lowest cell id");
        next_id = next_id.max(r + 1);
        area[r] += f64::from(graph.cell_area()[i]);
        count[r] += 1;
        for (_, j) in graph.neighbors(CellId(i as u32)) {
            let j = j.0 as usize;
            if joined(i, j) {
                assert_eq!(cell_region[j], *region, "joined neighbors share a region");
            }
        }
    }
    assert_eq!(count, regions.region_cell_count());
    for (a, &b) in area.iter().zip(regions.region_area()) {
        assert!((*a as f32 - b).abs() <= 1e-4 * b);
    }
    // Connected: a flood from the first cell of each region reaches all of it.
    let mut seen = vec![false; cell_region.len()];
    for start in 0..cell_region.len() {
        let Some(r) = cell_region[start] else {
            continue;
        };
        if seen[start] {
            continue;
        }
        let (mut stack, mut reached) = (vec![start], 0);
        seen[start] = true;
        while let Some(i) = stack.pop() {
            reached += 1;
            for (_, j) in graph.neighbors(CellId(i as u32)) {
                let j = j.0 as usize;
                if !seen[j] && cell_region[j] == Some(r) {
                    seen[j] = true;
                    stack.push(j);
                }
            }
        }
        assert_eq!(reached, count[r.0 as usize], "regions are connected");
    }
}

#[test]
fn regions_are_connected_and_maximal() {
    let world = sphere();
    let regions = &world.regions;
    let ocean = world.elevation.cell_is_ocean();
    let mountain = regions.mountain_ranges().cell_region();
    let biome = world.biomes.cell_biome();
    for i in 0..ocean.len() {
        assert_eq!(
            regions.landmasses().cell_region()[i].is_some(),
            !ocean[i],
            "land masses cover the land"
        );
        assert_eq!(regions.oceans().cell_region()[i].is_some(), ocean[i]);
        assert_eq!(
            regions.drainage_basins().cell_region()[i].is_some(),
            !ocean[i]
        );
        assert!(regions.biome_areas().cell_region()[i].is_some());
        if mountain[i].is_some() {
            assert!(world.hydrology.cell_elevation()[i] >= 0.7);
            assert!(world.hydrology.cell_lake()[i].is_none());
        }
    }
    check(&world, regions.landmasses(), |i, j| !ocean[i] && !ocean[j]);
    check(&world, regions.oceans(), |i, j| ocean[i] && ocean[j]);
    check(&world, regions.mountain_ranges(), |i, j| {
        mountain[i].is_some() && mountain[j].is_some()
    });
    check(&world, regions.biome_areas(), |i, j| biome[i] == biome[j]);
    for kind in [regions.oceans(), regions.mountain_ranges()] {
        assert!(!kind.is_empty());
    }
}

#[test]
fn a_basin_holds_the_land_upstream_of_one_outlet() {
    let world = sphere();
    let ocean = world.elevation.cell_is_ocean();
    let basins = world.regions.drainage_basins();
    let lake = world.hydrology.cell_lake();
    let mut outlets: Vec<Vec<(bool, u32)>> = vec![Vec::new(); basins.len()];
    for i in (0..ocean.len()).filter(|&i| !ocean[i]) {
        match downstream(&world, i).filter(|&j| !ocean[j]) {
            Some(j) => assert_eq!(basins.cell_region()[j], basins.cell_region()[i]),
            // A lake with no outlet drains nowhere from every cell: it counts once.
            None => {
                let basin = &mut outlets[basins.cell_region()[i].unwrap().0 as usize];
                let key = lake[i].map_or((false, i as u32), |l| (true, l));
                if !basin.contains(&key) {
                    basin.push(key);
                }
            }
        }
    }
    let outlets: Vec<usize> = outlets.iter().map(Vec::len).collect();
    assert!(outlets.iter().all(|&o| o == 1), "one outlet per basin");
    assert!(basins.len() > 1);
}

#[test]
fn every_topology_gets_regions() {
    let (max_cells, aspect_ratio) = (2000, 2.0);
    for tessellation in [
        Tessellation::VoronoiPlane {
            max_cells,
            aspect_ratio,
        },
        Tessellation::TorusHex {
            max_cells,
            aspect_ratio,
            jitter: 0.0,
        },
    ] {
        let world = world(tessellation);
        assert!(!world.regions.landmasses().is_empty());
        let total: u32 = world.regions.biome_areas().region_cell_count().iter().sum();
        assert_eq!(total, world.graph.cell_count());
    }
}

#[test]
fn invalid_mountain_elevation_is_rejected() {
    let world = sphere();
    for value in [-0.1, 1.5, f32::NAN] {
        let mut config = RegionConfig::default();
        config.mountain_elevation = value;
        let result = RegionLayer::generate(
            &world.graph,
            &world.elevation,
            &world.hydrology,
            &world.biomes,
            &config,
        );
        assert!(matches!(
            result,
            Err(WorldgenError::InvalidParameter {
                name: "mountain_elevation",
                ..
            })
        ));
        let mut config = WorldgenConfig::default();
        config.regions.mountain_elevation = value;
        let built = PlanetBuilder::new(Tessellation::QuadSphere { max_cells: 100 }, 1)
            .with_config(config)
            .build();
        assert!(built.is_err());
    }
}
